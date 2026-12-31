module CalibEngineEEDB
#==========================================================================================
  Aircraft-free engine calibration against ICAO EEDB data, built on RunEngine.size_engine /
  RunEngine.run_offdes (no aircraft sizing inside the loop).

  One engine per family: every rated thrust in the CSV is a take-off rating of the SAME
  physical engine. The engine is sized once at the design point (cruise), then each EEDB row is
  run at SLS with its thrust prescribed (FixedFeOffDes) and zero offtakes (EEDB conditions).

  Residuals (same form and weighting as CaliEng.make_obj):
    fuel flow at every row; OPR (= pilc*pihc) and BPR at the rows that carry them (rated rows).
==========================================================================================#
using TASOPT
using NLopt
using Printf
using CSV
using DataFrames
using Logging
include(__TASOPTindices__)
import ..RunEngine
import ..ObjectiveFactory

"""EEDB reference points (one row per CSV row, highest thrust first). `missing` = not given."""
struct EEDBData
    Fn_N::Vector{Float64}
    Wf_kgs::Vector{Float64}
    OPR::Vector{Union{Missing,Float64}}
    BPR::Vector{Union{Missing,Float64}}
    EINOx::Vector{Float64}
    EICO::Vector{Float64}
    EIUHC::Vector{Float64}
end

"""
    load_eedb_csv(path) -> EEDBData

Read a CSV produced from the EEDB raw sheets (columns `Thrust [kN]`, `BPR`, `OPR`, `Wf [kg/s]`,
`EINOx [g/kg]`, `EICO [g/kg]`, `EIUHC [g/kg]`). Rows are sorted by decreasing thrust, which is
also the warm-start order used by `evaluate_engine`.
"""
function load_eedb_csv(path::AbstractString)
    df = CSV.read(path, DataFrame; missingstring = "")
    df = sort(df, "Thrust [kN]"; rev = true)
    tofl(v) = [ismissing(x) ? missing : Float64(x) for x in v]
    return EEDBData(Float64.(df[!, "Thrust [kN]"]) .* 1e3, Float64.(df[!, "Wf [kg/s]"]),
                    tofl(df[!, "OPR"]), tofl(df[!, "BPR"]),
                    Float64.(df[!, "EINOx [g/kg]"]), Float64.(df[!, "EICO [g/kg]"]), Float64.(df[!, "EIUHC [g/kg]"]))
end

"""
    apply_params(par0, spec0, parameters, x; pilc_expo=nothing) -> (par, spec)

Copy `par0::TFParams` / `spec0::TFDesignSpec` and overwrite the fields named by `parameters`
(`Parameter` names are `:(par.<field>)` for TFParams or `:(spec.<field>)` for TFDesignSpec,
e.g. `:(par.epolf)`, `:(spec.BPR)`; only the last field name is used) with `x`.
Technology-level mode: a parameter named `:(par.eta_t)` sets ALL five map-peak polytropic
efficiencies at once, `e_i = eta_range.lo[i] + eta_t*(eta_range.hi[i] - eta_range.lo[i])`
(order fan, LPC, HPC, HPT, LPT; `eta_t` in [0,1]), so a higher `eta_t` means every component is
better. `eta_range` must then be given as `(lo = [...5], hi = [...5])`.
If `pilc_expo` is given, the LPC pressure ratio is tied to the HPC one as `pilc = pihc^pilc_expo`
(equal stage pressure ratio, `pilc_expo` = n_stage_LPC / n_stage_HPC); `pilc` must then not be
one of the calibrated parameters.
"""
function apply_params(par0::RunEngine.TFParams, spec0::RunEngine.TFDesignSpec,
                      parameters::AbstractVector{<:ObjectiveFactory.Parameter}, x::AbstractVector{<:Real};
                      pilc_expo::Union{Nothing,Real} = nothing, eta_range = nothing)
    par = deepcopy(par0)
    kw = Dict{Symbol,Any}(f => getfield(spec0, f) for f in fieldnames(RunEngine.TFDesignSpec))
    for (p, v) in zip(parameters, x)
        f = param_field(p)
        if f == :eta_t
            eta_range === nothing && error("Parameter eta_t needs `eta_range = (lo = [...], hi = [...])`")
            e = eta_range.lo .+ Float64(v) .* (eta_range.hi .- eta_range.lo)
            par.epolf, par.epollc, par.epolhc, par.epolht, par.epollt = e
        elseif hasfield(RunEngine.TFParams, f)
            setfield!(par, f, Float64(v))
        elseif haskey(kw, f)
            kw[f] = Float64(v)
        else
            error("Calibration parameter $(f) is neither a TFParams nor a TFDesignSpec field")
        end
    end
    if pilc_expo !== nothing
        any(p -> param_field(p) == :pilc, parameters) && error("pilc is tied to pihc (pilc_expo given) and cannot also be calibrated")
        kw[:pilc] = kw[:pihc]^pilc_expo
    end
    return par, RunEngine.TFDesignSpec(; kw...)
end

"""Copy of an (immutable) TFDesignSpec with some fields replaced, e.g. `respec(spec; Tt4_TO = 1800.0)`."""
respec(s::RunEngine.TFDesignSpec; kw...) =
    RunEngine.TFDesignSpec(; (f => getfield(s, f) for f in fieldnames(RunEngine.TFDesignSpec))..., kw...)

"""
    size_engine_corner(par, spec; Fe_rated, cond_corner=FlightCond(0, 0; ΔT=15), Tt4_TO0=spec.Tt4+50,
                       tol=0.5, maxiter=30) -> (; eng, Tt4_TO, converged, spec, iters)

Size the engine with turbine cooling sized at the take-off flat-rating corner point instead of at
a prescribed take-off Tt4. A flat-rated engine holds rated thrust up to the corner ambient
temperature and reaches its maximum Tt4 exactly there, so that is the hottest rated-thrust
operating point and the natural cooling-sizing condition. (EASA TCDS E.003 Issue 06 Sec. 6.1:
CFM56-5B3 take-off thrust "constant ... below 30 °C" = ISA+15 at sea level; for the CFM56-7B,
TCDS E.004 does not state it, secondary sources give 30 °C.)

Fixed-point loop on the cooling-sizing Tt4 (Tt4_TO):
  1. size_engine with cooling sized at (cond_corner, Tt4_TO)          [RunEngine.size_engine]
  2. run off-design at cond_corner with Fe = Fe_rated, no offtakes -> Tt4_corner
  3. Tt4_TO = Tt4_corner; repeat until |change| < tol [K]
`spec.cond_TO`/`spec.Tt4_TO` are overwritten; everything else in `spec` is the design point.
Throws if sizing or the corner off-design point does not converge (the caller treats it as a failed
evaluation).
"""
function size_engine_corner(par::RunEngine.TFParams, spec::RunEngine.TFDesignSpec; Fe_rated::Real,
                            cond_corner::RunEngine.FlightCond = RunEngine.FlightCond(0.0, 0.0; ΔT = 15.0),
                            Tt4_TO0::Real = spec.Tt4 + 50.0, tol::Real = 0.5, maxiter::Int = 30)
    Tt4_TO = Float64(Tt4_TO0)
    eng = nothing; spec_c = spec; guess = nothing; converged = false; iters = 0
    for iter in 1:maxiter
        iters = iter
        spec_c = respec(spec; cond_TO = cond_corner, Tt4_TO = Tt4_TO)
        eng, _, _ = RunEngine.size_engine(par, spec_c)
        eng.des.Lconv || error("size_engine_corner: design point not converged (iteration $iter)")
        r, _ = RunEngine.run_offdes(eng, cond_corner; Fe = Fe_rated, mofft = 0.0, Pofft = 0.0, guess = guess)
        r.Lconv || error("size_engine_corner: corner-point off-design not converged (iteration $iter)")
        guess = r
        change = abs(r.Tt4 - Tt4_TO)
        Tt4_TO = r.Tt4
        if change < tol
            converged = true
            break
        end
    end
    return (; eng, Tt4_TO, converged, spec = spec_c, iters)
end

"""Corrected-flow proxies at the four loss locations (only ratios to the reference point are used):
inlet (fan face, total flow), fan duct + nozzle (fan exit, bypass flow), core nozzle (LPT exit),
burner (HPC exit)."""
loss_wc(r::RunEngine.TFOperRes) = (pid  = r.mcore * (1 + r.BPR) * sqrt(r.Tt2) / r.pt2,
                                   pifn = r.mcore * r.BPR * sqrt(r.Tt21) / r.pt21,
                                   pitn = r.mcore * (1 + r.ff) * sqrt(r.Tt5) / r.pt5,
                                   pib  = r.mcore * sqrt(r.Tt3) / r.pt3)

set_losses!(p::RunEngine.TFParams, L) = (p.pid = L.pid; p.pifn = L.pifn; p.pitn = L.pitn; p.pib = L.pib; p)

"""Recommended fast loss-iteration settings for `evaluate_engine` / `make_obj` / `calibrate!`: warm start from the
previous row, tol 1e-4, full step for 6 passes then 0.5. Splat as `FAST_LOSSES...`."""
const FAST_LOSSES = (loss_opts = (tol = 1e-4, relax = 1.0, relax_iters = 6), loss_warm = true)

"""
    run_offdes_scaled_losses(eng, cond, Fe, guess, L0, WD; Lstart=L0, maxiter=30, tol=1e-6,
                             relax=0.5, relax_iters=maxiter) -> (r, L)

Off-design point with each pressure loss scaled by corrected flow squared,
`1 - pi = (1 - pi_D) * (Wc / Wc_D)^2`, where `L0` holds the design pressure ratios and `WD` the
reference corrected flows (`loss_wc` at the design point). Fixed-point iteration on the losses,
starting from `Lstart` (e.g. the previous row's converged losses), with step `relax` for the
first `relax_iters` passes and 0.5 under-relaxation after that (fallback if a full step
oscillates). Retried from a cold start if a warm-started point fails. Mutates the losses in
`eng.par`; the caller restores them. Defaults reproduce the original behaviour (cold start,
tol 1e-6, 0.5 relaxation); `tol=1e-4, relax=1.0, relax_iters=6` with warm `Lstart` gives the
same fuel flow to ~0.02 % and T3 to ~0.01 K in about a quarter of the solves.
"""
function run_offdes_scaled_losses(eng, cond::RunEngine.FlightCond, Fe::Real, guess, L0, WD;
                                  Lstart = L0, maxiter::Int = 30, tol::Real = 1e-6,
                                  relax::Real = 0.5, relax_iters::Int = maxiter)
    L = Lstart; r = nothing
    for it in 1:maxiter
        set_losses!(eng.par, L)
        r, _ = RunEngine.run_offdes(eng, cond; Fe = Fe, mofft = 0.0, Pofft = 0.0, guess = guess)
        if !r.Lconv && guess !== nothing
            r, _ = RunEngine.run_offdes(eng, cond; Fe = Fe, mofft = 0.0, Pofft = 0.0, guess = nothing)
        end
        r.Lconv || return (r, L)
        W = loss_wc(r)
        Lnew = NamedTuple{keys(L0)}(Tuple(1 - (1 - L0[k]) * (W[k] / WD[k])^2 for k in keys(L0)))
        maximum(abs(Lnew[k] - L[k]) for k in keys(L0)) < tol && return (r, Lnew)
        w = it <= relax_iters ? relax : 0.5
        L = NamedTuple{keys(L0)}(Tuple(w * Lnew[k] + (1 - w) * L[k] for k in keys(L0)))
    end
    r.Lconv = false     # losses did not settle
    return (r, L)
end

"""
    evaluate_engine(par, spec, data; sls=FlightCond(0,0), quiet=true, corner=nothing, scale_losses=false)
        -> (; sized::Bool, eng, res::Vector{Union{Nothing,TFOperRes}}, Tt4_TO)

Size the engine, then run every EEDB row at SLS with its thrust prescribed and zero offtakes.
Rows are run in decreasing-thrust order, each warm-started from the last converged row (a cold
start from the design point is unreliable at idle). A row that throws gives `nothing`; a row that
returns but did not converge is kept (check `.Lconv`). With `corner = nothing`
cooling is sized as in `spec` (cond_TO, Tt4_TO). With `corner = (; Fe_rated, cond_corner)` (cond_corner
optional, default SLS ISA+15) cooling is sized at the flat-rating corner point via `size_engine_corner`,
and the resulting cooling-sizing Tt4 is returned as `Tt4_TO` (NaN otherwise).

With `scale_losses = true` the inlet, fan duct/nozzle, core nozzle and burner pressure losses
(`pid`, `pifn`, `pitn`, `pib`) are scaled at each row by corrected flow squared relative to the
design point (`spec.cond`, `spec.Fe`), via `run_offdes_scaled_losses`, instead of held at their
design values. Sizing is unchanged. The losses in `par` are restored afterwards.
`loss_opts` (NamedTuple) is passed to `run_offdes_scaled_losses` (`tol`, `relax`, `relax_iters`,
`maxiter`); with `loss_warm = true` each row's loss iteration starts from the previous converged
row's losses instead of the design losses. `FAST_LOSSES` holds the recommended fast settings:
`evaluate_engine(...; scale_losses = true, FAST_LOSSES...)`.
"""
function evaluate_engine(par::RunEngine.TFParams, spec::RunEngine.TFDesignSpec, data::EEDBData;
                         sls::RunEngine.FlightCond = RunEngine.FlightCond(0.0, 0.0), quiet::Bool = true,
                         corner = nothing, scale_losses::Bool = false,
                         loss_opts::NamedTuple = NamedTuple(), loss_warm::Bool = false)
    run() = begin
        res = Vector{Union{Nothing,RunEngine.TFOperRes}}(nothing, length(data.Fn_N))
        eng = nothing
        Tt4_TO = NaN
        try
            if corner === nothing
                eng, _, _ = RunEngine.size_engine(par, spec)
            else
                sc = size_engine_corner(par, spec; corner...)
                sc.converged || return (; sized = false, eng = sc.eng, res, Tt4_TO = sc.Tt4_TO)
                eng, Tt4_TO = sc.eng, sc.Tt4_TO
            end
            eng.des.Lconv || return (; sized = false, eng, res, Tt4_TO)
        catch e
            e isa InterruptException && rethrow()
            return (; sized = false, eng, res, Tt4_TO)
        end
        guess = nothing
        p = eng.par
        L0 = (pid = p.pid, pifn = p.pifn, pitn = p.pitn, pib = p.pib)
        try
            WD = nothing
            if scale_losses
                rD, _ = RunEngine.run_offdes(eng, spec.cond; Fe = spec.Fe, mofft = 0.0, Pofft = 0.0)
                rD.Lconv || return (; sized = false, eng, res, Tt4_TO)
                WD = loss_wc(rD)
            end
            Lprev = L0
            for i in eachindex(data.Fn_N)
                try
                    if scale_losses
                        r, Lr = run_offdes_scaled_losses(eng, sls, data.Fn_N[i], guess, L0, WD;
                                                         Lstart = loss_warm ? Lprev : L0, loss_opts...)
                        (loss_warm && r.Lconv) && (Lprev = Lr)
                    else
                        r, _ = RunEngine.run_offdes(eng, sls; Fe = data.Fn_N[i], mofft = 0.0, Pofft = 0.0, guess = guess)
                    end
                    res[i] = r
                    r.Lconv && (guess = r)
                catch e
                    e isa InterruptException && rethrow()
                end
            end
        catch e
            e isa InterruptException && rethrow()
            return (; sized = false, eng, res, Tt4_TO)
        finally
            set_losses!(p, L0)
        end
        (; sized = true, eng, res, Tt4_TO)
    end
    return quiet ? with_logger(run, NullLogger()) : run()
end

"""Field name a calibration Parameter refers to: `:(spec.BPR)` -> `:BPR`."""
param_field(p::ObjectiveFactory.Parameter) = Symbol(last(split(string(p.name), ".")))

fuel_flow(r::RunEngine.TFOperRes) = r.mcore * r.ff
opr(r::RunEngine.TFOperRes) = r.pilc * r.pihc

"""
    eedb_penalty(ev, data; pen_wei=[1/3,1/3,1/3], pen_failed_sizing=10000.0, pen_failed_engine=300.0)

Mean absolute % error of fuel flow, OPR and BPR (each averaged over the rows that carry it),
weighted by `pen_wei`, plus `pen_failed_engine` per row that threw or did not converge.
Same form as CaliEng.make_obj.
"""
function eedb_penalty(ev, data::EEDBData; pen_wei::AbstractVector{<:Real} = [1/3, 1/3, 1/3],
                      pen_failed_sizing::Real = 10000.0, pen_failed_engine::Real = 300.0)
    ev.sized || return Float64(pen_failed_sizing)
    nW = length(data.Wf_kgs); nO = count(!ismissing, data.OPR); nB = count(!ismissing, data.BPR)
    pen = 0.0
    for (i, r) in enumerate(ev.res)
        if r === nothing || !r.Lconv
            pen += pen_failed_engine
            continue
        end
        pen += 100 * abs(fuel_flow(r) - data.Wf_kgs[i]) / data.Wf_kgs[i] * pen_wei[1] / nW
        ismissing(data.OPR[i]) || (pen += 100 * abs(opr(r) - data.OPR[i]) / data.OPR[i] * pen_wei[2] / nO)
        ismissing(data.BPR[i]) || (pen += 100 * abs(r.BPR - data.BPR[i]) / data.BPR[i] * pen_wei[3] / nB)
    end
    return pen
end

"""
    make_obj(par0, spec0, parameters, data; pilc_expo, pen_wei, print_every, ...) -> (; obj!, hist)

NLopt objective (derivative-free only). Every call starts from the same `par0`/`spec0`.
`hist` (ObjectiveFactory.OptHistory) records every call whose engine sized; `hist.PFEI` holds
the penalty without the failed-row part, for comparison with the total.
With `fc_target` given, `fc_weight * 100 * |fc - fc_target| / fc_target` is added, where `fc` is the
sized take-off turbine cooling fraction (`eng.fc`). Use it with Tmetal (`:(spec.Tmetal)`) as a
calibrated parameter to pin cooling to a sourced value instead of fixing Tmetal.
"""
function make_obj(par0::RunEngine.TFParams, spec0::RunEngine.TFDesignSpec,
                  parameters::AbstractVector{<:ObjectiveFactory.Parameter}, data::EEDBData;
                  pilc_expo::Union{Nothing,Real} = nothing, eta_range = nothing, pen_wei::AbstractVector{<:Real} = [1/3, 1/3, 1/3],
                  print_every::Int = 50, pen_failed_sizing::Real = 10000.0, pen_failed_engine::Real = 300.0,
                  corner = nothing, scale_losses::Bool = false,
                  loss_opts::NamedTuple = NamedTuple(), loss_warm::Bool = false,
                  fc_target::Union{Nothing,Real} = nothing, fc_weight::Real = 1.0)
    isempty(parameters) && throw(ArgumentError("`parameters` cannot be empty"))
    length(pen_wei) == 3 || throw(ArgumentError("three weights needed: fuel flow, OPR, BPR"))
    hist = ObjectiveFactory.OptHistory()
    count = 0
    function obj!(x, grad)
        (grad === nothing || isempty(grad)) || throw(ArgumentError("No gradient available; use derivative-free NLopt algorithms"))
        count += 1
        par, spec = apply_params(par0, spec0, parameters, x; pilc_expo, eta_range)
        ev = evaluate_engine(par, spec, data; corner, scale_losses, loss_opts, loss_warm)
        pen = eedb_penalty(ev, data; pen_wei, pen_failed_sizing, pen_failed_engine)
        # optional cooling-fraction target: percent deviation of the sized take-off cooling fraction, times fc_weight
        (fc_target !== nothing && ev.sized) && (pen += fc_weight * 100 * abs(ev.eng.fc - fc_target) / fc_target)
        if ev.sized
            nfail = count_failed(ev)
            push!(hist.test_param, copy(x)); push!(hist.penalty, pen)
            push!(hist.PFEI, pen - nfail * pen_failed_engine)
            push!(hist.violations, Vector{ObjectiveFactory.Constraint}())
        end
        ObjectiveFactory.InFlightPrintOutBest(hist, print_every, count)
        return pen
    end
    return (; obj!, hist)
end

count_failed(ev) = count(r -> r === nothing || !r.Lconv, ev.res)

"""
    calibrate!(par0, spec0, parameters, data; pilc_expo, pen_wei,
               alg_glo=:GN_CRS2_LM, maxeval_glo=2000, alg_loc=:LN_NELDERMEAD, maxeval_loc=2000,
               ftol_rel=1e-8, run_global=true, print_every=50, seed=nothing)
        -> (; x_best, pen_best, hist, status_glo, status_loc)

Global (bounded) search then local polish from the global best. Both stages share one history.
The best point of the whole history is written back into `parameters[i].val`.
`seed` (Integer) seeds NLopt's RNG so CRS2's random initial population differs between runs:
independent CRS2 runs with different seeds act as a multistart. NLopt's RNG is process-global,
so run parallel seeds in separate processes (Distributed), not threads.
"""
function calibrate!(par0::RunEngine.TFParams, spec0::RunEngine.TFDesignSpec,
                    parameters::AbstractVector{<:ObjectiveFactory.Parameter}, data::EEDBData;
                    pilc_expo::Union{Nothing,Real} = nothing, eta_range = nothing, pen_wei::AbstractVector{<:Real} = [1/3, 1/3, 1/3],
                    alg_glo::Symbol = :GN_CRS2_LM, maxeval_glo::Int = 2000,
                    alg_loc::Symbol = :LN_NELDERMEAD, maxeval_loc::Int = 2000,
                    ftol_rel::Real = 1e-8, run_global::Bool = true, print_every::Int = 50,
                    seed::Union{Nothing,Integer} = nothing, corner = nothing, scale_losses::Bool = false,
                    loss_opts::NamedTuple = NamedTuple(), loss_warm::Bool = false,
                    fc_target::Union{Nothing,Real} = nothing, fc_weight::Real = 1.0)
    seed === nothing || NLopt.srand(seed)
    (; obj!, hist) = make_obj(par0, spec0, parameters, data; pilc_expo, eta_range, pen_wei, print_every, corner, scale_losses,
                              loss_opts, loss_warm, fc_target, fc_weight)
    lo = [p.bon_lo for p in parameters]; up = [p.bon_up for p in parameters]
    x0 = clamp.([p.val for p in parameters], lo, up)
    status_glo = :SKIPPED
    if run_global
        opt = NLopt.Opt(alg_glo, length(x0))
        opt.lower_bounds = lo; opt.upper_bounds = up
        opt.min_objective = obj!; opt.maxeval = maxeval_glo; opt.ftol_rel = ftol_rel
        (_, x_g, status_glo) = NLopt.optimize(opt, x0)
        x0 = copy(x_g)
    end
    opt = NLopt.Opt(alg_loc, length(x0))
    opt.lower_bounds = lo; opt.upper_bounds = up
    opt.initial_step = [p.d_val > 0 ? p.d_val : 0.05 * (p.bon_up - p.bon_lo) for p in parameters]
    opt.min_objective = obj!; opt.maxeval = maxeval_loc; opt.ftol_rel = ftol_rel
    (_, _, status_loc) = NLopt.optimize(opt, x0)
    isempty(hist.penalty) && error("No evaluation sized successfully")
    ib = argmin(hist.penalty)
    x_best = copy(hist.test_param[ib])
    for (p, v) in zip(parameters, x_best)
        p.val = v
    end
    return (; x_best, pen_best = hist.penalty[ib], hist, status_glo, status_loc)
end

"""
    residual_table(ev, data) -> DataFrame

Per-row comparison of the evaluated engine with the EEDB data, plus the combustor-inlet state
(Tt3, pt3, core flow, burner air = core flow less turbine cooling and offtake, burner fuel-air
ratio) and Tt4 at each row.
"""
function residual_table(ev, data::EEDBData)
    rows = NamedTuple[]
    for (i, r) in enumerate(ev.res)
        ok = r !== nothing
        push!(rows, (Fn_kN = data.Fn_N[i] / 1e3, conv = ok && r.Lconv,
            Wf_ref = data.Wf_kgs[i], Wf_mod = ok ? fuel_flow(r) : NaN,
            Wf_err_pct = ok ? 100 * (fuel_flow(r) / data.Wf_kgs[i] - 1) : NaN,
            OPR_ref = data.OPR[i], OPR_mod = ok ? opr(r) : NaN,
            OPR_err_pct = (ok && !ismissing(data.OPR[i])) ? 100 * (opr(r) / data.OPR[i] - 1) : missing,
            BPR_ref = data.BPR[i], BPR_mod = ok ? r.BPR : NaN,
            BPR_err_pct = (ok && !ismissing(data.BPR[i])) ? 100 * (r.BPR / data.BPR[i] - 1) : missing,
            Tt4_K = ok ? r.Tt4 : NaN, Tt3_K = ok ? r.Tt3 : NaN, pt3_kPa = ok ? r.pt3 / 1e3 : NaN,
            mcore_kgs = ok ? r.mcore : NaN, mburner_kgs = ok ? r.mburner : NaN,
            FAR_burner = ok ? fuel_flow(r) / r.mburner : NaN, EINOx_ref = data.EINOx[i], EICO_ref = data.EICO[i]))
    end
    return DataFrame(rows)
end

"""Flatten a plain struct (TFParams / TFDesignSpec, FlightCond fields expanded) into a 2-column DataFrame."""
function struct_table(s)
    names = String[]; vals = Any[]
    for f in fieldnames(typeof(s))
        v = getfield(s, f)
        if v isa RunEngine.FlightCond
            for g in fieldnames(RunEngine.FlightCond)
                push!(names, "$(f).$(g)"); push!(vals, getfield(v, g))
            end
        else
            push!(names, String(f)); push!(vals, v)
        end
    end
    return DataFrame(name = names, value = vals)
end

end #CalibEngineEEDB
