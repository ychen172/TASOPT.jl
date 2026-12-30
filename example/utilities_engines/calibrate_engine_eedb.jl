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

"""
    evaluate_engine(par, spec, data; sls=FlightCond(0,0), quiet=true)
        -> (; sized::Bool, eng, res::Vector{Union{Nothing,TFOperRes}})

Size the engine, then run every EEDB row at SLS with its thrust prescribed and zero offtakes.
Rows are run in decreasing-thrust order, each warm-started from the last converged row (a cold
start from the design point is unreliable at idle). A row that throws gives `nothing`; a row that
returns but did not converge is kept (check `.Lconv`).
"""
function evaluate_engine(par::RunEngine.TFParams, spec::RunEngine.TFDesignSpec, data::EEDBData;
                         sls::RunEngine.FlightCond = RunEngine.FlightCond(0.0, 0.0), quiet::Bool = true)
    run() = begin
        res = Vector{Union{Nothing,RunEngine.TFOperRes}}(nothing, length(data.Fn_N))
        eng = nothing
        try
            eng, _, _ = RunEngine.size_engine(par, spec)
            eng.des.Lconv || return (; sized = false, eng, res)
        catch e
            e isa InterruptException && rethrow()
            return (; sized = false, eng, res)
        end
        guess = nothing
        for i in eachindex(data.Fn_N)
            try
                r, _ = RunEngine.run_offdes(eng, sls; Fe = data.Fn_N[i], mofft = 0.0, Pofft = 0.0, guess = guess)
                res[i] = r
                r.Lconv && (guess = r)
            catch e
                e isa InterruptException && rethrow()
            end
        end
        (; sized = true, eng, res)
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
"""
function make_obj(par0::RunEngine.TFParams, spec0::RunEngine.TFDesignSpec,
                  parameters::AbstractVector{<:ObjectiveFactory.Parameter}, data::EEDBData;
                  pilc_expo::Union{Nothing,Real} = nothing, eta_range = nothing, pen_wei::AbstractVector{<:Real} = [1/3, 1/3, 1/3],
                  print_every::Int = 50, pen_failed_sizing::Real = 10000.0, pen_failed_engine::Real = 300.0)
    isempty(parameters) && throw(ArgumentError("`parameters` cannot be empty"))
    length(pen_wei) == 3 || throw(ArgumentError("three weights needed: fuel flow, OPR, BPR"))
    hist = ObjectiveFactory.OptHistory()
    count = 0
    function obj!(x, grad)
        (grad === nothing || isempty(grad)) || throw(ArgumentError("No gradient available; use derivative-free NLopt algorithms"))
        count += 1
        par, spec = apply_params(par0, spec0, parameters, x; pilc_expo, eta_range)
        ev = evaluate_engine(par, spec, data)
        pen = eedb_penalty(ev, data; pen_wei, pen_failed_sizing, pen_failed_engine)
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
                    seed::Union{Nothing,Integer} = nothing)
    seed === nothing || NLopt.srand(seed)
    (; obj!, hist) = make_obj(par0, spec0, parameters, data; pilc_expo, eta_range, pen_wei, print_every)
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
