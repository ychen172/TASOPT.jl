#==========================================================================================
  CFM56-7B calibration against ICAO EEDB + Girão (2023) TAP test-cell reference point, swept over the
  parameters the data cannot pin (HPT, LPT polytropic efficiency, Tmetal). Each sweep point is a full
  calibration (GN_CRS2_LM then LN_NELDERMEAD).

  Design point: SLS ISA, Fn = 125.73 kN (Girão Fig 4.9, TAP CTR point 20, std day + facility modifiers).
  Set from measurement : fan PR = (P13/Pamb)/pid, LPC PR = (P25/Pamb)/pid,
                        HPC PR = (P3/Pamb)/pid / LPC PR with P3 = PS3/0.97 (Girão measured PS3/P2 = 29.0847 at his
                        P2 = 100.312 kPa; Ps3/P3 = 0.97 is Kurzke's CFM56-3 assumption, Girão's model implies 0.9735)
  Fixed               : pid .997, pib .95, pifn .9787, pitn .99, etab .9995, epsh = epsl = .01, no offtakes,
                        EEDB Wf x 43.1/42.083 (LHV), off-design losses scaled with Wc^2
  Cooling sizing      : flat-rating corner (121.4 kN, SLS ISA+15); if the design-point Tt4 (125.73 kN ISA)
                        is hotter, cooling is sized there instead
  Calibrated (5)      : BPR, Tt4, eta_pol LPC, eta_pol HPC, eta_pol fan (wide bounds; map-peak etas capped at 0.95)
  Targets             : 21 non-idle EEDB rows (fuel; OPR, BPR at rated rows);
                        Girão design point: corrected W2 362.83 kg/s, T3 838.0 K, T25 395.08 K
                        (T3/T25 as % error of the temperature rise over T2)
  Swept               : eta_pol HPT x eta_pol LPT x Tmetal on a NESTED UNIFORM GRID over wide bounds that
                        deliberately include infeasible regions; nothing skipped (filters afterwards).
                        Round R has 2^(R+1)+1 points per axis: R0 3, R1 5, R2 9, R3 17, R4 33, R5 65.
                        Each round runs only the points not in the previous round (R0 27, R1 +98, R2 +604,
                        R3 +4184, R4 +31024, R5 +238688); cumulative grid after round R is uniform, so a PCA of
                        rounds 0..R together is unbiased. Stop when the PCA of the filtered set converges.
                        Point id = i*65^2 + j*65 + k on the finest (65^3) lattice: stable across rounds.
  Post-filters (not applied here, flagged in output): cooling fraction 0.10-0.15, LPT >= HPT,
                        calibrated etas not at bound, fit threshold.

  Usage: julia calib_engine_eedb_7B_girao_sweep.jl task_id num_tasks [round] [out_dir] [seed_offset]
         round may instead come from env ROUND (the SLURM wrapper passes only task_id num_tasks):
           ROUND=2 sbatch -a 1-40 --time=03:00:00 julia-jobArr-orcd-notf.sh <this script>
         ~45 s per point (laptop): R0 27, R1 98, R2 604 (~8 CPU-h), R3 4184 (~52 CPU-h).
  Task k runs the round's new points k:num_tasks:N, appends after EACH point. Points already in ANY
  summary file in out_dir are skipped, so re-submitting (even with a different task count) resumes.
==========================================================================================#
using TASOPT, NLopt, Printf, CSV, DataFrames, Logging
include(__TASOPTindices__)
include(joinpath(__TASOPTroot__, "../example/UtilityFunctions/run_engine.jl"))
include(joinpath(__TASOPTroot__, "../example/UtilityFunctions/objective_factory.jl"))
include(joinpath(__TASOPTroot__, "../example/utilities_engines/calibrate_engine_eedb.jl"))
using .RunEngine: FlightCond, TFDesignSpec, engine_inputs_from_ac
using .ObjectiveFactory: Parameter
const C = CalibEngineEEDB

task_id   = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 1
num_tasks = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1
round_    = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : parse(Int, get(ENV, "ROUND", "0"))
save_dir  = length(ARGS) >= 4 ? ARGS[4] : joinpath(__TASOPTroot__, "../example/ModelSaved/Calib_EEDB_Sweep7B_Girao_V1")
seed_off  = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 0
mkpath(save_dir)

#### Sweep sample: nested uniform grid (see header)
const RMAX = 5                                         # finest round: 65 points per axis
const NF = 2^(RMAX + 1) + 1                            # 65
const BOUNDS = (ht = (0.80, 0.93), lt = (0.84, 0.94), Tmetal = (1150.0, 1500.0))
step_of(R) = 2^(RMAX - R)                              # lattice step of round R on the finest lattice (R0 32 ... R5 1)
in_round(i, j, k, R) = (st = step_of(R); i % st == 0 && j % st == 0 && k % st == 0)
"""New points of round R (in grid R, not in grid R-1), deterministic order."""
function round_points(R)
    0 <= R <= RMAX || error("round must be 0..$RMAX")
    pts = NamedTuple[]
    for i in 0:NF-1, j in 0:NF-1, k in 0:NF-1
        in_round(i, j, k, R) || continue
        (R > 0 && in_round(i, j, k, R - 1)) && continue
        u(n, lohi) = lohi[1] + n / (NF - 1) * (lohi[2] - lohi[1])
        push!(pts, (id = i * NF^2 + j * NF + k, gi = i, gj = j, gk = k,
                    ht = u(i, BOUNDS.ht), lt = u(j, BOUNDS.lt), Tmetal = u(k, BOUNDS.Tmetal)))
    end
    return pts
end
grid = round_points(round_)
my_pts = grid[task_id:num_tasks:length(grid)]
println("Round $(round_) ($(2^(round_+1)+1)/axis): task $(task_id)/$(num_tasks) runs $(length(my_pts)) of $(length(grid)) new points -> $(save_dir)")

#### Data
dall = C.load_eedb_csv(joinpath(__TASOPTroot__, "../example/ModelSaved/CFM56_7B_RQL.csv"))
dall.Wf_kgs .*= 43.1 / 42.083                         # equal fuel energy: real Jet-A vs TASOPT Jet-A
Frated = maximum(dall.Fn_N)                           # 121.4 kN (EEDB 7B27)
keep = findall(dall.Fn_N .>= 0.15 * Frated)           # idle held out
sub(d, k) = C.EEDBData(d.Fn_N[k], d.Wf_kgs[k], d.OPR[k], d.BPR[k], d.EINOx[k], d.EICO[k], d.EIUHC[k])
data = sub(dall, keep)
const FG = 125.73e3
const G = (Wc = 362.83, T3 = 838.0, T25 = 395.08, P13r = 177.088 / 101.325, P25r = 264.817 / 101.325, Wf = 1.4023)

#### Fixed engine
# reference aircraft: in a subfolder on the cluster, at the top of ModelSaved locally; use whichever exists
jld_name = "Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_210.jld2"
jld_dirs = joinpath.(__TASOPTroot__, "../example/ModelSaved", ["Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_", ""])
jld_i = findfirst(d -> isfile(joinpath(d, jld_name)), jld_dirs)
jld_i === nothing && error("reference aircraft $(jld_name) not found in: " * join(jld_dirs, ", "))
ac_ref = quickload_aircraft(joinpath(jld_dirs[jld_i], jld_name))
par_base, spec_ac = engine_inputs_from_ac(ac_ref)
par_base.mofft = 0.0; par_base.Pofft = 0.0
par_base.pid = 0.997; par_base.pib = 0.95; par_base.pifn = 164.108 / 167.686; par_base.pitn = 146.649 / 148.131
par_base.etab = 0.9995; par_base.epsh = 0.01; par_base.epsl = 0.01
const sls = FlightCond(0.0, 0.0)
corner = (; Fe_rated = Frated, cond_corner = FlightCond(0.0, 0.0; ΔT = 15.0))
pif_set  = G.P13r / par_base.pid
pilc_set = G.P25r / par_base.pid
const P3r = 29.0847 * 100.312 / 101.325 / 0.97        # P3/Pamb from measured PS3, Ps3/P3 = 0.97
pihc_set = P3r / par_base.pid / pilc_set
@printf("set from measurement: pif %.4f  pilc %.4f  pihc %.4f  (OPR %.2f)\n", pif_set, pilc_set, pihc_set, pilc_set * pihc_set)

params_template() = [
    Parameter(:(spec.BPR),    5.0,    6.5,    4.0,    0.1),
    Parameter(:(spec.Tt4),    1700.0, 1950.0, 1450.0, 20.0),
    Parameter(:(par.epollc),  0.89,   0.95,   0.80,   0.005),   # map-peak eta_pol; no 7B component above 0.95 (user judgment)
    Parameter(:(par.epolhc),  0.89,   0.95,   0.80,   0.005),
    Parameter(:(par.epolf),   0.91,   0.95,   0.84,   0.005)]
pen_wei = [0.6, 0.2, 0.2]; wG = 1.0

rise(T) = T - 288.15
# Speed options (env vars, for A/B timing): LOSSMODE=fast|orig (loss iteration: warm start from the previous row,
# tol 1e-4, full step; vs cold, 1e-6, 0.5 step), CORNERWARM=1|0 (corner cooling loop starts from the last converged
# Tt4_TO of this sweep point's optimization instead of Tt4+50; converges to the same 0.5 K tolerance)
const LOSSKW = get(ENV, "LOSSMODE", "fast") == "fast" ? C.FAST_LOSSES : (loss_opts = NamedTuple(), loss_warm = false)
const CORNERWARM = get(ENV, "CORNERWARM", "1") == "1"
println("loss mode: ", get(ENV, "LOSSMODE", "fast"), "   corner warm start: ", CORNERWARM)
const tt4_last = Ref(NaN)
function evaluate(par, spec, d = data; warm = CORNERWARM)
    ck = (warm && isfinite(tt4_last[])) ? (; corner..., Tt4_TO0 = tt4_last[]) : corner
    ev = C.evaluate_engine(par, spec, d; corner = ck, scale_losses = true, LOSSKW...)
    sizing = "corner"
    ev.sized && isfinite(ev.Tt4_TO) && (tt4_last[] = ev.Tt4_TO)
    if ev.sized && ev.Tt4_TO < spec.Tt4          # design point hotter than the corner: size cooling there
        spec2 = C.respec(spec; cond_TO = sls, Tt4_TO = spec.Tt4)
        ev = C.evaluate_engine(par, spec2, d; corner = nothing, scale_losses = true, LOSSKW...)
        sizing = "design"
    end
    return ev, sizing
end
function girao_vals(ev, spec)
    d = ev.eng.des
    W = d.mcore * (1 + spec.BPR)
    return (Wc = W * sqrt(d.Tt2 / 288.15) / (d.pt2 / 101325), T3 = d.Tt3, T25 = d.Tt25,
            P13r = d.pt21 / 101325, P25r = d.pt25 / 101325, Wf = d.mcore * d.ff, OPR = d.pt3 / d.pt2)
end
function penalty(ev, spec)
    pen = C.eedb_penalty(ev, data; pen_wei)
    ev.sized || return pen, nothing
    g = girao_vals(ev, spec)
    pen += wG * (100 * abs(g.Wc - G.Wc) / G.Wc + 100 * abs(rise(g.T3) - rise(G.T3)) / rise(G.T3) +
                 100 * abs(rise(g.T25) - rise(G.T25)) / rise(G.T25))
    return pen, g
end

tag   = "R$(round_)_task$(lpad(task_id, 4, '0'))"
f_sum = joinpath(save_dir, "summary_$(tag).csv")
f_pts = joinpath(save_dir, "points_$(tag).csv")
done = Set{Int}()
for f in filter(f -> startswith(f, "summary_") && endswith(f, ".csv"), readdir(save_dir))
    try
        union!(done, CSV.read(joinpath(save_dir, f), DataFrame).sweep_id)
    catch e                                            # another task may be mid-write: its points are its own anyway
        f == basename(f_sum) && rethrow()
    end
end

for s in my_pts
    sid = s.id
    sid in done && continue
    t0 = time()
    par0 = deepcopy(par_base); par0.epolht = s.ht; par0.epollt = s.lt
    spec0 = TFDesignSpec(cond = sls, Fe = FG, BPR = 5.0, pif = pif_set, pilc = pilc_set, pihc = pihc_set, Tt4 = 1700.0,
        M2 = spec_ac.M2, M25 = spec_ac.M25, cond_TO = spec_ac.cond_TO, Tmetal = s.Tmetal, Tt4_TO = spec_ac.Tt4_TO)
    params = params_template()
    np_ = length(params)
    best = Ref((pen = Inf, x = Float64[])); nev = Ref(0); tt4_last[] = NaN
    function obj(x, grad)
        nev[] += 1
        par, spec = C.apply_params(par0, spec0, params, x)
        ev, _ = evaluate(par, spec)
        p, _ = penalty(ev, spec)
        p < best[].pen && (best[] = (pen = p, x = copy(x)))
        return p
    end
    row = Dict{String,Any}("sweep_id" => sid, "round" => round_, "gi" => s.gi, "gj" => s.gj, "gk" => s.gk, "task_id" => task_id,
                           "seed" => sid + seed_off, "epolht" => s.ht, "epollt" => s.lt, "Tmetal" => s.Tmetal)
    try
        NLopt.srand(sid + seed_off)
        lo = [p.bon_lo for p in params]; up = [p.bon_up for p in params]
        o = NLopt.Opt(:GN_CRS2_LM, np_); o.lower_bounds = lo; o.upper_bounds = up; o.min_objective = obj
        o.maxeval = 2000; o.ftol_rel = 1e-8
        NLopt.optimize(o, [p.val for p in params])
        o = NLopt.Opt(:LN_NELDERMEAD, np_); o.lower_bounds = lo; o.upper_bounds = up; o.min_objective = obj
        o.maxeval = 1000; o.ftol_rel = 1e-8; o.initial_step = [p.d_val for p in params]
        NLopt.optimize(o, copy(best[].x))
        x = best[].x
        par, spec = C.apply_params(par0, spec0, params, x)
        ev, sizing = evaluate(par, spec; warm = false)          # final outputs: cold start, path-independent
        ev.sized || error("best point does not size")
        pen, g = penalty(ev, spec)
        tab = C.residual_table(ev, data)
        # full 28-row evaluation (idle held out) for combustor-inlet outputs
        spec_ev = sizing == "design" ? C.respec(spec; cond_TO = sls, Tt4_TO = spec.Tt4) : spec
        evall = C.evaluate_engine(par, spec_ev, dall; corner = sizing == "design" ? nothing : corner, scale_losses = true, LOSSKW...)
        ta = C.residual_table(evall, dall)
        idle = findall(dall.Fn_N .< 0.15 * Frated)
        atb(v, lo, hi) = min(v - lo, hi - v) < 1e-3
        fanb = any(atb(xi, p.bon_lo, p.bon_up) for (xi, p) in zip(x, params) if p.name in (:(par.epolf), :(par.epollc), :(par.epolhc)))
        merge!(row, Dict("status" => "ok", "penalty" => pen, "pen_eedb" => C.eedb_penalty(ev, data; pen_wei),
            "failed_rows" => C.count_failed(ev), "cooling_sized_at" => sizing,
            "BPR" => spec.BPR, "pif" => spec.pif, "pilc" => spec.pilc, "pihc" => spec.pihc, "Tt4_des" => spec.Tt4,
            "epolf" => par.epolf, "epollc" => par.epollc, "epolhc" => par.epolhc,
            "fc" => ev.eng.fc, "Tt4_TO" => ev.Tt4_TO,
            "G_Wc" => g.Wc, "G_T3" => g.T3, "G_T25" => g.T25, "G_P13r" => g.P13r, "G_P25r" => g.P25r, "G_Wf" => g.Wf, "G_OPR" => g.OPR,
            "Wf_err_mean_abs" => sum(abs, tab.Wf_err_pct) / nrow(tab), "Wf_err_max_abs" => maximum(abs, tab.Wf_err_pct),
            "OPR_err_mean_abs" => sum(abs, skipmissing(tab.OPR_err_pct)) / count(!ismissing, tab.OPR_err_pct),
            "BPR_err_mean_abs" => sum(abs, skipmissing(tab.BPR_err_pct)) / count(!ismissing, tab.BPR_err_pct),
            "idle_Wf_err_mean" => sum(ta.Wf_err_pct[idle]) / length(idle), "idle_failed" => count(.!ta.conv[idle]),
            "flag_fc_ok" => 0.10 <= ev.eng.fc <= 0.15, "flag_eta_at_bound" => fanb, "flag_lt_ge_ht" => s.lt >= s.ht,
            "n_evals" => nev[], "time_s" => time() - t0))
        pts = select(ta, :Fn_kN, :conv, :Wf_ref, :Wf_mod, :Wf_err_pct, :OPR_err_pct, :BPR_err_pct,
                     :Tt4_K, :Tt3_K, :pt3_kPa, :mcore_kgs, :mburner_kgs, :FAR_burner)
        insertcols!(pts, 1, :sweep_id => sid, :row => 1:nrow(pts), :fitted => [i in keep for i in 1:nrow(pts)])
        CSV.write(f_pts, pts; append = isfile(f_pts))
    catch e
        e isa InterruptException && rethrow()
        merge!(row, Dict("status" => "error: " * first(sprint(showerror, e), 200), "time_s" => time() - t0))
    end
    cols = ["sweep_id", "round", "gi", "gj", "gk", "task_id", "seed", "epolht", "epollt", "Tmetal", "status", "penalty", "pen_eedb", "failed_rows",
            "cooling_sized_at", "BPR", "pif", "pilc", "pihc", "Tt4_des", "epolf", "epollc", "epolhc", "fc", "Tt4_TO",
            "G_Wc", "G_T3", "G_T25", "G_P13r", "G_P25r", "G_Wf", "G_OPR",
            "Wf_err_mean_abs", "Wf_err_max_abs", "OPR_err_mean_abs", "BPR_err_mean_abs", "idle_Wf_err_mean", "idle_failed",
            "flag_fc_ok", "flag_eta_at_bound", "flag_lt_ge_ht", "n_evals", "time_s"]
    CSV.write(f_sum, DataFrame([c => [get(row, c, missing)] for c in cols]); append = isfile(f_sum))
    @printf("pt %6d  HPT %.2f LPT %.2f Tm %4.0f -> %s pen %s fc %s epolf %s lc %s hc %s BPR %s Tt4 %s (%.0f s)\n",
            sid, s.ht, s.lt, s.Tmetal, row["status"], string(round(get(row, "penalty", NaN), digits = 3)),
            string(round(get(row, "fc", NaN), digits = 3)), string(round(get(row, "epolf", NaN), digits = 4)),
            string(round(get(row, "epollc", NaN), digits = 4)), string(round(get(row, "epolhc", NaN), digits = 4)),
            string(round(get(row, "BPR", NaN), digits = 3)), string(round(get(row, "Tt4_des", NaN), digits = 0)), time() - t0)
    flush(stdout)
end
println("Round $(round_) task $(task_id) finished")
