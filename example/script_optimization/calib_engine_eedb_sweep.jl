#==========================================================================================
  Pilot sweep: EEDB engine calibration over a grid of FIXED parameters, to see how much the
  combustor-inlet conditions (fuel flow, burner air, T3, P3, FAR) vary among engines that all fit
  the EEDB data. Each grid point is a full calibration (GN_CRS2_LM then LN_NELDERMEAD) of
    eta_t (all 5 map-peak efficiencies together, Shukla 2025 min->max), BPR, pif, pihc, Tt4 (cruise).
  Swept (fixed during each calibration): cruise altitude, cruise thrust fraction of max rated,
  max metal temperature, take-off Tt4 for cooling sizing, combustor total-pressure ratio pib.

  Usage:  julia calib_engine_eedb_sweep.jl task_id num_tasks
          (SLURM: sbatch -a 1-90 julia-jobArr-orcd-notf.sh <this script>)
  Task k runs flattened grid points k:num_tasks:N and appends one summary row and one row per
  EEDB point after EACH grid point (re-running a task skips grid points it already finished).
  Merge with calib_engine_eedb_sweep_collect.jl.
==========================================================================================#
using TASOPT
using CSV, DataFrames, Printf
include(__TASOPTindices__)
include(joinpath(__TASOPTroot__, "../example/UtilityFunctions/run_engine.jl"))
include(joinpath(__TASOPTroot__, "../example/UtilityFunctions/objective_factory.jl"))
include(joinpath(__TASOPTroot__, "../example/utilities_engines/calibrate_engine_eedb.jl"))
using .RunEngine: FlightCond, TFParams, TFDesignSpec, engine_inputs_from_ac
using .ObjectiveFactory: Parameter
using .CalibEngineEEDB: load_eedb_csv, calibrate!, apply_params, evaluate_engine, eedb_penalty,
                        residual_table, count_failed

#### Task id
task_id   = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 1
num_tasks = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1
@assert 1 <= task_id <= num_tasks

#### Setup
engine_key = "CFM56_7B_RQL"
sweep_key  = "Calib_EEDB_Sweep_$(engine_key)_Pilot1"
save_dir   = joinpath(__TASOPTroot__, "../example/ModelSaved/$(sweep_key)")
mkpath(save_dir)
data = load_eedb_csv(joinpath(__TASOPTroot__, "../example/ModelSaved/$(engine_key).csv"))
Fmax = maximum(data.Fn_N)
stage_ratio = Dict("CFM56_7B_RQL" => 3 / 9, "CFM56_5B_RQL" => 4 / 9, "CFM56_5B_SAC" => 4 / 9) # n_LPC/n_HPC
pilc_expo = stage_ratio[engine_key]

#### Fixed engine parameters (V4 OAG 6-abreast 210-seat Jet model), no offtakes (EEDB)
ac_ref = quickload_aircraft(joinpath(__TASOPTroot__,
    "../example/ModelSaved/Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_/Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_210.jld2"))
par_ac, spec_ac = engine_inputs_from_ac(ac_ref)
par_ac.mofft = 0.0
par_ac.Pofft = 0.0

#### Efficiency line: min -> max over Shukla et al. 2025 Tables 3-5 (fan, LPC, HPC, HPT, LPT)
eta_range = (lo = [0.890, 0.870, 0.870, 0.889, 0.889], hi = [0.956, 0.923, 0.930, 0.901, 0.924])

#### Grid of fixed parameters (flattened; order of the product = order of grid ids)
grid_alt_ft  = [31000.0, 33000.0, 35000.0, 37000.0, 39000.0] # cruise altitude
grid_Fn_frac = [0.16, 0.18, 0.20, 0.22, 0.24]                 # cruise thrust / max rated thrust
grid_Tmetal  = [1250.0, 1310.0, 1370.0, 1430.0, 1490.0]       # [K] Shukla CFM56-7B baseline 1280, Lvl3 1493
grid_Tt4_TO  = [1650.0, 1700.0, 1750.0, 1800.0, 1850.0]       # [K] cooling-sizing take-off Tt4
grid_pib     = [0.95, 0.955, 0.96]                            # combustor pt4/pt3 (Saboohi: 5% loss)
cruise_Mach  = 0.78
grid = vec([(alt_ft = a, Fn_frac = f, Tmetal = tm, Tt4_TO = tt, pib = pb)
            for a in grid_alt_ft, f in grid_Fn_frac, tm in grid_Tmetal, tt in grid_Tt4_TO, pb in grid_pib])
my_ids = collect(task_id:num_tasks:length(grid))
println("Task $(task_id)/$(num_tasks): $(length(my_ids)) of $(length(grid)) grid points")

#### Calibration settings
pen_wei     = [0.6, 0.2, 0.2] # fuel flow, OPR, BPR
maxeval_glo = 2000
maxeval_loc = 1000
make_params() = [ # Parameter(name, initial, upper, lower, Nelder-Mead step); global search, so initial is not critical
    Parameter(:(par.eta_t), 0.5,    1.0,    0.0,    0.05),
    Parameter(:(spec.BPR),  5.5,    7.5,    4.0,    0.2),
    Parameter(:(spec.pif),  1.65,   2.10,   1.40,   0.03),
    Parameter(:(spec.pihc), 13.0,   20.0,   8.0,    0.5),
    Parameter(:(spec.Tt4),  1450.0, 1650.0, 1250.0, 20.0)]

#### Output files (one pair per task; appended after every grid point)
f_sum = joinpath(save_dir, "summary_task$(lpad(task_id, 4, '0')).csv")
f_pts = joinpath(save_dir, "points_task$(lpad(task_id, 4, '0')).csv")
done = isfile(f_sum) ? Set(CSV.read(f_sum, DataFrame).grid_id) : Set{Int}()

for gid in my_ids
    gid in done && continue
    g = grid[gid]
    t0 = time()
    par0 = deepcopy(par_ac); par0.pib = g.pib
    parameters = make_params()
    spec0 = TFDesignSpec(cond = FlightCond(g.alt_ft * 0.3048, cruise_Mach), Fe = g.Fn_frac * Fmax,
        BPR = 5.5, pif = 1.65, pilc = 13.0^pilc_expo, pihc = 13.0, Tt4 = 1450.0,
        M2 = spec_ac.M2, M25 = spec_ac.M25, cond_TO = spec_ac.cond_TO, Tt4_TO = g.Tt4_TO, Tmetal = g.Tmetal)
    row = Dict{String,Any}("grid_id" => gid, "task_id" => task_id, (String(k) => v for (k, v) in pairs(g))...)
    try
        out = calibrate!(par0, spec0, parameters, data; pilc_expo, eta_range, pen_wei,
                         alg_glo = :GN_CRS2_LM, maxeval_glo, alg_loc = :LN_NELDERMEAD, maxeval_loc,
                         print_every = typemax(Int), seed = gid)
        par_c, spec_c = apply_params(par0, spec0, parameters, out.x_best; pilc_expo, eta_range)
        ev = evaluate_engine(par_c, spec_c, data)
        tab = residual_table(ev, data)
        merge!(row, Dict("status" => "ok", "penalty" => eedb_penalty(ev, data; pen_wei), "failed_rows" => count_failed(ev),
            "eta_t" => out.x_best[1], "BPR_des" => spec_c.BPR, "pif_des" => spec_c.pif, "pilc_des" => spec_c.pilc,
            "pihc_des" => spec_c.pihc, "Tt4_des" => spec_c.Tt4,
            "epolf" => par_c.epolf, "epollc" => par_c.epollc, "epolhc" => par_c.epolhc, "epolht" => par_c.epolht, "epollt" => par_c.epollt,
            "fc_TO" => ev.eng.fc, "A2" => ev.eng.A2,
            "Wf_err_mean_abs" => sum(abs, tab.Wf_err_pct) / nrow(tab), "Wf_err_max_abs" => maximum(abs, tab.Wf_err_pct),
            "OPR_err_mean_abs" => sum(abs, skipmissing(tab.OPR_err_pct)) / count(!ismissing, tab.OPR_err_pct),
            "BPR_err_mean_abs" => sum(abs, skipmissing(tab.BPR_err_pct)) / count(!ismissing, tab.BPR_err_pct),
            "n_evals" => length(out.hist.penalty), "status_glo" => String(out.status_glo), "status_loc" => String(out.status_loc),
            "time_s" => time() - t0))
        pts = select(tab, Not([:EINOx_ref, :EICO_ref]))
        insertcols!(pts, 1, :grid_id => gid, :row => 1:nrow(pts))
        CSV.write(f_pts, pts; append = isfile(f_pts))
    catch e
        e isa InterruptException && rethrow()
        merge!(row, Dict("status" => "error: " * first(sprint(showerror, e), 200), "time_s" => time() - t0))
    end
    cols = ["grid_id", "task_id", "alt_ft", "Fn_frac", "Tmetal", "Tt4_TO", "pib", "status", "penalty", "failed_rows",
            "eta_t", "BPR_des", "pif_des", "pilc_des", "pihc_des", "Tt4_des", "epolf", "epollc", "epolhc", "epolht", "epollt",
            "fc_TO", "A2", "Wf_err_mean_abs", "Wf_err_max_abs", "OPR_err_mean_abs", "BPR_err_mean_abs",
            "n_evals", "status_glo", "status_loc", "time_s"]
    CSV.write(f_sum, DataFrame([c => [get(row, c, missing)] for c in cols]); append = isfile(f_sum))
    @printf("grid %4d  alt %5.0f  frac %.2f  Tmetal %4.0f  Tt4_TO %4.0f  pib %.3f  -> %s  penalty %s  (%.0f s)\n",
            gid, g.alt_ft, g.Fn_frac, g.Tmetal, g.Tt4_TO, g.pib, row["status"], string(get(row, "penalty", "-")), time() - t0)
    flush(stdout)
end
println("Task $(task_id) finished")
