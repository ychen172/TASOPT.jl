#==========================================================================================
  EEDB engine calibration over a full grid of FIXED parameters.
  Each grid point is a full calibration (GN_CRS2_LM then LN_NELDERMEAD) of
    eta_t (tech level along Shukla 2025 min->max efficiencies), BPR, pif, pihc, Tt4 (at the design point),
  with the fixed parameters below held at the grid values. Engines that fit EEDB acceptably are kept, and
  the spread of their combustor-inlet conditions (T3, P3, fuel flow, burner air, FAR) goes on to the
  combustor CRN calibration.

  Engine: set `engine` below to "7B" (CFM56-7B, 3-stage booster) or "5B" (CFM56-5B, 4-stage booster). The
  two runs differ only in the EEDB CSV (and hence Fmax) and the LPC/HPC split grid, shifted up one stage for
  the 5B. Each engine writes to its own folder Calib_EEDB_Grid_<engine_key>_V1.

  Design point: set `design_point` below.
    "cruise" (V1 production grid, 47,250 cases): start of cruise, M 0.78, Fn = Fn_frac * Fmax at alt_ft;
             cooling sized at the reference aircraft's rotate point (SL ISA, M 0.223) with a swept Tt4_TO.
    "SLS"    (630 cases): rated thrust at sea-level static ISA, Fn = Fmax; cooling sized at the take-off
             flat-rating corner point (SLS ISA+15 = 30 C, rated thrust) by CalibEngineEEDB.size_engine_corner,
             so Tt4_TO is computed (output column Tt4_TO_corner), not swept. Fn_frac, alt_ft and Tt4_TO are
             single dummy values (1, 0, NaN) in this mode. Writes to Calib_EEDB_GridSLS_<engine_key>_V1.
    The cruise grid (ids, values, output columns) is unchanged by the switch, so V1 runs stay resumable.

  Swept (fixed during each calibration):
    pilc_expo  LPC/HPC split, pilc = pihc^pilc_expo, as equivalent LPC stages n/9 (HPC has 9 stages):
               7B: 2/9, 3/9 (booster only), 3.5/9, 4/9 (booster + fan hub ~ 1 stage), 5/9
               5B: 3/9, 4/9 (booster only), 4.5/9, 5/9 (booster + fan hub ~ 1 stage), 6/9
               (7B fits piled at the top edge 5/9, so the 5B's 6/9 tests that edge.)
               Caveat when reading the top split: TASOPT's core skips the fan (pt19c = pt18) while EEDB OPR
               includes the fan hub, so the LPC must absorb the hub PR and the fit drifts to high splits; and
               at 6/9 the pihc >= 8 bound forces core OPR >= 32 (5B smoke test: pihc pinned at 8, OPR error 3.4 %).
    Fn_frac    design (start-of-cruise) thrust / max rated thrust                     [cruise only]
    alt_ft     design altitude (Mach fixed 0.78)                                       [cruise only]
    Tmetal     max turbine metal temperature (effective cooling-model knob); Shukla 7B baseline 1280 K
    Tt4_TO     take-off Tt4 used for cooling sizing (brackets TASOPT default 1833 K)  [cruise only]
    d_turb     turbine-vs-compressor efficiency offset: compressors (fan, LPC, HPC) at
               lo + eta_t (hi - lo), turbines (HPT, LPT) at lo + (eta_t + d_turb)(hi - lo) (unclamped)
    pid        inlet recovery pt2/pt0 (Drela engine.pdf eq. 114: "normally ~1"; TASOPT templates .995/.998)
    pib        combustor pt4/pt3: 4 % loss (point of interest) and 8 % (extreme, Rezvani 2010 Table 22)

  Usage:  julia calib_engine_eedb_grid.jl task_id num_tasks
          (SLURM, cruise: sbatch -a 1-90 --time=09:00:00 julia-jobArr-orcd-notf.sh <this script>;
                  SLS: 630 cases at ~30-60 s, e.g. sbatch -a 1-30 --time=03:00:00 ...)
  Task k runs grid ids k:num_tasks:N and appends after EACH point (re-running skips finished ids).
  Merge with:  julia calib_engine_eedb_sweep_collect.jl <sweep_key>   (e.g. Calib_EEDB_Grid_CFM56_7B_RQL_V1)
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
engine       = "7B"  # "7B" (CFM56-7B) or "5B" (CFM56-5B)
design_point = "cruise" # "cruise" (V1 grid) or "SLS" (rated-thrust sizing, corner-point cooling)
engine_key = Dict("7B" => "CFM56_7B_RQL", "5B" => "CFM56_5B_RQL")[engine]
sweep_key  = Dict("cruise" => "Calib_EEDB_Grid_$(engine_key)_V1", "SLS" => "Calib_EEDB_GridSLS_$(engine_key)_V1")[design_point]
save_dir   = joinpath(__TASOPTroot__, "../example/ModelSaved/$(sweep_key)")
mkpath(save_dir)
data = load_eedb_csv(joinpath(__TASOPTroot__, "../example/ModelSaved/$(engine_key).csv"))
Fmax = maximum(data.Fn_N)

#### Fixed engine parameters (V4 OAG 6-abreast 210-seat Jet model), no offtakes (EEDB)
# reference aircraft: in a subfolder on the cluster, at the top of ModelSaved locally; use whichever exists
jld_name = "Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_210.jld2"
jld_dirs = joinpath.(__TASOPTroot__, "../example/ModelSaved", ["Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_", ""])
jld_i = findfirst(d -> isfile(joinpath(d, jld_name)), jld_dirs)
jld_i === nothing && error("reference aircraft $(jld_name) not found in: " * join(jld_dirs, ", "))
ac_ref = quickload_aircraft(joinpath(jld_dirs[jld_i], jld_name))
par_ac, spec_ac = engine_inputs_from_ac(ac_ref)
par_ac.mofft = 0.0
par_ac.Pofft = 0.0
design_Mach = Dict("cruise" => 0.78, "SLS" => 0.0)[design_point]
# Take-off flat-rating corner (SLS mode): constant take-off thrust up to 30 C = ISA+15 at sea level.
# CFM56-5B: EASA TCDS E.003 Issue 06 Sec. 6.1 ("Constant thrust for ambient temperature below 30 C").
# CFM56-7B: TCDS E.004 does not state it; 30 C from CFM / Aircraft Commerce (secondary sources).
cond_corner = FlightCond(0.0, 0.0; ΔT = 15.0)
corner      = design_point == "SLS" ? (; Fe_rated = Fmax, cond_corner) : nothing

#### Efficiency line: min -> max over Shukla et al. 2025 Tables 3-5 (fan, LPC, HPC, HPT, LPT)
eta_lo = [0.890, 0.870, 0.870, 0.889, 0.889]
eta_hi = [0.956, 0.923, 0.930, 0.901, 0.924]
i_turb = [4, 5] # HPT, LPT get the d_turb offset
function eta_range_for(d_turb)
    sh = zeros(5); sh[i_turb] .= d_turb
    return (lo = eta_lo .+ sh .* (eta_hi .- eta_lo), hi = eta_hi .+ sh .* (eta_hi .- eta_lo))
end

#### Grid of fixed parameters (flattened; order of the product = order of grid ids)
grid_pilc_expo = Dict("7B" => [2, 3, 3.5, 4, 5], "5B" => [3, 4, 4.5, 5, 6])[engine] ./ 9 # equivalent LPC stages / 9 HPC stages
grid_Fn_frac   = Dict("cruise" => [0.15, 0.1875, 0.225, 0.2625, 0.30], "SLS" => [1.0])[design_point]
grid_alt_ft    = Dict("cruise" => [31000.0, 33000.0, 35000.0, 37000.0, 39000.0], "SLS" => [0.0])[design_point]
grid_Tmetal    = [1200.0, 1250.0, 1300.0, 1350.0, 1400.0, 1450.0, 1500.0]
grid_Tt4_TO    = Dict("cruise" => [1650.0, 1750.0, 1850.0], "SLS" => [NaN])[design_point] # SLS: computed at the corner
grid_d_turb    = [-0.4, 0.0, 0.4]
grid_pid       = [0.99, 0.995, 0.998]
grid_pib       = [0.96, 0.92]
grid = vec([(pilc_expo = x, Fn_frac = f, alt_ft = a, Tmetal = tm, Tt4_TO = tt, d_turb = dt, pid = pd, pib = pb)
            for x in grid_pilc_expo, f in grid_Fn_frac, a in grid_alt_ft, tm in grid_Tmetal, tt in grid_Tt4_TO,
                dt in grid_d_turb, pd in grid_pid, pb in grid_pib])
my_ids = collect(task_id:num_tasks:length(grid))
println("Task $(task_id)/$(num_tasks): $(length(my_ids)) of $(length(grid)) grid points")

#### Calibration settings
pen_wei     = [0.6, 0.2, 0.2] # fuel flow, OPR, BPR
maxeval_glo = 2000
maxeval_loc = 1000
make_params() = design_point == "cruise" ? [ # Parameter(name, initial, upper, lower, Nelder-Mead step); global search, so initial is not critical
    Parameter(:(par.eta_t), 0.5,    1.0,    0.0,    0.05),
    Parameter(:(spec.BPR),  5.5,    7.5,    4.0,    0.2),
    Parameter(:(spec.pif),  1.65,   2.10,   1.40,   0.03),
    Parameter(:(spec.pihc), 11.0,   20.0,   8.0,    0.5),  # 8-20 ~ 1.26-1.39 average stage PR over 9 HPC stages
    Parameter(:(spec.Tt4),  1450.0, 1650.0, 1250.0, 20.0)] : [
    Parameter(:(par.eta_t), 0.5,    1.0,    0.0,    0.05),
    Parameter(:(spec.BPR),  5.0,    7.5,    4.0,    0.2),
    Parameter(:(spec.pif),  1.70,   2.40,   1.40,   0.03), # wider than cruise: SLS fits sit at 1.9-2.1 (cruise grid pinned at 2.1)
    Parameter(:(spec.pihc), 11.0,   20.0,   8.0,    0.5),
    Parameter(:(spec.Tt4),  1600.0, 1950.0, 1400.0, 20.0)] # rated SLS ISA Tt4 (test fits 1590-1800 K)

#### Output files (one pair per task; appended after every grid point)
f_sum = joinpath(save_dir, "summary_task$(lpad(task_id, 4, '0')).csv")
f_pts = joinpath(save_dir, "points_task$(lpad(task_id, 4, '0')).csv")
done = isfile(f_sum) ? Set(CSV.read(f_sum, DataFrame).grid_id) : Set{Int}()
swept_cols = ["pilc_expo", "Fn_frac", "alt_ft", "Tmetal", "Tt4_TO", "d_turb", "pid", "pib"]

for gid in my_ids
    gid in done && continue
    g = grid[gid]
    t0 = time()
    par0 = deepcopy(par_ac)
    par0.pib = g.pib
    par0.pid = g.pid
    eta_range = eta_range_for(g.d_turb)
    parameters = make_params()
    spec0 = TFDesignSpec(cond = FlightCond(g.alt_ft * 0.3048, design_Mach), Fe = g.Fn_frac * Fmax,
        BPR = 5.5, pif = 1.65, pilc = 11.0^g.pilc_expo, pihc = 11.0, Tt4 = 1450.0,
        M2 = spec_ac.M2, M25 = spec_ac.M25, cond_TO = spec_ac.cond_TO, Tmetal = g.Tmetal,
        Tt4_TO = isnan(g.Tt4_TO) ? spec_ac.Tt4_TO : g.Tt4_TO) # SLS: cond_TO/Tt4_TO are overwritten by the corner loop
    row = Dict{String,Any}("grid_id" => gid, "task_id" => task_id, (String(k) => v for (k, v) in pairs(g))...)
    try
        out = calibrate!(par0, spec0, parameters, data; pilc_expo = g.pilc_expo, eta_range, pen_wei,
                         alg_glo = :GN_CRS2_LM, maxeval_glo, alg_loc = :LN_NELDERMEAD, maxeval_loc,
                         print_every = typemax(Int), seed = gid, corner)
        par_c, spec_c = apply_params(par0, spec0, parameters, out.x_best; pilc_expo = g.pilc_expo, eta_range)
        ev = evaluate_engine(par_c, spec_c, data; corner)
        corner === nothing || ev.sized || error("calibrated engine does not size (corner loop)")
        tab = residual_table(ev, data)
        merge!(row, Dict("status" => "ok", "penalty" => eedb_penalty(ev, data; pen_wei), "failed_rows" => count_failed(ev),
            "eta_t" => out.x_best[1], "BPR_des" => spec_c.BPR, "pif_des" => spec_c.pif, "pilc_des" => spec_c.pilc,
            "pihc_des" => spec_c.pihc, "Tt4_des" => spec_c.Tt4,
            "epolf" => par_c.epolf, "epollc" => par_c.epollc, "epolhc" => par_c.epolhc, "epolht" => par_c.epolht, "epollt" => par_c.epollt,
            "fc_TO" => ev.eng.fc, "A2" => ev.eng.A2, "Tt4_TO_corner" => ev.Tt4_TO,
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
    cols = ["grid_id", "task_id", swept_cols..., "status", "penalty", "failed_rows",
            "eta_t", "BPR_des", "pif_des", "pilc_des", "pihc_des", "Tt4_des", "epolf", "epollc", "epolhc", "epolht", "epollt",
            "fc_TO", "A2", (design_point == "SLS" ? ["Tt4_TO_corner"] : String[])..., "Wf_err_mean_abs", "Wf_err_max_abs", "OPR_err_mean_abs", "BPR_err_mean_abs",
            "n_evals", "status_glo", "status_loc", "time_s"]
    CSV.write(f_sum, DataFrame([c => [get(row, c, missing)] for c in cols]); append = isfile(f_sum))
    @printf("grid %5d  x %.3f frac %.4f alt %5.0f Tmetal %4.0f Tt4_TO %4.0f dT %+.1f pid %.3f pib %.2f -> %s  penalty %s  (%.0f s)\n",
            gid, g.pilc_expo, g.Fn_frac, g.alt_ft, g.Tmetal, isnan(g.Tt4_TO) ? get(row, "Tt4_TO_corner", NaN) : g.Tt4_TO,
            g.d_turb, g.pid, g.pib, row["status"],
            string(get(row, "penalty", "-")), time() - t0)
    flush(stdout)
end
println("Task $(task_id) finished")
