#==========================================================================================
  Calibrate a stand-alone TASOPT turbofan against ICAO EEDB data (no aircraft in the loop).
  One engine per family: all ratings in the CSV are take-off ratings of the same hardware.
  Design point = start of cruise (35 kft, M0.78), Fn = max rated thrust / 5.
  Residuals: fuel flow at every EEDB row (thrust prescribed, SLS, no offtake), OPR and BPR at the
  rated rows. Optimizer: GN_CRS2_LM (global) then LN_NELDERMEAD (local).
==========================================================================================#

#### Import engine module
using TASOPT
using CSV, DataFrames, JLD2, Printf
include(__TASOPTindices__)
include(joinpath(__TASOPTroot__, "../example/UtilityFunctions/run_engine.jl"))
include(joinpath(__TASOPTroot__, "../example/UtilityFunctions/objective_factory.jl"))
include(joinpath(__TASOPTroot__, "../example/utilities_engines/calibrate_engine_eedb.jl"))
using .RunEngine: FlightCond, TFParams, TFDesignSpec, engine_inputs_from_ac
using .ObjectiveFactory: Parameter, save_vec_struct_csv, save_jld2
using .CalibEngineEEDB: load_eedb_csv, calibrate!, apply_params, evaluate_engine, eedb_penalty,
                        residual_table, struct_table, count_failed

#### Setup (Reference cycle csv, save name)
engine_key = "CFM56_7B_RQL" # CFM56_7B_RQL | CFM56_5B_RQL | CFM56_5B_SAC (CSV in ModelSaved/)
save_key   = "Calib_EEDB_$(engine_key)_V1"
ref_csv    = joinpath(__TASOPTroot__, "../example/ModelSaved/$(engine_key).csv")
save_dir   = joinpath(__TASOPTroot__, "../example/ModelSaved/$(save_key)")
mkpath(save_dir)
data = load_eedb_csv(ref_csv)
println("Loaded $(length(data.Fn_N)) EEDB rows from $(ref_csv); max rated thrust $(maximum(data.Fn_N)/1e3) kN")

# LPC/HPC pressure-ratio tie pilc = pihc^(n_LPC/n_HPC) (equal stage pressure ratio), from stage counts:
# CFM56-7B: 3-stage booster, 9-stage HPC. CFM56-5B: 4-stage booster, 9-stage HPC.
stage_ratio = Dict("CFM56_7B_RQL" => 3 / 9, "CFM56_5B_RQL" => 4 / 9, "CFM56_5B_SAC" => 4 / 9)
pilc_expo = stage_ratio[engine_key]

#### Fixed engine parameters
# Losses, combustor efficiency, shaft losses, cooling-model constants and fuel from the V4 OAG
# 6-abreast 210-seat Jet model (Lvl3 technology), so the calibrated engine shares them.
ac_ref = quickload_aircraft(joinpath(__TASOPTroot__,
    "../example/ModelSaved/Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_/Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_210.jld2"))
par0, spec_ac = engine_inputs_from_ac(ac_ref)
par0.mofft = 0.0 # EEDB is measured without customer offtakes
par0.Pofft = 0.0
par0.pib   = 0.96 # combustor total-pressure ratio: 4% loss (Saboohi 2016 Table 2 lists 5% for the CFM56-7B27)

#### Cruise and SLS ambient conditions
cond_cruise = FlightCond(35000 * 0.3048, 0.78) # design point: start of cruise
Fn_design   = maximum(data.Fn_N) / 5           # [N] per engine
sls         = FlightCond(0.0, 0.0)             # EEDB test condition (ISA SLS)
# Cooling sizing: same condition, take-off Tt4 and metal temperature as the aircraft models
cond_TO, Tt4_TO, Tmetal = spec_ac.cond_TO, spec_ac.Tt4_TO, spec_ac.Tmetal

#### Parameters to be calibrated and their initial guesses
# Names: :(par.<TFParams field>) or :(spec.<TFDesignSpec field>). Parameter(name, initial, upper, lower, NM step)
parameters = [
    # map peak polytropic efficiencies (initial = Lvl3 narrow-body aircraft values). Bounds = min/max over
    # Shukla et al. 2025 Tables 3-5 (narrow-body, regional, wide-body; Baseline to Level-4)
    Parameter(:(par.epolf),  par0.epolf,  0.956, 0.890, 0.005),
    Parameter(:(par.epollc), par0.epollc, 0.923, 0.870, 0.005),
    Parameter(:(par.epolhc), par0.epolhc, 0.930, 0.870, 0.005),
    Parameter(:(par.epolht), par0.epolht, 0.901, 0.889, 0.002),
    Parameter(:(par.epollt), par0.epollt, 0.924, 0.889, 0.005),
    # Design point at cruise (pilc is tied to pihc, not calibrated)
    Parameter(:(spec.BPR),  5.5,    7.5,    4.0,    0.2),
    Parameter(:(spec.pif),  1.65,   2.10,   1.40,   0.03),
    Parameter(:(spec.pihc), 13.0,   20.0,   8.0,    0.5),
    Parameter(:(spec.Tt4),  1450.0, 1650.0, 1250.0, 20.0), # design-point Tt4 [K]
]
spec0 = TFDesignSpec(cond = cond_cruise, Fe = Fn_design,
    BPR = parameters[6].val, pif = parameters[7].val, pilc = parameters[8].val^pilc_expo, pihc = parameters[8].val,
    Tt4 = parameters[9].val, M2 = spec_ac.M2, M25 = spec_ac.M25,
    cond_TO = cond_TO, Tt4_TO = Tt4_TO, Tmetal = Tmetal)

#### Save fixed engine parameters and cycle used
CSV.write(joinpath(save_dir, "$(save_key)_fixed_params.csv"), struct_table(par0))
CSV.write(joinpath(save_dir, "$(save_key)_design_spec_initial.csv"), struct_table(spec0))
cp(ref_csv, joinpath(save_dir, "$(save_key)_reference_$(engine_key).csv"); force = true)
save_vec_struct_csv(joinpath(save_dir, "$(save_key)_initial_parameters.csv"), parameters)

#### Objective function setup and optimizer setup (Log optimization history)
pen_wei     = [0.6, 0.2, 0.2] # fuel flow, OPR, BPR (EEDB OPR/BPR are rounded/declared values, so weighted down)
maxeval_glo = 3000            # GN_CRS2_LM
maxeval_loc = 2000            # LN_NELDERMEAD
rng_seed    = 1               # CRS2 random population; different seeds = different starts
x_init = [p.val for p in parameters]
ev0 = evaluate_engine(apply_params(par0, spec0, parameters, x_init; pilc_expo)..., data)
println("Initial penalty = ", eedb_penalty(ev0, data; pen_wei), "  (failed rows: ", ev0.sized ? count_failed(ev0) : "sizing failed", ")")

#### Run optimization
t0 = time()
out = calibrate!(par0, spec0, parameters, data; pilc_expo, pen_wei,
                 alg_glo = :GN_CRS2_LM, maxeval_glo, alg_loc = :LN_NELDERMEAD, maxeval_loc, seed = rng_seed)
@printf("\nDone in %.0f s: best penalty %.4f (global %s, local %s), %d sized evaluations\n",
        time() - t0, out.pen_best, out.status_glo, out.status_loc, length(out.hist.penalty))

#### Post-process: calibrated engine, residuals, outputs
par_cal, spec_cal = apply_params(par0, spec0, parameters, out.x_best; pilc_expo)
ev = evaluate_engine(par_cal, spec_cal, data)
tab = residual_table(ev, data)
show(tab, allrows = true, allcols = true); println()
@printf("Penalty %.4f | failed rows %d | mean |Wf err| %.2f%% | max |Wf err| %.2f%%\n",
        eedb_penalty(ev, data; pen_wei), count_failed(ev), sum(abs, tab.Wf_err_pct) / nrow(tab), maximum(abs, tab.Wf_err_pct))

save_vec_struct_csv(joinpath(save_dir, "$(save_key)_optimized_parameters.csv"), parameters)
CSV.write(joinpath(save_dir, "$(save_key)_design_spec_calibrated.csv"), struct_table(spec_cal))
CSV.write(joinpath(save_dir, "$(save_key)_fixed_params_calibrated.csv"), struct_table(par_cal))
CSV.write(joinpath(save_dir, "$(save_key)_residuals.csv"), tab)
save_jld2(joinpath(save_dir, "$(save_key)_optimization_history.jld2"), out.hist)

#### Cross-check (7B only): combustor inlet vs Saboohi 2016 Table 1 / Lopez-Pintor 2026 Table 2
# CFM56-7B27 (121.4 kN rated) at 100/85/30/7%. Model data (Rezvani's cycle model), not test data.
if engine_key == "CFM56_7B_RQL"
    sab = (ratio = [1.0, 0.85, 0.30, 0.07], m3 = [44.52, 39.10, 20.87, 12.12], mf = [1.276, 1.040, 0.349, 0.119],
           P3_kPa = [2900, 2477, 1132, 559], T3_K = [800, 764, 613, 505])
    println("\nCFM56-7B27 combustor inlet vs Saboohi 2016 (model data):")
    @printf("%6s %18s %18s %20s %20s\n", "power", "T3 [K] mod/ref", "P3 [kPa] mod/ref", "mfuel [kg/s] mod/ref", "mcore [kg/s] / m3")
    for k in eachindex(sab.ratio)
        i = argmin(abs.(tab.Fn_kN .- 121.4 * sab.ratio[k]))
        @printf("%5.0f%% %8.1f / %6.1f %9.1f / %6.0f %10.3f / %7.3f %10.2f / %7.2f\n", 100 * sab.ratio[k],
                tab.Tt3_K[i], sab.T3_K[k], tab.pt3_kPa[i], sab.P3_kPa[k], tab.Wf_mod[i], sab.mf[k], tab.mcore_kgs[i], sab.m3[k])
    end
end
