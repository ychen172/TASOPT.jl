"""
This script compares and plots the engine performance between ethanol and jet fuel aircraft from R1 sizing process
    - Compare cruise phase engine efficiencies from the R1 sizing mission
    - Compare rotate-phase engine efficiencies
    - Thesis figures: Eth-vs-Jet % difference at rotate, at start of cruise, and at SLS matched specific power (1500 nmi)
"""

using TASOPT
include(__TASOPTindices__)
using Plots
using Glob
include(joinpath(@__DIR__,"../UtilityFunctions/Extract.jl"))
using .Extract: extract_acModel_compact!, init_results_2Layers, plot_cases_specified, extract_engine_performance

#### Setup IO
# Input case names - Retrofit
model_dir  = joinpath(__TASOPTroot__,"../example/ModelSaved")
save_dir   = joinpath(__TASOPTroot__,"../example/OutputAndPlots/Engine_Performance")
case_keys  = ["Opti_Jet_NoACT_V4_4_R1Sz_EtasEng_","Opti_Eth_NoACT_V4_3_R1Sz_EtasEng_"]
case_Nams  = ["Jet Fuel"                         ,"Ethanol"                          ]
save_prefi = "R1_Size_Fli_Eng_Perf"

#### Create save directory if not exist
mkpath(save_dir)

#### Helper: extract engine efficiencies at a given flight phase index
function eta_at_phase(ac, ip::Int)
    return extract_engine_performance(
        mdot_core     = ac.pare[iemcore, ip, 1],
        mdotf_mdotc   = ac.pare[ieff, ip, 1],
        mdot_offtak   = ac.pare[iemofft, ip, 1],
        vel_core_exh  = ac.pare[ieu6, ip, 1],
        vel_fan_exh   = ac.pare[ieu8, ip, 1],
        vel_inlet     = ac.pare[ieu0, ip, 1],
        BPR           = ac.pare[ieBPR, ip, 1],
        area_core_exh = ac.pare[ieA6, ip, 1],
        area_fan_exh  = ac.pare[ieA8, ip, 1],
        P_core_exh    = ac.pare[iep6, ip, 1],
        P_fan_exh     = ac.pare[iep8, ip, 1],
        P_inlet       = ac.pare[iep0, ip, 1],
        LHV_fuel      = TASOPT.engine.fuelLHV(ac.options.ifuel) - ac.pare[iehvapcombustor, ip, 1], #True liquid LHV (gas-phase fuelLHV minus
                                                                                                  #vaporization); NOT pare[iehfuel], the back-calculated "effective" value
        thrust        = ac.pare[ieFe, ip, 1])
end

#### Helper: extract cycle diagnostics (overall pressure ratio, Tt4/Tt2 temperature ratio,
#### total turbine cooling air fraction, bypass ratio, combustion-gas specific heat) at a given flight phase index
function cycle_diag_at_phase(ac, ip::Int)
    OPR     = ac.pare[iepid, ip, 1]*ac.pare[iepif, ip, 1]*ac.pare[iepilc, ip, 1]*ac.pare[iepihc, ip, 1]
    Tt4_Tt2 = ac.pare[ieTt4, ip, 1]/ac.pare[ieTt2, ip, 1]
    cool_frac = ac.pare[ieepsc1, ip, 1] + ac.pare[ieepsc2, ip, 1] + ac.pare[ieepsc3, ip, 1] + ac.pare[ieepsc4, ip, 1]
    BPR = ac.pare[ieBPR, ip, 1]
    cpt4 = ac.pare[iecpt4, ip, 1]
    return OPR, Tt4_Tt2, cool_frac, BPR, cpt4
end

#### Pre-allocate per-case result containers (one vector per case, filled over available ranges)
rans_per_case           = [Int[] for _ in case_keys]
eta_thermal_per_case    = [Float64[] for _ in case_keys]
eta_propu_per_case      = [Float64[] for _ in case_keys]
eta_total_per_case      = [Float64[] for _ in case_keys]
eta_thermal_TO_per_case = [Float64[] for _ in case_keys]
eta_propu_TO_per_case   = [Float64[] for _ in case_keys]
eta_total_TO_per_case   = [Float64[] for _ in case_keys]
OPR_per_case            = [Float64[] for _ in case_keys]
Tt4Tt2_per_case         = [Float64[] for _ in case_keys]
coolfrac_per_case       = [Float64[] for _ in case_keys]
BPR_per_case            = [Float64[] for _ in case_keys]
OPR_TO_per_case         = [Float64[] for _ in case_keys]
Tt4Tt2_TO_per_case      = [Float64[] for _ in case_keys]
coolfrac_TO_per_case    = [Float64[] for _ in case_keys]
BPR_TO_per_case         = [Float64[] for _ in case_keys]
specpow_per_case        = [Float64[] for _ in case_keys] #Specific power: P_Jet per unit total mass flow, [kW/(kg/s)]
specpow_TO_per_case     = [Float64[] for _ in case_keys]
cpt4_per_case           = [Float64[] for _ in case_keys] #Combustion-gas specific heat at Tt4, [J/(kg*K)]
cpt4_TO_per_case        = [Float64[] for _ in case_keys]
thrust_TO_per_case      = [Float64[] for _ in case_keys] #Takeoff (rotate) thrust, [kN]
dfan_per_case           = [Float64[] for _ in case_keys] #Fan diameter, [m]

#### Loop through each case to extract engine performance over cruise and takeoff
for (j, key_j) in enumerate(case_keys)
    # Idenfity available ranges within the case
    case_dir = joinpath(model_dir,key_j)
    pattern = Regex("^" * key_j * "(\\d+)\\.jld2\$") #Match "<key><range>.jld2" only, exclude "..._optimization_history.jld2"
    rans_avail = Int[]
    for f in glob(key_j*"*.jld2", case_dir)
        m = match(pattern, basename(f))
        if m !== nothing
            push!(rans_avail, parse(Int, m.captures[1]))
        end
    end
    sort!(rans_avail)
    println("$(key_j): found $(length(rans_avail)) available design ranges")

    #### Loop through each range
    for (i, ran_i) in enumerate(rans_avail)
        # Read in aircraft model
        ac = quickload_aircraft(joinpath(model_dir,key_j,key_j*"$(round(Int,ran_i)).jld2"))
        println("$(key_j)*$(ran_i) loaded")
        # Extract engine performance at cruise 1 condition
        eta_thermal, eta_propulsion, eta_total, specpow = eta_at_phase(ac, ipcruise1)
        OPR, Tt4Tt2, coolfrac, BPR, cpt4 = cycle_diag_at_phase(ac, ipcruise1)
        # Extract engine performance at rotate condition
        eta_thermal_TO, eta_propulsion_TO, eta_total_TO, specpow_TO = eta_at_phase(ac, iprotate)
        OPR_TO, Tt4Tt2_TO, coolfrac_TO, BPR_TO, cpt4_TO = cycle_diag_at_phase(ac, iprotate)
        # Process and collect engine efficiencies and cycle diagnostics
        push!(rans_per_case[j], ran_i)
        push!(eta_thermal_per_case[j], eta_thermal)
        push!(eta_propu_per_case[j], eta_propulsion)
        push!(eta_total_per_case[j], eta_total)
        push!(eta_thermal_TO_per_case[j], eta_thermal_TO)
        push!(eta_propu_TO_per_case[j], eta_propulsion_TO)
        push!(eta_total_TO_per_case[j], eta_total_TO)
        push!(OPR_per_case[j], OPR)
        push!(Tt4Tt2_per_case[j], Tt4Tt2)
        push!(coolfrac_per_case[j], coolfrac)
        push!(BPR_per_case[j], BPR)
        push!(OPR_TO_per_case[j], OPR_TO)
        push!(Tt4Tt2_TO_per_case[j], Tt4Tt2_TO)
        push!(coolfrac_TO_per_case[j], coolfrac_TO)
        push!(BPR_TO_per_case[j], BPR_TO)
        push!(specpow_per_case[j], specpow/1000.0) #[kW/(kg/s)]
        push!(specpow_TO_per_case[j], specpow_TO/1000.0)
        push!(cpt4_per_case[j], cpt4)
        push!(cpt4_TO_per_case[j], cpt4_TO)
        push!(thrust_TO_per_case[j], ac.pare[ieFe, iprotate, 1]/1000.0) #[kN]
        push!(dfan_per_case[j], ac.parg[igdfan]) #[m]
    end

end

#### Plots (original 20 single-quantity Jet-vs-Ethanol plots, commented out: not used in the thesis, kept for future use)
#### Design-range onset of Ethanol's fan-diameter clipping 
const DFAN_CLIP_RANGE = 2700.0 #nmi
const CLIP_VLINE = [(x=DFAN_CLIP_RANGE, label="Max DiaFan Lim (Eth)", color=:gray40)]

# # Engine thermal, propulsive, and total effciency at cruise 1, each as its own plot, in percent
# eta_thermal_pct_per_case = [100.0 .* v for v in eta_thermal_per_case]
# eta_propu_pct_per_case   = [100.0 .* v for v in eta_propu_per_case]
# eta_total_pct_per_case   = [100.0 .* v for v in eta_total_per_case]
# plot_cases_specified("Design/R1 Range [nmi]", "Engine Thermal Efficiency at Cruise [%]",
#                      rans_per_case, eta_thermal_pct_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_ThermalEff.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Engine Propulsive Efficiency at Cruise [%]",
#                      rans_per_case, eta_propu_pct_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_PropulsiveEff.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Engine Total Efficiency at Cruise [%]",
#                      rans_per_case, eta_total_pct_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_TotalEff.png"); vlines=CLIP_VLINE)
# 
# # Engine thermal, propulsive, and total efficiency at rotate, each as its own plot, in percent
# eta_thermal_TO_pct_per_case = [100.0 .* v for v in eta_thermal_TO_per_case]
# eta_propu_TO_pct_per_case   = [100.0 .* v for v in eta_propu_TO_per_case]
# eta_total_TO_pct_per_case   = [100.0 .* v for v in eta_total_TO_per_case]
# plot_cases_specified("Design/R1 Range [nmi]", "Engine Thermal Efficiency at Rotate [%]",
#                      rans_per_case, eta_thermal_TO_pct_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_ThermalEff_Rotate.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Engine Propulsive Efficiency at Rotate [%]",
#                      rans_per_case, eta_propu_TO_pct_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_PropulsiveEff_Rotate.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Engine Total Efficiency at Rotate [%]",
#                      rans_per_case, eta_total_TO_pct_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_TotalEff_Rotate.png"); vlines=CLIP_VLINE)
# 
# # Overall pressure ratio, Tt4/Tt2 temperature ratio, and turbine cooling air fraction, at cruise and rotate
# plot_cases_specified("Design/R1 Range [nmi]", "Overall Pressure Ratio at Cruise",
#                      rans_per_case, OPR_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_OPR.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Tt4/Tt2 at Cruise",
#                      rans_per_case, Tt4Tt2_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_Tt4Tt2.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Turbine Cooling Air Fraction at Cruise",
#                      rans_per_case, coolfrac_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_CoolAirFrac.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Overall Pressure Ratio at Rotate",
#                      rans_per_case, OPR_TO_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_OPR_Rotate.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Tt4/Tt2 at Rotate",
#                      rans_per_case, Tt4Tt2_TO_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_Tt4Tt2_Rotate.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Turbine Cooling Air Fraction at Rotate",
#                      rans_per_case, coolfrac_TO_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_CoolAirFrac_Rotate.png"); vlines=CLIP_VLINE)
# 
# # Bypass ratio, at cruise and rotate
# plot_cases_specified("Design/R1 Range [nmi]", "Bypass Ratio at Cruise",
#                      rans_per_case, BPR_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_BPR.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Bypass Ratio at Rotate",
#                      rans_per_case, BPR_TO_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_BPR_Rotate.png"); vlines=CLIP_VLINE)
# 
# # Specific power, P_Jet/(mcore(1+BPR)), as a function of range, at cruise and rotate
# plot_cases_specified("Design/R1 Range [nmi]", "Specific Power at Cruise [kW/(kg/s)]",
#                      rans_per_case, specpow_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_SpecificPower.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Specific Power at Rotate [kW/(kg/s)]",
#                      rans_per_case, specpow_TO_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_SpecificPower_Rotate.png"); vlines=CLIP_VLINE)
# 
# # Combustion-gas specific heat (cpt4) against specific power, at cruise and rotate
# plot_cases_specified("Specific Power at Cruise [kW/(kg/s)]", "cpt4 at Cruise [J/(kg*K)]",
#                      specpow_per_case, cpt4_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_cpt4_vs_SpecificPower.png"))
# plot_cases_specified("Specific Power at Rotate [kW/(kg/s)]", "cpt4 at Rotate [J/(kg*K)]",
#                      specpow_TO_per_case, cpt4_TO_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_cpt4_vs_SpecificPower_Rotate.png"))
# 
# # Takeoff (rotate) thrust and fan diameter, as a function of design range
# plot_cases_specified("Design/R1 Range [nmi]", "Thrust at Rotate [kN]",
#                      rans_per_case, thrust_TO_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_Thrust_Rotate.png"); vlines=CLIP_VLINE)
# plot_cases_specified("Design/R1 Range [nmi]", "Fan Diameter [m]",
#                      rans_per_case, dfan_per_case, case_Nams,
#                      joinpath(save_dir,"$(save_prefi)_FanDiameter.png"); vlines=CLIP_VLINE)
#### ==================================================================================================
#### Thesis figures: Ethanol-vs-Jet relative difference [%] = 100*(Eth/Jet - 1)
#### ==================================================================================================
jet_idx, eth_idx = 1, 2
ranges_common = sort(intersect(rans_per_case[jet_idx], rans_per_case[eth_idx]))
jet_pos = [findfirst(==(r), rans_per_case[jet_idx]) for r in ranges_common]
eth_pos = [findfirst(==(r), rans_per_case[eth_idx]) for r in ranges_common]
pct_diff(v) = [100.0 * (v[eth_idx][eth_pos[k]] / v[jet_idx][jet_pos[k]] - 1.0) for k in eachindex(ranges_common)]
line_kw  = (lw=4, markersize=12, markerstrokewidth=0)
plot_kw  = (xlabel="Design/R1 Range [nmi]", dpi=800, size=(1400, 900), guidefontsize=24, tickfontsize=18, legendfontsize=18,
            left_margin=16Plots.mm, bottom_margin=12Plots.mm)

#### (1) Rotate: OPR, specific power, thermal efficiency and Tt4/Tt2 (Tt4 is a takeoff design input, so Tt4/Tt2 is matched)
p_rot = plot(ranges_common, pct_diff(OPR_TO_per_case), label="Overall Pressure Ratio", color=:royalblue, marker=:square,
             ylabel="Ethanol vs Jet Fuel at Rotate [%]", legend=:topleft; plot_kw..., line_kw...)
plot!(p_rot, ranges_common, pct_diff(specpow_TO_per_case), label="Specific Power", color=:darkorange, marker=:diamond; line_kw...)
plot!(p_rot, ranges_common, pct_diff(eta_thermal_TO_per_case), label="Thermal Efficiency", color=:crimson, marker=:circle; line_kw...)
plot!(p_rot, ranges_common, pct_diff(Tt4Tt2_TO_per_case), label="Tt4/Tt2", color=:teal, marker=:utriangle; line_kw...)
hline!(p_rot, [0.0], line=(:dash, 1, :black), label="")
savefig(p_rot, joinpath(save_dir, "R1_Size_Rotate_EthVsJet_PctDiff_vs_Range.png"))

#### (2) Start of cruise: thermal, propulsive and overall efficiency (overall = thermal * propulsive)
p_cru = plot(ranges_common, pct_diff(eta_thermal_per_case), label="Thermal Efficiency", color=:crimson, marker=:circle,
             ylabel="Ethanol vs Jet Fuel at Start of Cruise [%]", legend=:topleft; plot_kw..., line_kw...)
plot!(p_cru, ranges_common, pct_diff(eta_propu_per_case), label="Propulsive Efficiency", color=:royalblue, marker=:square; line_kw...)
plot!(p_cru, ranges_common, pct_diff(eta_total_per_case), label="Overall Efficiency", color=:black, marker=:diamond; line_kw...)
hline!(p_cru, [0.0], line=(:dash, 1, :black), label="")
savefig(p_cru, joinpath(save_dir, "R1_Size_Cruise_EthVsJet_EtaPctDiff_vs_Range.png"))

#### (3) SLS at matched specific power, 1500 nmi designs: each engine is run off-design at SLS on its own fuel over a thrust
#### sweep (runOffDes, zero offtake), then OPR, true-LHV thermal efficiency and Tt4/Tt2 are interpolated onto a common
#### specific-power grid and compared at equal specific power.
include(joinpath(@__DIR__,"../UtilityFunctions/run_engine.jl"))
using .RunEngine: runOffDes
SLS_range = 1500     #[nmi] design range compared
n_Thr_ref = 50       #number of thrust levels between min and max mission thrust
SP_grid   = collect(10.0:2.0:48.0) #[kW/(kg/s)] common specific-power grid
M0, P0, T0, a0 = 0.0, 101320.0, 288.2, 340.2074661144284 #SLS

SP_sls  = [Float64[] for _ in case_keys]
OPR_sls = [Float64[] for _ in case_keys]
eta_sls = [Float64[] for _ in case_keys]
T42_sls = [Float64[] for _ in case_keys]
for (j, key_j) in enumerate(case_keys)
    ac = quickload_aircraft(joinpath(model_dir, key_j, key_j*"$(SLS_range).jld2"))
    LHV = TASOPT.engine.fuelLHV(ac.options.ifuel) - ac.pare[iehvapcombustor, ipcruise1, 1] #True liquid LHV
    Fe_all = ac.pare[ieFe, :, 1]
    for Fe_target in range(minimum(Fe_all[Fe_all .> 0.0]), maximum(Fe_all), length=n_Thr_ref)
        res = runOffDes(ac, M0, P0, T0, a0, Fe_target; zero_offtake=true)
        res.Lconv || continue #skip non-converged (low-thrust) points
        eta, _, _, sp = extract_engine_performance(mdot_core=res.mcore, mdotf_mdotc=res.ff, mdot_offtak=0.0,
            vel_core_exh=res.u6, vel_fan_exh=res.u8, vel_inlet=res.u0, BPR=res.BPR, area_core_exh=res.A6, area_fan_exh=res.A8,
            P_core_exh=res.p6, P_fan_exh=res.p8, P_inlet=P0, LHV_fuel=LHV, thrust=res.Fe)
        push!(SP_sls[j], sp/1000.0); push!(OPR_sls[j], res.OPR); push!(eta_sls[j], eta); push!(T42_sls[j], res.Tt4/res.Tt2)
    end
end
interp(x, y, x0) = (i = findfirst(>=(x0), x); (i === nothing || i == 1) ? NaN : y[i-1] + (y[i]-y[i-1])*(x0-x[i-1])/(x[i]-x[i-1]))
on_grid(j, v) = (p = sortperm(SP_sls[j]); [interp(SP_sls[j][p], v[j][p], s) for s in SP_grid])
pct_sls(v) = 100.0 .* (on_grid(eth_idx, v) ./ on_grid(jet_idx, v) .- 1.0)
d_OPR, d_eta, d_T42 = pct_sls(OPR_sls), pct_sls(eta_sls), pct_sls(T42_sls)
ok = .!(isnan.(d_OPR) .| isnan.(d_eta) .| isnan.(d_T42)) #keep SP values covered by both engines
p_sls = plot(SP_grid[ok], d_OPR[ok], label="Overall Pressure Ratio", color=:royalblue, marker=:square,
             ylabel="Ethanol vs Jet Fuel Engine Difference [%]", legend=:right; plot_kw...,
             xlabel="Specific Power at SLS [kW/(kg/s)]", line_kw...)
plot!(p_sls, SP_grid[ok], d_eta[ok], label="Thermal Efficiency", color=:crimson, marker=:circle; line_kw...)
plot!(p_sls, SP_grid[ok], d_T42[ok], label="Tt4/Tt2", color=:teal, marker=:utriangle; line_kw...)
hline!(p_sls, [0.0], line=(:dash, 1, :black), label="")
savefig(p_sls, joinpath(save_dir, "R1_Size_SLS_$(SLS_range)nmi_EthVsJet_PctDiff_vs_SpecificPower.png"))
