"""
This script compares the PFEI between ethanol and jet fuel aircraft from R1 sizing process
    - Compare PFEI between ethanol and jet fuel aircraft the sizing mission
    - Compare PFEI difference from TASOPT vs Breguet range (pure fuel energy density effect)
    - Same-airframe fuel swap: extra fuel weight and fuel energy density PFEI penalty when the Jet airframe
      flies on Ethanol LHV/density (merged from the former PFEI_FuelSwap_R1S.jl)
"""

using TASOPT
include(__TASOPTindices__)
using Plots
using Glob
using Statistics: median
include(joinpath(@__DIR__,"../UtilityFunctions/Breguet_range_solve_offdes.jl"))
using .Breguet: Bre_off_des

#### Setup IO
# Input case names - Retrofit
model_dir  = joinpath(__TASOPTroot__,"../example/ModelSaved")
save_dir   = joinpath(__TASOPTroot__,"../example/OutputAndPlots/OverallPFEI")
jet_key    = "Opti_Jet_NoACT_V4_4_R1Sz_EtasEng_"
eth_key    = "Opti_Eth_NoACT_V4_3_R1Sz_EtasEng_"
jet_Nam    = "Jet Fuel"
eth_Nam    = "Ethanol"
save_prefi = "R1_Size_PFEI"
ref_fuel   = :jet #Which fuel's airframe (L/D, engine efficiency, empty weight, reserve fraction) is
                   #held fixed as the reference for the Breguet range sweep below (:jet or :eth)
range_ref  = 2000 #nmi, the reference range where reference airframe performance and each fuel's
                   #own LHV/density are extracted for the Breguet calculation

#### Create save directory if not exist
mkpath(save_dir)

#### True (liquid) fuel lower heating value from TASOPT's species thermochemistry: gas-phase LHV from
#### fuelLHV(ifuel) minus the fuel's enthalpy of vaporization (same fuel enthalpy the burner uses in gas_burn).
#### NOT pare[iehfuel]: that is tfsize!/tfoper!'s back-calculated "effective" value (averaged cp over
#### stations 3-4, "just for info"), which runs ~4-5% low and is ~1.4% more biased for Ethanol than Jet.
LHV_true(ac) = TASOPT.engine.fuelLHV(ac.options.ifuel) - ac.pare[iehvapcombustor, ipcruise1, 1] #[J/kg]

#### Helper: discover available design ranges for a given case key (glob + regex on saved .jld2 files,
#### matching "<key><range>.jld2" only, excluding "..._optimization_history.jld2")
function available_ranges(model_dir, key)
    case_dir = joinpath(model_dir, key)
    pattern = Regex("^" * key * "(\\d+)\\.jld2\$")
    rans_avail = Int[]
    for f in glob(key*"*.jld2", case_dir)
        m = match(pattern, basename(f))
        if m !== nothing
            push!(rans_avail, parse(Int, m.captures[1]))
        end
    end
    sort!(rans_avail)
    return rans_avail
end

rans_jet = available_ranges(model_dir, jet_key)
rans_eth = available_ranges(model_dir, eth_key)
println("$(jet_key): found $(length(rans_jet)) available design ranges")
println("$(eth_key): found $(length(rans_eth)) available design ranges")

#### Only compare ranges that actually converged for BOTH fuels
ranges_common = sort(intersect(rans_jet, rans_eth))
println("Common ranges available: $(length(ranges_common))")

#### Loop through the common ranges once, loading both aircraft at each range and extracting PFEI
PFEI_jet = Float64[]
PFEI_eth = Float64[]
for ran_i in ranges_common
    ac_jet = quickload_aircraft(joinpath(model_dir, jet_key, jet_key*"$(ran_i).jld2"))
    ac_eth = quickload_aircraft(joinpath(model_dir, eth_key, eth_key*"$(ran_i).jld2"))
    println("Range $(ran_i) nmi: Jet and Ethanol loaded")

    push!(PFEI_jet, ac_jet.parm[imPFEI,1])
    push!(PFEI_eth, ac_eth.parm[imPFEI,1])
end

#### Actual (TASOPT-optimized) PFEI penalty of Ethanol vs Jet, at matching ranges
PFEIEthPenalty_Opt = 100.0 .* (PFEI_eth .- PFEI_jet) ./ PFEI_jet

#### Collect reference values for the simplified Breguet range calculation: pull L/D, engine total
#### efficiency, empty weight, and reserve fuel fraction from a SINGLE reference aircraft (ref_fuel
#### at range_ref), to be held FIXED across the whole Breguet sweep below. This isolates the pure
#### fuel-chemistry (LHV + density) effect from the optimizer's compensating airframe redesign
#### (bigger wing, heavier structure, etc.) that the TASOPT-optimized PFEI above already includes.
ac_jet_ref = quickload_aircraft(joinpath(model_dir, jet_key, jet_key*"$(range_ref).jld2"))
ac_eth_ref = quickload_aircraft(joinpath(model_dir, eth_key, eth_key*"$(range_ref).jld2"))
ac_ref = ref_fuel == :jet ? ac_jet_ref : ac_eth_ref

LD_ref        = ac_ref.para[iaCL, ipcruise1, 1] / ac_ref.para[iaCD, ipcruise1, 1]
eta_ref       = (1.0/(ac_ref.pare[ieTSFC, ipcruise1, 1]/gee)) *
                ((cos(ac_ref.para[iagamV, ipcruise1, 1])*ac_ref.pare[ieu0, ipcruise1, 1])/LHV_true(ac_ref))
wEmp_ref      = ac_ref.parm[imWTO,1] - ac_ref.parm[imWfuel,1] - ac_ref.parm[imWpay,1]
frac_rese_ref = ac_ref.parg[igfreserve]

#### Collect fuel information for Breguet range prediction (LHV and density are the only things
#### that differ between the two Bre_off_des calls below - everything else above is held constant)
LHV_jet     = LHV_true(ac_jet_ref)
LHV_eth     = LHV_true(ac_eth_ref)
rhofuel_jet = ac_jet_ref.parg[igrhofuel]
rhofuel_eth = ac_eth_ref.parg[igrhofuel]

#### Loop through the reference fuel's own ranges/payloads for Breguet range estimation: for each
#### point, ask "if the SAME reference airframe (fixed L/D, eta, empty weight) simply burned Jet
#### fuel vs Ethanol via the Breguet equation, how would PFEI compare?" - no optimizer redesign involved.
ref_key = ref_fuel == :jet ? jet_key : eth_key
PFEIEthPenalty_Breguet = zeros(length(ranges_common))
for (i, ran_i) in enumerate(ranges_common)
    ac_i = quickload_aircraft(joinpath(model_dir, ref_key, ref_key*"$(ran_i).jld2"))
    range_m = ac_i.parm[imRange,1]
    wPay_N  = ac_i.parm[imWpay,1]

    outJet = Bre_off_des(range_m, wPay_N;
                        LD = LD_ref, eta = eta_ref, LHV_Jkg = LHV_jet, wEmp_N = wEmp_ref,
                        rhoFuel_kgm3 = rhofuel_jet, frac_rese = frac_rese_ref,
                        wTO_Max_N=4e10, wPay_Max_N=1e10, volFuel_Max_m3=1e10/1e5) #Not considering physical limitations
    outEth = Bre_off_des(range_m, wPay_N;
                        LD = LD_ref, eta = eta_ref, LHV_Jkg = LHV_eth, wEmp_N = wEmp_ref,
                        rhoFuel_kgm3 = rhofuel_eth, frac_rese = frac_rese_ref,
                        wTO_Max_N=4e10, wPay_Max_N=1e10, volFuel_Max_m3=1e10/1e5) #Not considering physical limitations

    PFEIEthPenalty_Breguet[i] = 100.0*(outEth["PFEI_JJ_out"]-outJet["PFEI_JJ_out"])/outJet["PFEI_JJ_out"]
end

#### Plots
#### Single shared color sequence, same as empty_weight_R1S.jl/aero_per_R1S.jl's BASE_COLORS
const BASE_COLORS = [colorant"#0072B2", colorant"#CC3311"]

#### PFEI comparison: actual TASOPT-optimized PFEI, Jet vs Ethanol
p1 = plot(ranges_common, PFEI_jet, label=jet_Nam, color=BASE_COLORS[1], lw=4, marker=:circle, markersize=12, markerstrokewidth=0,
          xlabel="Design/R1 Range [nmi]", ylabel="Flight PFEI [J/J]", dpi=800,
          legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18,
          left_margin=16Plots.mm, bottom_margin=12Plots.mm)
plot!(p1, ranges_common, PFEI_eth, label=eth_Nam, color=BASE_COLORS[2], lw=4, marker=:square, markersize=12, markerstrokewidth=0,)
savefig(p1, joinpath(save_dir, "$(save_prefi)_PFEI.png"))

#### PFEI difference comparison: actual (optimized) penalty vs the pure-fuel-chemistry-only
#### Breguet-based penalty, to show how much of Ethanol's PFEI penalty is pure chemistry vs the
#### optimizer's compensating airframe redesign (the rest of this conversation's main finding)
# p2 = plot(ranges_common, PFEIEthPenalty_Opt, label="TASOPT Optimized Design", color=BASE_COLORS[1], lw=2.5, marker=:circle, markersize=3,
#           xlabel="Design/R1 Range [nmi]", ylabel="Ethanol Flight PFEI Penalty [%]", dpi=800,
#           legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18,
#           left_margin=16Plots.mm, bottom_margin=12Plots.mm)
# plot!(p2, ranges_common, PFEIEthPenalty_Breguet, label="Breguet Range Analysis with Fixed Parameters", color=BASE_COLORS[2], lw=2.5, marker=:circle, markersize=3)
# savefig(p2, joinpath(save_dir, "$(save_prefi)_EthPFEIPenalty.png"))

#### Isolate each of 4 effects (fuel energy density, engine efficiency, LD ratio, empty weight) INDEPENDENTLY
# from the SAME Jet baseline by individually perturbing each effect.
# Initialize container for percentage PFEI change with isolate effect from each component
per_dPFEI_fuel = zeros(length(ranges_common))
per_dPFEI_eta  = zeros(length(ranges_common))
per_dPFEI_LD   = zeros(length(ranges_common))
per_dPFEI_wEmp = zeros(length(ranges_common))
dWfuel_swap    = zeros(length(ranges_common)) #Fuel swap: (Wfuel on Ethanol - Wfuel on Jet)/WTO_jet, same Jet airframe, reserve incl. [-]
# Collect effect
for (i, ran_i) in enumerate(ranges_common)
    # Load model
    ac_jet_i = quickload_aircraft(joinpath(model_dir, jet_key, jet_key*"$(ran_i).jld2"))
    ac_eth_i = quickload_aircraft(joinpath(model_dir, eth_key, eth_key*"$(ran_i).jld2"))
    # Load cruise properties from jet(Reference) and ethanol(Perturbated)
    LD_jet_i   = ac_jet_i.para[iaCL, ipcruise1, 1] / ac_jet_i.para[iaCD, ipcruise1, 1]
    LD_eth_i   = ac_eth_i.para[iaCL, ipcruise1, 1] / ac_eth_i.para[iaCD, ipcruise1, 1]
    eta_jet_i  = (1.0/(ac_jet_i.pare[ieTSFC, ipcruise1, 1]/gee)) *
                 ((cos(ac_jet_i.para[iagamV, ipcruise1, 1])*ac_jet_i.pare[ieu0, ipcruise1, 1])/LHV_true(ac_jet_i))
    eta_eth_i  = (1.0/(ac_eth_i.pare[ieTSFC, ipcruise1, 1]/gee)) *
                 ((cos(ac_eth_i.para[iagamV, ipcruise1, 1])*ac_eth_i.pare[ieu0, ipcruise1, 1])/LHV_true(ac_eth_i))
    wEmp_jet_i = ac_jet_i.parm[imWTO,1] - ac_jet_i.parm[imWfuel,1] - ac_jet_i.parm[imWpay,1]
    wEmp_eth_i = ac_eth_i.parm[imWTO,1] - ac_eth_i.parm[imWfuel,1] - ac_eth_i.parm[imWpay,1]
    LHV_jet_i     = LHV_true(ac_jet_i)
    LHV_eth_i     = LHV_true(ac_eth_i)
    rhofuel_jet_i = ac_jet_i.parg[igrhofuel]
    rhofuel_eth_i = ac_eth_i.parg[igrhofuel]
    # Load constant parameters (unperturbed)
    frac_rese_i   = ac_jet_i.parg[igfreserve] #Held fixed at Jet's own value - not one of the 4 swapped variables
    # Load mission requirement
    range_m = ac_jet_i.parm[imRange,1]
    wPay_N  = ac_jet_i.parm[imWpay,1]
    # Default Breguet range setup
    common_kwargs = (wTO_Max_N=4e10, wPay_Max_N=1e10, volFuel_Max_m3=1e10/1e5) #Not considering physical limitations
    # Get a baseline jet fuel PFEI
    baseline = Bre_off_des(range_m, wPay_N; LD=LD_jet_i, eta=eta_jet_i, LHV_Jkg=LHV_jet_i, wEmp_N=wEmp_jet_i,
                           rhoFuel_kgm3=rhofuel_jet_i, frac_rese=frac_rese_i, common_kwargs...)
    PFEI_base = baseline["PFEI_JJ_out"]
    # Get peturbed PFEIs
    # Fuel only
    PFEI_Fuel = Bre_off_des(range_m, wPay_N; LD=LD_jet_i, eta=eta_jet_i, LHV_Jkg=LHV_eth_i, wEmp_N=wEmp_jet_i,
                            rhoFuel_kgm3=rhofuel_eth_i, frac_rese=frac_rese_i, common_kwargs...)
    # Combustor efficiency only
    PFEI_Eta  = Bre_off_des(range_m, wPay_N; LD=LD_jet_i, eta=eta_eth_i, LHV_Jkg=LHV_jet_i, wEmp_N=wEmp_jet_i,
                            rhoFuel_kgm3=rhofuel_jet_i, frac_rese=frac_rese_i, common_kwargs...)
    # LD ratio only
    PFEI_LD   = Bre_off_des(range_m, wPay_N; LD=LD_eth_i, eta=eta_jet_i, LHV_Jkg=LHV_jet_i, wEmp_N=wEmp_jet_i,
                            rhoFuel_kgm3=rhofuel_jet_i, frac_rese=frac_rese_i, common_kwargs...)
    # Empty weight only
    PFEI_WEmp = Bre_off_des(range_m, wPay_N; LD=LD_jet_i, eta=eta_jet_i, LHV_Jkg=LHV_jet_i, wEmp_N=wEmp_eth_i,
                            rhoFuel_kgm3=rhofuel_jet_i, frac_rese=frac_rese_i, common_kwargs...)
    # Get percentage effect
    per_dPFEI_fuel[i] = 100.0*(PFEI_Fuel["PFEI_JJ_out"]-PFEI_base)/PFEI_base
    per_dPFEI_eta[i]  = 100.0*(PFEI_Eta["PFEI_JJ_out"]-PFEI_base)/PFEI_base
    per_dPFEI_LD[i]   = 100.0*(PFEI_LD["PFEI_JJ_out"]-PFEI_base)/PFEI_base
    per_dPFEI_wEmp[i] = 100.0*(PFEI_WEmp["PFEI_JJ_out"]-PFEI_base)/PFEI_base
    dWfuel_swap[i]    = (PFEI_Fuel["wFuel_N_out"] - baseline["wFuel_N_out"]) / ac_jet_i.parm[imWTO,1]
end

#### Two-column bar plot, grouped by sign at each range. Left bar stacks the penalty (positive)
# components upward from 0; right bar stacks the benefit (negative) components downward from there.
const WATERFALL_COLORS = [:crimson, :royalblue, :seagreen, :purple]
waterfall_labels     = ["Fuel Energy Density", "Engine Efficiency", "Aircraft L/D Ratio", "Aircraft Empty Weight"]
waterfall_components = [per_dPFEI_fuel       , per_dPFEI_eta      , per_dPFEI_LD        , per_dPFEI_wEmp         ]
nk = length(waterfall_components)
const PENALTY_STACK_ORDER = [1, 3, 4, 2] #Penalty-bar stacking order (bottom->top): Fuel, L/D, Empty Weight, Engine Efficiency
nran = length(ranges_common)

#### Bar geometry: two bars (penalty, benefit) side by side per range point.
spacing  = nran > 1 ? median(diff(sort(ranges_common))) : 100.0
bar_gap  = spacing*0.04 # Gap between the penalty/benefit bars within one group
bar_w    = spacing*0.28 # Width of each individual bar
rect(xc,w,y0,y1) = Shape([xc-w/2,xc+w/2,xc+w/2,xc-w/2],[y0,y0,y1,y1])

p3 = plot(xlabel="Design/R1 Range [nmi]", ylabel="Ethanol PFEI Penalty [%]", dpi=800,
          legend=:topleft, size=(1800, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18,
          legendfontsize=18, left_margin=16Plots.mm, bottom_margin=12Plots.mm)

labeled = falses(nk) #Only the first rectangle drawn for a given component gets a (non-empty) label,
                      #so it shows up exactly once in the legend no matter how many ranges/bars it appears in
function draw_rect!(k, xc, y0, y1)
    lbl = labeled[k] ? "" : waterfall_labels[k]
    plot!(p3, rect(xc, bar_w, y0, y1), color=WATERFALL_COLORS[k], linecolor=WATERFALL_COLORS[k], label=lbl)
    labeled[k] = true
end

sum4_bottom = zeros(nran) #Bottom of the benefit bar's final (last-drawn) segment = the 4-component
                           #isolated sum, i.e. the real TASOPT curve minus the nonlinear residual
for i in 1:nran
    x = ranges_common[i]
    xL = x - bar_w/2 - bar_gap/2 #Penalty bar (left)
    xR = x + bar_w/2 + bar_gap/2 #Benefit bar (right)
    vals = [comp[i] for comp in waterfall_components]
    penalty_idx = [k for k in PENALTY_STACK_ORDER if vals[k] >= 0.0] #Engine Efficiency stacks last (on top) when it is a penalty
    benefit_idx = findall(<(0.0), vals)

    cum = 0.0
    for k in penalty_idx #Stack upward from 0
        y0 = cum
        cum += vals[k]
        draw_rect!(k, xL, y0, cum)
    end
    total_penalty = cum

    cum2 = total_penalty
    for k in benefit_idx #Stack downward from the penalty bar's total
        y1 = cum2
        cum2 += vals[k]
        draw_rect!(k, xR, cum2, y1)
    end
    sum4_bottom[i] = cum2
end

plot!(p3, ranges_common, sum4_bottom, label="Linear Model", color=:gray50, lw=2.5,
      linestyle=:dash, marker=:circle, markersize=4)
plot!(p3, ranges_common, PFEIEthPenalty_Opt, label="TASOPT Model", color=:black, lw=2.5,
      linestyle=:solid, marker=:diamond, markersize=4)
hline!(p3, [0.0], line=(:solid, 1, :black), label="")
savefig(p3, joinpath(save_dir, "$(save_prefi)_Composition.png"))

#### Same-airframe fuel swap (the "Fuel Energy Density" component above): extra fuel weight normalized by the Jet
#### take-off weight, alongside the resulting PFEI penalty. The real TASOPT Ethanol aircraft's fuel weight is deliberately
#### NOT used: it also includes the airframe/engine redesign. Crimson = "Fuel Energy Density" colour in the Composition plot.
p4 = plot(ranges_common, 100 .* dWfuel_swap, label="Extra Fuel Weight / Jet Fuel Takeoff Weight (Fuel Swap)",
          color=BASE_COLORS[1], lw=4, marker=:circle, markersize=12, markerstrokewidth=0,
          xlabel="Design/R1 Range [nmi]", ylabel="[%]", legend=:topleft, ylims=(0, 1.3*100*maximum(dWfuel_swap)),
          dpi=800, size=(1400, 900), guidefontsize=24, tickfontsize=18, legendfontsize=18,
          left_margin=16Plots.mm, bottom_margin=12Plots.mm)
plot!(p4, ranges_common, per_dPFEI_fuel, label="Fuel Energy Density PFEI Penalty",
      color=:crimson, lw=4, marker=:square, markersize=12, markerstrokewidth=0)
savefig(p4, joinpath(save_dir, "R1_Size_FuelSwap_ExtraFuelWeight_vs_Range.png"))
