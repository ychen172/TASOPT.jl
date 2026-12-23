"""
This script isolates ethanol's fuel energy density effect on PFEI with a same-airframe fuel swap (R1 sizing process)
    - The Jet aircraft at each design range (cruise L/D, engine overall efficiency, empty weight, reserve fraction)
      is flown through the simplified Breguet range equation twice: once with Jet fuel, once with Ethanol LHV/density.
      This is the same one-at-a-time substitution as the "Fuel Energy Density" component in PFEI_R1S.jl.
    - Plots, vs design range:
        1. Extra fuel weight from the swap (reserve included), normalized by the Jet aircraft take-off weight
        2. The resulting fuel energy density PFEI penalty
    - The real TASOPT Ethanol aircraft's fuel weight is deliberately NOT used: it also includes the airframe/engine
      redesign (empty weight, L/D, engine efficiency), not just the fuel energy density. Only its LHV/density are used.
Read-only on the saved aircraft. Output: OutputAndPlots/R1S_Mechanism/OverallPFEI/R1_Size_FuelSwap_ExtraFuelWeight_vs_Range.png
"""

using TASOPT
include(__TASOPTindices__)
using Plots
using Glob
include(joinpath(@__DIR__,"../UtilityFunctions/Breguet_range_solve_offdes.jl"))
using .Breguet: Bre_off_des

#### Setup IO (same cases as PFEI_R1S.jl, so this pairs with R1_Size_dPFEI_Composition.png)
model_dir = joinpath(__TASOPTroot__,"../example/ModelSaved")
save_dir  = joinpath(__TASOPTroot__,"../example/OutputAndPlots/R1S_Mechanism/OverallPFEI")
save_name = "R1_Size_FuelSwap_ExtraFuelWeight_vs_Range.png"
jet_key   = "Opti_Jet_NoACT_V4_4_R1Sz_EtasEng_"
eth_key   = "Opti_Eth_NoACT_V4_3_R1Sz_EtasEng_"
mkpath(save_dir)

#### Discover design ranges available for both fuels (matches "<key><range>.jld2" only)
function available_ranges(model_dir, key)
    pattern = Regex("^" * key * "(\\d+)\\.jld2\$")
    rans = Int[]
    for f in glob(key*"*.jld2", joinpath(model_dir, key))
        m = match(pattern, basename(f))
        m !== nothing && push!(rans, parse(Int, m.captures[1]))
    end
    return sort!(rans)
end
ranges_common = sort(intersect(available_ranges(model_dir, jet_key), available_ranges(model_dir, eth_key)))
println("Common ranges available: $(length(ranges_common))")

#### Start-of-cruise quantities for the Breguet equation (same definitions as PFEI_R1S.jl)
LD_of(ac)   = ac.para[iaCL, ipcruise1, 1] / ac.para[iaCD, ipcruise1, 1]
eta_of(ac)  = (1.0/(ac.pare[ieTSFC, ipcruise1, 1]/gee)) *                                               #Overall efficiency
              ((cos(ac.para[iagamV, ipcruise1, 1])*ac.pare[ieu0, ipcruise1, 1])/ac.pare[iehfuel, ipcruise1, 1]) # = V/(TSFC*LHV)
wEmp_of(ac) = ac.parm[imWTO,1] - ac.parm[imWfuel,1] - ac.parm[imWpay,1]                                 #Everything but fuel and payload

#### Same-airframe fuel swap at each design range
dPFEI_fuel  = zeros(length(ranges_common)) #Fuel energy density PFEI penalty [%]
dWfuel_swap = zeros(length(ranges_common)) #(Wfuel_eth - Wfuel_jet)/WTO_jet, same airframe [-]
for (i, ran_i) in enumerate(ranges_common)
    ac_jet = quickload_aircraft(joinpath(model_dir, jet_key, jet_key*"$(ran_i).jld2"))
    ac_eth = quickload_aircraft(joinpath(model_dir, eth_key, eth_key*"$(ran_i).jld2")) #Only its LHV/density are used

    # Breguet fuel burn of the Jet airframe for a given fuel (physical caps on WTO/payload/tank volume switched off)
    bre(LHV, rho) = Bre_off_des(ac_jet.parm[imRange,1], ac_jet.parm[imWpay,1];
                                LD=LD_of(ac_jet), eta=eta_of(ac_jet), LHV_Jkg=LHV, wEmp_N=wEmp_of(ac_jet),
                                rhoFuel_kgm3=rho, frac_rese=ac_jet.parg[igfreserve],
                                wTO_Max_N=4e10, wPay_Max_N=1e10, volFuel_Max_m3=1e10/1e5)
    out_jet = bre(ac_jet.pare[iehfuel, ipcruise1, 1], ac_jet.parg[igrhofuel])
    out_eth = bre(ac_eth.pare[iehfuel, ipcruise1, 1], ac_eth.parg[igrhofuel])

    dPFEI_fuel[i]  = 100.0*(out_eth["PFEI_JJ_out"] - out_jet["PFEI_JJ_out"])/out_jet["PFEI_JJ_out"]
    dWfuel_swap[i] = (out_eth["wFuel_N_out"] - out_jet["wFuel_N_out"]) / ac_jet.parm[imWTO,1] #Fuel incl. reserve
    println("Range $(ran_i) nmi: extra fuel / Jet WTO $(round(100dWfuel_swap[i],digits=2))%, ",
            "PFEI penalty $(round(dPFEI_fuel[i],digits=2))% (ratio $(round(dPFEI_fuel[i]/(100dWfuel_swap[i]),digits=3)))")
end

#### Plot (fonts as in PFEI_R1S.jl; crimson = "Fuel Energy Density" colour in R1_Size_dPFEI_Composition.png)
p = plot(ranges_common, 100 .* dWfuel_swap, label="Extra Fuel Weight / Jet Fuel Takeoff Weight (Fuel Swap)",
         color=colorant"#0072B2", lw=4, marker=:circle, markersize=12, markerstrokewidth=0,
         xlabel="Design/R1 Range [nmi]", ylabel="[%]", legend=:topleft, ylims=(0, 1.3*100*maximum(dWfuel_swap)),
         dpi=800, size=(1400, 900), guidefontsize=24, tickfontsize=18, legendfontsize=18,
         left_margin=16Plots.mm, bottom_margin=12Plots.mm)
plot!(p, ranges_common, dPFEI_fuel, label="Fuel Energy Density PFEI Penalty",
      color=:crimson, lw=4, marker=:square, markersize=12, markerstrokewidth=0)
savefig(p, joinpath(save_dir, save_name))
println("Saved: ", joinpath(save_dir, save_name))
