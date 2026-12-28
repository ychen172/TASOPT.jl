"""
This script compares and plots the empty weights between ethanol and jet fuel aircraft from R1 sizing process
    - Compare empty weight, fuel weight, passenger weight
    - Compare empty weight breakdown over engine weight, wing weight, fuselage weight, and others(hydraulic, landing gear, and tails)
"""

using TASOPT
include(__TASOPTindices__)
using Plots, StatsPlots
using Glob

#### Setup IO
# Input case names - Retrofit
model_dir  = joinpath(__TASOPTroot__,"../example/ModelSaved")
save_dir   = joinpath(__TASOPTroot__,"../example/OutputAndPlots/EmptyWeights") #All plots from this script go here
case_keys  = ["Opti_Jet_NoACT_V4_4_R1Sz_EtasEng_","Opti_Eth_NoACT_V4_3_R1Sz_EtasEng_"]
case_Nams  = ["Jet Fuel"                         ,"Ethanol"                          ]
save_prefi = "R1_Size_Fli_Weights"

#### Create save directory if not exist
mkpath(save_dir)

#### Pre-allocate per-case result containers (one vector per case, filled over available ranges), all in metric tons
rans_per_case    = [Int[] for _ in case_keys]
Wpay_per_case    = [Float64[] for _ in case_keys]
Wfuel_per_case   = [Float64[] for _ in case_keys]
Wempty_per_case  = [Float64[] for _ in case_keys]
Wfuse_per_case   = [Float64[] for _ in case_keys]
Wwing_per_case   = [Float64[] for _ in case_keys]
Weng_per_case    = [Float64[] for _ in case_keys]
Wothers_per_case = [Float64[] for _ in case_keys]
WhydLG_per_case  = [Float64[] for _ in case_keys] #Hydraulic + Nose Gear + Main Gear combined
Wtails_per_case  = [Float64[] for _ in case_keys] #Htail + Vtail combined
Wlg_per_case     = [Float64[] for _ in case_keys] #Nose Gear + Main Gear combined
Whyd_per_case    = [Float64[] for _ in case_keys] #Hydraulics (HPE systems) alone
WfuseVt_per_case = [Float64[] for _ in case_keys] #Fuselage parts sized by vertical-tail load: tail cone (torsion) + vertical-axis bending material
Minn_per_case    = [Float64[] for _ in case_keys] #Wing inboard root bending moment [kN*m]
WingS_per_case   = [Float64[] for _ in case_keys] #Wing planform area [m^2]
RootChord_per_case = [Float64[] for _ in case_keys] #Wing root chord [m]
WTO_per_case     = [Float64[] for _ in case_keys] #Takeoff weight [metric ton]
thrust_TO_per_case = [Float64[] for _ in case_keys] #Takeoff (rotate) thrust [kN]
dfan_per_case    = [Float64[] for _ in case_keys] #Fan diameter [m]
mtot_per_case    = [Float64[] for _ in case_keys] #Corrected total (core x (1+BPR)) mass flow at the engine design point (start of cruise) [kg/s]
Wcr1_per_case    = [Float64[] for _ in case_keys] #Start-of-cruise weight [metric ton]
thrust_cr1_per_case = [Float64[] for _ in case_keys] #Start-of-cruise thrust (engine design point) [kN]
WingLift_per_case = [Float64[] for _ in case_keys] #Wing structural design lift N*W_cruise1 - Lhtail [kN]

#### Loop through each case to extract weights over ranges
for (j, key_j) in enumerate(case_keys)
    # Idenfity available ranges within each case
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
        # Extract aircraft total takeoff weight, initial fuel weight, passenger weight, and emtpy weights
        WTO   = ac.parm[imWTO,1]
        Wfuel = ac.parm[imWfuel,1]
        Wpay  = ac.parm[imWpay,1]
        Wempty = WTO - Wfuel - Wpay #Matches TASOPT.plot_details' own definition

        # Extract empty weight breakdown, engine weight, wing weight, fuselage weight, and others(hydraulic, landing gear, and tails)
        Wfuse   = ac.fuselage.weight
        Wwing   = ac.wing.weight
        Weng    = ac.parg[igWeng]
        Whpesys = ac.parg[igWMTO] * ac.fuselage.HPE_sys.W
        Wlgnose = ac.landing_gear.nose_gear.weight.W
        Wlgmain = ac.landing_gear.main_gear.weight.W
        Whtail  = ac.htail.weight
        Wvtail  = ac.vtail.weight
        Wftank  = ac.parg[igWftank]
        Wtesys  = ac.parg[igWtesys]
        Wothers = Whpesys + Wlgnose + Wlgmain + Whtail + Wvtail + Wftank + Wtesys #Everything in Wempty besides fuselage/wing/engine
        WhydLG  = Whpesys + Wlgnose + Wlgmain
        Wtails  = Whtail + Wvtail
        Minn    = ac.wing.inboard.moment
        WingS   = ac.wing.layout.S
        RootChord = ac.wing.layout.root_chord

        # Process and collect weights, converting from force [N] to mass [metric ton]
        push!(rans_per_case[j], ran_i)
        push!(Wpay_per_case[j], Wpay/TASOPT.gee/1000.0)
        push!(Wfuel_per_case[j], Wfuel/TASOPT.gee/1000.0)
        push!(Wempty_per_case[j], Wempty/TASOPT.gee/1000.0)
        push!(Wfuse_per_case[j], Wfuse/TASOPT.gee/1000.0)
        push!(Wwing_per_case[j], Wwing/TASOPT.gee/1000.0)
        push!(Weng_per_case[j], Weng/TASOPT.gee/1000.0)
        push!(Wothers_per_case[j], Wothers/TASOPT.gee/1000.0)
        push!(WhydLG_per_case[j], WhydLG/TASOPT.gee/1000.0)
        push!(Wtails_per_case[j], Wtails/TASOPT.gee/1000.0)
        push!(Wlg_per_case[j], (Wlgnose + Wlgmain)/TASOPT.gee/1000.0)
        push!(Whyd_per_case[j], Whpesys/TASOPT.gee/1000.0)
        push!(WfuseVt_per_case[j], (ac.fuselage.cone.weight.W + ac.fuselage.bendingmaterial_v.weight.W)/TASOPT.gee/1000.0)
        # Landing gear + tails + hydraulics must cover all of Others (Wftank/Wtesys are expected to be 0 here)
        (Wftank + Wtesys) > 1e-6*Wothers && @warn "$(key_j)*$(ran_i): Wftank+Wtesys nonzero, missing from 6-stack empty weight breakdown"
        push!(Minn_per_case[j], Minn/1000.0)
        push!(WingS_per_case[j], WingS)
        push!(RootChord_per_case[j], RootChord)
        push!(WTO_per_case[j], WTO/TASOPT.gee/1000.0)
        push!(thrust_TO_per_case[j], ac.pare[ieFe, iprotate, 1]/1000.0) #[kN]
        push!(dfan_per_case[j], ac.parg[igdfan]) #[m]
        push!(mtot_per_case[j], ac.pared[iemblcD, ipcruise1]*(1.0 + ac.pared[ieBPR, ipcruise1])) #[kg/s]; tfweight.jl's weight ~ a(BPR)*mcore^b, effectively ~ total flow
        push!(Wcr1_per_case[j], ac.parg[igWMTO]*ac.para[iafracW, ipcruise1, 1]/TASOPT.gee/1000.0) #fracW is W/WMTO
        push!(thrust_cr1_per_case[j], ac.pare[ieFe, ipcruise1, 1]/1000.0) #[kN]

        # Wing structural design lift as in size_aircraft.jl wing sizing: N*W - Lhtail (cabin buoyancy neglected, <1%)
        Nlift = ac.parg[igNlift]
        Lht   = ac.parg[igWMTO] * ac.htail.CL_CLmax * ac.htail.layout.S / WingS #negative = tail download
        push!(WingLift_per_case[j], (Nlift*ac.parg[igWMTO]*ac.para[iafracW, ipcruise1, 1] - Lht)/1000.0)
    end

end

#### Plots
#### Grouped + stacked + hatched bar chart: one bar per case at every range (Jet solid, Ethanol hatched),
#### each bar internally stacked by weight component. Each component gets its own hatch style (applied to
#### the Ethanol/hatched bars only) in addition to its own color, for easier segment-by-segment distinction.
const HATCH_STYLES = [:/, :x, :+, :-] #Distinct, GR-valid hatch styles; :., :*, :o, :0, and :\\ were tested and unreliable

#### Single shared color sequence, applied positionally bottom-up in every stacked bar/line plot below
#### (taken from the original Empty Weight breakdown bar, which used Fuselage=teal/Wing=royalblue/
#### Engine=crimson/Others=purple bottom-to-top), so color always means "stack position" consistently
#### across all four plots, not a per-plot arbitrary palette.
const BASE_COLORS = [:teal, :royalblue, :crimson, :purple]

#### Design-range onset of Ethanol's fan-diameter clipping (soft upper-bound Constraint in the R1Size
#### optimization: parg[igdfan] vs 2.0m fan-diameter limit). Jet never reaches this bound in the sweep
#### (maxes out at 91.2% of the limit at 3000nmi), so past this range the comparison is no longer
#### apples-to-apples: Ethanol's engine is pinned against the bound while Jet's keeps growing freely.
const DFAN_CLIP_RANGE = 2700.0 #nmi; Ethanol's fan diameter first reaches 2.0m here

#### Builds one stacked groupedbar call per side (Jet, Ethanol) using the full component matrix at once,
#### so StatsPlots handles the stacking math itself (proven reliable, unlike manual bottom-tracking).
function plot_stacked_comparison_bar(ranges::Vector{Float64}, jet_components, eth_components, comp_labels, colors,
                                      ylabel_str, title_str, save_path; bar_width=85.0, gap=10.0, xticks=:auto)
    x_jet = ranges .- (bar_width/2 + gap/2)
    x_eth = ranges .+ (bar_width/2 + gap/2)
    # groupedbar(...; bar_position=:stack) stacks the FIRST column on top and the LAST column at the
    # bottom, so the matrix/color/style columns are fed in reverse of comp_labels to render bottom-up
    # in the order comp_labels was given (e.g. Payload->Empty->Fuel bottom to top).
    mat_jet = hcat(reverse(jet_components)...)
    mat_eth = hcat(reverse(eth_components)...)
    ymax = max(maximum(sum(jet_components)), maximum(sum(eth_components)))
    colors_row = reshape(reverse(colors), 1, :)
    nk = length(comp_labels)
    styles = HATCH_STYLES[mod1.(1:nk, length(HATCH_STYLES))]
    styles_row = reshape(reverse(styles), 1, :)

    # The real stacking series carry no legend of their own (label=""); a 2-col legend fills row-major
    # in series-add order, so two full-matrix groupedbar calls can't produce "all Jet in col 1, all Eth
    # in col 2" directly. Instead, draw invisible NaN dummy series afterward, ordered Jet1,Eth1,Jet2,Eth2,...
    # so row-major fill puts every Jet entry in column 1 and every Eth entry in column 2, each with the
    # real color+hatch swatch matching its stacked segment.
    p = groupedbar(x_jet, mat_jet, bar_position=:stack, bar_width=bar_width, color=colors_row, linecolor=:black,
                    label="", xlabel="Design/R1 Range [nmi]", ylabel=ylabel_str, dpi=800,
                    legend=:topleft, legend_column=2, xticks=xticks, ylims=(0.0, 1.45*ymax), size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18, left_margin=16Plots.mm, bottom_margin=12Plots.mm)
    groupedbar!(p, x_eth, mat_eth, bar_position=:stack, bar_width=bar_width, color=colors_row, linecolor=:black,
                fillstyle=styles_row, label="")

    for i in 1:nk
        bar!(p, [NaN], [NaN], color=colors[i], linecolor=:black, label=comp_labels[i]*" (Jet Fuel)")
        bar!(p, [NaN], [NaN], color=colors[i], linecolor=:black, fillstyle=styles[i], label=comp_labels[i]*" (Ethanol)")
    end

    # Mark where the fan-diameter constraint starts clipping, to flag where the Jet-vs-Ethanol
    # comparison is no longer apples-to-apples (see DFAN_CLIP_RANGE definition above)
    # vline!(p, [DFAN_CLIP_RANGE], line=(:dash, 2, :gray40), label="Max DiaFan Lim (Eth)")

    savefig(p, save_path)
    return p
end

jet_idx = findfirst(==("Jet Fuel"), case_Nams)
eth_idx = findfirst(==("Ethanol"), case_Nams)

#### Only compare ranges that actually converged for BOTH fuels, then keep every 2nd common range so bars can be wider
ranges_common_all = sort(intersect(rans_per_case[jet_idx], rans_per_case[eth_idx]))
ranges_common = Float64.(ranges_common_all[1:2:end])
println("Common ranges available: $(length(ranges_common_all)); plotting every 2nd => $(length(ranges_common)) bars")

#### Index lookup per case: for each common range, find its position within that case's own (possibly
#### differently-ordered/sized) result arrays, rather than assuming the two cases line up index-for-index
jet_pos = [findfirst(==(round(Int,r)), rans_per_case[jet_idx]) for r in ranges_common]
eth_pos = [findfirst(==(round(Int,r)), rans_per_case[eth_idx]) for r in ranges_common]

# plot_stacked_comparison_bar(ranges_common,
#     [Wpay_per_case[jet_idx][jet_pos], Wempty_per_case[jet_idx][jet_pos], Wfuel_per_case[jet_idx][jet_pos]],
#     [Wpay_per_case[eth_idx][eth_pos], Wempty_per_case[eth_idx][eth_pos], Wfuel_per_case[eth_idx][eth_pos]],
#     ["Payload", "Empty", "Fuel"], BASE_COLORS[1:3],
#     "Weight [ton]", "Total Weight Breakdown: Jet Fuel (solid) vs Ethanol (hatched)",
#     joinpath(save_dir, "$(save_prefi)_TotalWeight_BarCompare.png"))

#### Empty weight breakdown at 3 selected design ranges only (wider bars), with "Others" split into
#### Landing Gear, Tails (H+V), and Hydraulics stacked on top.
ranges_empty = [500.0, 1500.0, 2500.0]
all(r -> round(Int,r) in ranges_common_all, ranges_empty) || error("EmptyWeight_BarCompare: not all of $(ranges_empty) nmi converged for both fuels")
jet_pos_e = [findfirst(==(round(Int,r)), rans_per_case[jet_idx]) for r in ranges_empty]
eth_pos_e = [findfirst(==(round(Int,r)), rans_per_case[eth_idx]) for r in ranges_empty]
empty_comps(idx, pos) = [Wfuse_per_case[idx][pos], Wwing_per_case[idx][pos], Weng_per_case[idx][pos],
                         Wlg_per_case[idx][pos], Wtails_per_case[idx][pos], Whyd_per_case[idx][pos]]
plot_stacked_comparison_bar(ranges_empty, empty_comps(jet_idx, jet_pos_e), empty_comps(eth_idx, eth_pos_e),
    ["Fuselage", "Wing", "Engine", "Landing Gear", "Horizontal & Vertical Tails", "Hydraulics"],
    [BASE_COLORS; :darkorange; :olivedrab], #First 4 keep the old Fuselage/Wing/Engine/Others colours
    "Weight [ton]", "Empty Weight Breakdown: Jet Fuel (solid) vs Ethanol (hatched)",
    joinpath(save_dir, "$(save_prefi)_EmptyWeight_BarCompare.png"); bar_width=300.0, gap=30.0, xticks=ranges_empty)

#### Breakdown of "Others" into 2 groups: Hydraulics & Landing Gear combined (all fixed WMTO mass
#### fractions, so they move together and aren't independently meaningful - see discussion above;
#### Hydraulic alone is too small to warrant its own line/segment), and Tails (Htail+Vtail combined),
#### the genuinely independent structural driver. (Wftank/Wtesys are always 0 for these wing-fuel
#### cases, so they're omitted; both groups are pre-combined in the extraction loop above.)
# plot_stacked_comparison_bar(ranges_common,
#     [WhydLG_per_case[jet_idx][jet_pos], Wtails_per_case[jet_idx][jet_pos]],
#     [WhydLG_per_case[eth_idx][eth_pos], Wtails_per_case[eth_idx][eth_pos]],
#     ["Hydraulics & Landing Gear", "Horizontal & Vertical Tails"], BASE_COLORS[1:2],
#     "Weight [ton]", "Others Breakdown: Jet Fuel (solid) vs Ethanol (hatched)",
#     joinpath(save_dir, "$(save_prefi)_Others_BarCompare.png"))

#### Relative weight increase of Ethanol vs Jet, (Eth-Jet)/Jet*100, for each of the 4 empty-weight
#### components, across the FULL common-range sweep (not just every 2nd point, since this is a line
#### plot, not bars). As design range grows, required thrust grows too, and Engine/Landing Gear pull away
#### from Fuselage/Wing in relative terms, showing them as the main drivers of Ethanol's empty-weight penalty.
jet_pos_all = [findfirst(==(r), rans_per_case[jet_idx]) for r in ranges_common_all]
eth_pos_all = [findfirst(==(r), rans_per_case[eth_idx]) for r in ranges_common_all]

pct_diff(jet_vec, eth_vec) = [(eth_vec[eth_pos_all[k]] - jet_vec[jet_pos_all[k]]) / jet_vec[jet_pos_all[k]] * 100.0
                              for k in eachindex(ranges_common_all)]

pct_fuse   = pct_diff(Wfuse_per_case[jet_idx], Wfuse_per_case[eth_idx])
pct_wing   = pct_diff(Wwing_per_case[jet_idx], Wwing_per_case[eth_idx])
pct_eng    = pct_diff(Weng_per_case[jet_idx], Weng_per_case[eth_idx])
pct_lg     = pct_diff(Wlg_per_case[jet_idx], Wlg_per_case[eth_idx]) #Landing gear only (tails/hydraulics dropped)

#### Colors match BASE_COLORS positionally (Landing Gear takes the old "Others" purple, as in EmptyWeight_BarCompare).
#### Line/marker sizes match R1_Size_FuelSwap_ExtraFuelWeight_vs_Range.png (lw=4, markersize=12, no marker stroke).
line_kw = (lw=4, markersize=12, markerstrokewidth=0)
p = plot(ranges_common_all, pct_fuse, label="Fuselage", color=BASE_COLORS[1], marker=:circle,
         xlabel="Design/R1 Range [nmi]", ylabel="Ethanol vs Jet Fuel Weight Difference [%]", dpi=800,
         legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18, left_margin=16Plots.mm, bottom_margin=12Plots.mm;
         line_kw...)
plot!(p, ranges_common_all, pct_wing, label="Wing", color=BASE_COLORS[2], marker=:square; line_kw...)
plot!(p, ranges_common_all, pct_eng, label="Engine", color=BASE_COLORS[3], marker=:diamond; line_kw...)
plot!(p, ranges_common_all, pct_lg, label="Landing Gear", color=BASE_COLORS[4], marker=:utriangle; line_kw...)
hline!(p, [0.0], line=(:dash, 1, :black), label="")
# vline!(p, [DFAN_CLIP_RANGE], line=(:dash, 2, :gray40), label="Max DiaFan Lim (Eth)")
savefig(p, joinpath(save_dir, "$(save_prefi)_ComponentPctDiff_vs_Range.png"))

#### Absolute Ethanol-vs-Jet weight increase [metric ton]: landing gear vs tail-related structure (tails + tail cone +
#### fuselage side/"vertical-axis" bending material, the latter two sized by the vertical-tail load) vs the remaining
#### fuselage components (horizontal-axis bending, shell, ...: mixed tail/landing/pressure drivers).
abs_diff(jet_vec, eth_vec) = [eth_vec[eth_pos_all[k]] - jet_vec[jet_pos_all[k]] for k in eachindex(ranges_common_all)]
d_fuseVt    = abs_diff(WfuseVt_per_case[jet_idx], WfuseVt_per_case[eth_idx])
d_fuseOther = abs_diff(Wfuse_per_case[jet_idx], Wfuse_per_case[eth_idx]) .- d_fuseVt
d_tails     = abs_diff(Wtails_per_case[jet_idx], Wtails_per_case[eth_idx])
d_lg        = abs_diff(Wlg_per_case[jet_idx], Wlg_per_case[eth_idx])

d_tailRel = d_fuseVt .+ d_tails #Tails + tail cone + fuselage side ("vertical-axis") bending material
p_abs = plot(ranges_common_all, d_lg, label="Landing Gear", color=BASE_COLORS[4], marker=:utriangle,
             xlabel="Design/R1 Range [nmi]", ylabel="Ethanol vs Jet Fuel Weight Increase [ton]", dpi=800,
             legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18, left_margin=16Plots.mm, bottom_margin=12Plots.mm;
             line_kw...)
plot!(p_abs, ranges_common_all, d_tailRel, label="Tails, Tail Cone & Fuselage Side Bending Material", color=:darkorange, marker=:diamond; line_kw...)
plot!(p_abs, ranges_common_all, d_fuseOther, label="Other Fuselage Components", color=BASE_COLORS[1], marker=:square; line_kw...)
hline!(p_abs, [0.0], line=(:dash, 1, :black), label="")
savefig(p_abs, joinpath(save_dir, "$(save_prefi)_TailRelated_vs_LandingGear_AbsDiff_vs_Range.png"))

#### Same relative-increase line plot, but for the "Others" breakdown (Hydraulics & Landing Gear, Vertical & Horizontal Tails)
#### - colors match BASE_COLORS[1:2] positionally, drawn from Others_BarCompare's own palette.
pct_hydLG = pct_diff(WhydLG_per_case[jet_idx], WhydLG_per_case[eth_idx])
pct_tails = pct_diff(Wtails_per_case[jet_idx], Wtails_per_case[eth_idx])

# p2 = plot(ranges_common_all, pct_hydLG, label="Hydraulics & Landing Gear", color=BASE_COLORS[1], lw=2.5, marker=:circle, markersize=3,
#           xlabel="Design/R1 Range [nmi]", ylabel="Ethanol vs Jet Fuel Weight Difference [%]", dpi=800,
#           legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18, left_margin=16Plots.mm, bottom_margin=12Plots.mm)
# plot!(p2, ranges_common_all, pct_tails, label="Horizontal & Vertical Tails", color=BASE_COLORS[2], lw=2.5, marker=:circle, markersize=3)
# hline!(p2, [0.0], line=(:dash, 1, :black), label="")
# vline!(p2, [DFAN_CLIP_RANGE], line=(:dash, 2, :gray40), label="Max DiaFan Lim (Eth)")
# savefig(p2, joinpath(save_dir, "$(save_prefi)_Others_ComponentPctDiff_vs_Range.png"))

#### (Wing bending moment / root chord / wing density plots replaced by WingLoad_PctDiff_vs_Range.png below)

#### Empty weight only (not broken down by component), Jet vs Ethanol, across each case's own full range sweep
# p5 = plot(rans_per_case[jet_idx], Wempty_per_case[jet_idx], label="Jet Fuel", color=BASE_COLORS[1], lw=2.5, marker=:circle, markersize=3,
#           xlabel="Design/R1 Range [nmi]", ylabel="Empty Weight [ton]", dpi=800,
#           legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18, left_margin=16Plots.mm, bottom_margin=12Plots.mm)
# plot!(p5, rans_per_case[eth_idx], Wempty_per_case[eth_idx], label="Ethanol", color=BASE_COLORS[2], lw=2.5, marker=:circle, markersize=3)
# vline!(p5, [DFAN_CLIP_RANGE], line=(:dash, 2, :gray40), label="Max DiaFan Lim (Eth)")
# savefig(p5, joinpath(save_dir, "$(save_prefi)_EmptyWeight_vs_Range.png"))

#### Relative Ethanol-vs-Jet difference in start-of-cruise weight, start-of-cruise thrust (the engine sizing
#### point), and corrected total mass flow (Fitzgerald bare-engine weight in tfweight.jl is a(BPR)*mcore^b,
#### i.e. effectively proportional to total flow; core flow alone misses the BPR effect). Line/marker format matches ComponentPctDiff_vs_Range.png.

pct_Wcr1      = pct_diff(Wcr1_per_case[jet_idx], Wcr1_per_case[eth_idx])
pct_Thrustcr1 = pct_diff(thrust_cr1_per_case[jet_idx], thrust_cr1_per_case[eth_idx])
pct_mtot      = pct_diff(mtot_per_case[jet_idx], mtot_per_case[eth_idx])

p6 = plot(ranges_common_all, pct_Wcr1, label="Start of Cruise Weight", color=:teal, marker=:circle,
         xlabel="Design/R1 Range [nmi]", ylabel="Ethanol vs Jet Fuel Difference [%]", dpi=800,
         legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18, left_margin=16Plots.mm, bottom_margin=12Plots.mm;
         line_kw...)
plot!(p6, ranges_common_all, pct_Thrustcr1, label="Start of Cruise Thrust", color=:crimson, marker=:square; line_kw...)
plot!(p6, ranges_common_all, pct_mtot, label="Corrected Engine Mass Flow", color=:royalblue, marker=:diamond; line_kw...)
# Component weights drawn on top in light grey (no marker), told apart by line style:
# Landing gear (fixed fraction of MTOW) follows the weight curve, engine weight follows the total mass flow
plot!(p6, ranges_common_all, pct_lg, label="Landing Gear Weight", color=:gray60, ls=:dash, lw=3, marker=:none)
plot!(p6, ranges_common_all, pct_eng, label="Engine Weight", color=:gray60, ls=:dot, lw=3, marker=:none)
hline!(p6, [0.0], line=(:dash, 1, :black), label="")
# vline!(p6, [DFAN_CLIP_RANGE], line=(:dash, 2, :gray40), label="Max DiaFan Lim (Eth)")
savefig(p6, joinpath(save_dir, "$(save_prefi)_WTO_Thrust_MassFlow_PctDiff.png"))

#### Why the Ethanol wing weight does not grow: % difference (Ethanol vs Jet) of the wing design lift, root chord,
#### root bending moment (TASOPT's sizing moment, after weight/fuel/engine relief), and wing weight.
#### With span fixed at the limit, chord tracks lift -> deeper box offsets the moment, and relief (mostly wing
#### fuel) keeps the moment below lift. Line/marker format matches ComponentPctDiff_vs_Range.png.
pct_lift      = pct_diff(WingLift_per_case[jet_idx], WingLift_per_case[eth_idx])
pct_chord     = pct_diff(RootChord_per_case[jet_idx], RootChord_per_case[eth_idx])
pct_Mroot     = pct_diff(Minn_per_case[jet_idx], Minn_per_case[eth_idx])

p7 = plot(ranges_common_all, pct_lift, label="Wing Design Lift", color=:teal, marker=:circle,
          xlabel="Design/R1 Range [nmi]", ylabel="Ethanol vs Jet Fuel Difference [%]", dpi=800,
          legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18, left_margin=16Plots.mm, bottom_margin=12Plots.mm;
          line_kw...)
plot!(p7, ranges_common_all, pct_chord, label="Wing Root Chord", color=:royalblue, marker=:square; line_kw...)
plot!(p7, ranges_common_all, pct_Mroot, label="Root Bending Moment", color=:crimson, marker=:diamond; line_kw...)
plot!(p7, ranges_common_all, pct_wing, label="Wing Weight", color=:purple, marker=:utriangle; line_kw...)
hline!(p7, [0.0], line=(:dash, 1, :black), label="")
savefig(p7, joinpath(save_dir, "$(save_prefi)_WingLoad_PctDiff_vs_Range.png"))
