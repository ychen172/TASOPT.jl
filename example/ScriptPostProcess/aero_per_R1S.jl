"""
This script compares and plots the aerodynamic/geometric parameters between ethanol and jet fuel aircraft from R1 sizing process
    - Compare wing span, wing aspect ratio, wing surface area, and lift-to-drag ratio at start of cruise
"""

using TASOPT
include(__TASOPTindices__)
using Plots
using Glob

#### Setup IO
# Input case names - Retrofit
model_dir  = joinpath(__TASOPTroot__,"../example/ModelSaved")
save_dir   = joinpath(__TASOPTroot__,"../example/OutputAndPlots/Aerodynamics") #All plots from this script go here
case_keys  = ["Opti_Jet_NoACT_V4_4_R1Sz_EtasEng_","Opti_Eth_NoACT_V4_3_R1Sz_EtasEng_"]
case_Nams  = ["Jet Fuel"                         ,"Ethanol"                          ]
save_prefi = "R1_Size_Fli_Aero"

#### Create save directory if not exist
mkpath(save_dir)

#### Pre-allocate per-case result containers (one vector per case, filled over available ranges)
rans_per_case = [Int[] for _ in case_keys]
span_per_case = [Float64[] for _ in case_keys]
AR_per_case   = [Float64[] for _ in case_keys]
LD_per_case   = [Float64[] for _ in case_keys]
S_per_case    = [Float64[] for _ in case_keys]
induced_drag_frac = [Float64[] for _ in case_keys]
#Start-of-cruise drag components divided by CL, i.e. each component's share of D/L = 1/(L/D) (they sum to exactly D/L)
DLi_per_case    = [Float64[] for _ in case_keys] #Induced
DLwing_per_case = [Float64[] for _ in case_keys] #Wing profile (incl. fuselage lift-carryover CDover)
DLfuse_per_case = [Float64[] for _ in case_keys] #Fuselage
DLtail_per_case = [Float64[] for _ in case_keys] #Horizontal + vertical tails
DLnace_per_case = [Float64[] for _ in case_keys] #Nacelles

#### Loop through each case to extract aero/geometry parameters over ranges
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

        # Extract wing geometry and start-of-cruise aero performance
        span = ac.wing.layout.span
        AR   = ac.wing.layout.AR
        S    = ac.wing.layout.S
        CL   = ac.para[iaCL, ipcruise1, 1]
        CD   = ac.para[iaCD, ipcruise1, 1]

        CDfuse  = ac.para[iaCDfuse, ipcruise1, 1]
        CDi     = ac.para[iaCDi, ipcruise1, 1]
        CDwing  = ac.para[iaCDwing, ipcruise1, 1]
        CDhtail = ac.para[iaCDhtail, ipcruise1, 1]
        CDvtail = ac.para[iaCDvtail, ipcruise1, 1]
        CDnace  = ac.para[iaCDnace, ipcruise1, 1]
        CDover  = ac.para[iaCDover, ipcruise1, 1]

        push!(rans_per_case[j], ran_i)
        push!(span_per_case[j], span)
        push!(AR_per_case[j], AR)
        push!(S_per_case[j], S)
        push!(LD_per_case[j], CL/CD)
        push!(induced_drag_frac[j], (CDi)/(CDi+CDwing+CDfuse+CDhtail+CDvtail+CDnace))
        push!(DLi_per_case[j],    CDi/CL)
        push!(DLwing_per_case[j], (CDwing+CDover)/CL)
        push!(DLfuse_per_case[j], CDfuse/CL)
        push!(DLtail_per_case[j], (CDhtail+CDvtail)/CL)
        push!(DLnace_per_case[j], CDnace/CL)
        # Five components must reproduce the total D/L (no strut / BLI drag expected in these cases)
        abs((CDi+CDwing+CDover+CDfuse+CDhtail+CDvtail+CDnace) - CD) > 1e-6*CD && @warn "$(key_j)*$(ran_i): drag components do not sum to CD"
    end

end

#### Plots
#### Single shared color sequence, same as empty_weight_R1S.jl's BASE_COLORS, applied positionally
#### (Jet first, Ethanol second) across all plots in this script.
const BASE_COLORS = [:teal, :royalblue]

#### Design-range onset of each fuel's own wing-span clipping (soft upper-bound Constraint in the
#### R1Size optimization: wing.layout.span vs 35.814m Type-C gate limit). Jet clips later (~800nmi)
#### than Ethanol (~500nmi) since Ethanol's heavier fuel load pushes it against the span bound sooner.
const SPAN_CLIP_JET = 800.0 #nmi
const SPAN_CLIP_ETH = 500.0 #nmi

#### Builds one 2-curve comparison line plot (Jet vs Ethanol), styled consistently with empty_weight_R1S.jl.
#### show_span_clip adds two vertical dashed lines marking where each fuel's wing span hits the gate limit.
#### bold=true uses the DragOverLift_AbsDiff_vs_Range.png line style (lw=4, markersize=12, Jet circle / Ethanol square).
function plot_two_curves(ranges_per_case, y_per_case, case_Nams, ylabel_str, save_path;
                          legend_pos=:topleft, show_span_clip=false, bold=false)
    kw      = bold ? (lw=4, markersize=12, markerstrokewidth=0) : (lw=2.5, markersize=3)
    markers = bold ? (:circle, :square) : (:circle, :circle)
    p = plot(ranges_per_case[1], y_per_case[1], label=case_Nams[1], color=BASE_COLORS[1], marker=markers[1],
             xlabel="Design/R1 Range [nmi]", ylabel=ylabel_str, dpi=800,
             legend=legend_pos, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18,
             left_margin=16Plots.mm, bottom_margin=12Plots.mm; kw...)
    plot!(p, ranges_per_case[2], y_per_case[2], label=case_Nams[2], color=BASE_COLORS[2], marker=markers[2]; kw...)
    if show_span_clip
        vline!(p, [SPAN_CLIP_JET], line=(:dash, 2, BASE_COLORS[1]), label="Max Wingspan Lim (Jet)")
        vline!(p, [SPAN_CLIP_ETH], line=(:dash, 2, BASE_COLORS[2]), label="Max Wingspan Lim (Eth)")
    end
    savefig(p, save_path)
    return p
end

plot_two_curves(rans_per_case, AR_per_case, case_Nams, "Wing Aspect Ratio",
                joinpath(save_dir, "$(save_prefi)_AspectRatio.png");
                legend_pos=:topright, bold=true) #, show_span_clip=true)

plot_two_curves(rans_per_case, LD_per_case, case_Nams, "Lift-to-Drag Ratio at Cruise",
                joinpath(save_dir, "$(save_prefi)_LD_Cruise.png");
                legend_pos=:bottom, bold=true) #, show_span_clip=true)

# plot_two_curves(rans_per_case, S_per_case, case_Nams, "Wing Surface Area [m^2]",
#                 joinpath(save_dir, "$(save_prefi)_WingSurfaceArea.png");
#                 show_span_clip=true)

# plot_two_curves(rans_per_case, induced_drag_frac.*100, case_Nams, "Induced Drag / Total Drag [%]",
#                 joinpath(save_dir, "$(save_prefi)_InducedDragFraction.png");
#                 show_span_clip=true)

#### Percentage Ethanol-vs-Jet difference of each drag component's share of D/L = 1/(L/D) at start of cruise.
#### D/L (not CD) because the Ethanol cruise CL is 1-4% lower, which alone moves L/D by a comparable amount.
#### Each difference is normalized by the Jet's TOTAL D/L at that range, so the component curves sum to the % change
#### in total D/L (i.e. the Ethanol L/D penalty). Wing profile, tails, and nacelles are each within ~±1% and are
#### merged into one curve; the Total line is the sum of all components. Line/marker format matches empty_weight_R1S.jl's
#### ComponentPctDiff_vs_Range.png.
jet_idx, eth_idx = 1, 2
ranges_common = sort(intersect(rans_per_case[jet_idx], rans_per_case[eth_idx]))
jet_pos = [findfirst(==(r), rans_per_case[jet_idx]) for r in ranges_common]
eth_pos = [findfirst(==(r), rans_per_case[eth_idx]) for r in ranges_common]
DLtot_jet = [DLi_per_case[jet_idx][jet_pos[k]] + DLwing_per_case[jet_idx][jet_pos[k]] + DLfuse_per_case[jet_idx][jet_pos[k]] +
             DLtail_per_case[jet_idx][jet_pos[k]] + DLnace_per_case[jet_idx][jet_pos[k]] for k in eachindex(ranges_common)] # CD/CL of Jet
dDL(v) = [100.0 * (v[eth_idx][eth_pos[k]] - v[jet_idx][jet_pos[k]]) / DLtot_jet[k] for k in eachindex(ranges_common)] #[% of Jet total D/L]

dDL_i, dDL_wing, dDL_fuse = dDL(DLi_per_case), dDL(DLwing_per_case), dDL(DLfuse_per_case)
dDL_tail, dDL_nace        = dDL(DLtail_per_case), dDL(DLnace_per_case)
dDL_other = dDL_wing .+ dDL_tail .+ dDL_nace #Wing profile + tails + nacelles
dDL_tot   = dDL_i .+ dDL_fuse .+ dDL_other   #Total = % change in total D/L

line_kw = (lw=4, markersize=12, markerstrokewidth=0)
p_dDL = plot(ranges_common, dDL_i, label="Induced", color=:purple, marker=:utriangle,
             xlabel="Design/R1 Range [nmi]", ylabel="Ethanol vs Jet Fuel D/L Difference [%]", dpi=800,
             legend=:topleft, size=(1400, 900), titlefontsize=21, guidefontsize=24, tickfontsize=18, legendfontsize=18,
             left_margin=16Plots.mm, bottom_margin=12Plots.mm; line_kw...)
plot!(p_dDL, ranges_common, dDL_fuse, label="Fuselage", color=:teal, marker=:circle; line_kw...)
plot!(p_dDL, ranges_common, dDL_other, label="Wing Profile, Tails & Nacelles", color=:royalblue, marker=:square; line_kw...)
plot!(p_dDL, ranges_common, dDL_tot, label="Total", color=:black, marker=:circle, lw=6, markersize=12, markerstrokewidth=0)
hline!(p_dDL, [0.0], line=(:dash, 1, :black), label="")
savefig(p_dDL, joinpath(save_dir, "$(save_prefi)_DragOverLift_AbsDiff_vs_Range.png"))
