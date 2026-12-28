"""
Convergence of the multi-round R1-sizing (R1S) optimization: design-point PFEI of every saved
aircraft after each optimization round, for jet fuel and ethanol, overlaid on one plot.
Round 1 = V4 (first round), Round 4 = V4_3. Both fuels are plotted up to V4_3 for consistency
(jet fuel also has a V4_4, deliberately left out).
Colour = round (shared by both fuels), line style/marker = fuel (jet solid/circle, ethanol dashed/triangle).
Also prints the PFEI change between consecutive rounds and writes all values to a CSV.
Read-only on the saved aircraft; outputs go to OutputAndPlots/R1S_Generation_Convergence.
"""

using TASOPT
using Plots
using CSV, DataFrames
using Printf
include(__TASOPTindices__)

## IO
base_dir = joinpath(__TASOPTroot__,"../example/ModelSaved/UsedbyThesis/R1SinglePtSizeWithGenericAl_1980TechLevel_Mach08_230Seat_Model1A/ForceEtas_with_yEng_Model1A/AircraftModels")
save_dir = joinpath(__TASOPTroot__,"../example/OutputAndPlots/R1S_Generation_Convergence")
mkpath(save_dir)

## Rounds and fuels to compare (folder key: Opti_<fuel>_NoACT_<round>_R1Sz_EtasEng_)
rounds = ["V4","V4_1","V4_2","V4_3"]
fuels  = ["Jet","Eth"]
fuel_style = Dict("Jet"=>(:solid, :circle,    "Jet Fuel"),
                  "Eth"=>(:dash,  :utriangle, "Ethanol"))
round_colors = palette(:default)[1:length(rounds)] # same colours as compare_aircraft_models.jl plots

## Load the design-point PFEI of every saved aircraft
df = DataFrame(fuel=String[], round=String[], range_nmi=Int[], PFEI=Float64[])
for fuel in fuels, rnd in rounds
    key = "Opti_$(fuel)_NoACT_$(rnd)_R1Sz_EtasEng_"
    dir = joinpath(base_dir, key)
    for f in readdir(dir)
        m = match(Regex("^" * key * "(\\d+)\\.jld2\$"), f)
        m === nothing && continue
        ac = quickload_aircraft(joinpath(dir, f))
        push!(df, (fuel, rnd, parse(Int, m[1]), ac.parm[imPFEI,1]))
    end
end
sort!(df, [:fuel, :round, :range_nmi])
CSV.write(joinpath(save_dir, "R1S_PFEI_by_generation.csv"), df)

## PFEI change between consecutive rounds (same design range)
for fuel in fuels, k in 2:length(rounds)
    a = df[(df.fuel .== fuel) .& (df.round .== rounds[k-1]), :]
    b = df[(df.fuel .== fuel) .& (df.round .== rounds[k]),   :]
    j = innerjoin(a, b, on=:range_nmi, makeunique=true)
    chg = 100.0 .* (j.PFEI_1 ./ j.PFEI .- 1.0)
    @printf("%s Round %d -> %d: n=%d  median %+.3f%%  max|change| %.3f%%\n",
            fuel, k-1, k, nrow(j), sort(chg)[cld(length(chg),2)], maximum(abs.(chg)))
end

## Overlay plot (legend filled row by row: jet / ethanol of the same round side by side)
p = plot(xlabel="Design/R1 Range [nmi]", ylabel="Flight PFEI [J/J]", legend=:top, legendcolumns=2,
         dpi=800, ylims=(0.68,1.14), legendfontsize=6)
for (k, rnd) in enumerate(rounds), fuel in fuels
    r = df[(df.fuel .== fuel) .& (df.round .== rnd), :]
    ls, mk, name = fuel_style[fuel]
    plot!(p, r.range_nmi, r.PFEI, color=round_colors[k], ls=ls, lw=1.0, marker=mk, mc=round_colors[k],
          ms=2.5, msw=0, label="$(name) - Round $(k)")
end
savefig(p, joinpath(save_dir, "R1S_PFEI_by_generation_overlay.png"))
println("Saved to: ", save_dir)
