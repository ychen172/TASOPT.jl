#==========================================================================================
  Post-process an EEDB calibration sweep (calib_engine_eedb_grid*.jl + calib_engine_eedb_sweep_collect.jl):
  which calibrated engines fit the EEDB and the real fan, and how much do their combustor-inlet
  conditions (T3, P3, burner air, burner FAR) spread?

  Filter (all must hold):
    1. EEDB fit: mean |error| of fuel flow, OPR and BPR each <= tol_pct
    2. Fan: the design fan-face Mach that reproduces the real fan diameter d_fan_ref lies in M2_band.
       M2 only sets the fan-face area A2 in TASOPT (no BLI), so this is equivalent to asking
       whether the engine fits the real fan at a plausible design M2 (cycle unchanged).
    3. No calibrated variable within pin_frac of its optimizer bound ("pinned")
  An optional reference cycle (e.g. Saboohi 2016 for the 7B27) is overlaid for comparison only;
  it is never used as a filter.

  Usage: set run_engine (and optionally sweep_key / outdir) in the settings below, then
         julia --project=. example/ScriptPostProcess/calib_eedb_sweep_spread.jl
  Figures (tag = <tol>pct_unpinned_M2band_<lo>_<hi>):
    eedb_fan_fit_<tag>.png                     fuel flow / OPR / BPR vs EEDB + required-M2 histogram
    combustor_inlet_vs_<ref>_<tag>.png         burner air / FAR / T3 / P3 band (+ reference cycle if given)
      (combustor_inlet_spread_<tag>.png when there is no reference cycle)
    edge_curves_4x4_<tag>.png                  engines at the max / min of each quantity at max thrust,
                                               shown in all four quantities
    cycle_<engine>_<max|min><quantity>_id<grid_id>_<tag>.csv   Pycaso cycle file for each edge engine in save_cycles
==========================================================================================#
using TASOPT, CSV, DataFrames, Statistics, Printf, Plots

#### ---------------------------------------------------------------- settings (edit here)
run_engine = "7B"         # which sweep to post-process: "7B" or "5B" (a key of `presets` below)
sweep_key  = "Calib_EEDB_Grid_CFM56_$(run_engine)_RQL_V1"
dir        = joinpath(__TASOPTroot__, "../example/ModelSaved/$(sweep_key)")   # sweep data (summary_all.csv, points_all.csv)
outdir     = dir           # where figures, CSVs and cycle files are written
tol_pct   = 1.0            # [%] EEDB acceptance: mean |error| of fuel flow, OPR, BPR (try 1, 2, 3)
M2_calib  = 0.60           # fan-face Mach the sweep was run with (sets A2 in summary_all.csv)
hub_tip   = 0.30           # fan hub/tip ratio used to turn A2 into a diameter
pin_frac  = 1e-3           # "pinned" = within this fraction of the bound range of an optimizer bound
# Edge engines to write as Pycaso cycle files 
# each entry is (selecting quantity, :max or :min), quantity one of "burner air", "FAR", "T3", "P3"; 
# empty -> no cycle files.
save_cycles = [("T3", :max), ("FAR", :max)]
bounds = (eta_t = (0.0, 1.0), BPR_des = (4.0, 7.5), pif_des = (1.4, 2.1),   # optimizer bounds in
          pihc_des = (8.0, 20.0), Tt4_des = (1250.0, 1650.0))              # calib_engine_eedb_grid*.jl

# Engine-specific settings, picked from the sweep key. d_fan_ref must be a sourced value.
# M2_band = accepted design fan-face Mach. 0.55–0.65 is the published range (Sjögren et al. 2023, IJTPP 8(4):53, Table 1).
# edge_Fn_kN = thrust at which the 4x4 edge engines are selected (nothing = highest EEDB thrust; otherwise the
#              closest EEDB point).
# ref = nothing -> no reference cycle (spread only). Reference Fn/T3/P3/burner air/fuel flow at its own points,
# given inline or as a function that loads them (only called for the selected engine).
function ref_from_cycle_csv(file, name, tag)  # columns: Thrust (kN), Pt3[psi], Tt3[R], W4, W3[lbm/s] (burner air), Wf[lbm/s], ...
    c = CSV.read(joinpath(__TASOPTroot__, "../example/ModelSaved", file), DataFrame)
    lbm = 0.45359237
    return (name = name, tag = tag, Fn_kN = c[!, 1], P3 = c[!, "Pt3[psi]"] .* 6.894757, T3 = c[!, "Tt3[R]"] ./ 1.8,
            mburner = c[!, "W3[lbm/s]"] .* lbm, Wf = c[!, "Wf[lbm/s]"] .* lbm)
end
presets = Dict(
    "7B" => (engine = "CFM56-7B", eedb_csv = "CFM56_7B_RQL.csv", d_fan_ref = 1.55, M2_band = (0.55, 0.65), edge_Fn_kN = nothing,
             ref = (name = "Saboohi 2016 7B27", tag = "saboohi",
                    Fn_kN = [121.4, 103.19, 36.42, 8.498], T3 = [800.0, 764.0, 613.0, 505.0],
                    P3 = [2900.0, 2477.0, 1132.0, 559.0], mburner = [44.52, 39.10, 20.87, 12.12],
                    Wf = [1.276, 1.040, 0.349, 0.119])),
    "5B" => (engine = "CFM56-5B", eedb_csv = "CFM56_5B_RQL.csv", d_fan_ref = 68.3 * 0.0254,   # 68.3 in fan (CFM56-5B: up to 33,000 lbf, BPR up to 6)
             M2_band = (0.474, 0.56),   # below the published 0.55–0.65: the 1 % EEDB fits need 0.474–0.551 to fill 68.3 in
             edge_Fn_kN = 75.0,   # select edges near 75 kN: the top-thrust points are irregular for some 5B engines
             ref = () -> ref_from_cycle_csv("CFM5B_Finepts_NewLHV.csv", "NPSS CFM56-5B cycle", "npss")))
haskey(presets, run_engine) || error("run_engine = \"$(run_engine)\" has no entry in `presets`; use one of $(collect(keys(presets))).")
P0 = presets[run_engine]
engine, eedb_csv, d_fan_ref, M2_band, edge_Fn_kN, ref = P0.engine, P0.eedb_csv, P0.d_fan_ref, P0.M2_band, P0.edge_Fn_kN, P0.ref
ref isa Function && (ref = ref())
d_fan_ref === nothing && error("d_fan_ref is not set for $(engine); add a sourced fan diameter to `presets`.")
#### ----------------------------------------------------------------------------------------

summ = CSV.read(joinpath(dir, "summary_all.csv"), DataFrame)
pts  = sort(CSV.read(joinpath(dir, "points_all.csv"), DataFrame), [:grid_id, :Fn_kN])
mkpath(outdir)
swept = [c for c in [:pilc_expo, :Fn_frac, :alt_ft, :Mach, :Tmetal, :Tt4_TO, :d_turb, :pib, :pid, :pifn, :epsh, :epsl]
         if c in propertynames(summ)]

#### LHS runs: optimizer-noise check (re-runs of the same sample point with another seed), then drop the re-runs
if :rep_of in propertynames(summ)
    rep = summ[(summ.rep_of .> 0) .& coalesce.(summ.status .== "ok", false), :]
    if nrow(rep) > 0
        orig = select(summ, :grid_id => :rep_of, :penalty => :penalty_orig, :eta_t => :eta_orig)
        cmp = innerjoin(rep, orig, on = :rep_of)
        cmp = cmp[.!ismissing.(cmp.penalty_orig), :]
        dpen = abs.(cmp.penalty .- cmp.penalty_orig)
        @printf("Optimizer-noise check: %d re-runs, |Δpenalty| median %.4f  p90 %.4f  max %.4f;  |Δeta_t| median %.4f  max %.4f\n",
                nrow(cmp), median(dpen), quantile(dpen, 0.9), maximum(dpen),
                median(abs.(cmp.eta_t .- cmp.eta_orig)), maximum(abs.(cmp.eta_t .- cmp.eta_orig)))
    end
    summ = summ[summ.rep_of .== 0, :]
    pts = pts[in.(pts.grid_id, Ref(Set(summ.grid_id))), :]
end

#### Filter
s = summ[coalesce.(summ.status .== "ok", false), :]
fM(M) = M * (1 + 0.2M^2)^-3                          # corrected mass flow per unit area, up to a constant
A_real = pi / 4 * d_fan_ref^2 * (1 - hub_tip^2)
function M2_required(A2)                              # design M2 at which this cycle's fan is exactly d_fan_ref
    g = fM(M2_calib) * A2 / A_real; lo, hi = 0.05, 1.0
    for _ in 1:60; m = (lo + hi) / 2; fM(m) < g ? (lo = m) : (hi = m); end
    (lo + hi) / 2
end
s.M2req = M2_required.(s.A2)
at_bound(v, (lo, hi)) = (v .<= lo + pin_frac * (hi - lo)) .| (v .>= hi - pin_frac * (hi - lo))
s.pinned = reduce(.|, [at_bound(s[!, c], b) for (c, b) in pairs(bounds)])
eedb_ok = (s.Wf_err_mean_abs .<= tol_pct) .& (s.OPR_err_mean_abs .<= tol_pct) .& (s.BPR_err_mean_abs .<= tol_pct)
fan_ok  = M2_band[1] .<= s.M2req .<= M2_band[2]
acc = s[eedb_ok .& fan_ok .& .!s.pinned, :]
@printf("%s: %d grid points, %d ok | EEDB <= %g %%: %d | + fan %.3g m at M2 %g–%g: %d | + not pinned: %d\n",
        sweep_key, nrow(summ), nrow(s), tol_pct, count(eedb_ok), d_fan_ref, M2_band..., count(eedb_ok .& fan_ok), nrow(acc))
nrow(acc) == 0 && (println("No engine passes; loosen tol_pct or M2_band."); exit())
ids = Set(acc.grid_id); n = length(ids)
P = pts[in.(pts.grid_id, Ref(ids)), :]

for c in swept  # accepted / ok at each grid level
    length(unique(s[!, c])) <= 10 || continue
    println("  accepted by $(c): ", join(["$(v): $(count(==(v), acc[!, c]))/$(count(==(v), s[!, c]))" for v in sort(unique(s[!, c]))], "  "))
end
for c in [:eta_t, :BPR_des, :pif_des, :pihc_des, :Tt4_des, :M2req]
    @printf("  %-9s range %8.3f .. %8.3f  (median %8.3f)\n", c, extrema(acc[!, c])..., median(acc[!, c]))
end

#### Spread at the LTO points (100 / 85 / 30 / 7 % of the highest EEDB thrust)
F00 = maximum(P.Fn_kN)
rows = NamedTuple[]
println("\nCombustor inlet at the LTO points of the $(F00) kN rating, accepted engines (min / median / max)")
for (lab, r) in [("T/O 100%", 1.00), ("C/O 85%", 0.85), ("App 30%", 0.30), ("Idle 7%", 0.07)]
    sub = P[abs.(P.Fn_kN .- F00 * r) .< 0.01, :]
    nrow(sub) == 0 && continue
    st(v) = (minimum(v), median(v), maximum(v))
    @printf("%-9s T3 %6.1f/%6.1f/%6.1f K  P3 %6.0f/%6.0f/%6.0f kPa  m_burner %5.2f/%5.2f/%5.2f kg/s  FAR %.4f/%.4f/%.4f\n",
            lab, st(sub.Tt3_K)..., st(sub.pt3_kPa)..., st(sub.mburner_kgs)..., st(sub.FAR_burner)...)
    push!(rows, (point = lab, Fn_kN = F00 * r, n = nrow(sub),
        T3_min = minimum(sub.Tt3_K), T3_med = median(sub.Tt3_K), T3_max = maximum(sub.Tt3_K),
        P3_min = minimum(sub.pt3_kPa), P3_med = median(sub.pt3_kPa), P3_max = maximum(sub.pt3_kPa),
        mburner_min = minimum(sub.mburner_kgs), mburner_med = median(sub.mburner_kgs), mburner_max = maximum(sub.mburner_kgs),
        Wf_min = minimum(sub.Wf_mod), Wf_med = median(sub.Wf_mod), Wf_max = maximum(sub.Wf_mod), Wf_eedb = sub.Wf_ref[1],
        FAR_min = minimum(sub.FAR_burner), FAR_med = median(sub.FAR_burner), FAR_max = maximum(sub.FAR_burner)))
end
tag = @sprintf("%gpct_unpinned_M2band_%g_%g", tol_pct, M2_band...)
CSV.write(joinpath(outdir, "spread_LTO_$(tag).csv"), DataFrame(rows))
CSV.write(joinpath(outdir, "summary_accepted_$(tag).csv"), acc)

#### Figures
cm, cref = RGB(0/255, 114/255, 178/255), RGB(213/255, 94/255, 0)
function lines(col)  # all accepted engines as one NaN-separated series
    x = Float64[]; y = Float64[]
    for g in groupby(P, :grid_id)
        append!(x, g.Fn_kN); append!(y, coalesce.(g[!, col], NaN)); push!(x, NaN); push!(y, NaN)
    end
    x, y
end
function panel(col, yl, refpts)
    pl = plot(xlabel = "Thrust [kN]", ylabel = yl, legend = false, framestyle = :box, gridalpha = 0.15)
    plot!(pl, lines(col)...; color = cm, alpha = 0.35, lw = 1)
    refpts === nothing || scatter!(pl, refpts...; color = cref, ms = 5, markerstrokewidth = 0)
    pl
end
title = @sprintf("%g %% EEDB + %.3g m fan at design M2 %g–%g, no calibrated var. at a bound (n = %d)", tol_pct, d_fan_ref, M2_band..., n)

# 1. EEDB fit + required design M2
r1 = P[P.grid_id .== first(ids), :]
rr = dropmissing(r1[:, [:Fn_kN, :OPR_ref, :BPR_ref]])
h_lo = min(0.50, floor(20 * minimum(acc.M2req)) / 20)  # 0.50–0.70 unless the accepted engines go lower
pD = histogram(acc.M2req; bins = range(h_lo, 0.70, length = round(Int, (0.70 - h_lo) / 0.005) + 1), color = cm, linecolor = :white,
               xlabel = @sprintf("Design fan-face Mach giving exactly %.3g m", d_fan_ref), ylabel = "Engines",
               label = "calibrated engines", legend = :topright, framestyle = :box, gridalpha = 0.15)
vspan!(pD, collect(M2_band); color = cref, alpha = 0.08, label = "accepted M2 band")
vline!(pD, [M2_calib]; color = cref, lw = 2, label = @sprintf("TASOPT default %.2f", M2_calib))
fig1 = plot(panel(:Wf_mod, "Fuel flow [kg/s]", (r1.Fn_kN, r1.Wf_ref)), panel(:OPR_mod, "OPR [-]", (rr.Fn_kN, rr.OPR_ref)),
            panel(:BPR_mod, "BPR [-]", (rr.Fn_kN, rr.BPR_ref)), pD, layout = (2, 2), size = (1200, 900),
            left_margin = 5Plots.mm, bottom_margin = 5Plots.mm,
            plot_title = title * " — orange: EEDB / $(engine)", plot_titlefontsize = 11)
f1 = joinpath(outdir, "eedb_fan_fit_$(tag).png"); savefig(fig1, f1)

# 2. Combustor-inlet band, with the reference cycle if there is one
refp(y) = ref === nothing ? nothing : (ref.Fn_kN, y)
fig2 = plot(panel(:mburner_kgs, "Burner air [kg/s]", refp(ref === nothing ? nothing : ref.mburner)),
            panel(:FAR_burner, "Burner FAR [-]", refp(ref === nothing ? nothing : ref.Wf ./ ref.mburner)),
            panel(:Tt3_K, "T3 [K]", refp(ref === nothing ? nothing : ref.T3)),
            panel(:pt3_kPa, "P3 [kPa]", refp(ref === nothing ? nothing : ref.P3)), layout = (2, 2), size = (1200, 900),
            left_margin = 5Plots.mm, bottom_margin = 5Plots.mm,
            plot_title = title * (ref === nothing ? " — $(engine)" : " — orange: $(ref.name)"), plot_titlefontsize = 11)
f2 = joinpath(outdir, ref === nothing ? "combustor_inlet_spread_$(tag).png" : "combustor_inlet_vs_$(ref.tag)_$(tag).png")
savefig(fig2, f2)

# 3. Edge engines: for each quantity, the engines with its max / min at the selection thrust (the highest
#    EEDB thrust, or the EEDB point closest to the preset's edge_Fn_kN), shown in all four quantities
#    (row = selecting quantity, column = quantity shown)
qs = [(:mburner_kgs, "Burner air [kg/s]"), (:FAR_burner, "Burner FAR [-]"), (:Tt3_K, "T3 [K]"), (:pt3_kPa, "P3 [kPa]")]
qn = ["burner air", "FAR", "T3", "P3"]
Fs_all = sort(unique(P.Fn_kN))
Fsel = edge_Fn_kN === nothing ? F00 : Fs_all[argmin(abs.(Fs_all .- edge_Fn_kN))]
sel_lab = Fsel == F00 ? "T/O" : @sprintf("%g kN", Fsel)
edge_Fn_kN === nothing || @printf("\nEdge selection: EEDB point closest to %g kN is %g kN\n", edge_Fn_kN, Fsel)
TO = P[P.Fn_kN .== Fsel, :]
ext = [(TO.grid_id[argmax(TO[!, c])], TO.grid_id[argmin(TO[!, c])]) for (c, _) in qs]
hue = [RGB(0/255, 114/255, 178/255), RGB(213/255, 94/255, 0), RGB(0/255, 158/255, 115/255), RGB(204/255, 121/255, 167/255)]
grey = RGB(0.78, 0.80, 0.83)
curve(id, col) = (g = P[P.grid_id .== id, :]; (g.Fn_kN, g[!, col]))
pls = []
for i in 1:4, j in 1:4
    pl = plot(legend = (i == 1 && j == 1) ? :topleft : false, framestyle = :box, gridalpha = 0.15, titlefontsize = 9,
              guidefontsize = 8, tickfontsize = 7, xlabel = i == 4 ? "Thrust [kN]" : "",
              ylabel = j == 1 ? "selected by\n$(qn[i])" : "", title = i == 1 ? qs[j][2] : "")
    plot!(pl, lines(qs[j][1])...; color = grey, alpha = 0.35, lw = 0.6, label = "")
    Fsel == F00 || vline!(pl, [Fsel]; color = :black, ls = :dot, lw = 1, label = "")   # selection thrust
    plot!(pl, curve(ext[i][1], qs[j][1])...; color = hue[i], lw = 2.2, ls = :solid, label = "max at $(sel_lab)")
    plot!(pl, curve(ext[i][2], qs[j][1])...; color = hue[i], lw = 2.2, ls = :dash, label = "min at $(sel_lab)")
    push!(pls, pl)
end
fig3 = plot(pls..., layout = (4, 4), size = (1600, 1400), left_margin = 6Plots.mm, bottom_margin = 3Plots.mm,
            plot_title = "Edge engines (n = $(n) set): row = quantity whose max (solid) / min (dashed) at $(sel_lab) selects the engine; column = quantity shown",
            plot_titlefontsize = 12)
f3 = joinpath(outdir, "edge_curves_4x4_$(tag)" * (Fsel == F00 ? "" : @sprintf("_sel%gkN", Fsel)) * ".png"); savefig(fig3, f3)

println("\nEdge engines selected at $(Fsel) kN (values there):  selected by | grid_id | burner air  FAR  T3  P3 | split  Tmetal  Tt4_TO  eta_t  M2req")
for i in 1:4, (k, id) in enumerate(ext[i])
    r = acc[acc.grid_id .== id, :][1, :]; t = TO[TO.grid_id .== id, :][1, :]
    @printf("  %-3s %-10s | %6d | %6.2f %8.5f %6.1f %6.0f | %4.1f/9 %5.0f %5.0f %6.3f %6.3f\n", k == 1 ? "max" : "min", qn[i], id,
            t.mburner_kgs, t.FAR_burner, t.Tt3_K, t.pt3_kPa, 9r.pilc_expo, r.Tmetal, r.Tt4_TO, r.eta_t, r.M2req)
end
#### Cycle files for the selected edge engines, in the Pycaso format
#### one row per EEDB point, highest thrust first. Pt3 = compressor exit (Pycaso applies its own combustor
#### pressure loss), W3 = burner air (core air minus turbine cooling), W4 = W3 + Wf, T04 = burner exit Tt4,
#### EINOx / EICO = EEDB values at that point (calibration targets), dry air (WAR = 0), no nvPM data (left empty).
f_cyc = String[]
if !isempty(save_cycles)
    lbm, psi = 0.45359237, 6.894757
    eedb = sort(CSV.read(joinpath(__TASOPTroot__, "../example/ModelSaved", eedb_csv), DataFrame; missingstring = ""),
                "Thrust [kN]"; rev = true)   # same order as the point `row` index (load_eedb_csv)
    short = Dict("burner air" => "air", "FAR" => "FAR", "T3" => "T3", "P3" => "P3")
    println("\nCycle files (selected at $(sel_lab)):")
    for (qname, which) in save_cycles
        i = findfirst(==(qname), qn)
        i === nothing && error("save_cycles: unknown quantity \"$(qname)\"; use one of $(qn).")
        which in (:max, :min) || error("save_cycles: use :max or :min, got $(which).")
        id = ext[i][which == :max ? 1 : 2]
        g = sort(P[P.grid_id .== id, :], :Fn_kN; rev = true)
        maximum(abs.(eedb[g.row, "Thrust [kN]"] .- g.Fn_kN)) < 1e-6 || error("EEDB rows do not match the points of engine $(id).")
        cyc = DataFrame("Thrust (kN)" => g.Fn_kN, "Pt3[psi]" => g.pt3_kPa ./ psi, "Tt3[R]" => g.Tt3_K .* 1.8,
                        "W4[lbm/s]" => (g.mburner_kgs .+ g.Wf_mod) ./ lbm, "W3[lbm/s]" => g.mburner_kgs ./ lbm,
                        "Wf[lbm/s]" => g.Wf_mod ./ lbm, "T04[R]" => g.Tt4_K .* 1.8, "WAR[m]" => zeros(nrow(g)),
                        "EINOx[g/kgfuel]" => eedb[g.row, "EINOx [g/kg]"], "EICO[g/kgfuel]" => eedb[g.row, "EICO [g/kg]"],
                        "NVPMEIMass[mg/kg]" => fill(missing, nrow(g)), "NVPMEINum[mg/kg]" => fill(missing, nrow(g)))
        fc = joinpath(outdir, "cycle_$(engine)_$(which)$(short[qname])_id$(id)_$(tag)" *
                              (Fsel == F00 ? "" : @sprintf("_sel%gkN", Fsel)) * ".csv")
        CSV.write(fc, cyc); push!(f_cyc, fc)
        @printf("  %s %-10s -> engine %6d: %d points, T/O T3 %.1f K  burner air %.2f kg/s  FAR %.5f\n", which, qname, id,
                nrow(g), g.Tt3_K[1], g.mburner_kgs[1], g.FAR_burner[1])
    end
end

println("\nSaved in $(outdir):\n  ", join(basename.([f1, f2, f3, f_cyc...]), "\n  "),
        "\n  spread_LTO_$(tag).csv\n  summary_accepted_$(tag).csv")
