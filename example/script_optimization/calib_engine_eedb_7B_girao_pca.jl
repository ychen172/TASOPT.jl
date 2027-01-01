#==========================================================================================
  PCA convergence check for the nested-grid 7B sweep (calib_engine_eedb_7B_girao_sweep.jl).

  For each cumulative round R (all points of rounds 0..R = the full uniform (2^(R+1)+1)^3 grid):
    1. filter the calibrated engines (post-sweep plausibility filters below)
    2. z-score the combustor-inlet variables of the survivors, PCA (SVD of the correlation matrix)
    3. compare with round R-1: shift of each variable's mean (in std units), relative change of
       each std, change of explained-variance fractions, largest principal angle between the
       leading-PC subspaces
  Converged when all of: max |mean shift| < TOL_MEAN std, max |std change| < TOL_STD,
  max |explained-variance change| < TOL_EV, subspace angle < TOL_ANG deg.

  Variables: rated engine (7B27, 121.4 kN) at the four ICAO LTO modes (TO 100 %, CO 85 %, App 30 %,
  Idle 7 %), each of the four combustor inlet conditions T3, P3, burner air, burner FAR
  -> 16 variables (12 without idle). Only engines passing ALL filters enter the PCA.

  Usage: julia calib_engine_eedb_7B_girao_pca.jl [save_dir] [pen_max=2.0] [idle=0|1] [k=3]
     save_dir defaults to example/ModelSaved/Calib_EEDB_Sweep7B_Girao_V1 (the sweep's output folder)
     pen_max = 2.0 is a placeholder fit threshold, not a sourced value
     idle = 1: include the idle mode as PCA variables AND filter on idle (all idle rows converged,
               |mean idle fuel error| <= 10 %); idle = 0: idle ignored entirely.
==========================================================================================#
using CSV, DataFrames, Statistics, LinearAlgebra, Printf

save_dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "../ModelSaved/Calib_EEDB_Sweep7B_Girao_V1")
PEN_MAX  = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 2.0
IDLE     = length(ARGS) >= 3 ? ARGS[3] == "1" : false
K        = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 3          # leading PCs compared
const TOL_MEAN, TOL_STD, TOL_EV, TOL_ANG = 0.05, 0.05, 0.05, 10.0
const MODES = (TO = 121.4, CO = 103.19, App = 36.42, Idle = 8.498)   # 7B27 LTO thrusts [kN]
const VARS  = (:Tt3_K => "T3", :pt3_kPa => "P3", :mburner_kgs => "Wb", :FAR_burner => "FAR")   # combustor inlet conditions

# ignore an incomplete last line (job killed mid-write) and empty/claimed-only files
function read_complete(f)
    b = read(f); i = findlast(==(UInt8('\n')), b)
    i === nothing ? DataFrame() : CSV.read(IOBuffer(b[1:i]), DataFrame)
end
readall(prefix) = (dfs = [read_complete(joinpath(save_dir, f)) for f in readdir(save_dir) if startswith(f, prefix) && endswith(f, ".csv")];
                   dfs = filter(d -> nrow(d) > 0, dfs);
                   isempty(dfs) ? DataFrame() : vcat(dfs...; cols = :union))
S = readall("summary_R"); P = readall("points_R")
nrow(S) == 0 && error("no summary_R*.csv in $save_dir")
unique!(S, :sweep_id); unique!(P, [:sweep_id, :row])

#### filters
modes = IDLE ? pairs(MODES) : pairs(Base.structdiff(MODES, NamedTuple{(:Idle,)}))
ok(x) = !ismissing(x) && (x === true || x == "true")
function passes(r)
    r.status == "ok" || return false
    (ok(r.flag_fc_ok) && ok(r.flag_lt_ge_ht) && !ok(r.flag_eta_at_bound) && r.penalty <= PEN_MAX) || return false
    IDLE && !(r.idle_failed == 0 && abs(r.idle_Wf_err_mean) <= 10) && return false
    return true
end
# feature row for one engine: values at the mode thrusts (rows must be converged)
function features(pts)
    v = Float64[]
    for (_, Fn) in modes
        i = findfirst(x -> isapprox(x, Fn; atol = 1e-3), pts.Fn_kN)
        (i === nothing || !ok(pts.conv[i])) && return nothing
        for (c, _) in VARS; push!(v, pts[i, c]); end
    end
    return v
end
names_ = [string(m, "_", lab) for (m, _) in modes for (_, lab) in VARS]
Pg = Dict(k.sweep_id => sort(DataFrame(g), :row) for (k, g) in pairs(groupby(P, :sweep_id)))

function pca(X)
    mu = vec(mean(X; dims = 1)); sd = vec(std(X; dims = 1)); sd[sd .== 0] .= 1
    Z = (X .- mu') ./ sd'
    F = svd(Z ./ sqrt(max(size(Z, 1) - 1, 1)))
    ev = F.S .^ 2; return (; mu, sd, evfrac = ev ./ sum(ev), V = F.V)
end
maxangle(V1, V2, k) = (k = min(k, size(V1, 2), size(V2, 2)); acosd(clamp(minimum(svdvals(V1[:, 1:k]' * V2[:, 1:k])), 0, 1)))

@printf("save_dir %s\nfilters: status ok, fc 0.10-0.15, LPT >= HPT, no calibrated eta at bound, penalty <= %.2f%s; modes %s\n",
        save_dir, PEN_MAX, IDLE ? ", idle converged & |idle Wf err| <= 10 %" : "", join(keys(modes), "/"))
prev = nothing
for R in 0:maximum(S.round)
    Sr = S[S.round .<= R, :]
    nfull = (2^(R + 1) + 1)^3
    keep = filter(passes, eachrow(Sr))
    rows = eachrow(Sr); okr = filter(r -> r.status == "ok", rows)
    funnel = [("calibration ok", length(okr)), ("fc 0.10-0.15", count(r -> ok(r.flag_fc_ok), okr)),
              ("LPT >= HPT", count(r -> ok(r.flag_lt_ge_ht), okr)), ("no eta at bound", count(r -> !ok(r.flag_eta_at_bound), okr)),
              ("penalty <= $(PEN_MAX)", count(r -> r.penalty <= PEN_MAX, okr))]
    IDLE && push!(funnel, ("idle ok", count(r -> r.idle_failed == 0 && abs(r.idle_Wf_err_mean) <= 10, okr)))
    X = Vector{Float64}[]
    for r in keep
        f = haskey(Pg, r.sweep_id) ? features(Pg[r.sweep_id]) : nothing
        f === nothing || push!(X, f)
    end
    @printf("\n=== rounds 0-%d: %d of %d grid points done, %d pass filters, %d with all mode rows converged\n",
            R, nrow(Sr), nfull, length(keep), length(X))
    println("    each filter alone keeps: ", join(("$(a) $(b)" for (a, b) in funnel), ", "))
    nrow(Sr) < nfull && println("    (round $R incomplete: grid not yet uniform at this level)")
    if length(X) < length(names_) + 1
        println("    too few engines for a PCA of $(length(names_)) variables (need > $(length(names_)))")
        length(X) >= 2 && (M = reduce(hcat, X)'; for (j, n) in enumerate(names_)
            @printf("    %-10s mean %10.4g  std %9.3g\n", n, mean(M[:, j]), std(M[:, j])) end)
        global prev = nothing; continue
    end
    M = Matrix(reduce(hcat, X)'); p = pca(M)
    @printf("    explained variance PC1..%d: %s  (cum %.3f)\n", K, join((@sprintf("%.3f", x) for x in p.evfrac[1:K]), " "), sum(p.evfrac[1:K]))
    for j in eachindex(names_)
        @printf("    %-10s mean %10.4g  std %9.3g  PC1 %+.2f PC2 %+.2f\n", names_[j], p.mu[j], p.sd[j], p.V[j, 1], p.V[j, 2])
    end
    if prev !== nothing
        dm = maximum(abs.(p.mu .- prev.mu) ./ p.sd); ds = maximum(abs.(p.sd ./ prev.sd .- 1))
        de = maximum(abs.(p.evfrac[1:K] .- prev.evfrac[1:K])); da = maxangle(p.V, prev.V, K)
        conv = dm < TOL_MEAN && ds < TOL_STD && de < TOL_EV && da < TOL_ANG
        @printf("    vs rounds 0-%d: max mean shift %.3f std  max std change %.3f  max EV change %.3f  PC1-%d angle %.1f deg -> %s\n",
                R - 1, dm, ds, de, K, da, conv ? "CONVERGED" : "not converged")
    end
    CSV.write(joinpath(save_dir, "pca_R$(R).csv"),
              DataFrame(:variable => names_, :mean => p.mu, :std => p.sd,
                        (Symbol("PC$i") => p.V[:, i] for i in 1:min(K, size(p.V, 2)))...))
    global prev = p
end
