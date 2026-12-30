#= Merge the per-task outputs of calib_engine_eedb_grid.jl into summary_all.csv and points_all.csv.
   Usage: julia calib_engine_eedb_sweep_collect.jl [sweep_key]   =#
using TASOPT, CSV, DataFrames
sweep_key = length(ARGS) >= 1 ? ARGS[1] : "Calib_EEDB_Grid_CFM56_7B_RQL_V1" # or Calib_EEDB_Grid_CFM56_5B_RQL_V1
dir = joinpath(__TASOPTroot__, "../example/ModelSaved/$(sweep_key)")
readall(prefix) = begin
    fs = filter(f -> startswith(basename(f), prefix) && endswith(f, ".csv"), readdir(dir; join = true))
    isempty(fs) ? DataFrame() : sort(vcat((CSV.read(f, DataFrame) for f in fs)...; cols = :union), :grid_id)
end
summ = readall("summary_task")
pts = readall("points_task")
CSV.write(joinpath(dir, "summary_all.csv"), summ)
CSV.write(joinpath(dir, "points_all.csv"), pts)
nok = count(==("ok"), summ.status)
println("$(nrow(summ)) grid points ($(nok) ok, $(nrow(summ) - nok) error), $(nrow(pts)) point rows -> $(dir)")
