"""
This script compares multiple version of optimization and select the best one for each mission and collect them all into one folder
"""

using TASOPT
include(__TASOPTindices__)
using Plots
include(joinpath(@__DIR__,"../UtilityFunctions/Extract.jl"))
using .Extract: extract_acModel_compact!, init_results_2Layers, plot_cases_specified

#### Setup IO
# Input case names: R1S rerun generations
model_dir  = joinpath(@__DIR__, "../ModelSaved")
caseKeys   = ["Opti_Eth_NoACT_R1Sz_Max8_210S_M078_V1_","Opti_Eth_NoACT_R1Sz_Max8_210S_M078_V2_"]
ranges     = collect(300:100:3000)
# Output directory
save_name  = "Opti_Eth_NoACT_R1Sz_Max8_210S_M078_V2B_" #Save the new model to
# Fields to read out
const fields = [:(parm[imPFEI,1])]

#### Create save directory
save_dir  = joinpath(model_dir,save_name)
mkpath(save_dir)

#### Initialization
dataset = [init_results_2Layers(length(ranges), fields) for _ in caseKeys] #[dataset[Expr][:],...]
PFEI_collected = fill(Inf, length(ranges), length(caseKeys)) #nRange*nCases, Inf = no saved model

#### Extract data for the sized missions
for (j, caseKey) in enumerate(caseKeys)
    for (i, ran) in enumerate(ranges)
        # Read in the case
        ac_dir = joinpath(model_dir,caseKey,caseKey*"$(round(Int,ran)).jld2")
        if !isfile(ac_dir)
            println("File, $(ac_dir), not found: skipped")
            continue
        end
        ac = quickload_aircraft(ac_dir)
        println("File, $(ac_dir), read successfully")
        # Extract data
        extract_acModel_compact!(ac, dataset[j], i)
        PFEI_collected[i, j] = dataset[j][:(parm[imPFEI,1])][i]
        println("Data case $(j) at range $(ran) collected successfully")
    end
end

#### Screen out the best performance at each range
idx_col_best = map(argmin, eachrow(PFEI_collected))
for (i, ran) in enumerate(ranges)
    isinf(PFEI_collected[i, idx_col_best[i]]) ? println("Range $(round(Int,ran)): no saved model in any case") :
        println("Range $(round(Int,ran)): best from $(caseKeys[idx_col_best[i]]), PFEI = $(PFEI_collected[i, idx_col_best[i]])")
end

#### Save the copy the corresponding best model from each case into the new folder
for (idx,idx_best) in enumerate(idx_col_best)
    isinf(PFEI_collected[idx, idx_best]) && continue # no case has this range
    ran = round(Int, ranges[idx])
    #
    src = joinpath(model_dir,
                   caseKeys[idx_best],
                   caseKeys[idx_best] * "$(ran)_design_constraints.csv")
    dst = joinpath(save_dir,
                   save_name * "$(ran)_design_constraints.csv")
    cp(src, dst; force=true)
    #
    src = joinpath(model_dir,
                   caseKeys[idx_best],
                   caseKeys[idx_best] * "$(ran)_global_bounds.csv")
    dst = joinpath(save_dir,
                   save_name * "$(ran)_global_bounds.csv")
    cp(src, dst; force=true)
    #
    src = joinpath(model_dir,
                   caseKeys[idx_best],
                   caseKeys[idx_best] * "$(ran)_mission_requirements.csv")
    dst = joinpath(save_dir,
                   save_name * "$(ran)_mission_requirements.csv")
    cp(src, dst; force=true)
    #
    src = joinpath(model_dir,
                   caseKeys[idx_best],
                   caseKeys[idx_best] * "$(ran)_optimization_history.jld2")
    dst = joinpath(save_dir,
                   save_name * "$(ran)_optimization_history.jld2")
    cp(src, dst; force=true)
    #
    src = joinpath(model_dir,
                   caseKeys[idx_best],
                   caseKeys[idx_best] * "$(ran)_optimized_parameters.csv")
    dst = joinpath(save_dir,
                   save_name * "$(ran)_optimized_parameters.csv")
    cp(src, dst; force=true)
    #
    src = joinpath(model_dir,
                   caseKeys[idx_best],
                   caseKeys[idx_best] * "$(ran)_OptLog.txt")
    dst = joinpath(save_dir,
                   save_name * "$(ran)_OptLog.txt")
    cp(src, dst; force=true)
    #
    src = joinpath(model_dir,
                   caseKeys[idx_best],
                   caseKeys[idx_best] * "$(ran).jld2")
    dst = joinpath(save_dir,
                   save_name * "$(ran).jld2")
    cp(src, dst; force=true)
end

