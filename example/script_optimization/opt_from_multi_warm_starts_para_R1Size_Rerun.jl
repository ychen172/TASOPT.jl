"""
R1-sizing (R1S) design-range sweep: each design range is optimized for single-point PFEI at its own R1
(full payload), job-array parallel on the ORCD cluster (taskID starts from 1).
Settings follow the opt_from_multi_warm_starts_para_oag_Rerun.jl standard:
    - 737MAX8-like 210-seat (exit limit) single-class layout, 6 abreast
    - Cruise Mach 0.78
    - Lvl3 technology (Shukla et al. 2025) fixed as Requirements, Al-2024-T4 structural materials
    - LPC/HPC pressure ratio hard-coupled through the stage counts (nLPC/nHPC), LPC PR not a free variable
    - Turbine metal temperature only bounded from above by Tmetal (may run cooler); no fan diameter limit
    - Vtail cone-end placement fix lives in src/structures/update_fuse.jl, so it is always active
Two warm-start modes:
    - flag_single_seed = true : every range starts from the single seed model `seed_path`. Use with
                                flag_skip_global = false for a new lineage's first generation (global search,
                                the seed then only supplies the non-optimized airframe and the sizing start).
    - flag_single_seed = false: later generations; each range warm-starts from an ADJACENT range of the
                                previous generation `prev_save_key` (even index -> one lower, odd -> one higher).
                                If that neighbour has no saved model (failed), it falls back to the nearest range
                                (either direction) that does, same as resolve_warm_start_idx in the OAG Rerun script.
      flag_self_start = true (with flag_single_seed = false): each range instead restarts from ITS OWN model of
                                `prev_save_key` (fresh local search from the best design so far); falls back to the
                                adjacent-range rule above if that range has no saved model.
      flag_flip_parity = true: flips the adjacent-range direction (even -> one higher, odd -> one lower). With the
                                default the ranges form fixed pairs {1,2},{3,4},... that only ever warm-start from each
                                other; alternating this flag between generations lets designs propagate across pairs.
Run by: sbatch ../../julia-jobArr-orcd.sh  (julia xxx.jl task_id num_tasks)
"""

using TASOPT
include(__TASOPTindices__)
include(joinpath(__TASOPTroot__,"utils","sensitivity.jl"))
include(joinpath(__TASOPTroot__, "../example/UtilityFunctions/objective_factory.jl"))
using .ObjectiveFactory: Constraint, Parameter, OptHistory, Requirement, optimize_singlePt_PFEI!, optimizer_wrapper_global_local, size_aircraft_w_param!,
                         save_vec_struct_csv, load_csv_constraints, load_csv_parameters, load_csv_requirements, save_jld2, load_jld2, OffDesMission
const min_fuse_radius = TASOPT.structures.find_minimum_radius_for_seats_per_row
const upd_fuse_pax! = TASOPT.structures.update_fuse_for_pax!
const success_statuses = ObjectiveFactory.success_statuses

#### Warm start and save setup
save_dir = joinpath(__TASOPTroot__,"../example/ModelSaved/")
flag_single_seed = true # true: all ranges start from seed_path (generation 1). false: cross warm-start from prev_save_key
flag_self_start = false # Only when flag_single_seed = false. true: each range restarts from its own prev_save_key model (adjacent-range fallback if missing)
flag_flip_parity = false # Only for adjacent-range warm starts. true: even index -> one higher, odd -> one lower (alternate between generations)
seed_path = joinpath(__TASOPTroot__,"../example/ModelSaved/Opti_Jet_NoACT_OAG_Ml_6Se_TyC_24Bf_TailCorr_V4_210.jld2") #210-seat Jet OAG TailCorr_V4 model (Lvl3, M0.78, vtail fix); copy of the UsedbyThesis/.../After_Correct_Bug_For_Vtail_Anchoring one
prev_save_key = "Opti_Jet_NoACT_R1Sz_Max8_210S_M078_V1" # Only used when flag_single_seed = false
this_save_key = "Opti_Jet_NoACT_R1Sz_Max8_210S_M078_V1" # Bump by hand each generation
# Optimization configuration parameters
flag_skip_global = false #Switch on to skip the global search if confident that warm start model can converge
max_iter_sizing = 150 # Maximum iterations for TASOPT sizing
optimizers = [:GN_CRS2_LM, :LN_NELDERMEAD] # Optimizer choice. [Global,Local]
max_num_iter_opt = [30000, 800, 10000] # Maximum number of optimization steps [Global, Local Coarse, Local Fine]
max_num_round_loc = [120, 30] #Maximum number of adaptive bounds refinements rounds for local search [Local Coarse, Local Fine]
span_glo_to_loc = 0.25 # span_local_search/span_global_search
# Design ranges (same grid as the previous R1S study)
ranges_opti_nmi = collect(300.0:100.0:3000.0)
# Aircraft configuration (737MAX8-like)
num_seats_per_row = 6
num_pax = 210 #Single-class exit limit of the 737MAX8
wei_per_pass_N = 956.36773 #Weight per passenger [N]
# Fuel (Eth: 32 / 789.0 / 918187.9, Jet: 24 / 817.0 / 358694.0)
idx_fuel = 26 #Eth: 32, Jet: 26 (3-comp surrogate, same as Pycaso; 24 = legacy C14H30) #Assume off-design use the same fuel
rho_fuel_kgm3 = 817.0 #[kg/m3]
hvap_fuel_Jkg = 358694.0 #[J/kg]
# Fixed LPC/HPC stage counts for the pressure ratio coupling
nLPC = 3.0
nHPC = 10.0

#### Mission requirements (design range and engine location pushed per case after the fuselage update)
mis_opt = Requirement[]
push!(mis_opt, Requirement(:(parm[imWpay, 1]), wei_per_pass_N*num_pax*(1-1e-10))) #[N] Full payload, forces sizing at R1
push!(mis_opt, Requirement(:(parg[igWpaymax]), wei_per_pass_N*num_pax)) #[N] Maximum payload weight
push!(mis_opt, Requirement(:(options.ifuel), Int(idx_fuel)))
push!(mis_opt, Requirement(:(parg[igrhofuel]), rho_fuel_kgm3))
push!(mis_opt, Requirement(:(pare[iehvap, :, 1]), hvap_fuel_Jkg))
push!(mis_opt, Requirement(:(pare[iehvapcombustor, :, 1]), hvap_fuel_Jkg))
push!(mis_opt, Requirement(:(options.has_ACT_fuel), false)) # Whether to allow additional center fuel tank (ACT)
push!(mis_opt, Requirement(:(options.compensate_ACT), false)) # Whether to increase the aircraft length to accmondate for the cargo space taken by ACT
push!(mis_opt, Requirement(:(fuse_tank.ACT_eta_vol), 1.00)) # Volumetric efficiency of ACT fuel tank
push!(mis_opt, Requirement(:(fuse_tank.ACT_eta_wei), 1.00)) # Gravimetric efficiency of ACT fuel tank
push!(mis_opt, Requirement(:(para[iaMach, ipclimbn:ipdescent1, 1]), 0.78)) # Cruise Mach number
push!(mis_opt, Requirement(:(vtail.opt_sizing), TailSizing.OEI)) # Vertical tail sizing mode (Engine out or fixed volume)
push!(mis_opt, Requirement(:(parg[igCLveout]), 0.47)) # Vertical tail CL at engine out condition
push!(mis_opt, Requirement(:(htail.opt_sizing), TailSizing.CLmaxFwdCG)) # Horizontal tail sizing mode (Forward CG or fixed volume)
push!(mis_opt, Requirement(:(htail.CL_max_fwd_CG), -0.7)) # Horizontal tail CL at forward CG condition
push!(mis_opt, Requirement(:(pare[iepilc, ipclimb2:ipdescent4, 1]), :(pare[iepihc, ipclimb2:ipdescent4, 1]); expo=nLPC/nHPC)) # LPC PR at cruise
# Calibrated Fixed Design Parameters (Lvl 3 Technology Level)
push!(mis_opt, Requirement(:(pare[iepib, :, 1]), 0.957)) #Combustor pressure ratio
push!(mis_opt, Requirement(:(pare[ieepolf, :, 1]), 0.936)) #Fan Poly Eff
push!(mis_opt, Requirement(:(pare[ieepollc, :, 1]), 0.909)) #LPC Poly Eff
push!(mis_opt, Requirement(:(pare[ieepolhc, :, 1]), 0.905)) #HPC Poly Eff
push!(mis_opt, Requirement(:(pare[ieepolht, :, 1]), 0.897)) #HPT Poly Eff
push!(mis_opt, Requirement(:(pare[ieepollt, :, 1]), 0.916)) #LPT Poly Eff
push!(mis_opt, Requirement(:(pare[ieetab, :, 1]), 0.986)) #Combustion Eff
push!(mis_opt, Requirement(:(parg[igTmetal]), 1493.0)) #Maximum metal temperature
push!(mis_opt, Requirement(:(pare[ieTt4, ipstatic:iptakeoff, 1]), 1833.0)) #[K] Takeoff Tt4 (static, rotate, takeoff), sets the cooling-sizing point at rotate. Fixed, not optimized
mat_1_5 = TASOPT.materials.StructuralAlloy("Al-2024-T4"; max_avg_stress=1.1, safety_factor=1.5)
mat_3_0 = TASOPT.materials.StructuralAlloy("Al-2024-T4"; max_avg_stress=1.1, safety_factor=3.0)
mat_2_0 = TASOPT.materials.StructuralAlloy("Al-2024-T4"; max_avg_stress=1.1, safety_factor=2.0)
push!(mis_opt, Requirement(:(wing.inboard.caps.material), mat_1_5))
push!(mis_opt, Requirement(:(wing.outboard.caps.material), mat_1_5))
push!(mis_opt, Requirement(:(wing.inboard.webs.material), mat_1_5))
push!(mis_opt, Requirement(:(wing.outboard.webs.material), mat_1_5))
push!(mis_opt, Requirement(:(fuselage.bendingmaterial_h.material), mat_1_5))
push!(mis_opt, Requirement(:(fuselage.bendingmaterial_v.material), mat_1_5))
push!(mis_opt, Requirement(:(fuselage.floor.material), mat_1_5))
push!(mis_opt, Requirement(:(fuselage.skin.material), mat_3_0))
push!(mis_opt, Requirement(:(fuselage.cone.material), mat_2_0))

#### Constraints for this optimization
con_opt = Constraint[]
push!(con_opt, Constraint(:(wing.layout.span); pen_sca=1e4, lim_up=35.814)) # [m] Type C wing span constraint
push!(con_opt, Constraint(:(parm[imlBF, 1]); pen_sca=1e4, lim_up=2400.0)) # [m] Maximum balanced field length for takeoff
push!(con_opt, Constraint(:(para[iagamV, ipclimbn, 1]); pen_sca=1e4, lim_lo=0.015)) # [rad] Minimum cruise climb angle at TOC
push!(con_opt, Constraint(:(pare[ieTt3, :, 1]); pen_sca=1e4, lim_up=900.0)) # [K] Maximum compressor outlet temperature
push!(con_opt, Constraint(:(pare[ieTmet1, :, 1]); pen_sca=1e4, lim_up=:(parg[igTmetal]), eps_buff=1e-4)) # [K] Turbine metal temperature, may run cooler than Tmetal
# push!(con_opt, Constraint(:(parg[igdfan]); pen_sca=1e4, lim_up=2.0)) # [m] Maximum fan diameter (removed: no fan diameter limit)
push!(con_opt, Constraint(:(parm[imWTO, 1]); pen_sca=1e4, lim_up=:(parg[igWMTO]), eps_buff=1e-4)) # [N] Maximum takeoff weight
push!(con_opt, Constraint(:(parm[imVfuel, 1]); pen_sca=1e4, lim_up=:(parg[igVfmax]), eps_buff=1e-4)) # [m3] Maximum fuel volume
push!(con_opt, Constraint(:(para[iacdpw, ipclimb2:ipdescent4, 1]); pen_sca=1e4, lim_lo=1e-4)) # Wing profile cd must stay positive (guards airfoil-database extrapolation exploits); 1e-4 not 0 since a zero limit gives an Inf penalty, valid designs sit at >=1.5e-3

#### Parameters to be optimized (Initial guess(Only for local search), Upper bound, Lower bound, Initial Step Size(Only for local search))
bound_glob = Parameter[] #Spanwise engine location pushed per case after the fuselage update
push!(bound_glob, Parameter(:(wing.layout.sweep), 30.0, 60.0, 0.0, 5.0)) # [deg] Wing sweep angle
push!(bound_glob, Parameter(:(wing.layout.AR), 10.0, 20.0, 5.0, 1.5)) # Wing aspect ratio
push!(bound_glob, Parameter(:(wing.inboard.cross_section.thickness_to_chord), 0.13, 0.15, 0.09, 0.01)) # Wing inner thickness to chord, kept within the airfoil database (t/c 0.09-0.145; airfun extrapolates outside it)
push!(bound_glob, Parameter(:(wing.outboard.cross_section.thickness_to_chord), 0.13, 0.15, 0.09, 0.01)) # Wing outer thickness to chord, kept within the airfoil database
push!(bound_glob, Parameter(:(wing.inboard.λ), 0.7, 0.7, 0.1, 0.1)) # Wing inner taper ratio, capped at 0.7 (TASOPT default) as a stand-in for the Yehudi TASOPT does not model (gear, flaps)
push!(bound_glob, Parameter(:(wing.outboard.λ), 0.3, 1.0, 0.25, 0.1)) # Wing outer taper ratio ct/co, floored at 0.25 (TASOPT default) as a stand-in for tip stall/roll control TASOPT does not model
push!(bound_glob, Parameter(:(para[iarcls, ipclimb2:ipdescent4, 1]), 1.0, 2.0, 0.4, 0.15)) # Wing cl ratio span break to root at cruise
push!(bound_glob, Parameter(:(para[iarclt, ipclimb2:ipdescent4, 1]), 0.9, 0.9, 0.4, 0.15)) # Wing cl ratio of tip to root at cruise, capped at 0.9 (TASOPT clean default) since TASOPT has no local tip-stall check
push!(bound_glob, Parameter(:(para[iaCL, ipclimb2:ipdescent4, 1]), 0.6, 1.00, 0.3, 0.07)) # Wing CL at cruise
push!(bound_glob, Parameter(:(para[iaalt, ipcruise1, 1]), 10000.0, 20000.0, 4000.0, 1600.0)) # [m] Cruise altitude
push!(bound_glob, Parameter(:(pare[iepif, ipclimb2:ipdescent4, 1]), 2.0, 4.0, 1.25, 0.2)) # Fan PR at cruise
push!(bound_glob, Parameter(:(pare[iepihc,ipclimb2:ipdescent4, 1]), 10.0, 50.0, 1.25, 1.0)) # HPC PR at cruise
push!(bound_glob, Parameter(:(pare[ieBPR, ipclimb2:ipdescent4, 1]), 8.0, 30.0, 1.0, 2.0)) # Fan BPR at cruise
push!(bound_glob, Parameter(:(pare[ieTt4, ipclimb2:ipdescent4, 1]), 1500.0, 2000.0, 1000.0, 100.0)) #[K] Turbine inlet temperature at cruise
push!(bound_glob, Parameter(:(vtail.layout.AR), 2.0, 5.0, 1.0, 0.2)) #Vertical tail aspec ratio

#### Setup job-array for ORCD cluster run
@assert length(ARGS) >= 2 "Usage: julia xxx.jl task_id num_tasks"
task_id = parse(Int,ARGS[1]) #Current task id
num_tasks = parse(Int,ARGS[2]) #Total number of tasks
@assert 1 <= task_id <= num_tasks

#### Setup the previous-generation (read) and this-generation (write) save directories
prev_save_dir_actual = joinpath(save_dir,prev_save_key*"_")
save_dir_actual = joinpath(save_dir,this_save_key*"_")
mkpath(save_dir_actual)

#### Resolve which range index to warm-start range index `i` from (generations 2+): adjacent range first
# (even i -> lower, odd i -> upper), never itself; if missing, the nearest range by index distance that has a
# saved model in the previous generation. Errors only if nothing in the previous generation converged.
function resolve_warm_start_idx(i::Int, n::Int, has_result::Function; flip::Bool=false)
    prefer_lower = xor(iseven(i), flip)
    for d in 1:(n-1)
        order = prefer_lower ? (i-d, i+d) : (i+d, i-d)
        for cand in order
            (1 <= cand <= n) && has_result(cand) && return cand
        end
    end
    error("No range in the previous generation ($(prev_save_key)) has a saved model to warm-start range index $(i) from.")
end

#### Optimization
for i in task_id:num_tasks:length(ranges_opti_nmi)
    ran_i = round(Int,ranges_opti_nmi[i])
    #### Create inidividual log file for each task
    status_log = joinpath(save_dir_actual, "$(this_save_key)_$(ran_i)_OptLog.txt")
    open(status_log, "w") do io
        println(io, "Range_nmi,warm_start_from,Status")
    end

    #### Make copies for each task
    mis_opt_cur = deepcopy(mis_opt)
    con_opt_cur = deepcopy(con_opt)
    bound_glob_cur = deepcopy(bound_glob)

    #### Load the starting aircraft model
    if flag_single_seed
        ac = quickload_aircraft(seed_path)
        src_label = "seed"
    else #Cross warm-start from an adjacent (or nearest available) range of the previous generation
        prev_file(idx) = joinpath(prev_save_dir_actual, "$(prev_save_key)_$(round(Int,ranges_opti_nmi[idx])).jld2")
        src_idx = (flag_self_start && isfile(prev_file(i))) ? i : resolve_warm_start_idx(i, length(ranges_opti_nmi), idx -> isfile(prev_file(idx)); flip=flag_flip_parity)
        src_label = string(round(Int,ranges_opti_nmi[src_idx])) * (src_idx == i ? "_self" : "")
        println("Range $(ran_i) nmi: warm-starting from $(src_label) nmi of $(prev_save_key)")
        ac = quickload_aircraft(prev_file(src_idx))
    end
    @assert ac.is_sized[1] #Make sure mission 1 is sized

    #### Update payload, cabin and fuselage layout (737MAX8-like)
    ac.parm[imWperpax,:] .= wei_per_pass_N #Per-passenger weight [N]
    ac.parg[igWpaymax] = wei_per_pass_N*num_pax #Maximum payload [N]
    ac.parm[imWpay,:] .= ac.parg[igWpaymax]*(1-1e-10) #Forces the sizing mission to be R1
    ac.fuselage.cabin.exit_limit = num_pax #Exit limit same as the maximum single-class seat layout
    ac.fuselage.APU.W = 0.035*ac.parg[igWpaymax]
    ac.fuselage.seat.W = 0.10*ac.parg[igWpaymax]
    ac.fuselage.added_payload.W = 0.35*ac.parg[igWpaymax]
    fuse_radius = min_fuse_radius(num_seats_per_row, ac) #Minimum fuselage radius given the number of seats per row
    ac.fuselage.layout.cross_section.radius = fuse_radius
    ac.fuselage.cabin.front_seat_offset = 0.0  # [m] Front seat offset from the front of cylinder
    ac.fuselage.cabin.rear_seat_offset = 0.0 # [m] Back seat offset from the back of cylinder
    upd_fuse_pax!(ac) #Update cabin geometry

    #### Case-dependent requirements and parameters
    push!(mis_opt_cur, Requirement(:(parm[imRange,1]), ranges_opti_nmi[i]*1852.0)) #[m] Design range
    push!(mis_opt_cur, Requirement(:(parg[igxeng]), ac.wing.layout.box_x - fuse_radius)) # [m] Engine axial location
    push!(mis_opt_cur, Requirement(:(parg[igdxeng2wbox]), fuse_radius)) # [m] Same as above, for wing box location scaling
    push!(bound_glob_cur, Parameter(:(parg[igyeng]), 3.0*fuse_radius, 10.0*fuse_radius, 1.75*fuse_radius, 0.2*fuse_radius)) # [m] Span wise engine location

    #### If not running global search, fetch the warm start variables from the starting aircraft model
    par_opt_cur = deepcopy(bound_glob_cur) #Use directly global bound if starting from global search
    if flag_skip_global
        for (j,para_cur) in enumerate(par_opt_cur)
            # Get starting value from the warm start aircraft model
            try
                para_cur.val = getNestedProp_fromExpr(ac; parm_sym=para_cur.name)[5] #Start-of-cruise value for slices set from climb2
            catch
                para_cur.val = getNestedProp_fromExpr(ac; parm_sym=para_cur.name)[1] #Works for both number and single element vector
            end
            # Correct the local bounds be at least contained within global bounds
            bon_up = para_cur.bon_up
            bon_lo = para_cur.bon_lo
            para_cur.val = clamp(para_cur.val, bon_lo, bon_up)
            (span_glo_to_loc<1.0) || error("Local bound span needs to be smaller than global")
            dx = (bon_up - bon_lo)*span_glo_to_loc
            para_cur.bon_up = para_cur.val+0.5*dx
            para_cur.bon_lo = para_cur.val-0.5*dx
            if para_cur.bon_up>bon_up
                para_cur.bon_up = bon_up
                para_cur.bon_lo = bon_up - dx
            elseif para_cur.bon_lo<bon_lo
                para_cur.bon_lo = bon_lo
                para_cur.bon_up = bon_lo + dx
            end
            para_cur.d_val = para_cur.d_val*span_glo_to_loc
        end
    end

    #### Save the mission requirement
    save_vec_struct_csv(joinpath(save_dir_actual, "$(this_save_key)_$(ran_i)_mission_requirements.csv"), mis_opt_cur)
    save_vec_struct_csv(joinpath(save_dir_actual, "$(this_save_key)_$(ran_i)_design_constraints.csv"), con_opt_cur)
    save_vec_struct_csv(joinpath(save_dir_actual, "$(this_save_key)_$(ran_i)_global_bounds.csv"), bound_glob_cur)

    #### Run the global local optimization process
    par_opt_found, status_found, hist_found =
    optimizer_wrapper_global_local(ac, par_opt_cur, bound_glob_cur; miss_req=mis_opt_cur, constraints=con_opt_cur, max_iter_sizing=max_iter_sizing,
                                   optimizer_global=optimizers[1], max_iter_glo=max_num_iter_opt[1],   span_glo_to_loc=span_glo_to_loc, run_global=!flag_skip_global,
                                   optimizer_local =optimizers[2], max_iter_loc_C=max_num_iter_opt[2], max_round_loc_C=max_num_round_loc[1],
                                                                   max_iter_loc_F=max_num_iter_opt[3], max_round_loc_F=max_num_round_loc[2])

    #### Post-process the optimization results
    if status_found in success_statuses
        # attempt to update an aircraft model to save
        ac_copy = deepcopy(ac)
        sized_succeeded = size_aircraft_w_param!(ac_copy; mission_req=mis_opt_cur, parameters=par_opt_found, max_iter_sizing=max_iter_sizing)
        # correct the status
        status_found = sized_succeeded ? status_found : (:FAILED_TO_REPRODUCE)
        # Only save the new model if successfuly sized
        if sized_succeeded
            quicksave_aircraft(ac_copy, joinpath(save_dir_actual, "$(this_save_key)_$(ran_i).jld2"))
        end
    end

    #### save the results
    open(status_log, "a") do io
        println(io, "$(ranges_opti_nmi[i]),$(src_label),$(string(status_found))")
    end
    save_vec_struct_csv(joinpath(save_dir_actual, "$(this_save_key)_$(ran_i)_optimized_parameters.csv"), par_opt_found)
    save_jld2(joinpath(save_dir_actual, "$(this_save_key)_$(ran_i)_optimization_history.jld2"), hist_found)
end
