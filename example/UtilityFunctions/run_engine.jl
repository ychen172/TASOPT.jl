module RunEngine
using TASOPT
include(__TASOPTindices__)

"""
This module take the sized engine model from an aicraft model and run the off-design performance of the engine
"""

"""
Results for turbofan off-design operations
"""
mutable struct TFOperRes{T<:AbstractFloat}
    TSFC::T
    Fsp::T
    hfuel::T
    ff::T

    Fe::T
    mcore::T

    pif::T
    pilc::T
    pihc::T

    mbf::T
    mblc::T
    mbhc::T

    Nbf::T
    Nblc::T
    Nbhc::T

    Tt0::T
    ht0::T
    pt0::T
    cpt0::T
    Rt0::T

    Tt18::T
    ht18::T
    pt18::T
    cpt18::T
    Rt18::T

    Tt19::T
    ht19::T
    pt19::T
    cpt19::T
    Rt19::T

    Tt19c::T
    ht19c::T
    pt19c::T
    cpt19c::T
    Rt19c::T

    Tt2::T
    ht2::T
    pt2::T
    cpt2::T
    Rt2::T

    Tt21::T
    ht21::T
    pt21::T
    cpt21::T
    Rt21::T

    Tt25::T
    ht25::T
    pt25::T
    cpt25::T
    Rt25::T

    Tt25c::T
    ht25c::T
    pt25c::T
    cpt25c::T
    Rt25c::T

    Tt3::T
    ht3::T
    pt3::T
    cpt3::T
    Rt3::T

    Tt4::T
    ht4::T
    pt4::T
    cpt4::T
    Rt4::T

    Tt41::T
    ht41::T
    pt41::T
    cpt41::T
    Rt41::T

    Tt45::T
    ht45::T
    pt45::T
    cpt45::T
    Rt45::T

    Tt49::T
    ht49::T
    pt49::T
    cpt49::T
    Rt49::T

    Tt5::T
    ht5::T
    pt5::T
    cpt5::T
    Rt5::T

    Tt7::T
    ht7::T
    pt7::T
    cpt7::T
    Rt7::T

    u0::T

    T2::T
    u2::T
    p2::T
    cp2::T
    R2::T
    M2::T

    T25::T
    u25::T
    p25::T
    cp25::T
    R25::T
    M25::T

    T5::T
    u5::T
    p5::T
    cp5::T
    R5::T
    M5::T

    T6::T
    u6::T
    p6::T
    cp6::T
    R6::T
    M6::T
    A6::T

    T7::T
    u7::T
    p7::T
    cp7::T
    R7::T
    M7::T

    T8::T
    u8::T
    p8::T
    cp8::T
    R8::T
    M8::T
    A8::T

    u9::T
    A9::T

    epf::T
    eplc::T
    ephc::T
    epht::T
    eplt::T

    etaf::T
    etalc::T
    etahc::T
    etaht::T
    etalt::T

    BPR::T
    OPR::T
    mburner::T

    Lconv::Bool

    Tmrow::Vector{T} #Metal temperature for each cooled blade row [K] (output when opt_cooling=FixedCoolingFlowRatio)
end

"""
For BLI
assume zero Phiinl, Kinl, and no eng_has_BLI_cores
"""
function runOffDes(ac,M0_test,p0_test,T0_test,a0_test,Fe_test; zero_offtake::Bool=false)
    ####Extract parameters
    gee = TASOPT.gee
    # sea-level static inlet conditions
    M0 = M0_test#0.0
    p0 = p0_test#101320.0 #Pa
    T0 = T0_test#288.2 #K
    a0 = a0_test#340.2074661144284 #m/s
    # mision requirements
    Fe = Fe_test#130*1000.0 #ac.pare[ieFe,ipcruise1,1] #[N]thrust to be altered #single engine
    # for scaling
    pref = TASOPT.pref #101320.0 Pa
    Tref = TASOPT.Tref #288.2 K
    # for BLI
    Phiinl = 0.0
    Kinl = 0.0
    eng_has_BLI_cores = false #For 0 speed, having core or not does not matter
    # about the engine design (constant pressure ratio)
    pid = ac.pare[iepid,ipcruise1,1] #diffuser pressure ratio (0.998)
    pib = ac.pare[iepib,ipcruise1,1] #burner (0.94)
    pifn = ac.pare[iepifn,ipcruise1,1] #fan nozzle (0.98)
    pitn = ac.pare[iepitn,ipcruise1,1] #turbine nozzle (0.989)
    epsl = ac.pare[ieepsl,ipcruise1,1] #low spool shaft power loss fraction 1%
    epsh = ac.pare[ieepsh,ipcruise1,1] #high spool shaft power loss fraction 2.2%
    etab = ac.pare[ieetab,ipcruise1,1] #combustion efficiency 98%
    # about the engine design (gear ratio)
    Gearf = ac.parg[igGearf] #gear ratio (1.0) for no gear
    # about the engine design (design point pressure ratio, mass flow, and speed for map scaling purpose)
    pifD  = ac.pare[iepifD,ipcruise1,1]
    pilcD = ac.pare[iepilcD,ipcruise1,1]
    pihcD = ac.pare[iepihcD,ipcruise1,1]
    pihtD = ac.pare[iepihtD,ipcruise1,1]
    piltD = ac.pare[iepiltD,ipcruise1,1]
    #
    mbfD  = ac.pare[iembfD,ipcruise1,1]
    mblcD = ac.pare[iemblcD,ipcruise1,1]
    mbhcD = ac.pare[iembhcD,ipcruise1,1]
    mbhtD = ac.pare[iembhtD,ipcruise1,1]
    mbltD = ac.pare[iembltD,ipcruise1,1]
    #
    NbfD  = ac.pare[ieNbfD,ipcruise1,1]
    NblcD = ac.pare[ieNblcD,ipcruise1,1]
    NbhcD = ac.pare[ieNbhcD,ipcruise1,1]
    NbhtD = ac.pare[ieNbhtD,ipcruise1,1]
    NbltD = ac.pare[ieNbltD,ipcruise1,1]
    #
    epolf  = ac.pare[ieepolf,ipcruise1,1] #89.48
    epollc = ac.pare[ieepollc,ipcruise1,1] #88
    epolhc = ac.pare[ieepolhc,ipcruise1,1] #87
    epolht = ac.pare[ieepolht,ipcruise1,1] #88.9
    epollt = ac.pare[ieepollt,ipcruise1,1] #89.9
    # about the engine design (fixed geometry)
    A2  = ac.pare[ieA2,ipcruise1,1]
    A25 = ac.pare[ieA25,ipcruise1,1]
    A5  = ac.pare[ieA5,ipcruise1,1]
    A7  = ac.pare[ieA7,ipcruise1,1]
    # for off-design mission operation, use thrust as mision requirement
    opt_calc_call = TASOPT.engine.CalcMode.FixedFeOffDes
    opt_cooling = TASOPT.engine.CoolingOpt.FixedCoolingFlowRatio
    # about the engine design (fuel and combustor)
    Tfuel = ac.pare[ieTfuel,ipcruise1,1] #280 K
    ifuel = ac.options.ifuel
    hvap = ac.pare[iehvapcombustor,ipcruise1,1] #358694.0 J/kg for jet fuel
    # off-take (zeroed when matching a no-offtake reference such as ICAO EEDB certification data)
    mofft = zero_offtake ? 0.0 : (ac.parg[igmofWpay] * ac.parg[igWpay] + ac.parg[igmofWMTO] * ac.parg[igWMTO]) / ac.parg[igneng]
    Pofft = zero_offtake ? 0.0 : (ac.parg[igPofWpay] * ac.parg[igWpay] + ac.parg[igPofWMTO] * ac.parg[igWMTO]) / ac.parg[igneng] + ac.pare[ieHXrecircP,ipcruise1,1]
    Tt9 = ac.pare[ieTt9,ipcruise1,1] #[K] offtake air discharge total temperature
    pt9 = ac.pare[iept9,ipcruise1,1] #[Pa] offtake air discharge total pressure
    # cooling
    Mtexit = ac.pare[ieMtexit,ipcruise1,1] #turbine exit mach number for temperature calculation
    dTstrk = ac.pare[iedTstrk,ipcruise1,1] #temperatrue gradient for heat transfer
    StA = ac.pare[ieStA,ipcruise1,1] #Staton number for heat transfer
    efilm = ac.pare[ieefilm,ipcruise1,1] #cooling efficiency
    tfilm = ac.pare[ietfilm,ipcruise1,1] #film effectiveness
    fc0   = ac.pare[iefc0,ipcruise1,1] #design point fraction cooling flow fraction for efficiency scaling
    epht_fc = ac.pare[iedehtdfc,ipcruise1,1] #gradient of hpt efficiency with respect to the cooling flow fraction
    M4a = ac.pare[ieM4a,ipcruise1,1] #cooling flow outlet effective mach number
    ruc = ac.pare[ieruc,ipcruise1,1] #cooling flow outlet velocity ratio
    ncrow = ncrowx #both are the number of blade rows to be coolled directly fixed by the tasopt indices (4 rows)
    epsrow = ac.pare[ieepsc1:(ieepsc1+ncrowx-1),ipcruise1,1] #mass fraction of cooling air for the 4 rows (Driving parameters)
    Tmrow = ac.pare[ieTmet1:(ieTmet1+ncrowx-1),ipcruise1,1] #metal temprature for the 4 rows              (Driven parameters to be updated)
    # Initial guesses to be iterated
    M2 = ac.pare[ieM2,ipcruise1,1]
    M25 = ac.pare[ieM25,ipcruise1,1]
    pif = max(ac.pare[iepif,ipcruise1,1], 1.1)
    pilc = max(ac.pare[iepilc,ipcruise1,1], 1.1)
    pihc = max(ac.pare[iepihc,ipcruise1,1], 1.1)
    mbf = ac.pare[iembf,ipcruise1,1]
    mblc = ac.pare[iemblc,ipcruise1,1]
    mbhc = ac.pare[iembhc,ipcruise1,1]
    Tt4 = ac.pare[ieTt4,ipcruise1,1]
    pt5 = ac.pare[iept5,ipcruise1,1]
    mcore = ac.pare[iemcore,ipcruise1,1]
    #Heat exchanger variables (all 0 here dont worry)
    Δh_PreC = ac.pare[iePreCDeltah,ipcruise1,1]
    Δh_InterC = ac.pare[ieInterCDeltah,ipcruise1,1]
    Δh_Regen = ac.pare[ieRegenDeltah,ipcruise1,1]
    Δh_TurbC = ac.pare[ieTurbCDeltah,ipcruise1,1]
    Δp_PreC = ac.pare[iePreCDeltap,ipcruise1,1]
    Δp_InterC = ac.pare[ieInterCDeltap,ipcruise1,1]
    Δp_Regen = ac.pare[ieRegenDeltap,ipcruise1,1]

    ####Run engine
    out = 
    TASOPT.engine.tfoper!(
    gee, M0, T0, p0, a0, Tref, pref,
    Phiinl, Kinl, eng_has_BLI_cores,
    pid, pib, pifn, pitn,
    Gearf,
    pifD, pilcD, pihcD, pihtD, piltD,
    mbfD, mblcD, mbhcD, mbhtD, mbltD,
    NbfD, NblcD, NbhcD, NbhtD, NbltD,
    A2, A25, A5, A7,
    opt_calc_call,
    Tfuel, ifuel, hvap, etab,
    epolf, epollc, epolhc, epolht, epollt,
    mofft, Pofft,
    Tt9, pt9,
    epsl, epsh,
    opt_cooling,
    Mtexit, dTstrk, StA, efilm, tfilm,
    fc0, epht_fc,
    M4a, ruc,
    ncrowx, ncrow,
    epsrow, Tmrow,
    Fe,
    M2, pif, pilc, pihc, mbf, mblc, mbhc, Tt4, pt5, mcore, M25, 
    Δh_PreC, Δh_InterC, Δh_Regen, Δh_TurbC,
    Δp_PreC, Δp_InterC, Δp_Regen)

    #Tmrow is mutated in-place by tfoper! above (it's passed in as epsrow/Tmrow at line 321);
    #not part of tfoper!'s own return tuple `out`, so appended here explicitly.
    return TFOperRes(out..., Tmrow)
end

#==========================================================================================
  Aircraft-free engine sizing + off-design
  -----------------------------------------
  Mirrors what TASOPT does inside size_aircraft! (tfwrap.jl / tfcalc.jl), but with every
  input gathered into structs instead of read from an aircraft model:

    1. design   : tfsize!  at the design condition (cruise in TASOPT), cooling-flow ratios fixed
    2. cooling  : tfoper!  at the takeoff condition with Tt4 = Tt4_TO and metal temperature fixed
                  -> blade-row cooling-flow ratios epsrow
    3. repeat 1-2 until epsrow stops changing. TASOPT does this with a one-iteration lag that
       its weight loop absorbs; standalone there is no weight loop, so we converge it here.

  Usage:
    par  = TFParams(...)       # component losses/efficiencies, fuel, cooling model, offtakes
    spec = TFDesignSpec(...)   # design thrust + condition, cycle (BPR, PRs, Tt4), cooling sizing
    eng, cool, conv = size_engine(par, spec)
    res, _ = run_offdes(eng, FlightCond(0.0, 0.0); Tt4 = 1833.0)   # e.g. SLS at takeoff Tt4
  To start from a sized aircraft instead: par, spec = engine_inputs_from_ac(ac)
==========================================================================================#

"""Ambient condition at the engine inlet."""
struct FlightCond
    M0::Float64 #flight Mach number
    T0::Float64 #static temperature [K]
    p0::Float64 #static pressure [Pa]
    a0::Float64 #speed of sound [m/s]
end
"""FlightCond(alt_m, M0; ΔT=0): from TASOPT's standard atmosphere (ΔT = temperature offset [K])."""
function FlightCond(alt_m::Real, M0::Real; ΔT::Real = 0.0)
    atm = TASOPT.atmos(Float64(alt_m), Float64(ΔT))
    return FlightCond(Float64(M0), atm.T, atm.p, atm.a)
end

"""
Fixed engine technology/loss parameters, fuel, cooling-model constants and offtakes: everything
tfsize!/tfoper! need that is NOT a cycle design choice. Use `engine_inputs_from_ac` to fill it from
a sized aircraft (e.g. a default TASOPT model) and then overwrite what you want.
"""
Base.@kwdef mutable struct TFParams
    #pressure-loss ratios
    pid::Float64  #diffuser
    pib::Float64  #burner
    pifn::Float64 #fan nozzle
    pitn::Float64 #turbine nozzle
    #map peak polytropic efficiencies (the achieved efficiency comes from the map lookup)
    epolf::Float64
    epollc::Float64
    epolhc::Float64
    epolht::Float64
    epollt::Float64
    #shaft power-loss fractions, combustion efficiency, fan gear ratio
    epsl::Float64
    epsh::Float64
    etab::Float64
    Gearf::Float64 = 1.0
    #fuel
    Tfuel::Float64 #[K]
    ifuel::Int     #TASOPT fuel id (24 = Jet-A)
    hvap::Float64  #fuel enthalpy of vaporization in the combustor [J/kg]
    #turbine cooling model
    Mtexit::Float64
    dTstrk::Float64
    StA::Float64
    efilm::Float64
    tfilm::Float64
    fc0::Float64
    epht_fc::Float64
    M4a::Float64
    ruc::Float64
    #offtakes per engine (set both to 0 to match ICAO EEDB certification conditions)
    mofft::Float64 = 0.0 #[kg/s]
    Pofft::Float64 = 0.0 #[W]
    Tt9::Float64   #offtake air discharge total temperature [K]
    pt9::Float64   #offtake air discharge total pressure [Pa]
end

"""Cycle design choices and the cooling-sizing requirement."""
Base.@kwdef struct TFDesignSpec
    #design point
    cond::FlightCond #design condition (TASOPT: start of cruise)
    Fe::Float64      #design thrust per engine [N]
    BPR::Float64
    pif::Float64
    pilc::Float64
    pihc::Float64
    Tt4::Float64     #design-point Tt4 [K]
    M2::Float64      #fan-face Mach number
    M25::Float64     #HPC-face Mach number
    #cooling sizing
    cond_TO::FlightCond #takeoff condition (TASOPT: rotation)
    Tt4_TO::Float64     #takeoff Tt4 [K]
    Tmetal::Float64     #max allowed blade metal temperature [K]
end

"""
Design-point result of tfsize!. Fields follow tfsize!'s return order exactly so the tuple can be
splatted in. Note: station 2.5 here is the post-intercooler one (T25c ... A25), and there is no Tt4
(it is an input).
"""
struct TFSizeRes
    epsrow::Vector{Float64}
    Tmrow::Vector{Float64}
    TSFC::Float64; Fsp::Float64; hfuel::Float64; ff::Float64; mcore::Float64
    Tt0::Float64; ht0::Float64; pt0::Float64; cpt0::Float64; Rt0::Float64
    Tt18::Float64; ht18::Float64; pt18::Float64; cpt18::Float64; Rt18::Float64
    Tt19::Float64; ht19::Float64; pt19::Float64; cpt19::Float64; Rt19::Float64
    Tt19c::Float64; ht19c::Float64; pt19c::Float64; cpt19c::Float64; Rt19c::Float64
    Tt2::Float64; ht2::Float64; pt2::Float64; cpt2::Float64; Rt2::Float64
    Tt21::Float64; ht21::Float64; pt21::Float64; cpt21::Float64; Rt21::Float64
    Tt25::Float64; ht25::Float64; pt25::Float64; cpt25::Float64; Rt25::Float64
    Tt25c::Float64; ht25c::Float64; pt25c::Float64; cpt25c::Float64; Rt25c::Float64
    Tt3::Float64; ht3::Float64; pt3::Float64; cpt3::Float64; Rt3::Float64
    ht4::Float64; pt4::Float64; cpt4::Float64; Rt4::Float64
    Tt41::Float64; ht41::Float64; pt41::Float64; cpt41::Float64; Rt41::Float64
    Tt45::Float64; ht45::Float64; pt45::Float64; cpt45::Float64; Rt45::Float64
    Tt49::Float64; ht49::Float64; pt49::Float64; cpt49::Float64; Rt49::Float64
    Tt5::Float64; ht5::Float64; pt5::Float64; cpt5::Float64; Rt5::Float64
    Tt7::Float64; ht7::Float64; pt7::Float64; cpt7::Float64; Rt7::Float64
    u0::Float64
    T2::Float64; u2::Float64; p2::Float64; cp2::Float64; R2::Float64; A2::Float64
    T25c::Float64; u25c::Float64; p25c::Float64; cp25c::Float64; R25c::Float64; A25::Float64
    T5::Float64; u5::Float64; p5::Float64; cp5::Float64; R5::Float64; A5::Float64
    T6::Float64; u6::Float64; p6::Float64; cp6::Float64; R6::Float64; A6::Float64
    T7::Float64; u7::Float64; p7::Float64; cp7::Float64; R7::Float64; A7::Float64
    T8::Float64; u8::Float64; p8::Float64; cp8::Float64; R8::Float64; A8::Float64
    u9::Float64; A9::Float64
    epf::Float64; eplc::Float64; ephc::Float64; epht::Float64; eplt::Float64
    etaf::Float64; etalc::Float64; etahc::Float64; etaht::Float64; etalt::Float64
    Lconv::Bool
end

"""
A sized engine: the fixed geometry and map anchors set at the design point (exactly the set
TASOPT copies to every flight point in tfwrap.jl), plus the inputs that produced them.
"""
struct TFEngine
    par::TFParams
    spec::TFDesignSpec
    #fixed flow areas [m^2]
    A2::Float64; A25::Float64; A5::Float64; A7::Float64
    #map anchors: design pressure ratios, corrected flows, corrected speeds
    pifD::Float64; pilcD::Float64; pihcD::Float64; pihtD::Float64; piltD::Float64
    mbfD::Float64; mblcD::Float64; mbhcD::Float64; mbhtD::Float64; mbltD::Float64
    NbfD::Float64; NblcD::Float64; NbhcD::Float64; NbhtD::Float64; NbltD::Float64
    #turbine cooling (sized at takeoff)
    epsrow::Vector{Float64} #cooling-flow ratio per blade row
    fc::Float64             #total cooling-flow fraction of core flow, evaluated at the takeoff
                            #cooling-sizing point (same convention as TASOPT's pare[iefc])
    des::Union{TFSizeRes,Nothing} #design-point thermodynamic state (nothing when built by engine_from_ac:
                                  #a saved aircraft does not keep the full tfsize! output)
    guess0::NamedTuple      #default Newton starting point for run_offdes (the design point), same
                            #field names as TFOperRes: M2 pif pilc pihc mbf mblc mbhc Tt4 pt5 mcore M25 Fe
end

#---- design step: tfsize! with the cooling-flow ratios held fixed (as tfwrap.jl does for "design")
function _tfsize(par::TFParams, spec::TFDesignSpec, epsrow::Vector{Float64})
    c = spec.cond
    eps = copy(epsrow)
    Tmrow = zeros(ncrowx) #Allocation the number of metal temperature corresponding to the number of turbine blade rows to cool
    out = TASOPT.engine.tfsize!(TASOPT.gee, c.M0, c.T0, c.p0, c.a0, spec.M2, spec.M25,
        spec.Fe, 0.0, 0.0, false, #no BLI (Mechanical energy loss into heat for BLI, Kinetic energy defect for BLI, Does core get affected)
        spec.BPR, spec.pif, spec.pilc, spec.pihc,
        par.pid, par.pib, par.pifn, par.pitn,
        par.Tfuel, par.ifuel, par.hvap, par.etab,
        par.epolf, par.epollc, par.epolhc, par.epolht, par.epollt,
        par.mofft, par.Pofft,
        par.Tt9, par.pt9, spec.Tt4,
        par.epsl, par.epsh,
        TASOPT.engine.CoolingOpt.FixedCoolingFlowRatio,
        par.Mtexit, par.dTstrk, par.StA, par.efilm, par.tfilm,
        par.fc0, par.epht_fc,
        par.M4a, par.ruc,
        ncrowx, ncrowx,
        eps, Tmrow,
        0.0, 0.0, 0.0, 0.0, #no heat exchangers (flow enthalpy-extraction for Pre LPC Cool, Pre HPC Cool, Bleed Air Cool, Turbine Exit Regenerate)
        0.0, 0.0, 0.0) # pressure loss for heat exchanger (Bleed air pressure loss not factored in here)
    return TFSizeRes(out...)
end

#---- design anchors, same formulas as tfcalc.jl (CalcMode.Sizing branch)
function _build_engine(par::TFParams, spec::TFDesignSpec, d::TFSizeRes, epsrow::Vector{Float64}, fc::Float64)
    Tref, pref = TASOPT.Tref, TASOPT.pref
    fo = par.mofft / d.mcore
    #corrected mass flows
    mbfD  = d.mcore * sqrt(d.Tt2 / Tref)   / (d.pt2 / pref) * spec.BPR
    mblcD = d.mcore * sqrt(d.Tt19c / Tref) / (d.pt19c / pref)
    mbhcD = d.mcore * sqrt(d.Tt25c / Tref) / (d.pt25c / pref) * (1.0 - fo)
    mbhtD = d.mcore * sqrt(d.Tt41 / Tref)  / (d.pt41 / pref) * (1.0 - fo + d.ff)
    mbltD = d.mcore * sqrt(d.Tt45 / Tref)  / (d.pt45 / pref) * (1.0 - fo + d.ff)
    #corrected speeds (spool speeds are unity at design by definition)
    NbfD  = (1.0 / par.Gearf) / sqrt(d.Tt2 / Tref)
    NblcD = 1.0 / sqrt(d.Tt19c / Tref)
    NbhcD = 1.0 / sqrt(d.Tt25c / Tref)
    NbhtD = 1.0 / sqrt(d.Tt41 / Tref)
    NbltD = 1.0 / sqrt(d.Tt45 / Tref)
    #turbine pressure ratios in the approximate form consistent with tfoper!'s turbine efficiency
    Trh = d.Tt41 / (d.Tt41 + (d.ht45 - d.ht41) / d.cpt41)
    Trl = d.Tt45 / (d.Tt45 + (d.ht49 - d.ht45) / d.cpt45)
    pihtD = Trh^(d.cpt41 / (d.Rt41 * par.epolht))
    piltD = Trl^(d.cpt45 / (d.Rt45 * par.epollt))
    guess0 = (M2 = spec.M2, pif = spec.pif, pilc = spec.pilc, pihc = spec.pihc,
              mbf = mbfD, mblc = mblcD, mbhc = mbhcD,
              Tt4 = spec.Tt4, pt5 = d.pt5, mcore = d.mcore, M25 = spec.M25, Fe = spec.Fe)
    return TFEngine(par, spec, d.A2, d.A25, d.A5, d.A7,
        spec.pif, spec.pilc, spec.pihc, pihtD, piltD,
        mbfD, mblcD, mbhcD, mbhtD, mbltD,
        NbfD, NblcD, NbhcD, NbhtD, NbltD,
        copy(epsrow), fc, d, guess0)
end

"""
    run_offdes(eng, cond; Fe=nothing, Tt4=nothing, Tmetal=nothing, guess=nothing,
               Pofft=eng.par.Pofft, mofft=eng.par.mofft, A5fac=1.0, A7fac=1.0)

Off-design operation of a sized engine at `cond`. Give exactly one of
- `Fe`  : required thrust per engine [N]  -> CalcMode.FixedFeOffDes  (Tt4 is solved)
- `Tt4` : turbine inlet temperature [K]   -> CalcMode.FixedTt4OffDes (thrust is solved)
Cooling: by default the engine's sized cooling-flow ratios are used and metal temperatures are an
output (`res.Tmrow`). Pass `Tmetal` to instead hold the metal temperature and solve for the
cooling-flow ratios (this is the cooling-sizing call). `guess` (a previous TFOperRes) warm-starts the
Newton solve; otherwise the design point is used. Returns `(res::TFOperRes, epsrow)`.

Always check `res.Lconv`: a non-converged solve is returned without a warning. Starting from the
design point is unreliable far from design, e.g. low-power SLS points (idle, Tt4 well below design)
may not converge or may throw a DomainError inside the turbine map. For those, sweep down from a
converged higher-power point, passing each result as `guess` to the next call.
"""
function run_offdes(eng::TFEngine, cond::FlightCond; Fe = nothing, Tt4 = nothing, Tmetal = nothing,
                    guess = nothing, Pofft::Real = eng.par.Pofft, mofft::Real = eng.par.mofft,
                    A5fac::Real = 1.0, A7fac::Real = 1.0)
    (Fe === nothing) != (Tt4 === nothing) || error("run_offdes: give exactly one of Fe or Tt4")
    p = eng.par
    opt_calc_call = Fe === nothing ? TASOPT.engine.CalcMode.FixedTt4OffDes : TASOPT.engine.CalcMode.FixedFeOffDes
    if Tmetal === nothing
        opt_cooling = TASOPT.engine.CoolingOpt.FixedCoolingFlowRatio
        epsrow = copy(eng.epsrow)
        Tmrow = zeros(ncrowx)
    else
        opt_cooling = TASOPT.engine.CoolingOpt.FixedTmetal
        epsrow = zeros(ncrowx)
        Tmrow = fill(Float64(Tmetal), ncrowx)
    end
    #initial guesses for the Newton solve: previous result if given, else the design point
    g = guess === nothing ? eng.guess0 : guess
    M2g, pifg, pilcg, pihcg = g.M2, g.pif, g.pilc, g.pihc
    mbfg, mblcg, mbhcg = g.mbf, g.mblc, g.mbhc
    Tt4g, pt5g, mcoreg, M25g, Feg = g.Tt4, g.pt5, g.mcore, g.M25, g.Fe
    Tt4in = Tt4 === nothing ? Tt4g : Float64(Tt4)
    Fein  = Fe === nothing ? Feg : Float64(Fe)

    out = TASOPT.engine.tfoper!(
        TASOPT.gee, cond.M0, cond.T0, cond.p0, cond.a0, TASOPT.Tref, TASOPT.pref,
        0.0, 0.0, false, #no BLI
        p.pid, p.pib, p.pifn, p.pitn,
        p.Gearf,
        eng.pifD, eng.pilcD, eng.pihcD, eng.pihtD, eng.piltD,
        eng.mbfD, eng.mblcD, eng.mbhcD, eng.mbhtD, eng.mbltD,
        eng.NbfD, eng.NblcD, eng.NbhcD, eng.NbhtD, eng.NbltD,
        eng.A2, eng.A25, eng.A5 * A5fac, eng.A7 * A7fac,
        opt_calc_call,
        p.Tfuel, p.ifuel, p.hvap, p.etab,
        p.epolf, p.epollc, p.epolhc, p.epolht, p.epollt,
        Float64(mofft), Float64(Pofft),
        p.Tt9, p.pt9, # offtake thermal properties (fixed)
        p.epsl, p.epsh, # shaft loss fractions (fixed)
        opt_cooling, # determine if epsrow or Tmrow is updated
        p.Mtexit, p.dTstrk, p.StA, p.efilm, p.tfilm,
        p.fc0, p.epht_fc,
        p.M4a, p.ruc,
        ncrowx, ncrowx,
        epsrow, Tmrow,
        Fein,
        M2g, pifg, pilcg, pihcg, mbfg, mblcg, mbhcg, Tt4in, pt5g, mcoreg, M25g, #Initial guesses
        0.0, 0.0, 0.0, 0.0, #no heat exchangers
        0.0, 0.0, 0.0)
    #epsrow (FixedTmetal) or Tmrow (FixedCoolingFlowRatio) is mutated in place by tfoper!
    return TFOperRes(out..., Tmrow), epsrow
end

"""
    size_engine(par, spec; epsrow0=zeros(ncrowx), maxiter=30, tol=1e-10, verbose=false)

Size a turbofan without an aircraft: design point (tfsize!) + takeoff cooling sizing (tfoper! with
fixed metal temperature), iterated until the cooling-flow ratios converge.
Returns `(eng::TFEngine, cool::TFOperRes, converged::Bool)`; `cool` is the takeoff state used
for cooling sizing.
"""
function size_engine(par::TFParams, spec::TFDesignSpec; epsrow0::Vector{Float64} = zeros(ncrowx),
                     maxiter::Int = 30, tol::Real = 1e-10, verbose::Bool = false)
    epsrow = copy(epsrow0)
    guessTO = nothing
    cool = nothing
    converged = false
    for iter in 1:maxiter
        d = _tfsize(par, spec, epsrow)
        d.Lconv || @warn "size_engine: tfsize! did not converge (iteration $iter)"
        eng = _build_engine(par, spec, d, epsrow, NaN) #fc only known after cooling sizing
        cool, epsrow_new = run_offdes(eng, spec.cond_TO; Tt4 = spec.Tt4_TO, Tmetal = spec.Tmetal, guess = guessTO)
        cool.Lconv || @warn "size_engine: takeoff cooling-sizing tfoper! did not converge (iteration $iter)"
        guessTO = cool
        change = maximum(abs.(epsrow_new .- epsrow))
        epsrow = epsrow_new
        verbose && println("size_engine iter $iter: max |Δepsrow| = $change, epsrow = $epsrow")
        if change < tol
            converged = true
            break
        end
    end
    converged || @warn "size_engine: cooling-flow ratios not converged in $maxiter iterations"
    #final design consistent with the converged cooling-flow ratios
    d = _tfsize(par, spec, epsrow)
    fc = (1.0 - par.mofft / cool.mcore) * sum(epsrow) #at the takeoff cooling-sizing point, as TASOPT does
    return _build_engine(par, spec, d, epsrow, fc), cool, converged
end

"""
    engine_inputs_from_ac(ac; imission=1)

Gather `TFParams` and `TFDesignSpec` from a sized aircraft, using the same flight points TASOPT
uses: design at `ipcruise1`, cooling sizing at `iprotate`. Use it to verify `size_engine` against a
saved model, or as a starting point (copy and overwrite fields) for a stand-alone engine.
"""
function engine_inputs_from_ac(ac; imission::Int = 1)
    pe, pg = ac.pare, ac.parg
    ip, ipTO = ipcruise1, iprotate
    neng = pg[igneng]
    par = TFParams(
        pid = pe[iepid, ip, imission], pib = pe[iepib, ip, imission],
        pifn = pe[iepifn, ip, imission], pitn = pe[iepitn, ip, imission],
        epolf = pe[ieepolf, ip, imission], epollc = pe[ieepollc, ip, imission],
        epolhc = pe[ieepolhc, ip, imission], epolht = pe[ieepolht, ip, imission],
        epollt = pe[ieepollt, ip, imission],
        epsl = pe[ieepsl, ip, imission], epsh = pe[ieepsh, ip, imission],
        etab = pe[ieetab, ip, imission], Gearf = pg[igGearf],
        Tfuel = pe[ieTfuel, ip, imission], ifuel = ac.options.ifuel,
        hvap = pe[iehvapcombustor, ip, imission],
        Mtexit = pe[ieMtexit, ip, imission], dTstrk = pe[iedTstrk, ip, imission],
        StA = pe[ieStA, ip, imission], efilm = pe[ieefilm, ip, imission],
        tfilm = pe[ietfilm, ip, imission], fc0 = pe[iefc0, ip, imission],
        epht_fc = pe[iedehtdfc, ip, imission], M4a = pe[ieM4a, ip, imission],
        ruc = pe[ieruc, ip, imission],
        mofft = (pg[igmofWpay] * pg[igWpay] + pg[igmofWMTO] * pg[igWMTO]) / neng,
        Pofft = (pg[igPofWpay] * pg[igWpay] + pg[igPofWMTO] * pg[igWMTO]) / neng + pe[ieHXrecircP, ip, imission],
        Tt9 = pe[ieTt9, ip, imission], pt9 = pe[iept9, ip, imission])
    cond(j) = FlightCond(pe[ieM0, j, imission], pe[ieT0, j, imission], pe[iep0, j, imission], pe[iea0, j, imission])
    spec = TFDesignSpec(
        cond = cond(ip), Fe = pe[ieFe, ip, imission],
        BPR = pe[ieBPR, ip, imission], pif = pe[iepif, ip, imission],
        pilc = pe[iepilc, ip, imission], pihc = pe[iepihc, ip, imission],
        Tt4 = pe[ieTt4, ip, imission], M2 = pe[ieM2, ip, imission], M25 = pe[ieM25, ip, imission],
        cond_TO = cond(ipTO), Tt4_TO = pe[ieTt4, ipTO, imission], Tmetal = pg[igTmetal])
    return par, spec
end

"""
    engine_from_ac(ac; imission=1)

Build a `TFEngine` directly from a sized aircraft's stored design anchors (areas, map anchors,
cooling-flow ratios at `ipcruise1`) -- no sizing solve, so it is cheap enough to call inside
thrust sweeps / calibration loops. Gives the same tfoper! inputs as `runOffDes`. `des` is
`nothing` (the full tfsize! output is not saved on the aircraft); the default Newton starting
point is the stored `ipcruise1` state, read the same way `runOffDes` reads it.
Use `size_engine(engine_inputs_from_ac(ac)...)` instead if you want to re-size.
"""
function engine_from_ac(ac; imission::Int = 1)
    par, spec = engine_inputs_from_ac(ac; imission = imission)
    pe, ip = ac.pare, ipcruise1
    v(i) = pe[i, ip, imission]
    guess0 = (M2 = v(ieM2), pif = max(v(iepif), 1.1), pilc = max(v(iepilc), 1.1), pihc = max(v(iepihc), 1.1),
              mbf = v(iembf), mblc = v(iemblc), mbhc = v(iembhc),
              Tt4 = v(ieTt4), pt5 = v(iept5), mcore = v(iemcore), M25 = v(ieM25), Fe = v(ieFe))
    return TFEngine(par, spec, v(ieA2), v(ieA25), v(ieA5), v(ieA7),
        v(iepifD), v(iepilcD), v(iepihcD), v(iepihtD), v(iepiltD),
        v(iembfD), v(iemblcD), v(iembhcD), v(iembhtD), v(iembltD),
        v(ieNbfD), v(ieNblcD), v(ieNbhcD), v(ieNbhtD), v(ieNbltD),
        pe[ieepsc1:(ieepsc1 + ncrowx - 1), ip, imission], v(iefc), nothing, guess0)
end

end #RunEngine



# #Example to reproduce the inflight engine operations

# using TASOPT
# include(__TASOPTindices__)

# ####Load aircraft model to for engine test
# read_dir = joinpath(__TASOPTroot__,"../example/ModelSaved/Opti_Jet_NoACT_/Opti_Jet_NoACT_2900.jld2")
# ac2 = quickload_aircraft(read_dir)

# # print a reference case
# Fe_test1 = ac2.pare[ieFe,ipclimb1,1] #(N)
# M0_test1 = ac2.pare[ieM0,ipclimb1,1]
# p0_test1 = ac2.pare[iep0,ipclimb1,1] #(Pa)
# T0_test1 = ac2.pare[ieT0,ipclimb1,1] #(K)
# a0_test1 = ac2.pare[iea0,ipclimb1,1] #(m/s)
# OPR_test1 = ac2.pare[iepilc,ipclimb1,1]*ac2.pare[iepihc,ipclimb1,1]
# Tt4_test1 = ac2.pare[ieTt4,ipclimb1,1]
# TSFC_test1 = ac2.pare[ieTSFC,ipclimb1,1]
# println("engine thrust: $(Fe_test1/1000.0) N")
# println("Inlet mach number: $(M0_test1)")
# println("Inlet static pressure: $(p0_test1) Pa")
# println("Inlet static temperature: $(T0_test1) K")
# println("Inlet speed of sound: $(a0_test1) m/s")
# println("OPR: $(OPR_test1)")
# println("Tt4: $(Tt4_test1) K")
# println("TSFC: $(TSFC_test1)")

# result = RunEngine.runOffDes(ac2,M0_test1,p0_test1,T0_test1,a0_test1,Fe_test1)

# @assert result.Lconv

# println()
# println("Found engine thrust: $(result.Fe/1000.0) kN")
# println("Found OPR: $(result.pilc*result.pihc)")
# println("Found Tt4: $(result.Tt4) K")
# println("Found TSFC: $(result.TSFC)")