#! /usr/bin/env python3

import numpy as np
from math import *

# this default parameters come from compset bp5.qdc.2000.

# ---------------------------------------------------------------------------
# fric()/on_fault_vars slot registry (rule 5). ONE authoritative list.
#
# The same numbers index three things that must agree: par.on_fault_vars'
# 4th axis here and in the compset, case.setup's netcdf writer, and
# src/globalvar.f90's Fortran constants of the SAME NAMES. Slots 1-5 are
# friction-law-dependent legacy and stay numeric. Compsets may keep raw
# integers; this table is what they are checked against.
#
#  slot  name               meaning                                [unit] writer
#     6  FR_PORE_DP         pore pressure change                   [Pa]  porepressure.f90
#     7  FR_TNRM0           initial effective normal stress        [Pa]  netcdf_io (slot 8 of input)
#     8  FR_TSTK0           initial shear stress, strike           [Pa]  netcdf_io (slot 7)
#     9  FR_RSF_A           rate-and-state a                       [-]  netcdf_io (slot 1)
#    10  FR_RSF_B           rate-and-state b                       [-]  netcdf_io (slot 2)
#    11  FR_RSF_DC          critical slip distance Dc              [m]  netcdf_io (slot 3)
#    12  FR_RSF_V0          reference slip rate V0                 [m/s]  netcdf_io (slot 4)
#    13  FR_RSF_F0          reference friction f0/r0               [-]  netcdf_io (slot 5)
#    16  FR_VINI_N          initial slip rate, normal              [m/s]  meshgen
#    17  FR_VINI_S          initial slip rate, strike              [m/s]  meshgen
#    18  FR_VINI_D          initial slip rate, dip                 [m/s]  meshgen
#    19  FR_VINI_MAG        initial slip rate magnitude            [m/s]  meshgen
#    20  FR_STATE           state variable theta                   [s]  netcdf_io (slot 9) / faulting
#    22  FR_STATE_TRIAL     trial state update                     [s]  faulting
#    23  FR_THETA_PC        normal-stress state theta_pc           [Pa]  netcdf_io/faulting
#    24  FR_THETA_PC_TRIAL  trial theta_pc                         [Pa]  faulting
#    26  FR_V_TRIAL         trial slip rate magnitude              [m/s]  faulting
#    28  FR_TSTK            shear stress, strike                   [Pa]  faulting
#    29  FR_TDIP            shear stress, dip                      [Pa]  faulting
#    30  FR_TNRM            effective normal stress                [Pa]  faulting
#    31  FR_VXM             master node velocity x                 [m/s]  faulting
#    32  FR_VYM             master node velocity y                 [m/s]  faulting
#    33  FR_VZM             master node velocity z                 [m/s]  faulting
#    34  FR_VXS             slave node velocity x                  [m/s]  faulting
#    35  FR_VYS             slave node velocity y                  [m/s]  faulting
#    36  FR_VZS             slave node velocity z                  [m/s]  faulting
#    41  FR_ABS_KU          abs(KU) elastic force magnitude        [N]  faulting
#    42  FR_V_FINAL         final-step slip rate                   [m/s]  faulting
#    44  FR_SPARE44         spare (written zero)                   [-]  library_output
#    45  FR_SPARE45         spare (written zero)                   [-]  library_output
#    46  FR_VINIT           initial slip rate scalar               [m/s]  netcdf_io (slot 6)
#    47  FR_V_CURRENT       current slip rate (dt control)         [m/s]  faulting/solveTimeLoop
#    48  FR_STATE_INIT      initial state snapshot                 [s]  netcdf_io
#    49  FR_TDIP0           initial shear stress, dip              [Pa]  meshgen
#    51  FR_DARCY_S         Darcy velocity, strike                 [m/s]  porepressure
#    52  FR_DARCY_D         Darcy velocity, dip                    [m/s]  porepressure
#    71  FR_SLIP_S          accumulated slip, strike               [m]  faulting
#    72  FR_SLIP_D          accumulated slip, dip                  [m]  faulting
#    73  FR_SLIP_N          accumulated slip, normal               [m]  faulting
#    74  FR_VS_FINAL        final slip rate, strike                [m/s]  faulting
#    75  FR_VD_FINAL        final slip rate, dip                   [m/s]  faulting
#    76  FR_V_PEAK          running peak slip rate                 [m/s]  faulting
#    81  FR_RUPT_AREA       ruptured area                          [m^2]  faulting
#    82  FR_RUPT_SLIP       total slip in rupture                  [m]  faulting
#    83  FR_TRACT_START     traction at rupture start              [Pa]  faulting
#    84  FR_TRACT_END       traction at rupture end                [Pa]  faulting
# ---------------------------------------------------------------------------
FR_PORE_DP = 6
FR_TNRM0 = 7
FR_TSTK0 = 8
FR_RSF_A = 9
FR_RSF_B = 10
FR_RSF_DC = 11
FR_RSF_V0 = 12
FR_RSF_F0 = 13
FR_VINI_N = 16
FR_VINI_S = 17
FR_VINI_D = 18
FR_VINI_MAG = 19
FR_STATE = 20
FR_STATE_TRIAL = 22
FR_THETA_PC = 23
FR_THETA_PC_TRIAL = 24
FR_V_TRIAL = 26
FR_TSTK = 28
FR_TDIP = 29
FR_TNRM = 30
FR_VXM = 31
FR_VYM = 32
FR_VZM = 33
FR_VXS = 34
FR_VYS = 35
FR_VZS = 36
FR_ABS_KU = 41
FR_V_FINAL = 42
FR_SPARE44 = 44
FR_SPARE45 = 45
FR_VINIT = 46
FR_V_CURRENT = 47
FR_STATE_INIT = 48
FR_TDIP0 = 49
FR_DARCY_S = 51
FR_DARCY_D = 52
FR_SLIP_S = 71
FR_SLIP_D = 72
FR_SLIP_N = 73
FR_VS_FINAL = 74
FR_VD_FINAL = 75
FR_V_PEAK = 76
FR_RUPT_AREA = 81
FR_RUPT_SLIP = 82
FR_TRACT_START = 83
FR_TRACT_END = 84

class parameters:
    # cylce id. Simulate quasi-dynamic earthquake cycles from istart to iend.
    istart = 1
    iend = 1
    # mode of the code - quasi-dynamic (1) or fully-dynamic (2). 
    mode = 1

    # Fault dip in degrees (0 < dip <= 90). generateFaultInterface offsets the
    # fault surface by dx/tan(dip) per row from 1.24.14 on; versions up to
    # 1.24.12 used dx*cos(dip), which built a steeper plane, atan(1/cos(dip))
    # (50 became 57.3 degrees; 90 was unaffected). A planar or rough run with
    # dip other than 90 from an earlier version is not comparable with one now.
    dip = 90.

    # model_domain (in meters)
    fxmin, fxmax = -60.0e3, 60.0e3
    fymin, fymax = -50.0e3, 50.0e3
    fzmin, fzmax = -60.0e3, 0.0e3

    # creeping zone bounaries.
    # creeping zones are assinged on the lateral sides and bottom of 
    # the RSF controlled region and will slide at fixed loading slip rate.
    xminc, xmaxc, zminc = -50.0e3, 50.0e3, -40.0e3

    dx = 2000.0e0 # cell size, spatial resolution
    dy = dx
    dz = dx
    nuni_y_plus, nuni_y_minus = 5, 5 # along the fault-normal dimension, the number of cells share the dx cell size.
    enlarging_ratio = 1.3e0 # along the fault-normal dimension (y), cell size will be enlarged at this ratio compoundly.
    enlarging_ratio_xz = 1.0e0 # along strike (x) and dip (z), outside the fault box (par.faultgeom, else the domain): cell size grows at this ratio compoundly, capped at min(12*dx, 3 km). 1 = uniform (pre-1.21).

    # Isotropic material propterty.
    # Vp, Vs, Rou
    vp, vs, rou = 6.0e3, 3.464e3, 2.67e3
    # Optional heterogeneous shear modulus. None = uniform. Otherwise
    # dict(amp=Pa, lx=m, lz=m, z0=m, box=(bx, by, bz) m), all five required:
    # mu = rou*vs**2 + amp*cos(2 pi x/lx)*cos(2 pi (|z| + z0)/lz) inside
    # |x| <= bx, |y| <= by, |z| <= bz; density and vp/vs stay uniform. mu jumps
    # at the box edge unless the cosine is zero there.
    mat_het = None
    init_norm = -25.0e6 # initial normal stress in Pa. Negative compressive.

    # Controlling switches for EQquasi system
    insertFaultType = 0 # 0: no fault, 1: planar 2: rough.
    rough_fault = insertFaultType
    rheology    = 1 # elastic(1). 
    friclaw     = 3 # rsf_aging(3), rsf_slip(4).
    ntotft      = 1 # number of total faults.
    # Optional per-fault geometry override, one 5-tuple per fault:
    #   (xlo, xhi, ycoor, zlo, zhi) in meters.
    # None (default) means every fault uses the single domain-derived box
    # (ycoor = 0) that case.setup has always emitted; set this to a list of
    # len(ntotft) tuples to place faults at different y (e.g. a step-over).
    faultgeom   = None
    solver      = 1 # solver option. MUMPS(1, recommended). PETSc(2). PETSc with each rank owning a block of the mesh (3, experimental; runs bp 8 as well). Slip to traction (4, experimental): solver 3 with the slip-to-traction operator of the fault, built once from the MUMPS factor (32 columns per batch; a build of minutes to hours, run by progress lines EQ_S2T_PROG) and then one matrix-vector product per solve; it reproduces solver 3 to round-off and pays back over thousands of steps. Needs the PETSc build and the default KSPPREONLY + PCCHOLESKY options; any other Krylov or preconditioner option, or a factor solver other than MUMPS (named in the message), stops the run.
    nstep       = 10000 # total num of time steps for exiting, if not exit via sliprate threshold. In fdc's quasi-static phase (eqquasi_mode 2) the run continues until rupture, and nstep is a safety cap of at least 30000.
    nt_out      = 100 # Every nt_out time steps, disp of the whole model and on-fault variables will be written out in netCDF format.
    checkpoint_every = 0 # steps between mid-cycle checkpoints (scratch/checkpoint.r.nc); 0 = off. Solvers 1 and 2 only. Exact resume at KSPPREONLY+PCCHOLESKY.
    bp          = 5 
    # currently supported cases
    # 5 (SCEC-BP5)
    # 1001 (GM-cycle)

    # xi, minimum Dc
    # Lapusta et al. (2009) time-step factor, dtev = xi*Dc/Vmax. Measured for
    # BP8 at dx = 50 m: 0.05, 0.1 and 0.2 cost the same wall clock for a given
    # step count but reach 6.0, 17.0 and 22.3 days, agreeing to 0.003 log units
    # in peak slip rate. 0.2 is the default; tighten it per compset if a problem
    # needs it.
    xi = 0.2
    # Per-node time-step factor of Lapusta et al. (2000), eqs. 11-15. 0.0 : default. Off; every node uses the constant xi above. > 0 : gamma in the single-cell stiffness k = gamma*mu/dx (Lapusta et al. 2000, 2D antiplane: pi/4 = 0.785 for the spectral basis, 2/pi = 0.637 for piecewise-uniform cells; neither paper gives a value for 3D hex split nodes, so the choice is the user's); each fault node then gets its own factor from a, b, effective normal stress, Dc and the local shear modulus, capped at xi, so the step shrinks with dx and with stiffer rock. The solver stops (code 13) at a node whose cell is larger than h* = gamma*mu*Dc/((b-a)*sigma).
    xi_gamma = 0.0
    minDc = 0.13 # meters

    # loading 
    far_vel_load = 4e-10 # far field shear loading velocity (+x vel=far_vel_load on xz bound at y=ymax). A minus value is applied on the other side.
    far_norm_load_vel = 0.0 # far field fault-normal extensional loading velocity (+y vel=far_norm_load_vel on xz bound at y=ymax). 
    creep_slip_rate = 1.0e-9 # creeping slip rate outside of RSF controlled region.
    exit_slip_rate = 1.0e-3 # exiting slip rate for EQquasi [m/s].

    #################################
    ##### Frictional variables ######
    #################################
    # friclaw == 1, slip weakening
    fric_sw_fs = 0
    fric_sw_fd = 0
    fric_sw_D0 = 0
    # friclaw == 3, rate- and state- friction with aging law.
    fric_rsf_a, fric_rsf_b, fric_rsf_Dc = 0.004, 0.03, 0.14
    fric_rsf_deltaa = 0.036
    fric_rsf_r0 = 0.6
    fric_rsf_v0 = 1e-6
    # Creating the fault interface
    nfx = int((fxmax - fxmin)/dx + 1)
    nfz = int((fzmax - fzmin)/dz + 1)
    fx = np.linspace(fxmin,fxmax,nfx) # coordinates of fault grids along strike.
    fz = np.linspace(fzmin,fzmax,nfz) # coordinates of fault grids along dip.
    # Create on_fault_vars array for on_fault varialbes.
    # Always (ntotft, nfz, nfx, 100), with ntotft = 1 the degenerate case --
    # the same neutrality the Fortran requires (rule 13). A single-fault default
    # forced every multi-fault compset to allocate and fill its own 4-D array by
    # hand, which is two schemes for one thing (rule 19).
    #
    # For ntotft > 1 the strike/dip extents come from faultgeom, and the array
    # is sized by the LARGEST fault patch so every fault fits: the owner's
    # ruling, "keep the same nx nz ntotft structure, just arrays sized by the
    # largest fault patch".
    on_fault_vars = np.zeros((ntotft, nfz, nfx, 100))
    def shear_steady_state(a,b,v0,r0,load_rate,norm,slip_rate, rou, vs):
      # calculate shear stress at steady state
      res = -norm*a*asinh(slip_rate/2.0/v0*exp((r0+b*log(v0/load_rate))/a)) + rou*vs/2.0*slip_rate
      return res
      
    for ix, xcoor in enumerate(fx):
      for iz, zcoor in enumerate(fz):
      # assign a in RSF. a is a 2D distribution.
        if abs(zcoor)>=18e3 or abs(xcoor)>=32e3 or abs(zcoor)<=2e3: 
          on_fault_vars[0,iz,ix,FR_RSF_A] = fric_rsf_a + fric_rsf_deltaa
        elif abs(zcoor)<=16e3 and abs(zcoor)>=4e3 and abs(xcoor)<=30e3:
          on_fault_vars[0,iz,ix,FR_RSF_A] = fric_rsf_a
        else:
          tmp1 = (abs(abs(zcoor)-10e3) - 6e3)/2e3
          tmp2 = (abs(xcoor)-30e3)/2e3
          on_fault_vars[0,iz,ix,FR_RSF_A] = fric_rsf_a + max(tmp1,tmp2)*fric_rsf_deltaa
        on_fault_vars[0,iz,ix,FR_RSF_B] = fric_rsf_b # assign b in RSF 
        on_fault_vars[0,iz,ix,FR_RSF_DC] = fric_rsf_Dc # assign Dc in RSF.
        if (xcoor<=-18e3 and xcoor>=-30e3 and zcoor<=-4e3 and zcoor>=-16e3):
          on_fault_vars[0,iz,ix,FR_RSF_DC] = minDc # a special Dc zone.
        on_fault_vars[0,iz,ix,FR_RSF_V0] = fric_rsf_v0 # initial reference slip rate.
        on_fault_vars[0,iz,ix,FR_RSF_F0] = fric_rsf_r0 # initial reference friction.
        
        on_fault_vars[0,iz,ix,FR_VINIT] = creep_slip_rate # initial slip rates
        if (xcoor<=-18e3 and xcoor>=-30e3 and zcoor<=-4e3 and zcoor>=-16e3):
          on_fault_vars[0,iz,ix,FR_VINIT] = 0.03 # initial high slip rate patch.
        on_fault_vars[0,iz,ix,FR_STATE] = on_fault_vars[0,iz,ix,FR_RSF_DC]/creep_slip_rate # initial state var.
        on_fault_vars[0,iz,ix,FR_TNRM0] = init_norm # initial normal stress.
        on_fault_vars[0,iz,ix,FR_TSTK0] = shear_steady_state(on_fault_vars[0,iz,ix,FR_RSF_A], 
                                                    on_fault_vars[0,iz,ix,FR_RSF_B],
                                                    on_fault_vars[0,iz,ix,FR_RSF_V0],
                                                    on_fault_vars[0,iz,ix,FR_RSF_F0],
                                                    creep_slip_rate,
                                                    on_fault_vars[0,iz,ix,FR_TNRM0],
                                                    on_fault_vars[0,iz,ix,FR_VINIT],
                                                    rou,
                                                    vs)
    ###############################################
    ##### Domain boundaries for transferring ######
    ###############################################
    xmin_trans, xmax_trans = -25e3, 25e3
    zmin_trans = -25e3
    ymin_trans, ymax_trans = -5e3, 5e3
    dx_trans = 50 

    ###############################################################
    ##### Along-fault pore fluid diffusion, used when bp == 8 ######
    ###############################################################
    # Off by default, so every other compset is unaffected.
    fluid_src    = 0       # 0: off; 1: Gaussian source (GS); 2: Peaceman well (PW).
    fluid_q0     = 0.0     # total volume injection rate, m^3/s.
    fluid_toff   = 0.0     # injection turn-off time, s.
    fluid_tend   = 0.0     # final simulation time, s. 0 disables the time-based exit.
    fluid_Lgauss = 50.0    # characteristic size of the Gaussian source, m.
    fluid_Lfwid  = 1.0     # fault zone thickness, m.
    fluid_beta   = 1.0e-8  # pore and fluid compressibility, 1/Pa.
    fluid_phi    = 0.1     # porosity.
    fluid_perm   = 5.0e-14 # permeability, m^2.
    fluid_eta    = 1.0e-3  # fluid viscosity, Pa s.
    fluid_Swell  = 1.0e-7  # volumetric well storage, m^3/Pa.
    fluid_rwell  = 0.05    # true well radius, m. BP8 Table 1 (2026-08-12 revision).
    dt_cfl_factor = 0.5    # base time-step CFL factor f: dt = min(f*dx/vpmax, f*400/vpmax). 0.5 : default, the value every reference result was made with. Smaller values shrink the base step, which quantises the rupture steps, and so lower the step-size error at proportionally higher cost. Must be in (0, 0.5]; not allowed with time_integrator = 2. Measured error of the default 0.5 against RK45 (v1.27.0, measured once): bp7 full event, peak slip rate 7.6 % low (3.8 % at 0.25, 1.8 % at 0.125; about first order in f), moment 0.35 % low, station slip 0.31 % low, event end 1.1 % late; bp5 whole event, peak slip rate 1.4 % low, moment, slip and end time within 0.16 %. Cost on bp7: 1358, 2179, 3661 steps (loop time 82, 115, 180 s) at f = 0.5, 0.25, 0.125, against 455 steps (54 s) for time_integrator = 2 (RK45, solver 4). See running-a-case.md.
    dtmax        = 0.0     # cap on the adaptive time step, s. 0 means no cap.
    time_integrator = 1    # time integrator. 1 : default. The existing two-pass loop: per step, an explicit (Euler) slip predictor, a trapezoidal slip corrector, a Newton solve for the slip rate after each, then one exponential state update at the corrected slip rate; the step is xi*Dc/Vmax (per node if xi_gamma > 0), rounded down to a multiple of the base step dt, never below dt, capped by dtmax. Every reference result was made with it. 2 : adaptive Runge-Kutta, the Dormand-Prince 5(4) pair, on the fault displacement and the state (ln(V0*theta/Dc) for friclaw 3, psi for friclaw 4), slip rate from the Newton solve at every stage; 6 operator products per attempted step; the step is set by the error estimate alone (xi and xi_gamma are not applied, the step may fall below dt), capped by dtmax; its tolerances are rk_rtol, rk_atol_slip, rk_atol_state and rk_safety. Value 2 needs solver = 4, bp = 5 or 7, friclaw = 3 or 4, fric_pc_L = 0, xi_gamma = 0 and runs the first cycle only (it cannot continue a previous cycle); any other combination, or any other value, stops the run (codes 510, 511).
    tmax         = 0.0     # final simulated time, s. 0 means off. > 0 : the run stops at this time (the last step is cut to end on it) unless nstep or the slip-rate exit comes first; honoured by both time integrators, solver = 3 and 4 only (solver 1 or 2 stops with code 511).
    rk_rtol      = 1.0e-7  # time_integrator = 2 only. Relative tolerance of the RK45 error norm, the largest over the fault unknowns of |err| / (atol + rk_rtol*max(|y_n|, |y_n+1|)); a step is accepted when the norm is <= 1. Calibrated together with the three below on a quasi-dynamic spring-slider cycle and on test.bp5.qdc.2000 at dx = 4000 m to 5 s, against rk_rtol = 1e-10 and 1e-9: the loosest setting with no non-finite trial step on the slider; peak slip rate within 1e-5 (slider) and 1e-7 (bp5) of the tight run.
    rk_atol_slip = 1.0e-10 # time_integrator = 2 only. Absolute tolerance on the split-node displacement, m. Calibrated as 1e-3*rk_rtol.
    rk_atol_state = 1.0e-7 # time_integrator = 2 only. Absolute tolerance on the state: ln(V0*theta/Dc) for friclaw 3, psi for friclaw 4. Calibrated as rk_rtol.
    rk_safety    = 0.8     # time_integrator = 2 only. Safety factor of the step-size controller, in (0, 1]: the next step is rk_safety*err**(-1/5) times this one, within [0.2, 5]. 0.8 gave the fewest rejected steps on the spring-slider cycle (22 % of the attempts; 0.9: 25 %, 0.95: 28 %); the run stops above 30 %.
    # Prakash-Clifton relaxation distance for the normal-stress state variable, m.
    #   0.0 : default. No state; use the instantaneous effective normal stress.
    #  > 0  : relax the normal-stress state over this slip distance.
    fric_pc_L    = 0.0
    # Effective normal stress caps, Pa (negative = compressive). Applied only
    # when the fault is non-planar (rough_fault = 1) AND the material is
    # elastic (C_elastic = 1): on a bent or rough fault, normal stress can run
    # away at geometric asperities, and in the real Earth off-fault inelastic
    # deformation limits it. Previously these were the literals -10e6/-40e6 in
    # src/faulting.f90, invisible to every compset that they silently acted on.
    # Liu, Duan & Luo (2020) section 3.5 uses -10e6/-100e6.
    min_norm     = -10.0e6
    max_norm     = -40.0e6
    # ONE explicit switch, no gates: min_norm/max_norm apply iff this is 1.
    # OFF by default -- most cases never need caps. A case that wants them
    # sets this in its own user_defined_params.py; nothing else turns them
    # on, and nothing else turns them off.
    C_normal_stress_caps = 0

    ####################################
    ##### HPC resource allocation ######
    ####################################
    casename = "bp5-qd-2000"
    HPC_nnode = 1 # Number of computing nodes. On LS6, one node has 128 CPUs.
    HPC_ncpu = 3 # Number of CPUs requested.
    HPC_queue = "normal" # q status. Depending on systems, job WALLTIME and Node requested.
    HPC_time = "00:30:00" # WALLTIME, in hh:mm:ss format.
    HPC_account = "EAR22013" # Project account to be charged SUs against.
    HPC_email = "" # Email to receive job status.

    ##############################################
    ##### Single station time series output ######
    ##############################################

    # (x,z) coordinate pairs for on-fault stations (in km).
    st_coor_on_fault = [[-36.0, 0.0], [-16.0,0.0], [0.0,0.0], [16.0,0.0], \
       [36.0,0.0], [-24.0,0.0], [-16.0,0.0], [0.0,-10.0], [16.0,-10.0], [0.0,-22.0]]
       
    # (x,y,z) coordinates for off-fault stations (in km).
    st_coor_off_fault = [[0,8,0], [0,8,-10], [0,16,0], [0,16,-10], [0,32,0], \
       [0,32,-10], [0,48,0], [16,8,0], [-16,8,0]]
    n_on_fault = len(st_coor_on_fault)
    n_off_fault = len(st_coor_off_fault)

    # Additional solver options for AZTEC
    az_op = 2 # AZTEC options
    az_maxiter = 2000 # maximum iteration for AZTEC
    az_tol = 1.0e-7 # tolerance for solution in AZTEC.



MAT_HET_KEYS = ("amp", "lx", "lz", "z0", "box")


def mat_het_checked(par):
    """par.mat_het validated, or None when unset.

    All five keys are required and no others are allowed, so a typo (Z0,
    z_0) stops setup instead of running with a default. Wavelengths and box
    extents must be positive and |amp| < rou*vs**2, the same limits the
    solver enforces.
    """
    m = getattr(par, "mat_het", None)
    if not m:
        return None
    keys = set(m)
    if keys != set(MAT_HET_KEYS):
        raise SystemExit(
            f"par.mat_het needs exactly the keys {', '.join(MAT_HET_KEYS)}; "
            f"missing {sorted(set(MAT_HET_KEYS) - keys)}, "
            f"unknown {sorted(keys - set(MAT_HET_KEYS))}.")
    mu0 = par.rou * par.vs ** 2
    if abs(m["amp"]) >= mu0:
        raise SystemExit(f"par.mat_het: |amp| = {abs(m['amp'])} Pa must be "
                         f"< mu0 = rou*vs**2 = {mu0} Pa.")
    if m["lx"] <= 0 or m["lz"] <= 0:
        raise SystemExit("par.mat_het: lx and lz must be > 0.")
    if len(m["box"]) != 3 or min(m["box"]) <= 0:
        raise SystemExit("par.mat_het: box must be three extents (bx, by, bz) > 0 m.")
    return m


def shear_modulus_at(par, x, y, depth):
    """Shear modulus (Pa) at x, y (m) and depth >= 0 (m); mirrors the solver."""
    x, y, depth = (np.asarray(v, dtype=float) for v in (x, y, depth))
    mu0 = par.rou * par.vs ** 2
    m = mat_het_checked(par)
    if m is None:
        return np.full(np.broadcast(x, y, depth).shape, mu0)
    bx, by, bz = m["box"]
    inside = (np.abs(x) <= bx) & (np.abs(y) <= by) & (np.abs(depth) <= bz)
    pert = m["amp"] * np.cos(2 * pi * x / m["lx"]) \
        * np.cos(2 * pi * (np.abs(depth) + m["z0"]) / m["lz"])
    return mu0 + np.where(inside, pert, 0.0)


def lapusta_xi(kL, A, B, xic):
    """Per-cell time-step factor of Lapusta et al. (2000), eqs. 15a-c; the
    mirror of lapusta_xi in src/fric.f90. kL = gamma*mu/dx*Dc, A = a*sigma,
    B = b*sigma, xic the cap. Returns a value <= 0 when the rule gives no
    stable step (A <= 0, or the cell is larger than h*)."""
    if A <= 0.0 or kL <= 0.0:
        return -1.0
    chi = 0.25 * (kL / A - (B - A) / A) ** 2 - kL / A
    if chi > 0.0:
        return min(A / (kL - (B - A)), xic) if kL > B - A else -1.0
    return min(1.0 - (B - A) / kL, xic)


def shear_modulus_range(par):
    """(min, max) shear modulus over the model, Pa."""
    mu0 = par.rou * par.vs ** 2
    m = mat_het_checked(par)
    amp = abs(m["amp"]) if m else 0.0
    return mu0 - amp, mu0 + amp
