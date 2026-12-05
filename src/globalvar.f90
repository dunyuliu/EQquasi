! Copyright (C) 2020 Dunyu Liu <dliu@ig.utexas.edu>, Benchun Duan <bduan@tamu.edu>.
! MIT
MODULE globalvar
    implicit none

    ! Single source of truth for the version. It is stamped into every
    ! benchmark output header and into runInfo.json, so it is the provenance
    ! for any published comparison -- it must match a tag that exists.
    ! bp8 is unreleased: the -dev suffix says so truthfully in submission files.
    character (len = *), parameter :: EQQUASI_VERSION = '1.26.2'

    ! Steps accumulated in cons since it was last zeroed (ddS2tApply far-field
    ! proportionality tolerance scales with it: round-off grows like n*eps).
    integer (kind = 8) :: s2t_far_nacc = 0
    integer (kind=4) :: ckp_inhash(2) = 0 ! hash of the on-fault input as loaded (set by ckp_hash_inputs), stored in and compared against the checkpoint (issue 272).
    integer (kind=4) :: checkpoint_every = 0 ! par.checkpoint_every: steps between mid-cycle checkpoints, 0 = off (issue 272).
    integer (kind=4) :: itStart = 1 ! first step of the time loop (resume: checkpoint step + 1).
    logical :: ckpExists = .false.
    integer (kind=4) :: ckpFlag = 0

    ! Where the solver reads inputs from and writes outputs to, relative to
    ! its working directory. A case laid out by create.newcase runs the solver
    ! at the case root, with inputs in input/ and every output going to
    ! scratch/ so that a killed cycle cannot leave half-written files among the
    ! inputs. Both are resolved at startup by set_io_dirs (read_input.f90) and
    ! fall back to '' so the solver still runs standalone in a flat directory.
    character (len = 16) :: inputDir = '', outDir = ''
    ! Last netCDF path handed to check(), so a failure names the file.
    character (len = 120) :: lastNcPath = ''

    integer, parameter :: dp = selected_real_kind(15,307) ! precision of double precision
    real (kind=dp) :: pi = 3.14159265358979323846d0
    character (len = 30) :: sttmp, dptmp, proc_str 
    
    ! System control parameters
    integer (kind=4) :: eqquasi_mode     ! 1: quasi-dynamic/quasi-static; 2: fully-dynamic.
    integer (kind=4) :: status0, status1 ! status0/status1: inter-seismic (0) or co-seismic (1) for the last/current time step of the code.
    integer (kind=4) :: stoptag          ! stoptag: exit (1) or continue running (0) the code.
    integer (kind=4) :: icstart          ! icstart:
    integer (kind=4) :: C_elastic        ! 1: elastic, default; 2: ?.
    integer (kind=4) :: C_Nuclea         ! 1: artificial nucleation; 0: none, default.   
    integer (kind=4) :: friclaw          ! 3: RSF with aging law, default; 4:?.
    integer (kind=4) :: rough_fault      ! 1: insert customized fault interface; 0: none, default.
    integer (kind=4) :: bp               ! SCEC benchmark problem ID or ID tag for customization. BP5/BP7.
    
    integer (kind=4) :: numnp, numel, neq, maxa, IERR, me, &
        nprocs, np=1000000, it, itag, ivmax = 100, sol_op, &
        nxt, nyt, nzt, nftmx, nonmx, n4onf, n4nds, n4out=0, &
        ndout, nen=8, ned=3, nee=24, ndof=3, nint=8, noid=2, &
        ntotft, nnx, nnz, nres, nplpts, nhplt=20, nstep, &
        dis4uniF, dis4uniB, C_farfield = 0, nt_output_stress
    ! fric(slot, node, fault) named slots. One authoritative list (rule 5);
    ! the same numbers appear in scripts/defaultParameters.py (Python side)
    ! and the full slot -> meaning -> unit -> writer table lives there.
    ! Slots 1-5 are friction-law-dependent legacy and stay numeric.
    integer (kind=4), parameter :: FR_PORE_DP = 6  ! pore pressure change [Pa]
    integer (kind=4), parameter :: FR_TNRM0 = 7  ! initial effective normal stress [Pa]
    integer (kind=4), parameter :: FR_TSTK0 = 8  ! initial shear stress, strike [Pa]
    integer (kind=4), parameter :: FR_RSF_A = 9  ! rate-and-state a [-]
    integer (kind=4), parameter :: FR_RSF_B = 10  ! rate-and-state b [-]
    integer (kind=4), parameter :: FR_RSF_DC = 11  ! critical slip distance Dc [m]
    integer (kind=4), parameter :: FR_RSF_V0 = 12  ! reference slip rate V0 [m/s]
    integer (kind=4), parameter :: FR_RSF_F0 = 13  ! reference friction f0/r0 [-]
    integer (kind=4), parameter :: FR_VINI_N = 16  ! initial slip rate, normal [m/s]
    integer (kind=4), parameter :: FR_VINI_S = 17  ! initial slip rate, strike [m/s]
    integer (kind=4), parameter :: FR_VINI_D = 18  ! initial slip rate, dip [m/s]
    integer (kind=4), parameter :: FR_VINI_MAG = 19  ! initial slip rate magnitude [m/s]
    integer (kind=4), parameter :: FR_STATE = 20  ! state variable theta [s]
    integer (kind=4), parameter :: FR_STATE_TRIAL = 22  ! trial state update [s]
    integer (kind=4), parameter :: FR_THETA_PC = 23  ! normal-stress state theta_pc [Pa]
    integer (kind=4), parameter :: FR_THETA_PC_TRIAL = 24  ! trial theta_pc [Pa]
    integer (kind=4), parameter :: FR_V_TRIAL = 26  ! trial slip rate magnitude [m/s]
    integer (kind=4), parameter :: FR_TSTK = 28  ! shear stress, strike [Pa]
    integer (kind=4), parameter :: FR_TDIP = 29  ! shear stress, dip [Pa]
    integer (kind=4), parameter :: FR_TNRM = 30  ! effective normal stress [Pa]
    integer (kind=4), parameter :: FR_VXM = 31  ! master node velocity x [m/s]
    integer (kind=4), parameter :: FR_VYM = 32  ! master node velocity y [m/s]
    integer (kind=4), parameter :: FR_VZM = 33  ! master node velocity z [m/s]
    integer (kind=4), parameter :: FR_VXS = 34  ! slave node velocity x [m/s]
    integer (kind=4), parameter :: FR_VYS = 35  ! slave node velocity y [m/s]
    integer (kind=4), parameter :: FR_VZS = 36  ! slave node velocity z [m/s]
    integer (kind=4), parameter :: FR_ABS_KU = 41  ! abs(KU) elastic force magnitude [N]
    integer (kind=4), parameter :: FR_V_FINAL = 42  ! final-step slip rate [m/s]
    integer (kind=4), parameter :: FR_SPARE44 = 44  ! spare (written zero) [-]
    integer (kind=4), parameter :: FR_SPARE45 = 45  ! spare (written zero) [-]
    integer (kind=4), parameter :: FR_VINIT = 46  ! initial slip rate scalar [m/s]
    integer (kind=4), parameter :: FR_V_CURRENT = 47  ! current slip rate (dt control) [m/s]
    integer (kind=4), parameter :: FR_STATE_INIT = 48  ! initial state snapshot [s]
    integer (kind=4), parameter :: FR_TDIP0 = 49  ! initial shear stress, dip [Pa]
    integer (kind=4), parameter :: FR_DARCY_S = 51  ! Darcy velocity, strike [m/s]
    integer (kind=4), parameter :: FR_DARCY_D = 52  ! Darcy velocity, dip [m/s]
    integer (kind=4), parameter :: FR_SLIP_S = 71  ! accumulated slip, strike [m]
    integer (kind=4), parameter :: FR_SLIP_D = 72  ! accumulated slip, dip [m]
    integer (kind=4), parameter :: FR_SLIP_N = 73  ! accumulated slip, normal [m]
    integer (kind=4), parameter :: FR_VS_FINAL = 74  ! final slip rate, strike [m/s]
    integer (kind=4), parameter :: FR_VD_FINAL = 75  ! final slip rate, dip [m/s]
    integer (kind=4), parameter :: FR_V_PEAK = 76  ! running peak slip rate [m/s]
    integer (kind=4), parameter :: FR_RUPT_AREA = 81  ! ruptured area [m^2]
    integer (kind=4), parameter :: FR_RUPT_SLIP = 82  ! total slip in rupture [m]
    integer (kind=4), parameter :: FR_TRACT_START = 83  ! traction at rupture start [Pa]
    integer (kind=4), parameter :: FR_TRACT_END = 84  ! traction at rupture end [Pa]
    real (kind=dp), allocatable :: x(:,:), mat(:,:), fnft(:,:), &
        arn(:,:), r4nuc(:,:), arn4m(:,:), slp4fri(:,:), &
        globaldat(:,:), peakSlipRatePerFault(:,:), cons(:,:), constmp(:,:), consv(:,:), &
        consvtmp(:,:), consa(:,:), consf(:,:), consm(:,:), &
        brhs(:), d(:), v(:), mass(:), kstiff(:), dump(:), &
        f(:), right(:), resu(:), resu_1(:), eledet(:), &
        fric(:,:,:), un(:,:,:), us(:,:,:), ud(:,:,:), &
        fltslp(:,:,:), fltsta(:,:,:), x4nds(:,:), xonfs(:,:,:), &
        dout(:,:), rough_geo(:,:)
    integer (kind=4), allocatable:: ien(:,:), id(:,:), anonfs(:,:), &
        idhist(:,:), et(:), nftnd(:), ia(:), num(:), ja(:), &
        nsmp(:,:,:), lie(:,:), n4yn(:), an4nds(:,:), nonfs(:)   
    real (kind=dp) :: dtev, dtev1 ! dtev/dtev1: time step defined by ksi*L/Max(slip-rate)
    ! dtev is calculated from the formula and dtev1 is round numbers of dt. 
    real (kind=dp) :: dt ! minimum time step.
    real (kind=dp) :: totMomRate, totMomRateVW, totRuptArea, totTaoRuptArea, &
        totSlipRuptArea, maxSlipRate, &
        tdynastart, tdynaend, tcheck, t_end_status, t_start_status, &
        srcrad0=3.0d3, rdalfa=0.0d0, rdbeta=0.0d0
    ! fltxyz(lo/hi, x/y/z/dip, ift): per-fault bounding box + dip, ift = 1..ntotft.
    ! Allocated in readmodel once ntotft is known (was a hardcoded single-fault
    ! fltxyz(2,4,1)).
    real (kind=dp), allocatable :: fltxyz(:,:,:)
    real (kind=dp) :: xmin, xmax, ymin, ymax, zmin, zmax ! left/right/front/back/top/bot domain boundaries.
    real (kind=dp) :: dx ! grid cell sizes.
    real (kind=dp) :: rat ! geometrical enlarging ratio of cell size outside of uniform grid domain.
    ! Per-node time-step factor of Lapusta et al. (2000), eqs. 11-15 (1.23).
    ! 0 = off: every node uses the constant ksi (the old behaviour). > 0 : the
    ! constant gamma in the single-cell stiffness k = gamma*mu/dx; ksi becomes
    ! the cap on the per-node factor. See lapusta_xi in fric.f90.
    real (kind=dp) :: xi_gamma = 0.0d0
    real (kind=dp) :: ratxz = 1.0d0 ! x/z cell growth ratio outside the fault box (1.21; 1 = uniform, the old behaviour).
    ! Currently only along y direction outside of dis4uniF and dis4uniB.
    real (kind=dp) :: dymax, dxtmp
    real (kind=dp) :: xminc, xmaxc, zminc ! On-fault creeping zone left/right/top boundaries. 
    ! Outside of x>xmaxc, x<xminc, and z<zminc, the fault creeps at fixed slip rate of load_slip_rate.
    real (kind=dp) :: rough_fx_min, rough_fx_max, rough_fz_min ! left/right/top boundaries of the inserted fault interface.
    real (kind=dp) :: xsource=-9.0d3,ysource=0.0d0,zsource=-6.0d3 ! hypocenter location for artificial nucleation.
    real (kind=dp) :: term=200.0d0
    real (kind=dp) :: time=0.0d0
    real (kind=dp) :: mat0(1,3), ksi, minDc, slipr_thres, ttheta=10.0d0, far_load_rate, far_norm_load_vel, load_slip_rate, pma, sliprmax
    real (kind=dp) :: init_norm ! initial effective normal stress on the fault, MPa.
    real (kind=dp) :: critt0 ! critical time for the nucleation to occur.
    ! Effective normal stress caps, Pa (negative = compressive). Read from
    ! model.txt (scripts/case.setup writes par.min_norm/par.max_norm); these
    ! defaults are the values that were literals in faulting.f90 before, so a
    ! model.txt predating them leaves every existing case unchanged.
    real (kind=dp) :: min_norm = -10.0d6, max_norm = -40.0d6
    ! ONE explicit switch, no gates: caps apply iff C_normal_stress_caps == 1.
    ! Not coupled to C_elastic, not coupled to rough_fault. OFF by default --
    ! most cases never need caps, and a case that does says so in its own
    ! user_defined_params.py. A hidden second condition is what made
    ! work/bp1002caps.sci run ten cycles believing caps were on when they
    ! were not (2026-08-15).
    integer (kind=4) :: C_normal_stress_caps = 0
    logical :: capsActive = .false.
    ! parameters for friction laws.
    real (kind=dp) :: fric_sw_fs,       fric_sw_fd,      fric_sw_D0, &
        fric_rsf_a,       fric_rsf_b,      fric_rsf_Dc, &
        fric_rsf_deltaa0, fric_rsf_vinix,  fric_rsf_viniz, &
        fric_rsf_r0,      fric_rsf_v0,     fric_rsf_fw, &
        fric_rsf_vw,      fric_rsf_deltavw0, fric_tp_a_th, &
        fric_tp_rouc,     fric_tp_lambda,  fric_tp_h, &
        fric_tp_a_hy,     fric_tp_deltaa_hy0, fric_ww, &
        fric_w,           fric_ini_sliprate, fric_tp_Tini, &
        fric_tp_pini
    
    ! parameters for along-fault pore fluid diffusion in bp8 (SEAS BP8, fluid injection in 3D).
    integer (kind=4) :: fluid_src = 0 ! 0: off, default; 1: Gaussian source (GS); 2: Peaceman well (PW).
    character (len=2) :: bp8tag = 'GS' ! benchmark tag written into bp8 output headers.
    character (len=10) :: runDate = '0000/00/00' ! run date, written into output headers.
    integer (kind=4) :: pfWell = 0    ! fault node index of the well cell.
    real (kind=dp) :: fluid_q0        ! total volume injection rate, m^3/s.
    real (kind=dp) :: fluid_toff      ! injection turn-off time, s.
    real (kind=dp) :: fluid_tend      ! final simulation time, s. bp8 exits when time >= fluid_tend.
    real (kind=dp) :: fluid_Lgauss    ! characteristic size of the Gaussian source, m.
    real (kind=dp) :: fluid_Lfwid     ! fault zone thickness, m.
    real (kind=dp) :: fluid_beta      ! pore and fluid compressibility, 1/Pa.
    real (kind=dp) :: fluid_phi       ! porosity.
    real (kind=dp) :: fluid_perm      ! permeability, m^2.
    real (kind=dp) :: fluid_eta       ! fluid viscosity, Pa s.
    real (kind=dp) :: fluid_alpha     ! hydraulic diffusivity k/(phi*beta*eta), m^2/s.
    real (kind=dp) :: fluid_Swell     ! volumetric well storage, m^3/Pa.
    real (kind=dp) :: fluid_rwell     ! well radius, m.
    real (kind=dp) :: fluid_WI        ! Peaceman well index, m^3/(Pa s).
    real (kind=dp) :: fluid_pwell = 0.0d0 ! well pressure, Pa.
    real (kind=dp) :: dtmax = 0.0d0   ! cap on the adaptive time step, s. 0 means no cap.
    ! par.time_integrator: 1 = the existing two-pass loop (default); 2 = adaptive
    ! Dormand-Prince RK5(4) (par.solver = 4, bp 5 and 7 only; rkStep in
    ! solveTimeLoopPETScDD.f90). par.tmax: stop at this simulated time, s; 0 = off.
    integer (kind=4) :: time_integrator = 1
    real (kind=dp) :: tmax = 0.0d0
    ! RK45 tolerances and controller constants: user parameters, no compiled value.
    ! The defaults live in scripts/defaultParameters.py only (rk_rtol 1e-7,
    ! rk_atol_slip 1e-10, rk_atol_state 1e-7, rk_safety 0.8), calibrated on a
    ! spring-slider cycle and on test.bp5.qdc.2000 (see the comments there).
    ! Error norm: max over owned fault pairs and components
    ! of |err| / (atol + rk_rtol*max(|y_n|,|y_n+1|)), atol by class.
    ! par.rk_rtol, par.rk_atol_slip (m, split-node displacement), par.rk_atol_state
    ! (ln(V0*theta/Dc) for the aging law, psi for the slip law), par.rk_safety: read
    ! from model.txt when time_integrator = 2. -1 = not set: there is no compiled
    ! default, read_input.f90 stops (510) when a line is missing (rule 2).
    real (kind=dp) :: rk_rtol = -1.0d0, rk_atol_slip = -1.0d0, rk_atol_state = -1.0d0, rk_safety = -1.0d0
    ! Limits of the step-size change per attempt (Hairer, Norsett & Wanner 1993, II.4).
    real (kind=dp), parameter :: RK45_FAC_MIN = 0.2d0, RK45_FAC_MAX = 5.0d0
    ! 0: a non-compressive effective normal stress stops the run (508), as always.
    ! 1: an RK45 trial stage is being evaluated; check_effective_normal sets 2
    ! instead of stopping, and rkStep rejects the attempt and shrinks the step.
    integer (kind=4) :: rkTrialFlag = 0
    ! Optional heterogeneous shear modulus, read from input/mat_het.txt when
    ! that file exists (scripts/case.setup writes it iff par.mat_het is set).
    ! Inside the box |x| <= mat_het_box(1), |y| <= mat_het_box(2),
    ! |z| <= mat_het_box(3):
    !   mu = mu0 + amp*cos(2 pi x/lx)*cos(2 pi (|z| + z0)/lz),
    ! with mu0 = rou*vs**2 from model.txt; outside, mu = mu0. Density and
    ! Poisson's ratio stay uniform (vp/vs is kept). See shear_modulus_at.
    integer (kind=4) :: mat_het = 0
    real (kind=dp) :: mat_het_amp = 0.0d0, mat_het_lx = 1.0d0, mat_het_lz = 1.0d0, &
        mat_het_z0 = 0.0d0, mat_het_box(3) = 0.0d0
    ! Prakash-Clifton relaxation distance for the normal-stress state variable, m.
    !   0.0 : default. No state; strength uses the instantaneous effective
    !         normal stress. This is the zero-relaxation-distance limit and what
    !         SEAS BP8 eq. (10) requires.
    !  > 0  : relax the normal-stress state over this slip distance.
    real (kind=dp) :: fric_pc_L = 0.0d0
    real (kind=dp), allocatable :: pf(:), pfWt(:) ! pore pressure change, Pa; source weights.
    ! Finite-volume cell fractions for nodes on the boundary of Omega_f: 1/2 on
    ! an edge, so a corner node carries pfFx*pfFz = 1/4 of a dx^2 cell. Without
    ! them every node carries a full cell and Omega_f is effectively (N*dx)^2
    ! rather than (2*l_f)^2 -- 850 m instead of 800 m at dx = 50.
    real (kind=dp), allocatable :: pfFx(:), pfFz(:)
    integer (kind=4), allocatable :: pfActive(:)  ! 1 if the fault node is inside Omega_f.
    ! par.solver = 3 only; never set by solver 1 or 2. While ddActive, every
    ! rank holds its own block of the mesh only: numnp, numel, neq and the
    ! node/element arrays are that block's (ddGlobal keeps numnp, numel, neq
    ! of the whole mesh), meshgen covers grid lines ddBox(1,d)..ddBox(2,d)
    ! along x, y, z (d = 1, 2, 3), and faulting skips the fault nodes this
    ! rank does not own (fltMine(i,ift) false). ddFlt(1:2,d,ift) are the grid
    ! lines that bound fault ift's node rectangle; a fault node keeps its
    ! whole-mesh index i on every rank.
    logical :: ddActive = .false.
    logical, allocatable :: fltMine(:,:)
    integer (kind=4) :: ddBox(2,3), ddGlobal(3)
    integer (kind=4), allocatable :: ddFlt(:,:,:)

    ! Section 4.3 of SEAS BP8: slip, shear stress and pore pressure recorded
    ! along the two cross-section lines through the injection point, at a
    ! subsampled set of time steps.
    integer (kind=4) :: nProfStrike = 0, nProfDepth = 0 ! nodes on each line.
    integer (kind=4) :: nProfRec = 0     ! records written so far.
    integer (kind=4) :: nProfMax = 0     ! capacity.
    integer (kind=4) :: nProfSkip = 1    ! record every nProfSkip-th step.
    integer (kind=4), allocatable :: idProfStrike(:), idProfDepth(:) ! fault node ids.
    real (kind=dp), allocatable :: xProfStrike(:), xProfDepth(:)     ! coordinates, m.
    real (kind=dp), allocatable :: profTime(:), profVmax(:)
    ! (record, node) for each quantity on each line.
    real (kind=dp), allocatable :: profS2s(:,:), profS3s(:,:), profT2s(:,:), profT3s(:,:), profPs(:,:)
    real (kind=dp), allocatable :: profS2d(:,:), profS3d(:,:), profT2d(:,:), profT3d(:,:), profPd(:,:)

    ! parameters for nucleation in bp7.
    real (kind=dp) :: nucx  = -50,      nucz = -50 ! hypocenter x and z coordinates in m.
    real (kind=dp) :: nucdtao0 = 1.75d6             ! max amplitude of nucleation stress perturbation in Pa. 
    real (kind=dp) :: nucr  = 150.0d0           ! radius of the nucleation stress perturbation 
    real (kind=dp) :: nuct  = 1.0d0             ! duration of the nucleation stress perturbation.
    
    !Parameters for AZTEC
    integer (kind=4) ::dimestimate, AZTEC_OPTIONS, minneq,maxneq, N_update
    real (kind=dp), allocatable :: val(:)
    integer (kind=4), allocatable :: bindx(:), update(:)
    real (kind=dp) :: azmaxiter, aztol
    !AZTEC_OPTIONS == 1: default setup
    !AZTEC_OPTIONS == 2: options(AZ_max_iter) = 2000; options(AZ_output) = AZ_last; params(AZ_tol) = 1.0d-8
    !        params(AZ_drop) = 0.0d0; options(AZ_solver) = AZ_gmres; options(AZ_precond) = AZ_dom_decomp
    !        options(AZ_subdomain_solve) = AZ_ilu; params(AZ_ilut_fill) = 0;
    !AZTEC_OPTIONS == 3: 

contains

    ! Shear modulus, Pa, at (xc, yc, zc) in m (z negative down). Used for the
    ! element stiffness (meshgen) and for the fault's radiation damping and
    ! moment rate (faulting), so both use this one function. mu may vary in
    ! space: each caller gets the value at the point it passes in.
    function shear_modulus_at(xc, yc, zc) result(mu)
        real (kind=dp), intent(in) :: xc, yc, zc
        real (kind=dp) :: mu
        real (kind=dp), parameter :: twopi = 6.283185307179586d0
        mu = mat0(1,3)*mat0(1,2)**2
        if (mat_het == 1) then
            if (abs(xc) <= mat_het_box(1) .and. abs(yc) <= mat_het_box(2) &
                .and. abs(zc) <= mat_het_box(3)) then
                mu = mu + mat_het_amp*cos(twopi*xc/mat_het_lx) &
                    *cos(twopi*(abs(zc) + mat_het_z0)/mat_het_lz)
            endif
        endif
    end function shear_modulus_at

end MODULE globalvar
