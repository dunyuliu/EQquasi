! #0 set_io_dirs ---------------------------------------------------------
subroutine set_io_dirs
    ! The solver reads from input/ and writes to scratch/, both required.
    !
    ! A case laid out by create.newcase runs the solver at the case root, with
    ! every input in input/ and every output in scratch/. The output goes to
    ! scratch/ so that a cycle which is killed cannot leave half-written files
    ! among the inputs, which is what used to happen and made "delete the
    ! leftovers" impossible to do in one safe command.
    !
    ! Neither is optional and there is no fallback to bare filenames. A
    ! fallback would let the solver run in a directory that is not a case,
    ! silently write its output wherever it happened to be, and produce a
    ! result nobody could trace back to inputs -- the silent degradation
    ! PROJECT_RULES rule 2 exists to forbid. Run it through run.sh.
    use globalvar
    implicit none
    logical :: ok, haveOne
    integer (kind = 4) :: k
    character (len = 40) :: required(4)

    ! Every input the solver opens unconditionally. Checked here, together,
    ! rather than letting each open() fail on its own: a missing file reported
    ! by name at startup is one fix, whereas the same file discovered halfway
    ! through setup is a Fortran runtime error with a unit number.
    required(1) = 'input/model.txt'
    required(2) = 'input/stations.txt'
    required(3) = 'input/on_fault_vars_input.nc'
    required(4) = 'scratch/currentcycle.txt'

    ok = .true.
    do k = 1, 4
        inquire(file = trim(required(k)), exist = haveOne)
        if (.not. haveOne) ok = .false.
    enddo

    if (.not. ok) then
        write(*,*) '====================================================='
        write(*,*) '= EQquasi must be run from a prepared case          ='
        write(*,*) '=                                                   ='
        do k = 1, 4
            inquire(file = trim(required(k)), exist = haveOne)
            if (haveOne) then
                write(*,*) '=   found   : ', trim(required(k))
            else
                write(*,*) '=   MISSING : ', trim(required(k))
            endif
        enddo
        write(*,*) '=                                                   ='
        write(*,*) '= It reads input/ and writes scratch/, and runs     ='
        write(*,*) '= nowhere else -- no fallback to the current        ='
        write(*,*) '= directory, which would put results somewhere no   ='
        write(*,*) '= one could trace back to inputs.                   ='
        write(*,*) '=                                                   ='
        write(*,*) '= Run through run.sh, which stages both. To build a ='
        write(*,*) '= case: create.newcase <dir> <compset>, edit        ='
        write(*,*) '= user_defined_params.py, then ./case.setup         ='
        write(*,*) '====================================================='
        stop 6
    endif

    inputDir = 'input/'
    outDir   = 'scratch/'

end subroutine set_io_dirs

subroutine readcurrentcycle

    use globalvar
    implicit none
    
    open(1,file = trim(outDir)//'currentcycle.txt', form = 'formatted', status = 'old')
    read(1,*) icstart
    close(1)

end subroutine readcurrentcycle

! #2 readmodelgeometry -------------------------------------------------
subroutine readmodel
! This subroutine is read information from FE_global.txt
    use globalvar
    implicit none
    character (len=13), parameter :: rkKey(4) = (/ 'rk_rtol      ', 'rk_atol_slip ', 'rk_atol_state', 'rk_safety    ' /)
    real (kind = dp) :: rkVal(4) = -1.0d0
    integer (kind = 4) :: irk
    include 'mpif.h'

    character (len = 50) :: fileName
    real (kind = dp) :: vpmax
    logical::file_exists
    integer (kind = 4) :: ios
    integer (kind = 4) :: ift
    logical :: fltGeomFromFile
    character (len = 256) :: capsLine
    integer (kind = 4) :: iosCaps
    real (kind = dp) :: capsTmp1, capsTmp2, capsTmp3, capsTmp4, capsTmp5

    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"model.txt", EXIST=file_exists)
        !write(*,*) 'Checking FE_Model_Geometry.txt by the master procs', me
        if (.not. file_exists) then
            write(*,*) 'model.txt is required but missing ...'
        endif 
    endif 
    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"model.txt", EXIST=file_exists)
        if (.not. file_exists) then
            write(*,*) 'model.txt is still missing, so exiting EQdyna'
            stop
        endif 
    endif     
    
    open(unit = 1002, file = trim(inputDir)//'model.txt', form = 'formatted', status = 'old')
        read(1002,*) xmin, xmax
        read(1002,*) ymin, ymax
        read(1002,*) zmin, zmax
        read(1002,*) xminc, xmaxc, zminc ! creeping zone boundaries.
        read(1002,*) dis4uniF, dis4uniB
        read(1002,*) rat
        read(1002,*) dx 
        read(1002,*) mat0(1,1), mat0(1,2), mat0(1,3)
        read(1002,*) rough_fault
        read(1002,*) C_elastic
        read(1002,*) friclaw
        read(1002,*) ntotft ! 10
        read(1002,*) bp
        read(1002,*) ksi, minDc
        read(1002,*) slipr_thres
        read(1002,*) far_load_rate
        read(1002,*) far_norm_load_vel
        read(1002,*) load_slip_rate
        read(1002,*) init_norm
        read(1002,*) sol_op
        read(1002,*) AZTEC_OPTIONS
        read(1002,*) azmaxiter
        read(1002,*) aztol
        read(1002,*) nt_output_stress
        read(1002,*) eqquasi_mode
        read(1002,*) nstep
        ! Appended for bp8 (SEAS BP8, fluid injection in 3D). Read with iostat so
        ! that a model.txt written by an older case.setup still loads; the
        ! defaults in globalvar then leave fluid_src == 0, i.e. no fluid.
        read(1002,*,iostat=ios) fluid_src
        if (ios == 0) then
            read(1002,*) fluid_q0, fluid_toff, fluid_tend
            read(1002,*) fluid_Lgauss, fluid_Lfwid
            read(1002,*) fluid_beta, fluid_phi, fluid_perm, fluid_eta
            read(1002,*) fluid_Swell, fluid_rwell
            read(1002,*) dtmax
            read(1002,*,iostat=ios) fric_pc_L
        endif
        ! Effective normal stress caps, Pa (rule 4: appended scalar sitting
        ! BEFORE the optional faultgeom block, so absence must be detected
        ! without consuming the next record). A list-directed
        ! read(1002,*) here was wrong twice over: on a pre-caps model.txt
        ! whose next line is faultgeom it swallowed fault 1's geometry --
        ! data/bp1002's file yielded min_norm=-60000, max_norm=2500 Pa
        ! and desynchronised the whole geometry loop -- and its iostat
        ! fallback masked malformed lines as if they were absent. Read the
        ! line whole instead: three numbers parse -> it is faultgeom, put it
        ! back; exactly two -> caps; anything else non-empty -> stop loudly.
        min_norm = -10.0d6
        max_norm = -40.0d6
        read(1002,'(A)',iostat=ios) capsLine
        if (ios == 0) then
            read(capsLine,*,iostat=iosCaps) capsTmp1, capsTmp2, capsTmp3, &
                capsTmp4, capsTmp5
            if (iosCaps == 0) then
                backspace(1002)          ! five numbers: faultgeom, not ours
            else
            read(capsLine,*,iostat=iosCaps) capsTmp1, capsTmp2, capsTmp3
            if (iosCaps == 0) then
                ! three numbers: caps plus the enforce flag.
                min_norm = capsTmp1
                max_norm = capsTmp2
                C_normal_stress_caps = int(capsTmp3 + 0.5d0)
            else
                read(capsLine,*,iostat=iosCaps) capsTmp1, capsTmp2
                if (iosCaps == 0) then
                    ! Two numbers: a model.txt written before the flag
                    ! existed. Values load, caps stay OFF -- and the run
                    ! says so below, because a case that believed caps were
                    ! on when they were not cost ten cycles once.
                    min_norm = capsTmp1
                    max_norm = capsTmp2
                else
                    write(*,*) 'model.txt: expected the two normal-stress'
                    write(*,*) 'caps (min_norm max_norm, Pa) or the faultgeom'
                    write(*,*) 'block, got: ', trim(capsLine)
                    stop 8
                endif
            endif
            endif
        endif
        ! x/z cell growth ratio outside the fault box (1.21). One number on its
        ! own line, after the caps and before faultgeom; a model.txt written
        ! before 1.21 has no such line and keeps ratxz = 1 (uniform). Read the
        ! line whole, as for the caps: two or more numbers -> it is faultgeom,
        ! put it back; one number -> ratxz; anything else non-empty -> stop.
        ratxz = 1.0d0
        read(1002,'(A)',iostat=ios) capsLine
        if (ios == 0) then
            read(capsLine,*,iostat=iosCaps) capsTmp1, capsTmp2
            if (iosCaps == 0) then
                backspace(1002)
            else
                read(capsLine,*,iostat=iosCaps) capsTmp1
                if (iosCaps == 0) then
                    ratxz = capsTmp1
                elseif (len_trim(capsLine) > 0) then
                    write(*,*) 'model.txt: expected enlarging_ratio_xz (one number)'
                    write(*,*) 'or the faultgeom block, got: ', trim(capsLine)
                    stop 11
                endif
            endif
        endif
        if (ratxz < 1.0d0) then
            write(*,*) 'model.txt: enlarging_ratio_xz must be >= 1, got ', ratxz
            stop 11
        endif
        ! Lapusta et al. (2000) per-node time-step factor (1.23). A KEYWORD
        ! line, 'xi_gamma <value>', after enlarging_ratio_xz and before
        ! faultgeom: counting numbers cannot tell another bare scalar from
        ! the one above. Absent (a model.txt from before 1.23, or the next
        ! record is faultgeom) -> put the line back, xi_gamma stays 0 = off.
        xi_gamma = 0.0d0
        read(1002,'(A)',iostat=ios) capsLine
        if (ios == 0) then
            if (index(adjustl(capsLine), 'xi_gamma') == 1) then
                capsLine = adjustl(capsLine)
                read(capsLine(9:),*,iostat=iosCaps) xi_gamma
                ! .not.(>= 0) also rejects NaN, which fails every comparison and
                ! would otherwise pass "< 0" and then turn the feature off at
                ! "xi_gamma > 0" without a word. Huge values are caught too.
                if (iosCaps /= 0 .or. .not. (xi_gamma >= 0.0d0 .and. xi_gamma <= 1.0d6)) then
                    write(*,*) 'model.txt: expected "xi_gamma <finite value >= 0>", got: ', trim(capsLine)
                    stop 13
                endif
            else
                backspace(1002)
            endif
        endif
        ! Mid-cycle checkpoint interval (1.25, issue 272). KEYWORD line
        ! 'checkpoint_every <N>' after xi_gamma and before faultgeom; absent
        ! -> put the line back, 0 = off. Written by case.setup only when N > 0.
        checkpoint_every = 0
        read(1002,'(A)',iostat=ios) capsLine
        if (ios == 0) then
            if (index(adjustl(capsLine), 'checkpoint_every') == 1) then
                capsLine = adjustl(capsLine)
                read(capsLine(17:),*,iostat=iosCaps) checkpoint_every
                if (iosCaps /= 0 .or. checkpoint_every < 0) then
                    write(*,*) 'model.txt: expected "checkpoint_every <integer >= 0>", got: ', trim(capsLine)
                    stop 14
                endif
            else
                backspace(1002)
            endif
        endif
        ! Time integrator and final time. Two KEYWORD lines,
        ! 'time_integrator <1|2>' and 'tmax <seconds>', after xi_gamma and
        ! before faultgeom, read the same way: absent (an older model.txt) ->
        ! put the line back; time_integrator stays 1 and tmax 0 = off.
        time_integrator = 1
        read(1002,'(A)',iostat=ios) capsLine
        if (ios == 0) then
            if (index(adjustl(capsLine), 'time_integrator') == 1) then
                capsLine = adjustl(capsLine)
                read(capsLine(16:),*,iostat=iosCaps) time_integrator
                if (iosCaps /= 0 .or. (time_integrator /= 1 .and. time_integrator /= 2)) then
                    write(*,*) 'model.txt: par.time_integrator must be 1 (existing loop) or 2 (RK45), got: ', trim(capsLine)
                    stop 510
                endif
            else
                backspace(1002)
            endif
        endif
        tmax = 0.0d0
        read(1002,'(A)',iostat=ios) capsLine
        if (ios == 0) then
            if (index(adjustl(capsLine), 'tmax') == 1) then
                capsLine = adjustl(capsLine)
                read(capsLine(5:),*,iostat=iosCaps) tmax
                ! .not.(>= 0) also rejects NaN; huge() rejects Inf.
                if (iosCaps /= 0 .or. .not. (tmax >= 0.0d0 .and. tmax < huge(1.0d0))) then
                    write(*,*) 'model.txt: expected "tmax <finite seconds >= 0>" (0 = off), got: ', trim(capsLine)
                    stop 510
                endif
            else
                backspace(1002)
            endif
        endif
        ! RK45 tolerances and safety factor (1.26). Four KEYWORD lines after tmax,
        ! in this order, written by case.setup when time_integrator = 2 and
        ! required then: the solver holds no tolerance of its own (rule 2).
        do irk = 1, 4
            read(1002,'(A)',iostat=ios) capsLine
            if (ios /= 0) exit
            capsLine = adjustl(capsLine)
            if (index(capsLine, trim(rkKey(irk))//' ') /= 1) then
                backspace(1002)
                exit
            endif
            read(capsLine(len_trim(rkKey(irk))+1:),*,iostat=iosCaps) rkVal(irk)
            if (iosCaps /= 0 .or. .not. (rkVal(irk) > 0.0d0 .and. rkVal(irk) < huge(1.0d0))) then
                write(*,*) 'model.txt: expected "', trim(rkKey(irk)), ' <finite value > 0>", got: ', trim(capsLine)
                stop 510
            endif
        enddo
        rk_rtol = rkVal(1)
        rk_atol_slip = rkVal(2)
        rk_atol_state = rkVal(3)
        rk_safety = rkVal(4)
        if (time_integrator == 2 .and. (minval(rkVal) <= 0.0d0 .or. rk_safety > 1.0d0)) then
            write(*,*) 'model.txt: par.time_integrator = 2 needs the lines rk_rtol, rk_atol_slip,'
            write(*,*) 'rk_atol_state, rk_safety after tmax, each > 0 and rk_safety <= 1; got ', rkVal
            write(*,*) 'There is no built-in tolerance. Rerun case.setup.'
            stop 510
        endif
        ! Optional per-fault geometry block, one line per fault:
        !   xlo xhi ycoor zlo zhi   (meters)
        ! Appended after the bp8 block and read with iostat so a model.txt
        ! from before this existed -- which leaves the file positioned past
        ! EOF already once the reads above start failing -- still loads:
        ! every fault falls back to the single domain-derived box below.
        allocate(fltxyz(2,4,ntotft))
        fltGeomFromFile = .true.
        do ift = 1, ntotft
            read(1002,*,iostat=ios) fltxyz(1,1,ift), fltxyz(2,1,ift), fltxyz(1,2,ift), &
                                     fltxyz(1,3,ift), fltxyz(2,3,ift)
            if (ios /= 0) then
                fltGeomFromFile = .false.
                exit
            endif
            fltxyz(2,2,ift) = fltxyz(1,2,ift) ! degenerate box: one y-plane per fault
            fltxyz(1,4,ift) = 270.0d0/180.0d0*pi
            fltxyz(2,4,ift) = 90.0d0/180.0d0*pi
        enddo
    ! One explicit switch. No C_elastic gate, no rough_fault coupling.
    capsActive = (C_normal_stress_caps == 1)
    if (me == 0 .and. xi_gamma > 0.0d0) write(*,'(X,A,F6.3,A,F6.3,A)') &
        '= time step: Lapusta et al. (2000) per-node xi, gamma = ', xi_gamma, ', cap ', ksi, ' ='
    if (me == 0 .and. time_integrator == 2) write(*,'(X,A,4ES10.3,A)') &
        '= time integrator: 2, adaptive RK45 (Dormand-Prince 5(4)); rk_rtol, rk_atol_slip, rk_atol_state, rk_safety = ', &
        rk_rtol, rk_atol_slip, rk_atol_state, rk_safety, ' ='
    if (me == 0 .and. tmax > 0.0d0) write(*,'(X,A,ES15.7,A)') &
        '= the run stops at par.tmax = ', tmax, ' s ='
    if (me == 0 .and. ratxz /= 1.0d0) write(*,'(X,A,F6.3,A)') &
        '= x/z cells grow by ', ratxz, ' per step outside the fault box ='
    ! Always state it: the only way to know caps are on is to be told.
    if (me == 0) then
        if (capsActive) then
            write(*,*) '= normal-stress caps ON  (C_normal_stress_caps = 1) ='
            write(*,*) '=   min_norm, max_norm (Pa) =', min_norm, max_norm
        else
            write(*,*) '= normal-stress caps OFF (C_normal_stress_caps = 0) ='
        endif
    endif

    close(1002)

    ! Optional heterogeneous shear modulus (see shear_modulus_at in
    ! globalvar). Its own file, not more appended model.txt lines: absent
    ! means uniform, and no older case can misread it.
    INQUIRE(FILE=trim(inputDir)//"mat_het.txt", EXIST=file_exists)
    if (file_exists) then
        open(unit = 1009, file = trim(inputDir)//'mat_het.txt', form = 'formatted', status = 'old')
        read(1009,*) mat_het_amp, mat_het_lx, mat_het_lz, mat_het_z0
        read(1009,*) mat_het_box(1), mat_het_box(2), mat_het_box(3)
        close(1009)
        if (mat_het_lx <= 0.0d0 .or. mat_het_lz <= 0.0d0) then
            if (me == 0) write(*,*) 'mat_het.txt: wavelengths must be > 0, got ', mat_het_lx, mat_het_lz
            stop 'Stopped'
        endif
        if (abs(mat_het_amp) >= mat0(1,3)*mat0(1,2)**2) then
            if (me == 0) write(*,*) 'mat_het.txt: |amp| must be < mu0 so mu stays positive.'
            stop 'Stopped'
        endif
        mat_het = 1
        if (me == 0) then
            write(*,*) '= Heterogeneous shear modulus (mat_het.txt):'
            write(*,*) '=   amp, lx, lz, z0 =', mat_het_amp, mat_het_lx, mat_het_lz, mat_het_z0
            write(*,*) '=   box |x|,|y|,|z| <=', mat_het_box
        endif
    endif
    
    ! The rate-and-state box must lie inside the model. A bare `stop` here
    ! printed nothing at all, which is the least useful thing a guard can do:
    ! the run ends with no message, no code, and no indication that the
    ! geometry was rejected rather than the solver failing.
    if (xminc < xmin .or. xmaxc > xmax .or. zminc < zmin) then
        write(*,*) '====================================================='
        write(*,*) '= The rate-and-state box falls outside the model.   ='
        write(*,*) '=   xminc, xmin =', xminc, xmin
        write(*,*) '=   xmaxc, xmax =', xmaxc, xmax
        write(*,*) '=   zminc, zmin =', zminc, zmin
        write(*,*) '= Fix par.xminc/xmaxc/zminc, or the model bounds,   ='
        write(*,*) '= in user_defined_params.py and rerun case.setup.   ='
        write(*,*) '====================================================='
        stop 4
    endif
    !ccosphi=coheplas*dcos(atan(bulk))
    !sinphi=dsin(atan(bulk))
    !nstep=idnint(term/dt)
    !rdampk=rdampk*dt    
    !tv = 2.0d0*dx/3464.0d0
    
    allocate(nonfs(ntotft))
    allocate(nftnd(ntotft))

    if (rough_fault == 1) then
        call read_fault_rough_geometry
        fileName = 'roughness.nc'
        call netcdf_write_roughness(fileName)
    endif

    ! Per-fault bounding box (x/z extent, y position, dip). If model.txt
    ! carried the optional per-fault geometry block it is already filled
    ! above; otherwise every fault is given the same domain-derived box: a
    ! same-shaped loop for ift = 1..ntotft rather than a single-fault
    ! assignment, so ntotft > 1 exercises the identical statements ntotft == 1
    ! does.
    if (.not. fltGeomFromFile) then
        do ift = 1, ntotft
            fltxyz(1,1,ift)=xmin
            fltxyz(2,1,ift)=xmax
            fltxyz(1,2,ift)=0.0d0
            fltxyz(2,2,ift)=0.0d0
            fltxyz(1,3,ift)=zmin
            fltxyz(2,3,ift)=zmax
            fltxyz(1,4,ift)=270.0d0/180.0d0*pi
            fltxyz(2,4,ift)=90.0d0/180.0d0*pi
        enddo
    endif

    ! CFL on the fastest P wave in the model: with mat_het, mu reaches
    ! mu0 + |amp|, and vp scales with sqrt(mu) (vp/vs is kept).
    vpmax = mat0(1,1)
    if (mat_het == 1) vpmax = mat0(1,1)*sqrt((mat0(1,3)*mat0(1,2)**2 + abs(mat_het_amp))/(mat0(1,3)*mat0(1,2)**2))
    dt = min(0.5d0*dx/vpmax, 0.5d0*400.0d0/vpmax) ! minimum time step size based on CFL criteria with alpha = 0.5.
    dymax = min(12.0d0*dx, 3.0d3) ! The coarsest element size near ymax/ymin in m.
    
    ! Mode 2 (quasi-static phase of fdc) runs until the next rupture, i.e.
    ! until exitCriteria sets stoptag; nstep is only a safety cap. It is at
    ! least 30000, the cap this used to hardcode, and a larger par.nstep
    ! raises it: a cycle that has not ruptured by step 30000 used to end
    ! there and hand a non-rupture state to the dynamic code.
    if (eqquasi_mode == 2) then
        nstep = max(nstep, 30000)
    endif
    
    !...time hostories output steps
    nplpts = 0    !initialize number of time history plot
    if (nhplt > 0) then
        nplpts = int(nstep/nhplt) + 2
    endif

    
    
end subroutine readmodel

! #5 readfric --------------------------------------------------------
subroutine readfric
! This subroutine is read information from FE_Material.txt
    use globalvar
    implicit none
    include 'mpif.h'

    logical::file_exists
    integer(kind=4):: i, j 
    
    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"fric.txt", EXIST=file_exists)
        !write(*,*) 'Checking FE_Fric.txt by the master procs', me
        if (.not. file_exists) then
            write(*,*) 'fric.txt is required but missing ...'
        endif 
    endif 
    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"fric.txt", EXIST=file_exists)
        if (.not. file_exists) then
            write(*,*) 'fric.txt is still missing, so exiting EQdyna'
            stop
        endif 
    endif     
    
    open(unit = 1005, file = trim(inputDir)//'fric.txt', form = 'formatted', status = 'old')
    if (friclaw == 1) then ! slip-weakening
        read(1005,*) fric_sw_fs
        read(1005,*) fric_sw_fd
        read(1005,*) fric_sw_D0
    endif 
    if (friclaw == 3) then ! aging law
        do i = 1, 4
            read(1005,*)
        enddo
        read(1005,*) fric_rsf_a
        read(1005,*) fric_rsf_deltaa0
        read(1005,*) fric_rsf_b
        read(1005,*) fric_rsf_Dc
        read(1005,*) fric_rsf_r0
        read(1005,*) fric_rsf_v0
        read(1005,*)
        read(1005,*) fric_rsf_vinix    
        read(1005,*) fric_rsf_viniz    
    endif     
    if (friclaw == 4) then ! strong-rate weakening
        do i = 1, 4
            read(1005,*)
        enddo
        read(1005,*) fric_rsf_a
        read(1005,*) fric_rsf_deltaa0
        read(1005,*) fric_rsf_b
        read(1005,*) fric_rsf_Dc
        read(1005,*) fric_rsf_r0
        read(1005,*) fric_rsf_v0
        read(1005,*)
        read(1005,*) fric_rsf_vinix    
        read(1005,*) fric_rsf_viniz    
        read(1005,*)
        read(1005,*) fric_rsf_fw
        read(1005,*) fric_rsf_vw
        read(1005,*) fric_rsf_deltavw0    
    endif         
    if (friclaw == 5) then ! strong-rate weakening + termop
        do i = 1, 4
            read(1005,*)
        enddo
        read(1005,*) fric_rsf_a
        read(1005,*) fric_rsf_deltaa0
        read(1005,*) fric_rsf_b
        read(1005,*) fric_rsf_Dc
        read(1005,*) fric_rsf_r0
        read(1005,*) fric_rsf_v0
        read(1005,*)
        read(1005,*) fric_rsf_vinix    
        read(1005,*) fric_rsf_viniz    
        read(1005,*)
        read(1005,*) fric_rsf_fw
        read(1005,*) fric_rsf_vw
        read(1005,*) fric_rsf_deltavw0        
        read(1005,*)
        read(1005,*) fric_tp_a_th
        read(1005,*) fric_tp_rouc
        read(1005,*) fric_tp_lambda
        read(1005,*) fric_tp_h
        read(1005,*) fric_tp_a_hy
        read(1005,*) fric_tp_deltaa_hy0
        read(1005,*) fric_ww
        read(1005,*) fric_w
        read(1005,*) 
        read(1005,*) fric_ini_sliprate
        read(1005,*) fric_tp_Tini
        read(1005,*) fric_tp_pini
        ! read(1005,*) dxtp
        ! read(1005,*) tpw
    endif     
    close(1005)
end subroutine readfric
! #6 readstations --------------------------------------------------------
subroutine readstations1
! This subroutine is read information from stations.txt
    use globalvar
    implicit none
    include 'mpif.h'

    logical::file_exists
    integer(kind=4):: i, j 
    
    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"stations.txt", EXIST=file_exists)
        !write(*,*) 'Checking stations.txt by the master procs', me
        if (.not. file_exists) then
            write(*,*) 'stations.txt is required but missing ...'
        endif 
    endif 
    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"stations.txt", EXIST=file_exists)
        if (.not. file_exists) then
            write(*,*) 'stations.txt is still missing, so exiting EQdyna'
            stop
        endif 
    endif     
    
    open(unit = 1006, file = trim(inputDir)//'stations.txt', form = 'formatted', status = 'old')
        read(1006,*) n4nds
        read(1006,*) (nonfs(i), i = 1, ntotft)
        !write(*,*) 'n4nds,nonfs',n4nds, (nonfs(i), i = 1, ntotft), me
    close(1006)
end subroutine readstations1
! #7 readstations2 --------------------------------------------------------
subroutine readstations2
! This subroutine is read information from stations.txt
    use globalvar
    implicit none
    include 'mpif.h'

    logical::file_exists
    integer(kind=4):: i, j 
    
    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"stations.txt", EXIST=file_exists)
        !write(*,*) 'Checking stations.txt by the master procs', me
        if (.not. file_exists) then
            write(*,*) 'stations.txt is required but missing ...'
        endif 
    endif 
    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"stations.txt", EXIST=file_exists)
        if (.not. file_exists) then
            write(*,*) 'stations.txt is still missing, so exiting EQdyna'
            stop
        endif 
    endif     
    
    open(unit = 1006, file = trim(inputDir)//'stations.txt', form = 'formatted', status = 'old')
        read(1006,*) 
        read(1006,*) 
        read(1006,*)
        do i = 1, ntotft
            do j = 1, nonfs(i)
                read(1006,*) xonfs(1,j,i), xonfs(2,j,i)
                !write(*,*) xonfs(1,j,i), xonfs(2,j,i)
            enddo 
            read(1006,*)
        enddo
        do i = 1, n4nds
            read(1006,*) x4nds(1,i), x4nds(2,i), x4nds(3,i)
            !write(*,*) x4nds(1,i), x4nds(2,i), x4nds(3,i)
        enddo 
    close(1006)
    
    xonfs=xonfs*1000.0d0  !convert from km to m
    x4nds=x4nds*1000.0d0        
        
end subroutine readstations2

! #8 read_rough_geometry ------------------------------------------------
subroutine read_fault_rough_geometry
! This subroutine is read information from FE_Fault_Rough_Geometry.txt
    use globalvar
    implicit none
    include 'mpif.h'

    logical :: file_exists
    integer (kind = 4) :: i, j, i1, j1, nnx1, nnz1, itmp
    real (kind = dp), allocatable, dimension(:,:) :: rough_geo_tmp
    real (kind=dp)::n1Tmp,n2Tmp
    
    if (me == 0) then 
        INQUIRE(FILE=trim(inputDir)//"bFault_Rough_Geometry.txt", EXIST=file_exists)
        if (.not. file_exists) then
            write(*,*) 'bFault_Rough_Geometry.txt is missing, so exiting EQquasi'
            stop
        endif 
    endif     
    
    open(unit = 1008, file = trim(inputDir)//'bFault_Rough_Geometry.txt', form = 'formatted', status = 'old')
        read(1008,*) n1Tmp, n2Tmp ! nums of grids along strike by dip, and nums of grids to pick a data point.
        read(1008,*) dxtmp, rough_fx_min, rough_fz_min 
    close(1008)
    nnx = int(n1Tmp)
    nnz = int(n2Tmp)
    rough_fx_max = (nnx - 1)*dxtmp + rough_fx_min
    
    write(*,*) 'nnx, nnz, rough_fx_max, rough_fx_min = ', nnx, nnz, rough_fx_max, rough_fx_min
    allocate(rough_geo(3,nnx*nnz))
    
    open(unit = 1008, file = trim(inputDir)//'bFault_Rough_Geometry.txt', form = 'formatted', status = 'old')
        read(1008,*)
        read(1008,*)
        do i = 1, nnx*nnz 
            read(1008,*) rough_geo(1,i), rough_geo(2,i), rough_geo(3,i)
        enddo
    close(1008)
        
end subroutine read_fault_rough_geometry
