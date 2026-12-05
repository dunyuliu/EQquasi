! netcdf_io reads and writes out arrays into netcdf format.
! A Fortran example code is shown here https://www.unidata.ucar.edu/software/netcdf/examples/programs/sfc_pres_temp_wr.f90
! A companion exmaple code to read the data written by sfc_pres_temp_wr.f90 could be found via 
! https://www.unidata.ucar.edu/software/netcdf/examples/programs/sfc_pres_temp_rd.f90.
! Note that if a 6 X 12 data on a lat-lon grid is to be created, the variable array should be in 
! this format - on_fault_vars(lon, lat). 
! In our cases, lat = z/dip and lon = x/strike. So, on_fault_vars should be on_fault_vars(nx,nz)

! subroutines contained in this file includes: 
! - #1: netcdf_write
! - #2: netcdf_write_on_fault
! - #3: netcdf_write_roughness
! - #4: netcdf_read_on_fault
! - #5: netcdf_read_on_fault_restart
! - #A1: check

! ---------------------------------------------------------------------
! #6 / #7: mid-cycle checkpoint (par.checkpoint_every, issue 272).
! One walk (ckp_walk) lists every saved array and every checked attribute;
! mode 1 defines, mode 2 writes, mode 3 reads and compares, so the writer
! and the reader cannot drift apart. Rank 0 only (par.solver 1 and 2 keep
! the whole model there).
! ---------------------------------------------------------------------
module ckp_mod
    use netcdf
    use globalvar
    implicit none
    interface ckp_var
        module procedure ckp_v1, ckp_v2, ckp_v3
    end interface ckp_var
contains

! Every checkpoint error path ends here, after its message: the whole job is
! aborted with code 15. A rank-0-only stop would leave the other ranks blocked
! in the next collective.
subroutine ckp_die()
    include 'mpif.h'
    integer :: ierr
    flush(6)
    call MPI_ABORT(MPI_COMM_WORLD, 15, ierr)
    stop 15
end subroutine ckp_die

! Local to the checkpoint helpers: check() ends with a plain stop (exit 0),
! a checkpoint netCDF error must abort the job non-zero (ckp_die). check()
! itself is unchanged for its other callers.
subroutine ckp_chk(status)
    integer, intent(in) :: status
    if (status /= nf90_noerr) then
        write(*,*) 'checkpoint: netCDF error: ', trim(nf90_strerror(status))
        write(*,*) 'while handling: ', trim(lastNcPath)
        flush(6)
        call ckp_die()
    endif
end subroutine ckp_chk

subroutine ckp_core(ncid, mode, nm, shp, vid)
    integer, intent(in) :: ncid, mode, shp(:)
    character(len=*), intent(in) :: nm
    integer, intent(out) :: vid
    integer :: d(size(shp)), k, dids(size(shp)), ln
    character(len=3) :: sfx
    vid = -1
    if (mode == 1) then
        do k = 1, size(shp)
            write(sfx,'(I0)') k
            call ckp_chk(nf90_def_dim(ncid, nm//'_'//trim(sfx), shp(k), d(k)))
        enddo
        call ckp_chk(nf90_def_var(ncid, nm, NF90_DOUBLE, d, vid))
    else
        call ckp_chk(nf90_inq_varid(ncid, nm, vid))
        if (mode == 3) then
            call ckp_chk(nf90_inquire_variable(ncid, vid, dimids=dids))
            do k = 1, size(shp)
                call ckp_chk(nf90_inquire_dimension(ncid, dids(k), len=ln))
                if (ln /= shp(k)) then
                    write(*,*) 'checkpoint: ', nm, ' dim ', k, ' is ', ln, ' in the file, ', shp(k), ' in this run'
                    call ckp_die()
                endif
            enddo
        endif
    endif
end subroutine ckp_core

subroutine ckp_v1(ncid, mode, nm, a)
    integer, intent(in) :: ncid, mode
    character(len=*), intent(in) :: nm
    real(kind=8), intent(inout) :: a(:)
    integer :: vid
    if (size(a) == 0) return
    call ckp_core(ncid, mode, nm, shape(a), vid)
    if (mode == 2) call ckp_chk(nf90_put_var(ncid, vid, a))
    if (mode == 3) call ckp_chk(nf90_get_var(ncid, vid, a))
end subroutine ckp_v1

subroutine ckp_v2(ncid, mode, nm, a)
    integer, intent(in) :: ncid, mode
    character(len=*), intent(in) :: nm
    real(kind=8), intent(inout) :: a(:,:)
    integer :: vid
    if (size(a) == 0) return
    call ckp_core(ncid, mode, nm, shape(a), vid)
    if (mode == 2) call ckp_chk(nf90_put_var(ncid, vid, a))
    if (mode == 3) call ckp_chk(nf90_get_var(ncid, vid, a))
end subroutine ckp_v2

subroutine ckp_v3(ncid, mode, nm, a)
    integer, intent(in) :: ncid, mode
    character(len=*), intent(in) :: nm
    real(kind=8), intent(inout) :: a(:,:,:)
    integer :: vid
    if (size(a) == 0) return
    call ckp_core(ncid, mode, nm, shape(a), vid)
    if (mode == 2) call ckp_chk(nf90_put_var(ncid, vid, a))
    if (mode == 3) call ckp_chk(nf90_get_var(ncid, vid, a))
end subroutine ckp_v3

subroutine ckp_ai(ncid, mode, nm, v)
    integer, intent(in) :: ncid, mode, v(:)
    character(len=*), intent(in) :: nm
    integer :: f(size(v))
    if (mode == 1) call ckp_chk(nf90_put_att(ncid, NF90_GLOBAL, nm, v))
    if (mode == 3) then
        call ckp_chk(nf90_get_att(ncid, NF90_GLOBAL, nm, f))
        if (any(f /= v)) then
            write(*,*) 'checkpoint mismatch in ', nm, ': file has ', f, ', this run has ', v
            call ckp_die()
        endif
    endif
end subroutine ckp_ai

subroutine ckp_ad(ncid, mode, nm, v)
    integer, intent(in) :: ncid, mode
    real(kind=8), intent(in) :: v
    character(len=*), intent(in) :: nm
    real(kind=8) :: f(1)
    if (mode == 1) call ckp_chk(nf90_put_att(ncid, NF90_GLOBAL, nm, (/ v /)))
    if (mode == 3) then
        call ckp_chk(nf90_get_att(ncid, NF90_GLOBAL, nm, f))
        if (f(1) /= v) then
            write(*,*) 'checkpoint mismatch in ', nm, ': file has ', f(1), ', this run has ', v
            call ckp_die()
        endif
    endif
end subroutine ckp_ad

! Vector of doubles, compared whole; the message names the field and the
! first differing entry.
subroutine ckp_adv(ncid, mode, nm, v)
    integer, intent(in) :: ncid, mode
    real(kind=8), intent(in) :: v(:)
    character(len=*), intent(in) :: nm
    real(kind=8) :: f(size(v))
    integer :: k
    if (mode == 1) call ckp_chk(nf90_put_att(ncid, NF90_GLOBAL, nm, v))
    if (mode == 3) then
        call ckp_chk(nf90_get_att(ncid, NF90_GLOBAL, nm, f))
        do k = 1, size(v)
            if (f(k) /= v(k)) then
                write(*,*) 'checkpoint mismatch in ', nm, ' entry ', k, ': file has ', f(k), ', this run has ', v(k)
                call ckp_die()
            endif
        enddo
    endif
end subroutine ckp_adv

! The constants of the run (model.txt, mat_het.txt and the on-fault input) as read into
! memory: stored in the checkpoint and compared on resume, so a checkpoint
! written under other friction or material constants is refused. Only the
! fric_* entries the friction law reads are walked (the rest are never set).
subroutine ckp_consts(ncid, mode)
    integer, intent(in) :: ncid, mode
    call ckp_ai(ncid, mode, 'eqquasi_mode', (/ eqquasi_mode /))
    call ckp_ai(ncid, mode, 'friclaw', (/ friclaw /))
    call ckp_ai(ncid, mode, 'C_elastic', (/ C_elastic /))
    call ckp_ai(ncid, mode, 'rough_fault', (/ rough_fault /))
    call ckp_ai(ncid, mode, 'C_normal_stress_caps', (/ C_normal_stress_caps /))
    call ckp_ai(ncid, mode, 'mat_het', (/ mat_het /))
    call ckp_ai(ncid, mode, 'fluid_src', (/ fluid_src /))
    call ckp_adv(ncid, mode, 'mat0', mat0(1,1:3))
    call ckp_ad(ncid, mode, 'dx', dx)
    call ckp_ad(ncid, mode, 'rat', rat)
    call ckp_ad(ncid, mode, 'ratxz', ratxz)
    call ckp_ad(ncid, mode, 'minDc', minDc)
    call ckp_ad(ncid, mode, 'load_slip_rate', load_slip_rate)
    call ckp_ad(ncid, mode, 'init_norm', init_norm)
    call ckp_ad(ncid, mode, 'min_norm', min_norm)
    call ckp_ad(ncid, mode, 'max_norm', max_norm)
    call ckp_ad(ncid, mode, 'fric_pc_L', fric_pc_L)
    call ckp_adv(ncid, mode, 'fltxyz', reshape(fltxyz, (/ size(fltxyz) /)))
    if (mat_het == 1) then
        call ckp_ad(ncid, mode, 'mat_het_amp', mat_het_amp)
        call ckp_ad(ncid, mode, 'mat_het_lx', mat_het_lx)
        call ckp_ad(ncid, mode, 'mat_het_lz', mat_het_lz)
        call ckp_ad(ncid, mode, 'mat_het_z0', mat_het_z0)
        call ckp_adv(ncid, mode, 'mat_het_box', mat_het_box)
    endif
    if (friclaw == 1) then
        call ckp_ad(ncid, mode, 'fric_sw_fs', fric_sw_fs)
        call ckp_ad(ncid, mode, 'fric_sw_fd', fric_sw_fd)
        call ckp_ad(ncid, mode, 'fric_sw_D0', fric_sw_D0)
    endif
    if (friclaw >= 3) then
        call ckp_ad(ncid, mode, 'fric_rsf_a', fric_rsf_a)
        call ckp_ad(ncid, mode, 'fric_rsf_deltaa0', fric_rsf_deltaa0)
        call ckp_ad(ncid, mode, 'fric_rsf_b', fric_rsf_b)
        call ckp_ad(ncid, mode, 'fric_rsf_Dc', fric_rsf_Dc)
        call ckp_ad(ncid, mode, 'fric_rsf_r0', fric_rsf_r0)
        call ckp_ad(ncid, mode, 'fric_rsf_v0', fric_rsf_v0)
        call ckp_ad(ncid, mode, 'fric_rsf_vinix', fric_rsf_vinix)
        call ckp_ad(ncid, mode, 'fric_rsf_viniz', fric_rsf_viniz)
    endif
    if (friclaw >= 4) then
        call ckp_ad(ncid, mode, 'fric_rsf_fw', fric_rsf_fw)
        call ckp_ad(ncid, mode, 'fric_rsf_vw', fric_rsf_vw)
        call ckp_ad(ncid, mode, 'fric_rsf_deltavw0', fric_rsf_deltavw0)
    endif
    if (friclaw >= 5) then
        call ckp_ad(ncid, mode, 'fric_tp_a_th', fric_tp_a_th)
        call ckp_ad(ncid, mode, 'fric_tp_rouc', fric_tp_rouc)
        call ckp_ad(ncid, mode, 'fric_tp_lambda', fric_tp_lambda)
        call ckp_ad(ncid, mode, 'fric_tp_h', fric_tp_h)
        call ckp_ad(ncid, mode, 'fric_tp_a_hy', fric_tp_a_hy)
        call ckp_ad(ncid, mode, 'fric_tp_deltaa_hy0', fric_tp_deltaa_hy0)
        call ckp_ad(ncid, mode, 'fric_ww', fric_ww)
        call ckp_ad(ncid, mode, 'fric_w', fric_w)
        call ckp_ad(ncid, mode, 'fric_ini_sliprate', fric_ini_sliprate)
        call ckp_ad(ncid, mode, 'fric_tp_Tini', fric_tp_Tini)
        call ckp_ad(ncid, mode, 'fric_tp_pini', fric_tp_pini)
    endif
end subroutine ckp_consts

subroutine ckp_walk(ncid, mode, nrec, nprof, sc, ii)
    integer, intent(in) :: ncid, mode, nrec, nprof
    real(kind=8), intent(inout) :: sc(:)
    integer, intent(inout) :: ii(:)
    integer :: nf(ntotft), vid, did
    nf = nftnd(1:ntotft)
    ! attributes: compared on read, a mismatch is a different run
    call ckp_ai(ncid, mode, 'cycle', (/ icstart /))
    if (mode == 1) call ckp_chk(nf90_put_att(ncid, NF90_GLOBAL, 'eqquasi_version', EQQUASI_VERSION))
    if (mode == 3) call ckp_version(ncid)
    call ckp_ai(ncid, mode, 'numnp', (/ numnp /))
    call ckp_ai(ncid, mode, 'numel', (/ numel /))
    call ckp_ai(ncid, mode, 'neq', (/ neq /))
    call ckp_ai(ncid, mode, 'ntotft', (/ ntotft /))
    call ckp_ai(ncid, mode, 'nftmx', (/ nftmx /))
    call ckp_ai(ncid, mode, 'nonmx', (/ nonmx /))
    call ckp_ai(ncid, mode, 'ndout', (/ ndout /))
    call ckp_ai(ncid, mode, 'bp', (/ bp /))
    call ckp_ai(ncid, mode, 'solver', (/ sol_op /))
    call ckp_ai(ncid, mode, 'nt_output_stress', (/ nt_output_stress /))
    call ckp_ai(ncid, mode, 'nftnd', nf)
    call ckp_ad(ncid, mode, 'ksi', ksi)
    call ckp_ad(ncid, mode, 'dt', dt)
    call ckp_ad(ncid, mode, 'dtmax', dtmax)
    call ckp_ad(ncid, mode, 'slipr_thres', slipr_thres)
    call ckp_ad(ncid, mode, 'far_load_rate', far_load_rate)
    call ckp_ad(ncid, mode, 'far_norm_load_vel', far_norm_load_vel)
    call ckp_ad(ncid, mode, 'xi_gamma', xi_gamma)
    call ckp_consts(ncid, mode)
    call ckp_ai(ncid, mode, 'onfault_input_hash', ckp_inhash)
    if (mode == 1) then
        call ckp_chk(nf90_put_att(ncid, NF90_GLOBAL, 'par_nstep', (/ nstep /)))
        call ckp_chk(nf90_def_dim(ncid, 'nscalars', size(sc), did))
        call ckp_chk(nf90_def_var(ncid, 'scalars', NF90_DOUBLE, (/ did /), vid))
        call ckp_chk(nf90_def_dim(ncid, 'nints', size(ii), did))
        call ckp_chk(nf90_def_var(ncid, 'ints', NF90_INT, (/ did /), vid))
    endif
    if (mode == 2) then
        call ckp_chk(nf90_inq_varid(ncid, 'scalars', vid))
        call ckp_chk(nf90_put_var(ncid, vid, sc))
        call ckp_chk(nf90_inq_varid(ncid, 'ints', vid))
        call ckp_chk(nf90_put_var(ncid, vid, ii))
    endif
    if (mode == 3) then
        call ckp_chk(nf90_inq_varid(ncid, 'scalars', vid))
        call ckp_chk(nf90_get_var(ncid, vid, sc))
        call ckp_chk(nf90_inq_varid(ncid, 'ints', vid))
        call ckp_chk(nf90_get_var(ncid, vid, ii))
    endif
    ! live arrays, whole
    call ckp_var(ncid, mode, 'resu', resu)
    call ckp_var(ncid, mode, 'cons', cons)
    call ckp_var(ncid, mode, 'constmp', constmp)
    call ckp_var(ncid, mode, 'consv', consv)
    call ckp_var(ncid, mode, 'consvtmp', consvtmp)
    call ckp_var(ncid, mode, 'consa', consa)
    call ckp_var(ncid, mode, 'consf', consf)
    call ckp_var(ncid, mode, 'fric', fric)
    call ckp_var(ncid, mode, 'slp4fri', slp4fri)
    call ckp_var(ncid, mode, 'fltslp', fltslp)
    call ckp_var(ncid, mode, 'fnft', fnft)
    ! buffers indexed by step: columns 1:nrec only
    call ckp_var(ncid, mode, 'globaldat', globaldat(:,1:nrec))
    call ckp_var(ncid, mode, 'peakSlipRatePerFault', peakSlipRatePerFault(:,1:nrec))
    call ckp_var(ncid, mode, 'fltsta', fltsta(:,1:nrec,:))
    if (ndout > 0) call ckp_var(ncid, mode, 'dout', dout(:,1:nrec))
    if (bp == 8) then
        call ckp_var(ncid, mode, 'pf', pf)
        call ckp_var(ncid, mode, 'profTime', profTime(1:nprof))
        call ckp_var(ncid, mode, 'profVmax', profVmax(1:nprof))
        call ckp_var(ncid, mode, 'profS2s', profS2s(1:nprof,:))
        call ckp_var(ncid, mode, 'profS3s', profS3s(1:nprof,:))
        call ckp_var(ncid, mode, 'profT2s', profT2s(1:nprof,:))
        call ckp_var(ncid, mode, 'profT3s', profT3s(1:nprof,:))
        call ckp_var(ncid, mode, 'profPs', profPs(1:nprof,:))
        call ckp_var(ncid, mode, 'profS2d', profS2d(1:nprof,:))
        call ckp_var(ncid, mode, 'profS3d', profS3d(1:nprof,:))
        call ckp_var(ncid, mode, 'profT2d', profT2d(1:nprof,:))
        call ckp_var(ncid, mode, 'profT3d', profT3d(1:nprof,:))
        call ckp_var(ncid, mode, 'profPd', profPd(1:nprof,:))
    endif
end subroutine ckp_walk

subroutine ckp_version(ncid)
    integer, intent(in) :: ncid
    character(len=64) :: v
    v = ''
    call ckp_chk(nf90_get_att(ncid, NF90_GLOBAL, 'eqquasi_version', v))
    if (trim(v) /= EQQUASI_VERSION) then
        write(*,*) 'checkpoint mismatch in eqquasi_version: file has ', trim(v), ', this run has ', EQQUASI_VERSION
        call ckp_die()
    endif
end subroutine ckp_version

subroutine ckp_fsize(fn, nbytes)
    character(len=*), intent(in) :: fn
    integer(kind=8), intent(out) :: nbytes
    logical :: ex
    nbytes = 0
    inquire(file=fn, exist=ex)
    if (ex) inquire(file=fn, size=nbytes)
end subroutine ckp_fsize

! Cut fn back to nbytes (append-only text written during the run).
subroutine ckp_truncate(fn, nbytes)
    character(len=*), intent(in) :: fn
    integer(kind=8), intent(in) :: nbytes
    integer(kind=8) :: have, done, chunk
    integer :: st
    character(len=:), allocatable :: buf
    call ckp_fsize(fn, have)
    if (have < nbytes) then
        write(*,*) 'checkpoint: ', fn, ' has ', have, ' bytes, the checkpoint recorded ', nbytes
        call ckp_die()
    endif
    if (have == nbytes) return
    allocate(character(len=1048576) :: buf)
    open(8801, file=fn, access='stream', form='unformatted', status='old', action='read')
    open(8802, file=fn//'.tmp', access='stream', form='unformatted', status='replace')
    done = 0
    do while (done < nbytes)
        chunk = min(int(len(buf),8), nbytes - done)
        read(8801) buf(1:chunk)
        write(8802) buf(1:chunk)
        done = done + chunk
    enddo
    close(8801)
    close(8802)
    call rename(fn//'.tmp', fn, st)
    if (st /= 0) then
        write(*,*) 'checkpoint: could not truncate ', fn
        call ckp_die()
    endif
end subroutine ckp_truncate

end module ckp_mod

! Hash of the on-fault input (a, b, Dc, v0, r0, initial slip rate, shear and
! normal stress, state) as it sits in fric right after the load, one pass over
! the arrays already in memory; the input files are not read again. Two
! polynomial hashes mod different primes over the 32-bit halves of every
! double, in int64 so nothing overflows.
subroutine ckp_hash_inputs
    use globalvar
    implicit none
    integer :: ift, n, s, slots(10)
    integer(kind=8) :: h1, h2, bits, lo, hi
    slots = (/ FR_RSF_A, FR_RSF_B, FR_RSF_DC, FR_RSF_V0, FR_RSF_F0, FR_VINIT, FR_TSTK0, FR_TNRM0, &
               FR_STATE, FR_STATE_INIT /)
    h1 = 17_8; h2 = 31_8
    do ift = 1, ntotft
        do n = 1, nftnd(ift)
            do s = 1, size(slots)
                bits = transfer(fric(slots(s), n, ift), 0_8)
                lo = iand(bits, 4294967295_8)
                hi = iand(ishft(bits, -32), 4294967295_8)
                h1 = mod(h1*1000003_8 + lo, 2147483629_8)
                h1 = mod(h1*1000003_8 + hi, 2147483629_8)
                h2 = mod(h2*999983_8 + hi, 2147483587_8)
                h2 = mod(h2*999983_8 + lo, 2147483587_8)
            enddo
        enddo
    enddo
    ckp_inhash = (/ int(h1), int(h2) /)
end subroutine ckp_hash_inputs

subroutine netcdf_write_checkpoint(itDone)
    use ckp_mod
    implicit none
    integer, intent(in) :: itDone
    integer :: ncid, st, ii(4)
    real(kind=8) :: sc(19)
    integer(kind=8) :: b1, b2
    logical :: op
    character(len=512) :: tmp, fin
    tmp = trim(outDir)//'checkpoint.r.nc.tmp'
    fin = trim(outDir)//'checkpoint.r.nc'
    b1 = 0; b2 = 0
    if (bp == 5 .or. bp == 7) then
        inquire(unit=9002, opened=op); if (op) flush(9002)
        inquire(unit=9003, opened=op); if (op) flush(9003)
        call ckp_fsize(trim(outDir)//'p1output.txt', b1)
        call ckp_fsize(trim(outDir)//'p2output.txt', b2)
    endif
    sc = (/ time, dtev, dtev1, pma, maxSlipRate, totMomRate, totMomRateVW, totRuptArea, &
            totTaoRuptArea, totSlipRuptArea, t_end_status, t_start_status, tdynastart, &
            tdynaend, tcheck, fluid_pwell, dble(s2t_far_nacc), dble(b1), dble(b2) /)
    ii = (/ itDone, status0, status1, nProfRec /)
    lastNcPath = tmp
    call ckp_chk(nf90_create(trim(tmp), NF90_CLOBBER, ncid))
    call ckp_walk(ncid, 1, itDone, nProfRec, sc, ii)
    call ckp_chk(nf90_enddef(ncid))
    call ckp_walk(ncid, 2, itDone, nProfRec, sc, ii)
    call ckp_chk(nf90_close(ncid))
    call rename(trim(tmp), trim(fin), st)
    if (st /= 0) then
        write(*,*) 'checkpoint: rename of ', trim(tmp), ' failed'
        call ckp_die()
    endif
end subroutine netcdf_write_checkpoint

subroutine netcdf_read_checkpoint(itDone)
    use ckp_mod
    implicit none
    integer, intent(out) :: itDone
    integer :: ncid, ii(4), vid, nst(1)
    real(kind=8) :: sc(19)
    character(len=512) :: fin
    fin = trim(outDir)//'checkpoint.r.nc'
    lastNcPath = fin
    call ckp_chk(nf90_open(trim(fin), NF90_NOWRITE, ncid))
    call ckp_chk(nf90_inq_varid(ncid, 'ints', vid))
    call ckp_chk(nf90_get_var(ncid, vid, ii))
    itDone = ii(1)
    call ckp_chk(nf90_get_att(ncid, NF90_GLOBAL, 'par_nstep', nst))
    if (nstep < itDone) then
        write(*,*) 'checkpoint: cannot resume past nstep: checkpoint at step ', itDone, ', par.nstep = ', nstep
        call ckp_die()
    endif
    if (nst(1) /= nstep) write(*,*) 'checkpoint: note: nstep was ', nst(1), ' when written, resuming with ', nstep
    call ckp_walk(ncid, 3, itDone, ii(4), sc, ii)
    call ckp_chk(nf90_close(ncid))
    time = sc(1); dtev = sc(2); dtev1 = sc(3); pma = sc(4); maxSlipRate = sc(5)
    totMomRate = sc(6); totMomRateVW = sc(7); totRuptArea = sc(8); totTaoRuptArea = sc(9)
    totSlipRuptArea = sc(10); t_end_status = sc(11); t_start_status = sc(12)
    tdynastart = sc(13); tdynaend = sc(14); tcheck = sc(15); fluid_pwell = sc(16)
    s2t_far_nacc = int(anint(sc(17)), 8)
    status0 = ii(2); status1 = ii(3); nProfRec = ii(4)
    if (bp == 5 .or. bp == 7) then
        call ckp_truncate(trim(outDir)//'p1output.txt', int(anint(sc(18)), 8))
        call ckp_truncate(trim(outDir)//'p2output.txt', int(anint(sc(19)), 8))
    endif
    write(*,*) 'checkpoint: resumed after step ', itDone, ' at time ', time
end subroutine netcdf_read_checkpoint

! #1
subroutine netcdf_write(outfile, outtype)
    use netcdf
    use globalvar
    implicit none 
    character (len = 50 ) :: outfile, outtype, lat_name, lon_name, lat_units, lon_units, var_1_name, var_1_unit, UNITS
    integer (kind = 4) :: ncid, lat_dimid, lon_dimid, lat_varid, lon_varid, var_1_id, ilat, ilon, i, j, nlat, nlon
    integer (kind = 4) :: dimids(2),  nsmp_tmp(2,nftmx)
    integer (kind = 4), allocatable, dimension(:) :: lat_index, lon_index

    UNITS = 'units'
    if (outtype == 'disp') then 
        lat_name = 'node_id'
        lon_name = 'disp_dim_id'
        lat_units = 'unit'
        lon_units = 'unit'
        var_1_name = 'disp'
        var_1_unit = 'meters'
        nlat = numnp
        nlon = ndof
    elseif (outtype == 'coor') then 
        lat_name = 'node_id'
        lon_name = 'coor_dim_id'
        lat_units = 'unit'
        lon_units = 'unit'
        var_1_name = 'coordinates'
        var_1_unit = 'meters'
        nlat = numnp
        nlon = ndof
    elseif (outtype == 'ien') then 
        lat_name = 'element_id'
        lon_name = 'node_index_id'
        lat_units = 'unit'
        lon_units = 'unit'
        var_1_name = 'node_id'
        var_1_unit = 'unit'
        nlat = numel
        nlon = nen
    elseif (outtype == 'nsmp') then
        lat_name = 'fault_node_id'
        lon_name = 'slave_master_id'
        lat_units = 'unit'
        lon_units = 'unit'
        var_1_name = 'node_id'
        var_1_unit = 'unit'
        nlat = nftmx
        nlon = 2
        do i = 1, nftmx
            do j = 1, 2
                nsmp_tmp(j,i) = nsmp(j,i,1)
            enddo 
        enddo 
    endif 
    allocate(lon_index(nlon))
    lon_index = (/ (i, i = 1, nlon) /)
    ! par.solver = 3 (ddActive): rank 0 writes the header only, with numnp or
    ! numel set to the whole mesh's. The entries of lat_name and of the
    ! variable follow from the ranks, each its own (ddColsToFile).
    if (.not. ddActive) then
        allocate(lat_index(nlat))
        lat_index = (/ (i, i = 1, nlat) /)
    endif
    ! Create the netCDF file.
    lastNcPath = outfile
    call check(nf90_create(trim(outfile), NF90_CLOBBER, ncid))
    
    ! Define the dimensions.
    call check(nf90_def_dim(ncid, lat_name, nlat, lat_dimid))
    call check(nf90_def_dim(ncid, lon_name, nlon, lon_dimid))
    
    ! Define coordiante variables. They will hold the coordinate 
    ! information, that is, the latitudes (y), and longitudes (x). A varid is 
    ! returned for each.
    call check(nf90_def_var(ncid, lat_name, NF90_INT, lat_dimid, lat_varid))
    call check(nf90_def_var(ncid, lon_name, NF90_INT, lon_dimid, lon_varid))
    
    ! Assign units attributes to coordinate var data. This attaches a
    ! text attribute to each of the coordinate variables, containing the
    ! units.
    call check( nf90_put_att(ncid, lat_varid, UNITS, lat_units) )
    call check( nf90_put_att(ncid, lon_varid, UNITS, lon_units) )    

    ! Define the netcdf variables. The dimids array is used to pass the 
    ! dimids of the dimensions of the netCDF variables.
    dimids = (/ lon_dimid, lat_dimid /)
    if (outtype == 'disp' .or. outtype == 'coor') then 
        call check(nf90_def_var(ncid, var_1_name, NF90_DOUBLE, dimids, var_1_id)) 
    elseif (outtype == 'nsmp' .or. outtype == 'ien') then 
        call check(nf90_def_var(ncid, var_1_name, NF90_INT, dimids, var_1_id)) 
    endif 
    ! Assign units attributes to the pressure and temperature netCDF
    ! variables.
    call check(nf90_put_att(ncid, var_1_id, UNITS, var_1_unit))
    
    ! End definitions.
    call check(nf90_enddef(ncid))
    ! Write data.
    ! Write the coordinate variable data. This will put the x, and y 
    ! of our data grid into the netCDF file.
    if (.not. ddActive) call check(nf90_put_var(ncid, lat_varid, lat_index))
    call check(nf90_put_var(ncid, lon_varid, lon_index))
    
    ! Write the data. This will write our displacement fields "cons" which is defined 
    ! globally. Its dimension is 3 by numnp (row by column).
    if (ddActive) then
        continue
    elseif (outtype == 'disp') then
        call check(nf90_put_var(ncid, var_1_id, cons))
    elseif (outtype == 'coor') then 
        call check(nf90_put_var(ncid, var_1_id, x))
    elseif (outtype == 'ien') then 
        call check(nf90_put_var(ncid, var_1_id, ien))
    elseif (outtype == 'nsmp') then 
        call check(nf90_put_var(ncid, var_1_id, nsmp_tmp))
    endif 
    ! Close the file.
    call check(nf90_close(ncid))
    !call writegrid(outfile, xpos, ypos, zpos, data_arr, nxtmp, nytmp, nztmp)

end subroutine netcdf_write

! #2
! netcdf_write_on_fault writes on-fault quantities to netcdf files.
!
! Each fault has its own local (strike, dip) grid, sized from its own
! fltxyz(:,:,ift) box, not from the whole-model mesh (nxt, nzt): those only
! happen to coincide with the fault's own extent when a single fault spans
! the entire model, which is the only case exercised so far. A fault node's
! local (i,j) is recovered from its own coordinates rather than assumed from
! loop order, since node ordinal number is not guaranteed to enumerate a
! fault's own strike-major grid once a fault does not span the whole mesh.
! The written arrays are padded to the largest fault's extent
! (nfxMax, nfzMax) and carry an explicit nid_fault dimension of size ntotft,
! so the same statements run whether ntotft is 1 or more.
subroutine netcdf_write_on_fault(outfile)
    use netcdf
    use globalvar
    implicit none
    include 'mpif.h'
    character (len = 50 ) :: outfile, lat_name, lon_name, flt_name, lat_units, lon_units, flt_units, UNITS
    character (len = 50), allocatable, dimension(:) :: var_name, var_unit
    integer (kind = 4) :: ncid, lat_dimid, lon_dimid, flt_dimid, lat_varid, lon_varid, flt_varid, &
        var_id(20), i, j, n, ift, nlat, nlon, nvar
    integer (kind = 4) :: dimids(3)
    integer (kind = 4), allocatable, dimension(:) :: lat_index, lon_index, flt_index
    integer (kind = 4), allocatable, dimension(:) :: nfx, nfz
    integer (kind = 4) :: nfxMax, nfzMax
    real (kind = dp), allocatable, dimension(:,:,:,:) :: on_fault_vars
    real (kind = dp), allocatable, dimension(:) :: piece, zcol
    integer (kind = 4), allocatable :: own(:,:)
    integer (kind = 4) :: rr, p, ni, nj, npiece, mpistat(MPI_STATUS_SIZE)

    nvar = 15 ! nvar variables.

    ! Per-fault local grid extent, from that fault's own bounding box.
    allocate(nfx(ntotft), nfz(ntotft))
    do ift = 1, ntotft
        nfx(ift) = int((fltxyz(2,1,ift) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
        nfz(ift) = int((fltxyz(2,3,ift) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
    enddo
    nfxMax = maxval(nfx)
    nfzMax = maxval(nfz)

    ! par.solver = 3 (ddActive): every rank calls this. A rank fills only the
    ! fault nodes it owns, which on each fault are one rectangle, strike
    ! own(1,ift)..own(2,ift) by dip own(3,ift)..own(4,ift), and sends them to
    ! rank 0. Rank 0 writes the header and then one rank's rectangles at a
    ! time, so no rank holds a whole fault's fields.
    allocate(own(4,ntotft))
    own(1,:) = 1
    own(2,:) = nfxMax
    own(3,:) = 1
    own(4,:) = nfzMax
    if (ddActive) then
        own(1,:) = nfxMax + 1
        own(2,:) = 0
        own(3,:) = nfzMax + 1
        own(4,:) = 0
        do ift = 1, ntotft
            do n = 1, nftnd(ift)
                if (.not. fltMine(n,ift)) cycle
                i = int((x(1,nsmp(1,n,ift)) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
                j = int((x(3,nsmp(1,n,ift)) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
                own(1,ift) = min(own(1,ift), i)
                own(2,ift) = max(own(2,ift), i)
                own(3,ift) = min(own(3,ift), j)
                own(4,ift) = max(own(4,ift), j)
            enddo
            ! What goes to rank 0 below is that rectangle, whole.
            ni = max(0, own(2,ift) - own(1,ift) + 1)
            nj = max(0, own(4,ift) - own(3,ift) + 1)
            if (count(fltMine(1:nftnd(ift),ift)) /= ni*nj) then
                write(*,*) 'par.solver=3: rank', me, 'owns', count(fltMine(1:nftnd(ift),ift)), &
                    'nodes of fault', ift, ', not one rectangle of', ni, 'by', nj, &
                    '; fault.*.nc cannot be written.'
                flush(6)
                call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
            endif
        enddo
    endif
    allocate(var_name(nvar), var_unit(nvar), on_fault_vars(minval(own(1,:)):maxval(own(2,:)), &
        minval(own(3,:)):maxval(own(4,:)), nvar, ntotft)) ! on_fault_vars(lon,lat,nvar,fault)
    on_fault_vars = 0.0d0

    UNITS     = 'units'
    lat_name  = 'nid_dip'
    lon_name  = 'nid_strike'
    flt_name  = 'nid_fault'
    lat_units = 'unit'
    lon_units = 'unit'
    flt_units = 'unit'
    var_name  = [ character(len=20) :: 'shear_strike', 'shear_dip', 'effective_normal', 'slip_rate' , 'state_variable', &
        'state_normal', 'vxm', 'vym', 'vzm', 'vxs', 'vys', 'vzs', 'slips', 'slipd', 'slipn']
    var_unit  = [ character(len=20) :: 'Pa'          , 'Pa'       , 'Pa'              , 'm/s'       , 'unit'          , &
        'Pa'          , 'm/s', 'm/s', 'm/s', 'm/s', 'm/s', 'm/s', 'slips', 'slipd', 'slipn']
    nlat = nfzMax ! Total nodes along dip.
    nlon = nfxMax ! Total nodes along strike.

    allocate(lat_index(nlat), lon_index(nlon), flt_index(ntotft))

    lat_index = (/ (i, i = 1, nlat) /)
    lon_index = (/ (i, i = 1, nlon) /)
    flt_index = (/ (i, i = 1, ntotft) /)

    do ift = 1, ntotft
        do n = 1, nftnd(ift)
            if (ddActive) then
                if (.not. fltMine(n,ift)) cycle ! par.solver = 3: the rank that owns it sends it.
            endif
            i = int((x(1,nsmp(1,n,ift)) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
            j = int((x(3,nsmp(1,n,ift)) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
            on_fault_vars(i,j,1,ift)  = fric(FR_TSTK, n, ift) ! tstk0
            on_fault_vars(i,j,2,ift)  = fric(FR_TDIP, n, ift) ! tdip0
            on_fault_vars(i,j,3,ift)  = fric(FR_TNRM, n, ift) ! tnorm0
            on_fault_vars(i,j,4,ift)  = fric(FR_V_TRIAL, n, ift) ! sliprate
            on_fault_vars(i,j,5,ift)  = fric(FR_STATE, n, ift) ! state
            on_fault_vars(i,j,6,ift)  = fric(FR_THETA_PC, n, ift) ! state variable for normal stress, theta_pc
            on_fault_vars(i,j,7,ift)  = fric(FR_VXM, n, ift) ! vxm
            on_fault_vars(i,j,8,ift)  = fric(FR_VYM, n, ift) ! vym
            on_fault_vars(i,j,9,ift)  = fric(FR_VZM, n, ift) ! vzm
            on_fault_vars(i,j,10,ift) = fric(FR_VXS, n, ift) ! vxs
            on_fault_vars(i,j,11,ift) = fric(FR_VYS, n, ift) ! vys
            on_fault_vars(i,j,12,ift) = fric(FR_VZS, n, ift) ! vzs
            on_fault_vars(i,j,13,ift) = fric(FR_SLIP_S, n, ift) ! vxs
            on_fault_vars(i,j,14,ift) = fric(FR_SLIP_D, n, ift) ! vys
            on_fault_vars(i,j,15,ift) = fric(FR_SLIP_N, n, ift) ! vzs
        enddo
    enddo
    ! par.solver = 3: this rank's rectangles in one message, own(4,ntotft)
    ! first, then per fault and variable the rectangle's values.
    if (ddActive) then
        npiece = 4*ntotft
        do ift = 1, ntotft
            ni = own(2,ift) - own(1,ift) + 1
            nj = own(4,ift) - own(3,ift) + 1
            if (ni > 0) npiece = npiece + ni*nj*nvar
        enddo
        allocate(piece(npiece))
        piece(1:4*ntotft) = reshape(dble(own), (/ 4*ntotft /))
        p = 4*ntotft
        do ift = 1, ntotft
            ni = own(2,ift) - own(1,ift) + 1
            nj = own(4,ift) - own(3,ift) + 1
            if (ni <= 0) cycle
            do i = 1, nvar
                piece(p+1:p+ni*nj) = reshape(on_fault_vars(own(1,ift):own(2,ift), &
                    own(3,ift):own(4,ift), i, ift), (/ ni*nj /))
                p = p + ni*nj
            enddo
        enddo
        if (me /= 0) then
            call MPI_Send(piece, npiece, MPI_DOUBLE_PRECISION, 0, 76, MPI_COMM_WORLD, IERR)
            return
        endif
    endif
    ! Create the netCDF file.
    lastNcPath = outfile
    call check(nf90_create(trim(outfile), NF90_CLOBBER, ncid))

    ! Define the dimensions.
    call check(nf90_def_dim(ncid, lat_name, nlat, lat_dimid))
    call check(nf90_def_dim(ncid, lon_name, nlon, lon_dimid))
    call check(nf90_def_dim(ncid, flt_name, ntotft, flt_dimid))

    ! Define coordiante variables. They will hold the coordinate
    ! information, that is, the latitudes (y), and longitudes (x). A varid is
    ! returned for each.
    call check(nf90_def_var(ncid, lat_name, NF90_INT, lat_dimid, lat_varid))
    call check(nf90_def_var(ncid, lon_name, NF90_INT, lon_dimid, lon_varid))
    call check(nf90_def_var(ncid, flt_name, NF90_INT, flt_dimid, flt_varid))

    ! Assign units attributes to coordinate var data. This attaches a
    ! text attribute to each of the coordinate variables, containing the
    ! units.
    call check( nf90_put_att(ncid, lat_varid, UNITS, lat_units) )
    call check( nf90_put_att(ncid, lon_varid, UNITS, lon_units) )
    call check( nf90_put_att(ncid, flt_varid, UNITS, flt_units) )

    ! Record the dip (z) node spacing this file was built with, as a global
    ! attribute. netcdf_read_on_fault_restart recovers a node's (i,j) slot by
    ! dividing by *its own* dx (int((z - fltxyz(1,3,ift))/dx + 0.5d0) + 1); a
    ! restart file whose dip-axis spacing differs -- e.g. a coupled EQdyna
    ! cycle, which uses its own dz for this axis -- would otherwise land data
    ! on the wrong physical node with no shape mismatch to catch it, since
    ! both codes pad to the same (nfxMax, nfzMax, ntotft) shape regardless
    ! (PATHWAY_FORWARD.md row 5). Stamping dx here lets the reader verify it.
    call check(nf90_put_att(ncid, NF90_GLOBAL, "dip_node_spacing", dx))

    ! Define the netcdf variables. The dimids array is used to pass the
    ! dimids of the dimensions of the netCDF variables.
    dimids = (/ lon_dimid, lat_dimid, flt_dimid /)

    do i = 1, nvar
        call check(nf90_def_var(ncid, var_name(i), NF90_DOUBLE, dimids, var_id(i)))
        ! Assign units attributes to the pressure and temperature netCDF
        ! variables.
        call check(nf90_put_att(ncid, var_id(i), UNITS, var_unit(i)))
    enddo

    ! End definitions.
    call check(nf90_enddef(ncid))

    ! Write data.
    ! Write the coordinate variable data. This will put the x, and y
    ! of our data grid into the netCDF file.
    call check(nf90_put_var(ncid, lat_varid, lat_index))
    call check(nf90_put_var(ncid, lon_varid, lon_index))
    call check(nf90_put_var(ncid, flt_varid, flt_index))

    ! Write the data. This will write our displacement fields "cons" which is defined
    ! globally. Its dimension is 3 by numnp (row by column).
    if (.not. ddActive) then
        do i = 1,nvar
            call check(nf90_put_var(ncid, var_id(i), on_fault_vars(:,:,i,:)))
        enddo
    else
        ! Zero everywhere first, one strike line at a time, as on_fault_vars
        ! starts above (a smaller fault's padding stays zero); then each
        ! rank's rectangles, rank 0's own first.
        allocate(zcol(nfzMax))
        zcol = 0.0d0
        do ift = 1, ntotft
            do i = 1, nvar
                do j = 1, nfxMax
                    call check(nf90_put_var(ncid, var_id(i), zcol, start = (/ j, 1, ift /), &
                        count = (/ 1, nfzMax, 1 /)))
                enddo
            enddo
        enddo
        do rr = 0, nprocs-1
            if (rr > 0) then
                call MPI_Probe(rr, 76, MPI_COMM_WORLD, mpistat, IERR)
                call MPI_Get_count(mpistat, MPI_DOUBLE_PRECISION, npiece, IERR)
                deallocate(piece)
                allocate(piece(npiece))
                call MPI_Recv(piece, npiece, MPI_DOUBLE_PRECISION, rr, 76, MPI_COMM_WORLD, mpistat, IERR)
            endif
            own = reshape(int(piece(1:4*ntotft)), (/ 4, ntotft /))
            p = 4*ntotft
            do ift = 1, ntotft
                ni = own(2,ift) - own(1,ift) + 1
                nj = own(4,ift) - own(3,ift) + 1
                if (ni <= 0) cycle
                do i = 1, nvar
                    call check(nf90_put_var(ncid, var_id(i), reshape(piece(p+1:p+ni*nj), (/ ni, nj /)), &
                        start = (/ own(1,ift), own(3,ift), ift /), count = (/ ni, nj, 1 /)))
                    p = p + ni*nj
                enddo
            enddo
        enddo
    endif

    ! Close the file.
    call check(nf90_close(ncid))
    !call writegrid(outfile, xpos, ypos, zpos, data_arr, nxtmp, nytmp, nztmp)

end subroutine netcdf_write_on_fault

! #3
subroutine netcdf_write_roughness(outfile)
    use netcdf
    use globalvar
    implicit none 
    character (len = 50 ) :: outfile, outtype, lat_name, lon_name, lat_units, lon_units, UNITS
    character (len = 50), allocatable, dimension(:) :: var_name, var_unit
    integer (kind = 4) :: ncid, lat_dimid, lon_dimid, lat_varid, lon_varid, var_id(20), ilat, ilon, i, j, nlat, nlon, nvar
    integer (kind = 4) :: dimids(2)
    integer (kind = 4), allocatable, dimension(:) :: lat_index, lon_index
    real (kind = dp), allocatable, dimension(:,:,:) :: on_fault_vars

    nvar = 3 ! nvar variables.
    allocate(var_name(nvar), var_unit(nvar), on_fault_vars(nnx, nnz, nvar)) ! on_fault_vars(lon,lat,nvar)
    on_fault_vars = 0.0d0
    
    UNITS     = 'units'
    lat_name  = 'nid_dip'
    lon_name  = 'nid_strike'
    lat_units = 'unit'
    lon_units = 'unit'
    var_name  = [ character(len=20) :: 'peak', 'pypx', 'pypz' ]
    var_unit  = [ character(len=20) :: 'm'          , 'unit'       , 'unit']
    nlat      = nnz ! Total nodes along dip. 
    nlon      = nnx ! Total nodes along strike.  
    
    allocate(lat_index(nlat))
    allocate(lon_index(nlon))
    
    lat_index = (/ (i, i = 1, nlat) /)
    lon_index = (/ (i, i = 1, nlon) /)
    
    do i = 1, nnx
        do j = 1, nnz
            on_fault_vars(i,j,1) = rough_geo(1, (i-1)*nnz+j) ! tstk0
            on_fault_vars(i,j,2) = rough_geo(2, (i-1)*nnz+j) ! tdip0
            on_fault_vars(i,j,3) = rough_geo(3, (i-1)*nnz+j) ! tnorm0
        enddo 
    enddo 
    ! Create the netCDF file.
    lastNcPath = outfile
    call check(nf90_create(trim(outfile), NF90_CLOBBER, ncid))
    
    ! Define the dimensions.
    call check(nf90_def_dim(ncid, lat_name, nlat, lat_dimid))
    call check(nf90_def_dim(ncid, lon_name, nlon, lon_dimid))
    
    ! Define coordiante variables. They will hold the coordinate 
    ! information, that is, the latitudes (y), and longitudes (x). A varid is 
    ! returned for each.
    call check(nf90_def_var(ncid, lat_name, NF90_INT, lat_dimid, lat_varid))
    call check(nf90_def_var(ncid, lon_name, NF90_INT, lon_dimid, lon_varid))
    
    ! Assign units attributes to coordinate var data. This attaches a
    ! text attribute to each of the coordinate variables, containing the
    ! units.
    call check( nf90_put_att(ncid, lat_varid, UNITS, lat_units) )
    call check( nf90_put_att(ncid, lon_varid, UNITS, lon_units) )    

    ! Define the netcdf variables. The dimids array is used to pass the 
    ! dimids of the dimensions of the netCDF variables.
    dimids = (/ lon_dimid, lat_dimid /)
    
    do i = 1, nvar
        call check(nf90_def_var(ncid, var_name(i), NF90_DOUBLE, dimids, var_id(i))) 
        ! Assign units attributes to the pressure and temperature netCDF
        ! variables.
        call check(nf90_put_att(ncid, var_id(i), UNITS, var_unit(i)))
    enddo 

    ! End definitions.
    call check(nf90_enddef(ncid))
    
    ! Write data.
    ! Write the coordinate variable data. This will put the x, and y 
    ! of our data grid into the netCDF file.
    call check(nf90_put_var(ncid, lat_varid, lat_index))
    call check(nf90_put_var(ncid, lon_varid, lon_index))
    
    ! Write the data. This will write our displacement fields "cons" which is defined 
    ! globally. Its dimension is 3 by numnp (row by column).
    do i = 1,nvar
        call check(nf90_put_var(ncid, var_id(i), on_fault_vars(:,:,i)))
    enddo
    
    ! Close the file.
    call check(nf90_close(ncid))
    !call writegrid(outfile, xpos, ypos, zpos, data_arr, nxtmp, nytmp, nztmp)

end subroutine netcdf_write_roughness

! Subroutine #4.
! netcdf_read_on_fault reads in on-fault quantities from netcdf files created by case.setup.
!
! The file may be in either of two layouts, detected from the rank of its
! variables -- never from ntotft:
!   - legacy 2-D layout (dims: dip, strike), written by every compset before
!     multi-fault support, for the one fault that then spanned the whole
!     model grid.
!   - 3-D layout (dims: dip, strike, nid_fault), written by case.setup's
!     multi-fault netcdf_write_on_fault_vars, padded to the largest fault's
!     (nfxMax, nfzMax) extent -- the same convention netcdf_write_on_fault
!     (this file) uses for its own output, see that subroutine's header.
! Either way, a fault node's local (i,j) is recovered from its own
! coordinates rather than assumed from loop order (node ordinal number is
! not guaranteed to enumerate a fault's own strike-major grid once a fault
! does not span the whole mesh), so this same code runs whether ntotft is 1
! or more.
subroutine netcdf_read_on_fault(infile)
    use netcdf
    use globalvar
    implicit none
    character (len = 50 ) :: infile
    integer (kind = 4) :: ncid, var_id(20), i, j, n, ift, nvar, ndims_var
    integer (kind = 4) :: dimids3(3), dimlen1, dimlen2, dimlen3
    integer (kind = 4), allocatable, dimension(:) :: nfx, nfz
    integer (kind = 4) :: nfxMax, nfzMax, i0, i1, j0, j1
    real (kind = dp), allocatable, dimension(:,:,:,:) :: on_fault_vars

    nvar = 9

    ! Per-fault local grid extent, from that fault's own bounding box; same
    ! formula as netcdf_write_on_fault, so the padded shape agrees exactly.
    allocate(nfx(ntotft), nfz(ntotft))
    do ift = 1, ntotft
        nfx(ift) = int((fltxyz(2,1,ift) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
        nfz(ift) = int((fltxyz(2,3,ift) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
    enddo
    nfxMax = maxval(nfx)
    nfzMax = maxval(nfz)

    ! Read the whole (strike, dip) grid, or with par.solver = 3 only the
    ! rectangle that holds the fault nodes this rank owns.
    call on_fault_read_range(nfxMax, nfzMax, i0, i1, j0, j1)
    allocate(on_fault_vars(i0:i1,j0:j1,ntotft,nvar))
    on_fault_vars = 0.0d0

    ! Open the file. NF90_NOWRITE tells netCDF we want read-only access to the file.
    lastNcPath = infile
    call check( nf90_open(trim(infile), NF90_NOWRITE, ncid))

    ! Get the varid of the data variables, based on their names.
    call check( nf90_inq_varid(ncid, "a",  var_id(1)))
    call check( nf90_inq_varid(ncid, "b",  var_id(2)))
    call check( nf90_inq_varid(ncid, "Dc", var_id(3)))
    call check( nf90_inq_varid(ncid, "v0", var_id(4)))
    call check( nf90_inq_varid(ncid, "r0", var_id(5)))
    call check( nf90_inq_varid(ncid, "init_slip_rate",     var_id(6)))
    call check( nf90_inq_varid(ncid, "init_shear_stress",  var_id(7)))
    call check( nf90_inq_varid(ncid, "init_normal_stress", var_id(8)))
    call check( nf90_inq_varid(ncid, "init_state",         var_id(9)))

    ! Detect the file layout from the rank of "a": 2 for the legacy
    ! single-fault format, 3 once a nid_fault dimension is present.
    dimids3 = 0
    call check( nf90_inquire_variable(ncid, var_id(1), ndims = ndims_var, dimids = dimids3))

    if (ndims_var == 2) then
        ! Legacy format has no fault dimension at all -- it structurally
        ! cannot supply more than fault 1's data. Fail loudly rather than
        ! silently leaving fault 2..ntotft zeroed.
        if (ntotft > 1) then
            print *, 'netcdf_read_on_fault: ', trim(infile), &
                ' has no nid_fault dimension (rank-2 legacy format) but ntotft = ', &
                ntotft, '. Regenerate on_fault_vars_input.nc with case.setup.'
            stop 'Stopped'
        endif
        call check( nf90_inquire_dimension(ncid, dimids3(1), len = dimlen1))
        call check( nf90_inquire_dimension(ncid, dimids3(2), len = dimlen2))
        if (dimlen1 /= nfx(1) .or. dimlen2 /= nfz(1)) then
            print *, 'netcdf_read_on_fault: ', trim(infile), &
                ' strike/dip extent (', dimlen1, dimlen2, &
                ') does not match fault 1''s mesh extent (', nfx(1), nfz(1), ').'
            stop 'Stopped'
        endif
        do i = 1, nvar
            call check( nf90_get_var(ncid, var_id(i), on_fault_vars(:, :, 1, i), &
                start = (/ i0, j0 /), count = (/ i1-i0+1, j1-j0+1 /)))
        enddo
    elseif (ndims_var == 3) then
        call check( nf90_inquire_dimension(ncid, dimids3(1), len = dimlen1))
        call check( nf90_inquire_dimension(ncid, dimids3(2), len = dimlen2))
        call check( nf90_inquire_dimension(ncid, dimids3(3), len = dimlen3))
        if (dimlen1 /= nfxMax .or. dimlen2 /= nfzMax .or. dimlen3 /= ntotft) then
            print *, 'netcdf_read_on_fault: ', trim(infile), &
                ' shape (', dimlen1, dimlen2, dimlen3, &
                ') does not match expected (nfxMax, nfzMax, ntotft) = (', &
                nfxMax, nfzMax, ntotft, ').'
            stop 'Stopped'
        endif
        do i = 1, nvar
            call check( nf90_get_var(ncid, var_id(i), on_fault_vars(:, :, :, i), &
                start = (/ i0, j0, 1 /), count = (/ i1-i0+1, j1-j0+1, ntotft /)))
        enddo
    else
        print *, 'netcdf_read_on_fault: ', trim(infile), &
            ' variable "a" has unsupported rank ', ndims_var, '; expected 2 or 3.'
        stop 'Stopped'
    endif

    do ift = 1, ntotft
        do n = 1, nftnd(ift)
            if (ddActive) then
                if (.not. fltMine(n,ift)) cycle ! par.solver = 3: another rank reads it.
            endif
            i = int((x(1,nsmp(1,n,ift)) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
            j = int((x(3,nsmp(1,n,ift)) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
            fric(FR_RSF_A,  n, ift) = on_fault_vars(i,j,ift,1) ! a
            fric(FR_RSF_B, n, ift) = on_fault_vars(i,j,ift,2) ! b
            fric(FR_RSF_DC, n, ift) = on_fault_vars(i,j,ift,3) ! Dc
            fric(FR_RSF_V0, n, ift) = on_fault_vars(i,j,ift,4) ! v0
            fric(FR_RSF_F0, n, ift) = on_fault_vars(i,j,ift,5) ! r0
            fric(FR_VINIT, n, ift) = on_fault_vars(i,j,ift,6) ! init_slip_rate
            fric(FR_TSTK0,  n, ift) = on_fault_vars(i,j,ift,7) ! shear
            fric(FR_TNRM0,  n, ift) = on_fault_vars(i,j,ift,8) ! norm
            fric(FR_STATE, n, ift) = on_fault_vars(i,j,ift,9) ! state variable
            ! The aging law (friclaw 3) carries theta, a time in seconds. The
            ! slip law (friclaw 4) carries psi = f* + b*ln(V* theta / Dc), which
            ! is dimensionless and of order f*. Compsets specify the initial
            ! state as theta, following SEAS BP8 eq. (30), so convert it here
            ! rather than handing the slip law a number 10^9 times too large:
            ! exp(psi/a) then overflows and the Newton solve returns NaN on the
            ! very first step.
            if (friclaw == 4) then
                fric(FR_STATE, n, ift) = fric(FR_RSF_F0, n, ift) &
                    + fric(FR_RSF_B, n, ift) * dlog(fric(FR_RSF_V0, n, ift) &
                    * on_fault_vars(i,j,ift,9) / fric(FR_RSF_DC, n, ift))
            endif
            ! Snapshot the initial state. The t = 0 row of the station files is
            ! written when the file is created, which happens at the end of the
            ! run, so reading fric(20) there reports the *final* state under the
            ! label t = 0. Keep the initial value so that row is honest.
            fric(FR_STATE_INIT, n, ift) = fric(FR_STATE, n, ift) ! initial state
            fric(FR_V_CURRENT, n, ift) = fric(FR_VINIT, n, ift) ! peak slip rate
            fric(FR_THETA_PC, n, ift) = abs(fric(FR_TNRM0, n, ift)) ! initialize theta_pc as abs(normal stress)
        enddo
    enddo

    ! Close the file, freeing all resources.
    call check( nf90_close(ncid))

end subroutine netcdf_read_on_fault

! Subroutine #5.
! netcdf_read_on_fault_restart reads in additional on-fault quantities from netcdf files created by previous cycles.
!
! Phase one re-reads a, b, Dc, v0, r0 from infile1 (on_fault_vars_input.nc,
! the same file netcdf_read_on_fault reads for cycle 1): rank-detected and
! coordinate-mapped exactly as there, see that subroutine's header. Phase
! two reads the previous cycle's state from infile2 (fault.r.nc, written by
! netcdf_write_on_fault) and was already ift-looped.
subroutine netcdf_read_on_fault_restart(infile1, infile2)
    use netcdf
    use globalvar
    implicit none
    character (len = 50 ) :: infile1, infile2
    integer (kind = 4)    :: ncid,  var_id(20), i, j, n, ift, nvar, ndims_var
    integer (kind = 4) :: dimids3(3), dimlen1, dimlen2, dimlen3
    integer (kind = 4), allocatable, dimension(:) :: nfx, nfz
    integer (kind = 4) :: nfxMax, nfzMax, i0, i1, j0, j1
    integer (kind = 4) :: att_status
    real (kind = dp) :: file_dip_spacing
    real (kind = dp), allocatable, dimension(:,:,:,:) :: on_fault_vars
    real (kind = dp), allocatable, dimension(:,:,:,:) :: on_fault_vars4

    ! Per-fault local grid extent, shared by both phases below.
    allocate(nfx(ntotft), nfz(ntotft))
    do ift = 1, ntotft
        nfx(ift) = int((fltxyz(2,1,ift) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
        nfz(ift) = int((fltxyz(2,3,ift) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
    enddo
    nfxMax = maxval(nfx)
    nfzMax = maxval(nfz)

    ! Read in 5 variables a, b, Dc, v0, r0.
    nvar = 5
    ! Read the whole (strike, dip) grid, or with par.solver = 3 only the
    ! rectangle that holds the fault nodes this rank owns.
    call on_fault_read_range(nfxMax, nfzMax, i0, i1, j0, j1)
    allocate(on_fault_vars(i0:i1,j0:j1,ntotft,nvar))
    on_fault_vars = 0.0d0

    ! Open the file. NF90_NOWRITE tells netCDF we want read-only access to the file.
    lastNcPath = infile1
    call check( nf90_open(trim(infile1), NF90_NOWRITE, ncid))

    ! Get the varid of the data variables, based on their names.
    call check( nf90_inq_varid(ncid, "a",  var_id(1)))
    call check( nf90_inq_varid(ncid, "b",  var_id(2)))
    call check( nf90_inq_varid(ncid, "Dc", var_id(3)))
    call check( nf90_inq_varid(ncid, "v0", var_id(4)))
    call check( nf90_inq_varid(ncid, "r0", var_id(5)))

    ! Detect the file layout from the rank of "a", as netcdf_read_on_fault does.
    dimids3 = 0
    call check( nf90_inquire_variable(ncid, var_id(1), ndims = ndims_var, dimids = dimids3))

    if (ndims_var == 2) then
        if (ntotft > 1) then
            print *, 'netcdf_read_on_fault_restart: ', trim(infile1), &
                ' has no nid_fault dimension (rank-2 legacy format) but ntotft = ', &
                ntotft, '. Regenerate on_fault_vars_input.nc with case.setup.'
            stop 'Stopped'
        endif
        call check( nf90_inquire_dimension(ncid, dimids3(1), len = dimlen1))
        call check( nf90_inquire_dimension(ncid, dimids3(2), len = dimlen2))
        if (dimlen1 /= nfx(1) .or. dimlen2 /= nfz(1)) then
            print *, 'netcdf_read_on_fault_restart: ', trim(infile1), &
                ' strike/dip extent (', dimlen1, dimlen2, &
                ') does not match fault 1''s mesh extent (', nfx(1), nfz(1), ').'
            stop 'Stopped'
        endif
        do i = 1, nvar
            call check( nf90_get_var(ncid, var_id(i), on_fault_vars(:, :, 1, i), &
                start = (/ i0, j0 /), count = (/ i1-i0+1, j1-j0+1 /)))
        enddo
    elseif (ndims_var == 3) then
        call check( nf90_inquire_dimension(ncid, dimids3(1), len = dimlen1))
        call check( nf90_inquire_dimension(ncid, dimids3(2), len = dimlen2))
        call check( nf90_inquire_dimension(ncid, dimids3(3), len = dimlen3))
        if (dimlen1 /= nfxMax .or. dimlen2 /= nfzMax .or. dimlen3 /= ntotft) then
            print *, 'netcdf_read_on_fault_restart: ', trim(infile1), &
                ' shape (', dimlen1, dimlen2, dimlen3, &
                ') does not match expected (nfxMax, nfzMax, ntotft) = (', &
                nfxMax, nfzMax, ntotft, ').'
            stop 'Stopped'
        endif
        do i = 1, nvar
            call check( nf90_get_var(ncid, var_id(i), on_fault_vars(:, :, :, i), &
                start = (/ i0, j0, 1 /), count = (/ i1-i0+1, j1-j0+1, ntotft /)))
        enddo
    else
        print *, 'netcdf_read_on_fault_restart: ', trim(infile1), &
            ' variable "a" has unsupported rank ', ndims_var, '; expected 2 or 3.'
        stop 'Stopped'
    endif

    do ift = 1, ntotft
        do n = 1, nftnd(ift)
            if (ddActive) then
                if (.not. fltMine(n,ift)) cycle ! par.solver = 3: another rank reads it.
            endif
            i = int((x(1,nsmp(1,n,ift)) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
            j = int((x(3,nsmp(1,n,ift)) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
            fric(FR_RSF_A,  n, ift) = on_fault_vars(i,j,ift,1) ! a
            fric(FR_RSF_B, n, ift) = on_fault_vars(i,j,ift,2) ! b
            fric(FR_RSF_DC, n, ift) = on_fault_vars(i,j,ift,3) ! Dc
            fric(FR_RSF_V0, n, ift) = on_fault_vars(i,j,ift,4) ! v0
            fric(FR_RSF_F0, n, ift) = on_fault_vars(i,j,ift,5) ! r0
        enddo
    enddo
    ! Close the file, freeing all resources.
    call check( nf90_close(ncid))

    deallocate(on_fault_vars)

    ! Phase two, read in initial conditions from restart files fault.r.nc
    ! (written by netcdf_write_on_fault, which carries an explicit nid_fault
    ! dimension of size ntotft and per-fault local (strike, dip) grids -- see
    ! that subroutine's header comment).
    nvar = 12
    allocate(on_fault_vars4(i0:i1,j0:j1,nvar,ntotft))
    ! Open the file. NF90_NOWRITE tells netCDF we want read-only access to the file.
    lastNcPath = infile2
    call check( nf90_open(trim(infile2), NF90_NOWRITE, ncid))

    ! Precondition: infile2's dip-axis node spacing must equal this run's dx.
    ! The j-index loop below (and nfz above) assumes it is, by dividing by
    ! dx; infile2 can be fault.dyna.r.nc copied from a coupled EQdyna cycle
    ! (scripts/case.setup), and EQdyna uses an independent dz for the same
    ! axis. A shape mismatch cannot catch this -- both codes pad to the same
    ! (nfxMax, nfzMax, ntotft) regardless of dz -- so check the stamped
    ! spacing explicitly rather than silently misaligning the fault grid
    ! along dip (PROJECT_RULES.md rule 2; PATHWAY_FORWARD.md row 5).
    ! netcdf_write_on_fault always stamps its own dx, so a same-code restart
    ! cycle (infile2 written by this program) passes unchanged.
    att_status = nf90_get_att(ncid, NF90_GLOBAL, "dip_node_spacing", file_dip_spacing)
    if (att_status /= nf90_noerr) then
        print *, 'netcdf_read_on_fault_restart: ', trim(infile2), &
            ' carries no "dip_node_spacing" global attribute, so its dip-axis', &
            ' node spacing cannot be verified against this run''s dx = ', dx, '.'
        print *, 'Two causes. (1) A coupled restart (e.g. fault.dyna.r.nc from EQdyna) must', &
            ' stamp this attribute with its own dz before EQquasi can read it.'
        print *, '(2) A restart written by an older EQquasi version that did not stamp it', &
            ' (1.19.1 did not). If EQquasi wrote the file with this run''s dx, copy it, then stamp the original:'
        print *, '  cp fault.r.nc fault.r.nc.bak'
        print *, '  python3 -c "import netCDF4; d = netCDF4.Dataset(''fault.r.nc'', ''a''); ', &
            'd.setncattr(''dip_node_spacing'', DX); d.close()"   (DX = this run''s dx)'
        print *, 'Older versions wrote single-precision files, so a run continued this way', &
            ' agrees with an all-new run only to about 1e-7.'
        stop 'Stopped'
    endif
    if (abs(file_dip_spacing - dx) > 1.0d-6 * dx) then
        print *, 'netcdf_read_on_fault_restart: ', trim(infile2), &
            ' dip-axis node spacing (', file_dip_spacing, &
            ') does not match this run''s dx (', dx, ').'
        print *, 'A coupled restart with dz /= dx misaligns the fault grid', &
            ' along dip; regenerate the restart with matching spacing.'
        stop 'Stopped'
    endif

    ! Get the varid of the data variables, based on their names.
    ! 'shear_strike', 'shear_dip', 'effective_normal', 'slip_rate' , 'state_variable', 'vxm', 'vym', 'vzm', 'vxs', 'vys', 'vzs'
    call check( nf90_inq_varid(ncid, "shear_strike",     var_id(1)))
    call check( nf90_inq_varid(ncid, "shear_dip",        var_id(2)))
    call check( nf90_inq_varid(ncid, "effective_normal", var_id(3)))
    call check( nf90_inq_varid(ncid, "slip_rate",        var_id(4)))
    call check( nf90_inq_varid(ncid, "state_variable",   var_id(5)))
    call check( nf90_inq_varid(ncid, "state_normal",     var_id(6)))
    call check( nf90_inq_varid(ncid, "vxm", var_id(7) ))
    call check( nf90_inq_varid(ncid, "vym", var_id(8) ))
    call check( nf90_inq_varid(ncid, "vzm", var_id(9) ))
    call check( nf90_inq_varid(ncid, "vxs", var_id(10)))
    call check( nf90_inq_varid(ncid, "vys", var_id(11)))
    call check( nf90_inq_varid(ncid, "vzs", var_id(12)))
    ! Read the data
    do i = 1, nvar
        call check( nf90_get_var(ncid, var_id(i), on_fault_vars4(:,:,i,:), &
            start = (/ i0, j0, 1 /), count = (/ i1-i0+1, j1-j0+1, ntotft /)))
    enddo

    do ift = 1, ntotft
        do n = 1, nftnd(ift)
            if (ddActive) then
                if (.not. fltMine(n,ift)) cycle ! par.solver = 3: another rank reads it.
            endif
            i = int((x(1,nsmp(1,n,ift)) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
            j = int((x(3,nsmp(1,n,ift)) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
            fric(FR_TSTK0,  n, ift) = on_fault_vars4(i,j,1,ift)! tstk0
            fric(FR_TDIP0, n, ift) = on_fault_vars4(i,j,2,ift)! tdip0
            fric(FR_TNRM0,  n, ift) = on_fault_vars4(i,j,3,ift)! tnorm0
            fric(FR_VINIT, n, ift) = on_fault_vars4(i,j,4,ift)! sliprate
            fric(FR_STATE, n, ift) = on_fault_vars4(i,j,5,ift)! state
            fric(FR_THETA_PC, n, ift) = on_fault_vars4(i,j,6,ift)! state_normal
            fric(FR_VXM, n, ift) = on_fault_vars4(i,j,7,ift)! vxm
            fric(FR_VYM, n, ift) = on_fault_vars4(i,j,8,ift)! vym
            fric(FR_VZM, n, ift) = on_fault_vars4(i,j,9,ift)! vzm
            fric(FR_VXS, n, ift) = on_fault_vars4(i,j,10,ift)! vxs
            fric(FR_VYS, n, ift) = on_fault_vars4(i,j,11,ift)! vys
            fric(FR_VZS, n, ift) = on_fault_vars4(i,j,12,ift)! vzs
            fric(FR_STATE_INIT, n, ift) = fric(FR_STATE, n, ift)! state at cycle start
            fric(FR_V_CURRENT, n, ift) = fric(FR_VINIT, n, ift)! peak slip rate
            !fric(FR_THETA_PC, n, ift) = abs(fric(FR_TNRM0, n, ift))! initialize theta_pc as abs(normal stress)
        enddo
    enddo
    ! Close the file, freeing all resources.
    call check( nf90_close(ncid))

    deallocate(on_fault_vars4)

end subroutine netcdf_read_on_fault_restart

! on_fault_read_range gives the (strike, dip) index range of the on-fault
! input files that a rank reads: all of it, or with par.solver = 3 the
! rectangle that holds the fault nodes the rank owns.
subroutine on_fault_read_range(nfxMax, nfzMax, i0, i1, j0, j1)
    use globalvar
    implicit none
    integer (kind = 4), intent(in)  :: nfxMax, nfzMax
    integer (kind = 4), intent(out) :: i0, i1, j0, j1
    integer (kind = 4) :: n, ift, i, j

    i0 = 1
    i1 = nfxMax
    j0 = 1
    j1 = nfzMax
    if (.not. ddActive) return

    i0 = nfxMax + 1
    i1 = 0
    j0 = nfzMax + 1
    j1 = 0
    do ift = 1, ntotft
        do n = 1, nftnd(ift)
            if (.not. fltMine(n,ift)) cycle
            i = int((x(1,nsmp(1,n,ift)) - fltxyz(1,1,ift))/dx + 0.5d0) + 1
            j = int((x(3,nsmp(1,n,ift)) - fltxyz(1,3,ift))/dx + 0.5d0) + 1
            i0 = min(i0, i)
            i1 = max(i1, i)
            j0 = min(j0, j)
            j1 = max(j1, j)
        enddo
    enddo
    if (i1 < i0) then ! this rank owns no fault node: read one value, use none
        i0 = 1
        i1 = 1
        j0 = 1
        j1 = 1
    endif
end subroutine on_fault_read_range

subroutine check(status)
    use netcdf
    use globalvar, only: lastNcPath, ddActive, IERR
    include 'mpif.h'
    integer, intent ( in) :: status
    
    if(status /= nf90_noerr) then 
      print *, 'netCDF error: ', trim(nf90_strerror(status))
      print *, 'while handling: ', trim(lastNcPath)
      flush(6)
      if (ddActive) call MPI_ABORT(MPI_COMM_WORLD, 1, IERR) ! par.solver = 3: a rank reads its own part
      stop "Stopped"
    end if
end subroutine check  