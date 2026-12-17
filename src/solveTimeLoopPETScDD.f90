! Output writers of the distributed time loop (par.solver = 3), module procedures
! since refactor step 3a: each names the globalvar entities it uses (use ... only)
! and takes what the loop owns as arguments. None uses PETSc.
module ddOutputWriters
contains

subroutine ddColsToFile(fname, vname, idname, m, n, gi, gv)
    ! Columns gi(1:n) of the m-row variable vname of the netCDF file fname,
    ! and the same entries of its index variable idname, from every rank.
    ! gi are whole-mesh numbers, increasing. Rank 0 has written the file's
    ! header (netcdf_write); it takes one rank's columns at a time and
    ! writes each run of consecutive numbers, so it never holds more than
    ! one rank's part. Integers travel as doubles, which is exact.
    use globalvar, only: dp, me, nprocs, IERR, lastNcPath
    use mpi
    use netcdf
    implicit none
    character (len = *), intent(in) :: fname, vname, idname
    integer (kind = 4), intent(in) :: m, n, gi(n)
    real (kind = dp), intent(in) :: gv(m,n)
    integer (kind = 4), allocatable :: ri(:)
    real (kind = dp), allocatable :: rv(:,:)
    integer (kind = 4) :: ncid, vid, iid, rr, q1, q2, cnt(1)
    cnt(1) = n
    if (me /= 0) then
        call MPI_Send(cnt, 1, MPI_INTEGER, 0, 71, MPI_COMM_WORLD, IERR)
        call MPI_Send(gi, n, MPI_INTEGER, 0, 72, MPI_COMM_WORLD, IERR)
        call MPI_Send(gv, m*n, MPI_DOUBLE_PRECISION, 0, 73, MPI_COMM_WORLD, IERR)
        return
    endif
    lastNcPath = fname
    call check(nf90_open(trim(fname), NF90_WRITE, ncid))
    call check(nf90_inq_varid(ncid, vname, vid))
    call check(nf90_inq_varid(ncid, idname, iid))
    do rr = 0, nprocs-1
        if (rr == 0) then
            allocate(ri(n), rv(m,n))
            ri = gi
            rv = gv
        else
            call MPI_Recv(cnt, 1, MPI_INTEGER, rr, 71, MPI_COMM_WORLD, MPI_STATUS_IGNORE, IERR)
            allocate(ri(cnt(1)), rv(m,cnt(1)))
            call MPI_Recv(ri, cnt(1), MPI_INTEGER, rr, 72, MPI_COMM_WORLD, MPI_STATUS_IGNORE, IERR)
            call MPI_Recv(rv, m*cnt(1), MPI_DOUBLE_PRECISION, rr, 73, MPI_COMM_WORLD, &
                MPI_STATUS_IGNORE, IERR)
        endif
        q1 = 1
        do while (q1 <= cnt(1))
            q2 = q1
            do while (q2 < cnt(1))
                if (ri(q2+1) /= ri(q2) + 1) exit
                q2 = q2 + 1
            enddo
            call check(nf90_put_var(ncid, vid, rv(:,q1:q2), start = (/ 1, ri(q1) /), &
                count = (/ m, q2-q1+1 /)))
            call check(nf90_put_var(ncid, iid, ri(q1:q2), start = (/ ri(q1) /), &
                count = (/ q2-q1+1 /)))
            q1 = q2 + 1
        enddo
        deallocate(ri, rv)
    enddo
    call check(nf90_close(ncid))
end subroutine ddColsToFile

subroutine ddWriteNodal(fname, ftype, vname, a, nodeOwner, gnode, nOwnNodes)
    ! A whole-mesh nodal file, netcdf_write's 'coor' or 'disp': the header
    ! from rank 0, then every rank's own nodes.
    use globalvar, only: dp, me, numnp, ddGlobal, ndof
    implicit none
    character (len = 50) :: fname, ftype
    character (len = *), intent(in) :: vname
    real (kind = dp), intent(in) :: a(:,:)
    integer (kind = 4), intent(in) :: nodeOwner(:), gnode(:), nOwnNodes
    integer (kind = 4), allocatable :: gi(:)
    real (kind = dp), allocatable :: gv(:,:)
    integer (kind = 4) :: nn, q, keep
    if (me == 0) then
        keep = numnp
        numnp = ddGlobal(1)
        call netcdf_write(fname, ftype)
        numnp = keep
    endif
    allocate(gi(nOwnNodes), gv(ndof,nOwnNodes))
    q = 0
    do nn = 1, numnp
        if (nodeOwner(nn) == me) then
            q = q + 1
            gi(q) = gnode(nn)
            gv(:,q) = a(:,nn)
        endif
    enddo
    call ddColsToFile(fname, vname, 'node_id', ndof, nOwnNodes, gi, gv)
    deallocate(gi, gv)
end subroutine ddWriteNodal

subroutine ddWriteMeshFiles(nodeOwner, gnode, nOwnNodes)
    ! eqquasi.mesh.{coor,ien,nsmp}.nc in whole-mesh numbering, as solvers
    ! 1 and 2 write them from checkAndReport. Each rank sends its own
    ! nodes, elements and fault-1 pairs.
    use globalvar, only: dp, me, outDir, x, numel, ddGlobal, ddBox, nzt, nyt, nen, ien, &
        nftnd, nftmx, fltMine, nsmp
    implicit none
    integer (kind = 4), intent(in) :: nodeOwner(:), gnode(:), nOwnNodes
    integer (kind = 4), allocatable :: gi(:)
    real (kind = dp), allocatable :: gv(:,:)
    integer (kind = 4) :: jx, jy, jz, ee, kk, ii, q, keep
    character (len = 50) :: fname, ftype

    fname = trim(outDir)//'eqquasi.mesh.coor.nc'
    ftype = 'coor'
    call ddWriteNodal(fname, ftype, 'coordinates', x, nodeOwner, gnode, nOwnNodes)

    ! Elements: whole-mesh element number, and its eight whole-mesh nodes.
    fname = trim(outDir)//'eqquasi.mesh.ien.nc'
    ftype = 'ien'
    if (me == 0) then
        keep = numel
        numel = ddGlobal(2)
        call netcdf_write(fname, ftype)
        numel = keep
    endif
    allocate(gi(numel), gv(nen,numel))
    ee = 0
    do jx = ddBox(1,1)+1, ddBox(2,1)
        do jz = ddBox(1,3)+1, ddBox(2,3)
            do jy = ddBox(1,2)+1, ddBox(2,2)
                ee = ee + 1
                gi(ee) = ((jx-2)*(nzt-1) + (jz-2))*(nyt-1) + jy - 1
                do kk = 1, nen
                    gv(kk,ee) = gnode(ien(kk,ee))
                enddo
            enddo
        enddo
    enddo
    call ddColsToFile(fname, 'node_id', 'element_id', nen, numel, gi, gv)
    deallocate(gi, gv)

    ! Split-node pairs of fault 1 (all netcdf_write stores): whole-mesh
    ! node numbers from each pair's owner. The file has nftmx columns;
    ! rank 0 writes zero past the fault's last node.
    fname = trim(outDir)//'eqquasi.mesh.nsmp.nc'
    ftype = 'nsmp'
    if (me == 0) call netcdf_write(fname, ftype)
    q = count(fltMine(1:nftnd(1),1))
    if (me == 0) q = q + nftmx - nftnd(1)
    allocate(gi(q), gv(2,q))
    gv = 0.0d0
    q = 0
    do ii = 1, nftnd(1)
        if (fltMine(ii,1)) then
            q = q + 1
            gi(q) = ii
            gv(1,q) = gnode(nsmp(1,ii,1))
            gv(2,q) = gnode(nsmp(2,ii,1))
        endif
    enddo
    if (me == 0) then
        do ii = nftnd(1)+1, nftmx
            q = q + 1
            gi(q) = ii
        enddo
    endif
    call ddColsToFile(fname, 'node_id', 'fault_node_id', 2, q, gi, gv)
    deallocate(gi, gv)
end subroutine ddWriteMeshFiles

subroutine ddIOCheck(fname)
    ! MPI-IO returns its errors; none is survivable here.
    use globalvar, only: me, IERR
    use mpi
    implicit none
    character (len = *), intent(in) :: fname
    if (IERR == MPI_SUCCESS) return
    write(*,*) 'par.solver=3: rank', me, 'MPI-IO failed on ', trim(fname)
    flush(6)
    call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
end subroutine ddIOCheck

subroutine ddTextRecords(fname, reclen, n, pos, buf, append)
    ! This rank's n lines of a text file whose lines all have reclen bytes
    ! (newline included): line q goes to record pos(q), 0-based and
    ! increasing, counted from the start of the file, or from its present
    ! end when append is set. Called by every rank; no rank sees another
    ! rank's lines.
    use globalvar, only: me, IERR
    use mpi
    implicit none
    character (len = *), intent(in) :: fname
    integer (kind = 4), intent(in) :: reclen, n, pos(n)
    character (len = reclen), intent(in) :: buf(n)
    logical, intent(in) :: append
    integer (kind = 4) :: fh, q1, q2
    integer (kind = MPI_OFFSET_KIND) :: base, off
    call MPI_File_open(MPI_COMM_WORLD, trim(fname), ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), &
        MPI_INFO_NULL, fh, IERR)
    call ddIOCheck(fname)
    base = 0
    if (append) then
        if (me == 0) then
            call MPI_File_get_size(fh, base, IERR)
            call ddIOCheck(fname)
        endif
        call MPI_Bcast(base, 1, MPI_OFFSET, 0, MPI_COMM_WORLD, IERR)
    else
        call MPI_File_set_size(fh, base, IERR)
        call ddIOCheck(fname)
    endif
    q1 = 1
    do while (q1 <= n)
        q2 = q1
        do while (q2 < n)
            if (pos(q2+1) /= pos(q2) + 1) exit
            q2 = q2 + 1
        enddo
        off = base + int(pos(q1), MPI_OFFSET_KIND)*reclen
        call MPI_File_write_at(fh, off, buf(q1:q2), reclen*(q2-q1+1), MPI_CHARACTER, &
            MPI_STATUS_IGNORE, IERR)
        call ddIOCheck(fname)
        q1 = q2 + 1
    enddo
    call MPI_File_close(fh, IERR)
    call ddIOCheck(fname)
end subroutine ddTextRecords

subroutine ddProfSetup(profN, profI, profP)
    ! Which fault-1 nodes go to p1output.txt (k = 1) and p2output.txt
    ! (k = 2) -- output_prof's own coordinate tests, bp 5 and 7 -- and for
    ! the ones this rank owns, profI(q,k), the line profP(q,k) they take
    ! in each block of lines: the number of profile nodes before them on
    ! the fault. One integer per fault node and file, summed over ranks,
    ! once.
    use globalvar, only: dp, bp, x, nftnd, nsmp, fltMine, IERR
    use mpi
    implicit none
    integer (kind = 4), intent(inout) :: profN(2)
    integer (kind = 4), allocatable, intent(inout) :: profI(:,:), profP(:,:)
    integer (kind = 4), allocatable :: flag(:)
    integer (kind = 4) :: ii, kk, nf, cnt
    real (kind = dp) :: xx, zz
    logical :: s1, s2
    nf = nftnd(1)
    cnt = count(fltMine(1:nf,1))
    allocate(flag(2*max(1,nf)), profI(max(1,cnt),2), profP(max(1,cnt),2))
    flag = 0
    do ii = 1, nf
        if (.not. fltMine(ii,1)) cycle
        xx = x(1,nsmp(1,ii,1))
        zz = x(3,nsmp(1,ii,1))
        if (bp == 5) then
            s1 = abs(xx)<=38.0d3.and.abs(zz-(-10.0d3))<0.01d0
            s2 = abs(xx)<=0.01d0.and.abs(zz)<=40.0d3
        else
            s1 = abs(zz-0.0d3)<0.01d0
            s2 = abs(xx)<=0.01d0
        endif
        if (s1) flag(ii) = 1
        if (s2) flag(nf+ii) = 1
    enddo
    call MPI_Allreduce(MPI_IN_PLACE, flag, 2*nf, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, IERR)
    profN = 0
    do kk = 1, 2
        cnt = 0
        do ii = 1, nf
            if (flag((kk-1)*nf+ii) == 0) cycle
            if (fltMine(ii,1)) then
                profN(kk) = profN(kk) + 1
                profI(profN(kk),kk) = ii
                profP(profN(kk),kk) = cnt
            endif
            cnt = cnt + 1
        enddo
    enddo
    deallocate(flag)
end subroutine ddProfSetup

subroutine ddWriteProf(profN, profI, profP)
    ! One block of lines appended to p1output.txt and p2output.txt, as
    ! output_prof writes it: each rank its own profile nodes' lines.
    use globalvar, only: dp, time, fric, outDir, FR_SLIP_S, FR_SLIP_D, FR_TSTK, FR_TDIP
    implicit none
    integer (kind = 4), intent(in) :: profN(2), profI(:,:), profP(:,:)
    character (len = 162), allocatable :: buf(:)
    character (len = 12) :: pname(2)
    integer (kind = 4) :: kk, q, ii
    pname = (/ 'p1output.txt', 'p2output.txt' /)
    do kk = 1, 2
        allocate(buf(profN(kk)))
        do q = 1, profN(kk)
            ii = profI(q,kk)
            write(buf(q)(1:161),'(1x,5e32.21e4)') time,fric(FR_SLIP_S,ii,1),fric(FR_SLIP_D,ii,1),fric(FR_TSTK,ii,1),fric(FR_TDIP,ii,1)
            buf(q)(162:162) = achar(10)
        enddo
        call ddTextRecords(trim(outDir)//pname(kk), 162, profN(kk), profP(1:profN(kk),kk), buf, .true.)
        deallocate(buf)
    enddo
end subroutine ddWriteProf

subroutine ddWriteCplot
    ! cplot_<fault>EQquasi.txt and cplot_<fault>ruptarea_trac_slip.txt, one
    ! line per fault node in the fault's node order, as
    ! output_onfault_transfer and output_ruptarea_trac_slip write them:
    ! each rank its own nodes' lines.
    use globalvar, only: dp, ntotft, nftnd, fltMine, x, nsmp, fric, fnft, outDir, FR_V_TRIAL, &
        FR_STATE, FR_TSTK, FR_TDIP, FR_TNRM, FR_VXM, FR_VYM, FR_VZM, FR_VXS, FR_VYS, FR_VZS, &
        FR_SPARE44, FR_SPARE45, FR_RUPT_AREA, FR_RUPT_SLIP, FR_TRACT_START, FR_TRACT_END
    implicit none
    character (len = 514), allocatable :: b1(:)
    character (len = 130), allocatable :: b2(:)
    integer (kind = 4), allocatable :: pos(:)
    integer (kind = 4) :: ii, jft, q
    character (len = 8) :: fttmp, faultTag
    do jft = 1, ntotft
        if (nftnd(jft) <= 0) cycle
        fttmp = faultTag(jft)
        q = count(fltMine(1:nftnd(jft),jft))
        allocate(pos(q), b1(q), b2(q))
        q = 0
        do ii = 1, nftnd(jft)
            if (.not. fltMine(ii,jft)) cycle
            q = q + 1
            pos(q) = ii - 1
            write(b1(q)(1:513),'(1x,16e32.21e4)') x(1,nsmp(1,ii,jft)), -x(3,nsmp(1,ii,jft)), &
                fric(FR_V_TRIAL,ii,jft), fric(FR_STATE,ii,jft), fric(FR_TSTK,ii,jft), &
                fric(FR_TDIP,ii,jft), fric(FR_TNRM,ii,jft), &
                fric(FR_VXM,ii,jft), fric(FR_VYM,ii,jft), fric(FR_VZM,ii,jft), &
                fric(FR_VXS,ii,jft), fric(FR_VYS,ii,jft), fric(FR_VZS,ii,jft), &
                fric(FR_SPARE44,ii,jft), fric(FR_SPARE45,ii,jft), fnft(ii,jft)
            b1(q)(514:514) = achar(10)
            write(b2(q)(1:129),'(1x,4e32.21e4)') fric(FR_RUPT_AREA,ii,jft), fric(FR_RUPT_SLIP,ii,jft), &
                fric(FR_TRACT_START,ii,jft), fric(FR_TRACT_END,ii,jft)
            b2(q)(130:130) = achar(10)
        enddo
        call ddTextRecords(trim(outDir)//'cplot_'//trim(fttmp)//'EQquasi.txt', 514, q, pos, b1, .false.)
        call ddTextRecords(trim(outDir)//'cplot_'//trim(fttmp)//'ruptarea_trac_slip.txt', 130, q, pos, &
            b2, .false.)
        deallocate(pos, b1, b2)
    enddo
end subroutine ddWriteCplot

subroutine ddProfLines
    ! bp 8, the section 4.3 files: each rank recorded the profile-line
    ! nodes it owns (bp8_profile_record) and holds zero for the others,
    ! so the sum over ranks is the line. Ten line histories, once; rank 0
    ! writes them (output_bp8_profiles).
    use globalvar, only: IERR, nProfRec, nProfMax, nProfStrike, nProfDepth, &
        profS2s, profS3s, profT2s, profT3s, profPs, profS2d, profS3d, profT2d, profT3d, profPd
    use mpi
    implicit none
    integer (kind = 4) :: ns, nd
    if (nProfRec == 0) return
    ns = nProfMax*nProfStrike
    nd = nProfMax*nProfDepth
    call MPI_Allreduce(MPI_IN_PLACE, profS2s, ns, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profS3s, ns, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profT2s, ns, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profT3s, ns, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profPs,  ns, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profS2d, nd, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profS3d, nd, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profT2d, nd, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profT3d, nd, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(MPI_IN_PLACE, profPd,  nd, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
end subroutine ddProfLines

end module ddOutputWriters

! Slip-to-traction operator procedures of the distributed time loop (par.solver = 4),
! module procedures since refactor steps 3b and 3c: ddS2tW, ddS2tRhs,
! ddS2tRedistribute, ddS2tA2A (3b, no PETSc) and ddS2tSetState, ddS2tBuild,
! ddS2tApply, ddS2tStations with the fault-pair helpers they call, ddFltPack,
! ddFltUnpack, ddFltReverse and ddBoundFtKu (3c, PETSc: use petscksp inside each).
! Each names the globalvar entities it uses (use ... only) and takes what the
! loop owns as arguments; the ghosted fault Vec, the PC and the factor Mat are
! arguments, their scratch (floc, parr, perr, xloc, Bmm, Xmm, elemu, ntag) is local.
#include <petsc/finclude/petscksp.h>
module ddS2tOperator
contains

function ddS2tW(code)
    ! Prescribed far-field velocity of a constrained dof, the same
    ! code table as ddBoundLoad.
    use globalvar, only: dp, far_load_rate, far_norm_load_vel
    implicit none
    real (kind = dp) :: ddS2tW
    integer (kind = 4), intent(in) :: code
    if (code == -2) then
        ddS2tW = -far_load_rate
    elseif (code == -3) then
        ddS2tW = far_load_rate
    elseif (code == -21) then
        ddS2tW = -far_norm_load_vel
    elseif (code == -31) then
        ddS2tW = far_norm_load_vel
    else
        ddS2tW = 0.0d0
    endif
end function ddS2tW

subroutine ddS2tRhs(nBE, beEl, beIdx, beEs, rloc, ntag, elemu)
    ! The right-hand side of ddBoundLoad from the current constmp
    ! (second half of ddBoundLoad, unchanged).
    use globalvar, only: dp, nen, ndof, nee, ien, constmp
    implicit none
    integer (kind = 4), intent(in) :: nBE, beEl(:), beIdx(:,:)
    real (kind = dp), intent(in) :: beEs(:,:,:)
    real (kind = dp), intent(out) :: rloc(:)
    integer (kind = 4), intent(out) :: ntag
    real (kind = dp), intent(inout) :: elemu(nee)
    integer (kind = 4) :: ii, jj, nn, b
    rloc = 0.0d0
    do b = 1, nBE
        ntag = 0
        do ii = 1, nen
            nn = ien(ii,beEl(b))
            do jj = 1, ndof
                ntag = ntag + 1
                elemu(ntag) = constmp(jj,nn)
            enddo
        enddo
        do jj = 1, nee
            if (beIdx(jj,b) == 0) then
                do ii = 1, nee
                    if (beIdx(ii,b) > 0) then
                        rloc(beIdx(ii,b)) = rloc(beIdx(ii,b)) - beEs(ii,jj,b)*elemu(jj)
                    endif
                enddo
            endif
        enddo
    enddo
end subroutine ddS2tRhs

subroutine ddS2tRedistribute(s2tNcol, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tS, s2tC, s2tY, s2tYall)
    ! Owner layout (rows s2tDsp(me)+1.. of count s2tCnt(me)) to the even layout
    ! (rank r: rows ncol*r/nprocs+1 .. ncol*(r+1)/nprocs). Both are contiguous
    ! partitions of the same global row order, so every rank sends a contiguous
    ! row block to each overlapping rank; columns go in chunks of cb.
    use globalvar, only: dp, me, nprocs, IERR
    use mpi
    implicit none
    integer (kind = 4), intent(in) :: s2tNcol, s2tCnt(0:nprocs-1), s2tDsp(0:nprocs-1)
    integer (kind = 4), allocatable, intent(inout) :: s2tCntB(:), s2tDspB(:)
    integer (kind = 4), intent(out) :: s2tNrB
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tY(:), s2tYall(:)
    integer (kind = 4), parameter :: cb = 64
    integer (kind = 4) :: r, c0, nc, k, nrOld, o, lo, hi
    integer (kind = 4), allocatable :: sc(:), sd(:), rc(:), rd(:)
    real (kind = dp), allocatable :: sb(:), rb(:), Sn(:,:), Cn(:)
    real (kind = dp), allocatable :: cfull(:)
    nrOld = s2tCnt(me)
    allocate(s2tCntB(0:nprocs-1), s2tDspB(0:nprocs-1))
    do r = 0, nprocs-1
        s2tDspB(r) = int((int(s2tNcol,8)*r)/nprocs, 4)
        s2tCntB(r) = int((int(s2tNcol,8)*(r+1))/nprocs, 4) - s2tDspB(r)
    enddo
    s2tNrB = s2tCntB(me)
    allocate(sc(0:nprocs-1), sd(0:nprocs-1), rc(0:nprocs-1), rd(0:nprocs-1))
    ! rows I send to r: overlap of my old block with r's new block; rows I
    ! receive from r: overlap of r's old block with my new block
    do r = 0, nprocs-1
        lo = max(s2tDsp(me), s2tDspB(r))
        hi = min(s2tDsp(me)+s2tCnt(me), s2tDspB(r)+s2tCntB(r))
        sc(r) = max(0, hi-lo)
        lo = max(s2tDsp(r), s2tDspB(me))
        hi = min(s2tDsp(r)+s2tCnt(r), s2tDspB(me)+s2tCntB(me))
        rc(r) = max(0, hi-lo)
    enddo
    allocate(Sn(max(1,s2tNrB), s2tNcol), Cn(max(1,s2tNrB)), stat = k)
    if (k /= 0) then
        write(*,'(A,I0,A,I0,A,I0,A,F0.2,A)') 'EQ_S2T: rank ', me, ' cannot allocate the redistributed operator block: ', &
            max(1,s2tNrB), ' rows x ', s2tNcol, ' columns = ', 8.0d0*dble(max(1,s2tNrB))*dble(s2tNcol)/1.0d9, &
            ' GB (the old and the new layout are held together while rows move)'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    allocate(sb(max(1,sum(sc))*cb), rb(max(1,sum(rc))*cb))
    do c0 = 1, s2tNcol, cb
        nc = min(cb, s2tNcol-c0+1)
        o = 0
        do r = 0, nprocs-1
            sd(r) = o
            lo = max(s2tDsp(me), s2tDspB(r))
            if (sc(r) > 0) then
                do k = 1, nc
                    sb(o+1:o+sc(r)) = s2tS(lo-s2tDsp(me)+1:lo-s2tDsp(me)+sc(r), c0+k-1)
                    o = o + sc(r)
                enddo
            endif
        enddo
        o = 0
        do r = 0, nprocs-1
            rd(r) = o
            o = o + rc(r)*nc
        enddo
        call ddS2tA2A(sb, sc*nc, sd, rb, rc*nc, rd)
        do r = 0, nprocs-1
            if (rc(r) > 0) then
                lo = max(s2tDsp(r), s2tDspB(me))
                o = rd(r)
                do k = 1, nc
                    Sn(lo-s2tDspB(me)+1:lo-s2tDspB(me)+rc(r), c0+k-1) = rb(o+1:o+rc(r))
                    o = o + rc(r)
                enddo
            endif
        enddo
    enddo
    ! the far-field column: gather whole, slice (s2tNcol doubles)
    allocate(cfull(s2tNcol))
    call MPI_Allgatherv(s2tC, nrOld, MPI_DOUBLE_PRECISION, cfull, s2tCnt, s2tDsp, &
        MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, IERR)
    if (s2tNrB > 0) Cn(1:s2tNrB) = cfull(s2tDspB(me)+1:s2tDspB(me)+s2tNrB)
    call move_alloc(Sn, s2tS)
    call move_alloc(Cn, s2tC)
    allocate(s2tY(max(1,s2tNrB)), s2tYall(s2tNcol))
    s2tY = 0.0d0
end subroutine ddS2tRedistribute

subroutine ddS2tA2A(sb, sc, sd, rb, rc, rd)
    use globalvar, only: dp, nprocs, IERR
    use mpi
    implicit none
    real (kind = dp), intent(in) :: sb(*)
    real (kind = dp), intent(inout) :: rb(*)
    integer (kind = 4), intent(in) :: sc(0:nprocs-1), sd(0:nprocs-1), rc(0:nprocs-1), rd(0:nprocs-1)
    call MPI_Alltoallv(sb, sc, sd, MPI_DOUBLE_PRECISION, rb, rc, rd, MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, IERR)
end subroutine ddS2tA2A


subroutine ddFltPack(a, fvec, nLocF, locFlt)
    ! Own and ghost fault pairs of a into the ghosted fault Vec fvec (six values per pair).
    use globalvar, only: dp, ndof, numnp, nsmp
    use petscksp
    implicit none
    real (kind = dp), intent(in) :: a(ndof,numnp)
    Vec :: fvec
    integer (kind = 4), intent(in) :: nLocF, locFlt(:,:)
    Vec :: floc
    PetscErrorCode :: perr
    PetscScalar, pointer :: parr(:)
    integer (kind = 4) :: ll, kk
    call VecGhostGetLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call VecGetArray(floc, parr, perr)
    CHKERRA(perr)
    do ll = 1, nLocF
        do kk = 1, 3
            parr(6*(ll-1)+kk)   = a(kk, nsmp(1,locFlt(1,ll),locFlt(2,ll)))
            parr(6*(ll-1)+3+kk) = a(kk, nsmp(2,locFlt(1,ll),locFlt(2,ll)))
        enddo
    enddo
    call VecRestoreArray(floc, parr, perr)
    CHKERRA(perr)
    call VecGhostRestoreLocalForm(fvec, floc, perr)
    CHKERRA(perr)
end subroutine ddFltPack

subroutine ddFltUnpack(a, l1, l2, fvec, locFlt)
    ! Pairs l1..l2 of the ghosted fault Vec fvec back into a.
    use globalvar, only: dp, ndof, numnp, nsmp
    use petscksp
    implicit none
    real (kind = dp), intent(inout) :: a(ndof,numnp)
    integer (kind = 4), intent(in) :: l1, l2
    Vec :: fvec
    integer (kind = 4), intent(in) :: locFlt(:,:)
    Vec :: floc
    PetscErrorCode :: perr
    PetscScalar, pointer :: parr(:)
    integer (kind = 4) :: ll, kk
    call VecGhostGetLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call VecGetArray(floc, parr, perr)
    CHKERRA(perr)
    do ll = l1, l2
        do kk = 1, 3
            a(kk, nsmp(1,locFlt(1,ll),locFlt(2,ll))) = parr(6*(ll-1)+kk)
            a(kk, nsmp(2,locFlt(1,ll),locFlt(2,ll))) = parr(6*(ll-1)+3+kk)
        enddo
    enddo
    call VecRestoreArray(floc, parr, perr)
    CHKERRA(perr)
    call VecGhostRestoreLocalForm(fvec, floc, perr)
    CHKERRA(perr)
end subroutine ddFltUnpack

subroutine ddFltReverse(a, fvec, nOwnF, nLocF, locFlt)
    ! Sum every rank's part of a fault-pair quantity at the pair's owner.
    use globalvar, only: dp, ndof, numnp
    use petscksp
    implicit none
    real (kind = dp), intent(inout) :: a(ndof,numnp)
    Vec :: fvec
    integer (kind = 4), intent(in) :: nOwnF, nLocF, locFlt(:,:)
    PetscErrorCode :: perr
    call ddFltPack(a, fvec, nLocF, locFlt)
    call VecGhostUpdateBegin(fvec, ADD_VALUES, SCATTER_REVERSE, perr)
    CHKERRA(perr)
    call VecGhostUpdateEnd(fvec, ADD_VALUES, SCATTER_REVERSE, perr)
    CHKERRA(perr)
    call ddFltUnpack(a, 1, nOwnF, fvec, locFlt)
end subroutine ddFltReverse

subroutine ddBoundFtKu(nBE, beEl, beEs, fvec, nOwnF, nLocF, locFlt)
    ! bound_ft_ku on this rank: -K u at the constrained nodes of own
    ! fault elements; the parts are then summed at each pair's owner.
    use globalvar, only: dp, ndof, nen, nee, et, ien, id, itag, consf, constmp, cons
    use petscksp
    implicit none
    integer (kind = 4), intent(in) :: nBE, beEl(:), nOwnF, nLocF, locFlt(:,:)
    real (kind = dp), intent(in) :: beEs(:,:,:)
    Vec :: fvec
    integer (kind = 4) :: ii, jj, mm, nn, b, ntag
    real (kind = dp) :: elemu(nee)
    consf = 0.0d0
    do b = 1, nBE
        if (et(beEl(b)) /= 2) cycle
        ntag = 0
        do ii = 1, nen
            nn = ien(ii,beEl(b))
            do jj = 1, ndof
                ntag = ntag + 1
                if (itag == 0) then
                    elemu(ntag) = constmp(jj,nn)
                else
                    elemu(ntag) = cons(jj,nn)
                endif
            enddo
        enddo
        do ii = 1, nen
            nn = ien(ii,beEl(b))
            do jj = 1, ndof
                if (id(jj,nn) < 0) then
                    do mm = 1, nee
                        consf(jj,nn) = consf(jj,nn) - beEs((ii-1)*3+jj,mm,b)*elemu(mm)
                    enddo
                endif
            enddo
        enddo
    enddo
    call ddFltReverse(consf, fvec, nOwnF, nLocF, locFlt)
end subroutine ddBoundFtKu

subroutine ddS2tSetState(gc, s2tNcol, s2tDsp, fvec, nOwnF, nLocF, locFlt)
    ! constmp = unit fault-pair dof gc (0-based, global pair order),
    ! or the far-field velocity pattern when gc == s2tNcol, or zero.
    use globalvar, only: me, ndof, numnp, id, constmp
    use petscksp
    implicit none
    integer (kind = 4), intent(in) :: gc, s2tNcol, nOwnF, nLocF, locFlt(:,:)
    integer (kind = 4), allocatable, intent(in) :: s2tDsp(:)
    Vec :: fvec
    Vec :: floc
    PetscErrorCode :: perr
    PetscScalar, pointer :: parr(:)
    integer (kind = 4) :: nn, jj
    constmp = 0.0d0
    if (gc == s2tNcol) then
        do nn = 1, numnp
            if (id(1,nn) > 0) cycle
            do jj = 1, ndof
                constmp(jj,nn) = ddS2tW(id(jj,nn))
            enddo
        enddo
    endif
    call VecGhostGetLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call VecGetArray(floc, parr, perr)
    CHKERRA(perr)
    parr = 0.0d0
    if (gc >= s2tDsp(me) .and. gc < s2tDsp(me) + 6*nOwnF) parr(gc - s2tDsp(me) + 1) = 1.0d0
    call VecRestoreArray(floc, parr, perr)
    CHKERRA(perr)
    call VecGhostRestoreLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call VecGhostUpdateBegin(fvec, INSERT_VALUES, SCATTER_FORWARD, perr)
    CHKERRA(perr)
    call VecGhostUpdateEnd(fvec, INSERT_VALUES, SCATTER_FORWARD, perr)
    CHKERRA(perr)
    call ddFltUnpack(constmp, 1, nLocF, fvec, locFlt)
end subroutine ddS2tSetState

subroutine ddS2tBuild(pc, fvec, bvec, xvec, Fmm, pnOwn, pneq, pnLoc, allLoc, nOwnF, nLocF, locFlt, nBE, beEl, beIdx, beEs, &
    rloc, uloc, lbase, nLocDof, stnNode, &
    s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, &
    s2tSu, s2tCu, s2tU, s2tUprev, s2tBuildSec, farOnly)
    ! Dense S (6*nOwnF local rows per rank, s2tNcol columns) and the far-field
    ! column s2tC, by MatMatTransposeSolve on the MUMPS factor, 32 columns per
    ! batch; the right-hand sides are sparse and go in as a transposed AIJ block.
    ! farOnly (the Schur driver, -eq_s2t_schur): only the far-field column (s2tC,
    ! s2tCu) is solved, s2tS and s2tSu stay zero, and the routine returns before the
    ! redistribution; ddS2tSchurFill fills them and redistributes.
    use globalvar, only: dp, me, nprocs, IERR, ndof, nee, numnp, n4out, nsmp, id, itag, consf, constmp
    use petscksp
    use mpi
    implicit none
    PC :: pc
    Vec :: fvec, bvec, xvec, xloc, floc
    Mat :: Fmm, Bmm, Xmm
    PetscInt, intent(in) :: pnOwn, pneq, pnLoc
    PetscInt, intent(in) :: allLoc(:)
    integer (kind = 4), intent(in) :: nOwnF, nLocF, locFlt(:,:), nBE, beEl(:), beIdx(:,:), nLocDof, lbase(:)
    real (kind = dp), intent(in) :: beEs(:,:,:)
    real (kind = dp), intent(inout) :: rloc(:), uloc(:)
    integer (kind = 4), allocatable, intent(in) :: stnNode(:)
    integer (kind = 4), allocatable, intent(inout) :: s2tCnt(:), s2tDsp(:), s2tCntB(:), s2tDspB(:)
    integer (kind = 4), intent(inout) :: s2tNrB, s2tNcol, s2tNst
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tGall(:), s2tOwn(:), s2tY(:), s2tYall(:)
    logical, allocatable, intent(inout) :: s2tPair(:)
    real (kind = dp), allocatable, intent(inout) :: s2tSu(:,:), s2tCu(:), s2tU(:), s2tUprev(:)
    real (kind = dp), intent(inout) :: s2tBuildSec
    logical, intent(in) :: farOnly
    PetscErrorCode :: perr
    PetscScalar, pointer :: parr(:)
    character (len = 16) :: pcTypeStr
    integer (kind = 4) :: gc0
    integer (kind = 4) :: i, r, ntag
    real (kind = dp) :: elemu(nee)
    integer (kind = 4), parameter :: nbat0 = 32
    integer (kind = 4) :: ibat, kk, gc, nbat, nn, ll, jj, nr
    PetscInt :: pk, pnb
    Vec :: vcol
    real (kind = dp) :: t0
    Mat :: Btm
    PetscInt :: rs, re, ri(1), ci(1), pz0 = 0, pone = 1
    PetscInt, allocatable :: dnzA(:), onzA(:)
    PetscScalar :: vv(1)
    integer (kind = 4), allocatable :: lrow(:), lcol(:), grow(:), gcol(:), rcnt(:), rdsp(:), tmpi(:)
    real (kind = dp), allocatable :: lval(:), gval(:), tmpr(:)
    integer (kind = 4) :: nlz, cap, ntot, ie, r0
    ! The operator is built on the MUMPS factor: any other factor solver
    ! stops the run on every rank. pcTypeStr (set to 'cholesky' after the
    ! loop's KSP check) is the scratch for the factor type name here.
    call PCFactorGetMatSolverType(pc, pcTypeStr, perr)
    CHKERRA(perr)
    if (trim(pcTypeStr) /= MATSOLVERMUMPS) then
        if (me == 0) write(*,'(A,A,A)') "EQ_S2T: the factor solver type is '", trim(pcTypeStr), "', not mumps"
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    pcTypeStr = 'cholesky'
    t0 = MPI_Wtime()
    nbat = 0
    allocate(s2tCnt(0:nprocs-1), s2tDsp(0:nprocs-1))
    nr = 6*nOwnF
    call MPI_Allgather(nr, 1, MPI_INTEGER, s2tCnt, 1, MPI_INTEGER, MPI_COMM_WORLD, IERR)
    s2tDsp(0) = 0
    do r = 1, nprocs-1
        s2tDsp(r) = s2tDsp(r-1) + s2tCnt(r-1)
    enddo
    s2tNcol = s2tDsp(nprocs-1) + s2tCnt(nprocs-1)
    if (s2tNcol < 1) then
        if (me == 0) write(*,*) 'EQ_S2T: no fault pair to build the operator on'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    allocate(s2tS(max(1,nr), s2tNcol), s2tC(max(1,nr)), s2tGall(s2tNcol), s2tOwn(max(1,nr)), stat = ie)
    if (ie /= 0) then
        write(*,'(A,I0,A,I0,A,I0,A,F0.2,A)') 'EQ_S2T: rank ', me, ' cannot allocate its operator block: ', max(1,nr), &
            ' rows x ', s2tNcol, ' columns = ', 8.0d0*dble(max(1,nr))*dble(s2tNcol)/1.0d9, &
            ' GB (the whole operator is (6*Nf)^2*8 bytes); use fewer faults or more ranks, or par.solver = 3'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    s2tS = 0.0d0
    s2tNst = 0
    if (allocated(stnNode)) s2tNst = ndof*n4out
    allocate(s2tSu(max(1,s2tNst), s2tNcol), s2tCu(max(1,s2tNst)), s2tU(max(1,s2tNst)), s2tUprev(max(1,s2tNst)))
    s2tSu = 0.0d0
    s2tCu = 0.0d0
    s2tU = 0.0d0
    s2tUprev = 0.0d0
    allocate(s2tPair(numnp))
    s2tPair = .false.
    do ll = 1, nLocF
        s2tPair(nsmp(1,locFlt(1,ll),locFlt(2,ll))) = .true.
        s2tPair(nsmp(2,locFlt(1,ll),locFlt(2,ll))) = .true.
    enddo
    pnb = nbat0
    call MatCreateDense(PETSC_COMM_WORLD, pnOwn, PETSC_DECIDE, pneq, pnb, &
        PETSC_NULL_SCALAR_ARRAY, Bmm, perr)
    CHKERRA(perr)
    call MatDuplicate(Bmm, MAT_DO_NOT_COPY_VALUES, Xmm, perr)
    CHKERRA(perr)
    nbat = (s2tNcol + 1 + nbat0 - 1)/nbat0
    gc0 = 0
    if (farOnly) then
        nbat = 1
        gc0 = s2tNcol
    endif
    cap = 4096
    allocate(lrow(cap), lcol(cap), lval(cap))
    do ibat = 1, nbat
        nlz = 0
        do kk = 1, nbat0
            gc = gc0 + (ibat-1)*nbat0 + kk - 1
            call ddS2tSetState(gc, s2tNcol, s2tDsp, fvec, nOwnF, nLocF, locFlt)
            call ddS2tRhs(nBE, beEl, beIdx, beEs, rloc, ntag, elemu)
            call VecZeroEntries(bvec, perr)
            CHKERRA(perr)
            call VecSetValuesLocal(bvec, pnLoc, allLoc, rloc, ADD_VALUES, perr)
            CHKERRA(perr)
            call VecAssemblyBegin(bvec, perr)
            CHKERRA(perr)
            call VecAssemblyEnd(bvec, perr)
            CHKERRA(perr)
                call VecGetOwnershipRange(bvec, rs, re, perr)
                CHKERRA(perr)
                call VecGetArray(bvec, parr, perr)
                CHKERRA(perr)
                do ie = 1, int(re - rs)
                    if (parr(ie) /= 0.0d0) then
                        if (nlz == cap) then
                            allocate(tmpi(2*cap), tmpr(2*cap))
                            tmpi(1:cap) = lrow(1:cap); call move_alloc(tmpi, lrow)
                            allocate(tmpi(2*cap))
                            tmpi(1:cap) = lcol(1:cap); call move_alloc(tmpi, lcol)
                            tmpr(1:cap) = lval(1:cap); call move_alloc(tmpr, lval)
                            cap = 2*cap
                        endif
                        nlz = nlz + 1
                        lrow(nlz) = int(rs) + ie - 1
                        lcol(nlz) = kk - 1
                        lval(nlz) = parr(ie)
                    endif
                enddo
                call VecRestoreArray(bvec, parr, perr)
                CHKERRA(perr)
        enddo
            ! Bt = RHS^T: nbat0 x pneq, all rows and columns owned by rank 0 (the
            ! PETSc/MUMPS interface reads only rank 0's diagonal block, imumps.c MatMatSolve_MUMPS).
            allocate(rcnt(0:nprocs-1), rdsp(0:nprocs-1))
            call MPI_Gather(nlz, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, IERR)
            ntot = 0
            if (me == 0) then
                rdsp(0) = 0
                do r0 = 1, nprocs-1
                    rdsp(r0) = rdsp(r0-1) + rcnt(r0-1)
                enddo
                ntot = rdsp(nprocs-1) + rcnt(nprocs-1)
            endif
            allocate(grow(max(1,ntot)), gcol(max(1,ntot)), gval(max(1,ntot)))
            call MPI_Gatherv(lrow, nlz, MPI_INTEGER, grow, rcnt, rdsp, MPI_INTEGER, 0, MPI_COMM_WORLD, IERR)
            call MPI_Gatherv(lcol, nlz, MPI_INTEGER, gcol, rcnt, rdsp, MPI_INTEGER, 0, MPI_COMM_WORLD, IERR)
            call MPI_Gatherv(lval, nlz, MPI_DOUBLE_PRECISION, gval, rcnt, rdsp, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERR)
            allocate(dnzA(max(1,nbat0)), onzA(max(1,nbat0)))
            dnzA = 0
            onzA = 0
            if (me == 0) then
                do ie = 1, ntot
                    dnzA(gcol(ie)+1) = dnzA(gcol(ie)+1) + 1
                enddo
                call MatCreateAIJ(PETSC_COMM_WORLD, pnb, pneq, pnb, pneq, pz0, dnzA, pz0, onzA, Btm, perr)
            else
                call MatCreateAIJ(PETSC_COMM_WORLD, pz0, pz0, pnb, pneq, pz0, dnzA, pz0, onzA, Btm, perr)
            endif
            CHKERRA(perr)
            if (me == 0) then
                do ie = 1, ntot
                    ri(1) = gcol(ie)
                    ci(1) = grow(ie)
                    vv(1) = gval(ie)
                    call MatSetValues(Btm, pone, ri, pone, ci, vv, INSERT_VALUES, perr)
                    CHKERRA(perr)
                enddo
            endif
            call MatAssemblyBegin(Btm, MAT_FINAL_ASSEMBLY, perr)
            CHKERRA(perr)
            call MatAssemblyEnd(Btm, MAT_FINAL_ASSEMBLY, perr)
            CHKERRA(perr)
            call MatMatTransposeSolve(Fmm, Btm, Xmm, perr)
            CHKERRA(perr)
            call MatDestroy(Btm, perr)
            CHKERRA(perr)
            deallocate(rcnt, rdsp, grow, gcol, gval, dnzA, onzA)
        do kk = 1, nbat0
            gc = gc0 + (ibat-1)*nbat0 + kk - 1
            if (gc > s2tNcol) cycle
            pk = kk - 1
            call MatDenseGetColumnVecRead(Xmm, pk, vcol, perr)
            CHKERRA(perr)
            call VecCopy(vcol, xvec, perr)
            CHKERRA(perr)
            call MatDenseRestoreColumnVecRead(Xmm, pk, vcol, perr)
            CHKERRA(perr)
            call VecGhostUpdateBegin(xvec, INSERT_VALUES, SCATTER_FORWARD, perr)
            CHKERRA(perr)
            call VecGhostUpdateEnd(xvec, INSERT_VALUES, SCATTER_FORWARD, perr)
            CHKERRA(perr)
            call VecGhostGetLocalForm(xvec, xloc, perr)
            CHKERRA(perr)
            call VecGetArray(xloc, parr, perr)
            CHKERRA(perr)
            do i = 1, nLocDof
                uloc(i) = parr(i)
            enddo
            call VecRestoreArray(xloc, parr, perr)
            CHKERRA(perr)
            call VecGhostRestoreLocalForm(xvec, xloc, perr)
            CHKERRA(perr)
            if (s2tNst > 0) then
                do ll = 1, n4out
                    jj = stnNode(ll)
                    if (jj > 0) then
                        if (id(1,jj) > 0) then
                            do nn = 1, ndof
                                if (gc < s2tNcol) then
                                    s2tSu(ndof*(ll-1)+nn, gc+1) = uloc(lbase(jj)+nn)
                                else
                                    s2tCu(ndof*(ll-1)+nn) = uloc(lbase(jj)+nn)
                                endif
                            enddo
                        endif
                    endif
                enddo
            endif
            call ddS2tSetState(gc, s2tNcol, s2tDsp, fvec, nOwnF, nLocF, locFlt)
            do nn = 1, numnp
                if (id(1,nn) > 0) then
                    do jj = 1, ndof
                        constmp(jj,nn) = uloc(lbase(nn)+jj)
                    enddo
                endif
            enddo
            itag = 0
            call ddBoundFtKu(nBE, beEl, beEs, fvec, nOwnF, nLocF, locFlt)
            call ddFltPack(consf, fvec, nLocF, locFlt)
            call VecGhostGetLocalForm(fvec, floc, perr)
            CHKERRA(perr)
            call VecGetArray(floc, parr, perr)
            CHKERRA(perr)
            if (gc < s2tNcol) then
                s2tS(1:nr, gc+1) = parr(1:nr)
            else
                s2tC(1:nr) = parr(1:nr)
            endif
            call VecRestoreArray(floc, parr, perr)
            CHKERRA(perr)
            call VecGhostRestoreLocalForm(fvec, floc, perr)
            CHKERRA(perr)
        enddo
        if (me == 0) write(*,'(A,2I8,ES13.5,2I10)') 'EQ_S2T_PROG ibat nbat sec ncol nr ', ibat, nbat, MPI_Wtime() - t0, s2tNcol, nr
        flush(6)
    enddo
    call MatDestroy(Bmm, perr)
    call MatDestroy(Xmm, perr)
    if (farOnly) then
        s2tBuildSec = MPI_Wtime() - t0
        return
    endif
    ! The build solves leave the last column in uloc; step 1 takes its
    ! velocity from uloc - uprev, which must start from zero as in the exact path.
    uloc = 0.0d0
    call ddS2tRedistribute(s2tNcol, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tS, s2tC, s2tY, s2tYall)
    s2tBuildSec = MPI_Wtime() - t0
    if (me == 0) write(*,'(A,ES13.5,2I8)') 'EQ_S2T built sec ncol nbat ', s2tBuildSec, s2tNcol, nbat
    flush(6)
end subroutine ddS2tBuild

subroutine ddS2tSchurGuard(nOwnF, nst, pnOwn, pneq, Fs, ncolG)
    ! Sized guard of the Schur driver (board 22j), per node. schurBuildS2t calls it after
    ! ddS2tSchurAnalyse (K2 assembled, MUMPS analysis of the Schur factorization Fs done)
    ! and before ddS2tBuild allocates s2tS, the numeric factorization and every dense
    ! block below. K2 and the MUMPS analysis structures are sparse and already resident,
    ! so MemAvailable already excludes them; the ordinary factor Fmm is numerically
    ! factored at KSPSetUp, before buildS2t, and is not counted either.
    ! ncolG = 6 x the global fault-pair count; ddS2tSchurFill checks it equals the
    ! s2tNcol ddS2tBuild sets.
    ! Per rank, 8 bytes a value, the dense blocks the rank holds at once; nc = ncol,
    ! r = max(1, 6*nOwnF) (s2tS rows), rB = this rank's block after ddS2tRedistribute
    ! (as computed there), s = max(1, nst) (s2tSu rows), z = 1 on rank 0, else 0:
    !   phase 1 ddS2tBuild (farOnly):           (r + s) nc               s2tS, s2tSu
    !   phase 2 factorization and column copy:  (r + s + 64) nc + z 2 nc^2
    !           (sbuf ncol x 64; MUMPS's Schur front in its workspace and PETSc's
    !           F->schur dense buffer MUMPS copies into, on rank 0)
    !   phase 3 station rows (Fs destroyed):    (r + 3 s) nc + 2 pnOwn s + z 2 pneq s
    !           (su, suG; Bst, Xst dense pnOwn x nst on every rank; MUMPS's
    !           centralized dense right-hand side and solution on rank 0)
    !   phase 4 ddS2tRedistribute:              (r + rB + s) nc + (r + rB) 64
    !           (Sn, sb, rb)
    ! projected = 8 x max(phases)/1e9 + INFO(15) of Fs / 1e3 (MUMPS's estimate, in MB
    ! of 1e6 bytes, of its in-core factorization data on this process), summed over
    ! the ranks of each node (MPI_COMM_TYPE_SHARED). Limit, per node:
    ! -eq_s2t_schur_max_gb if given, else 0.5 x MemAvailable of /proc/meminfo read by
    ! the node's leader; neither: that node refuses. Any node over its limit stops the
    ! run on every rank; there is no fallback to the default build.
    ! Provenance (bp5, v1.28.1, step 0, runs/20261217_s2t_schur_guard2/step0/decision.txt):
    ! RSS growth after the guard summed over ranks 5.18 GB (1 rank) and 7.27 GB
    ! (4 ranks) against dense estimate + MUMPS INFOG(17) of the Schur factorization
    ! 8.05 and 12.15 GB; the old rank-0 dense estimate alone missed the factor and the
    ! other ranks.
    use globalvar, only: dp, me, nprocs, IERR
    use petscksp
    use mpi
    implicit none
    integer (kind = 4), intent(in) :: nOwnF, nst
    PetscInt, intent(in) :: pnOwn, pneq
    Mat :: Fs
    integer (kind = 4), intent(out) :: ncolG
    PetscReal :: limGB
    PetscBool :: limSet
    PetscErrorCode :: perr
    PetscInt :: p15, pinfo
    integer (kind = 4) :: nf, ios, u, dec, decMax, nodeComm, nodeRank, nodeSize, k, nNode, kw
    real (kind = dp) :: nc, r, rB, s, z, ph(4), denseGB, projGB, nodeGB, availKB, wv(4), ratio, worst
    real (kind = dp), allocatable :: allv(:,:)
    character (len = 256) :: line
    character (len = 8) :: src
    call MPI_Allreduce(nOwnF, nf, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, IERR)
    ncolG = 6*nf
    call PetscOptionsGetReal(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, '-eq_s2t_schur_max_gb', limGB, limSet, perr)
    CHKERRA(perr)
    nc = dble(ncolG)
    r = dble(max(1, 6*nOwnF))
    rB = dble((int(ncolG,8)*(me+1))/nprocs - (int(ncolG,8)*me)/nprocs)
    s = dble(max(1, nst))
    z = 0.0d0
    if (me == 0) z = 1.0d0
    ph(1) = (r + s)*nc
    ph(2) = (r + s + 64.0d0)*nc + z*2.0d0*nc*nc
    ph(3) = (r + 3.0d0*s)*nc + 2.0d0*dble(pnOwn)*s + z*2.0d0*dble(pneq)*s
    ph(4) = (r + rB + s)*nc + (r + rB)*64.0d0
    denseGB = 8.0d0*maxval(ph)/1.0d9
    p15 = 15
    call MatMumpsGetInfo(Fs, p15, pinfo, perr)
    CHKERRA(perr)
    projGB = denseGB + dble(pinfo)/1.0d3
    call MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, nodeComm, IERR)
    call MPI_Comm_rank(nodeComm, nodeRank, IERR)
    call MPI_Comm_size(nodeComm, nodeSize, IERR)
    nodeGB = 0.0d0
    call MPI_Reduce(projGB, nodeGB, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, nodeComm, IERR)
    src = 'option'
    if (.not. limSet) src = 'meminfo'
    wv = 0.0d0
    if (nodeRank == 0) then
        dec = 0
        if (.not. limSet) then
            availKB = -1.0d0
            open(newunit = u, file = '/proc/meminfo', status = 'old', action = 'read', iostat = ios)
            if (ios == 0) then
                do
                    read(u, '(A)', iostat = ios) line
                    if (ios /= 0) exit
                    if (line(1:13) == 'MemAvailable:') then
                        read(line(14:), *, iostat = ios) availKB
                        if (ios /= 0) availKB = -1.0d0
                        exit
                    endif
                enddo
                close(u)
            endif
            if (availKB <= 0.0d0) then
                write(*,*) 'EQ_S2T_SCHUR_GUARD: -eq_s2t_schur cannot read MemAvailable from /proc/meminfo ', &
                    'for its memory limit; give the limit with -eq_s2t_schur_max_gb <GB>. Refusing.'
                flush(6)
                dec = 2
            endif
            limGB = 0.5d0*availKB*1024.0d0/1.0d9
        endif
        if (dec == 0 .and. nodeGB > limGB) dec = 1
        wv = (/ nodeGB, dble(limGB), dble(nodeSize), dble(dec) /)
    endif
    if (me == 0) then
        allocate(allv(4, 0:nprocs-1))
    else
        allocate(allv(4, 1))
    endif
    call MPI_Gather(wv, 4, MPI_DOUBLE_PRECISION, allv, 4, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERR)
    decMax = 0
    if (me == 0) then
        ! world rank 0 is its node's leader (key 0 keeps the world order)
        nNode = 0
        kw = 0
        worst = -huge(1.0d0)
        do k = 0, nprocs-1
            if (allv(3,k) < 0.5d0) cycle
            nNode = nNode + 1
            if (allv(2,k) > 0.0d0) then
                ratio = allv(1,k)/allv(2,k)
            else
                ratio = huge(1.0d0)
            endif
            if (ratio > worst) then
                worst = ratio
                kw = k
            endif
            decMax = max(decMax, int(allv(4,k) + 0.5d0))
        enddo
        write(*,'(A,I0,A,I0,A,ES11.4,A,ES11.4,A,A,A,ES11.4,A,ES11.4,A,I0)') 'EQ_S2T_SCHUR_GUARD ncol=', ncolG, &
            ' nodes=', nNode, ' projected_GB=', allv(1,0), ' limit_GB=', allv(2,0), ' source=', trim(src), &
            ' worst_projected_GB=', allv(1,kw), ' worst_limit_GB=', allv(2,kw), ' worst_ranks=', int(allv(3,kw) + 0.5d0)
        do k = 0, nprocs-1
            if (allv(3,k) < 0.5d0 .or. int(allv(4,k) + 0.5d0) /= 1) cycle
            write(*,'(A,ES11.4,A,I0,A,ES11.4,A)') 'EQ_S2T_SCHUR_GUARD: -eq_s2t_schur needs an estimated ', allv(1,k), &
                ' GB on a node of ', int(allv(3,k) + 0.5d0), ' ranks, above the limit of ', allv(2,k), &
                ' GB; raise the limit with -eq_s2t_schur_max_gb <GB> (per node) or remove -eq_s2t_schur. Refusing.'
        enddo
        flush(6)
    endif
    deallocate(allv)
    call MPI_Comm_free(nodeComm, IERR)
    call MPI_Bcast(decMax, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, IERR)
    if (decMax /= 0) call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
end subroutine ddS2tSchurGuard

subroutine ddS2tSchurAnalyse(Amat, l2g, fvec, pnOwn, pneq, pnLoc, allLoc, nOwnEq, nOwnF, nLocF, locFlt, &
    nBE, beEl, beIdx, beEs, K2, Fs, isc, finfo, tSym, n0, gfree, cidx, tAna)
    ! First half of the Schur driver's operator (-eq_s2t_schur), split from
    ! ddS2tSchurFill so that ddS2tSchurGuard can read MUMPS's own estimate of the Schur
    ! factorization before its numeric factorization and before any dense block is
    ! allocated: K2, the Schur index set (rank 0) and the MUMPS analysis
    ! (MatCholeskyFactorSymbolic). The K2 layout, the Schur set and the triangle rule are
    ! described in ddS2tSchurFill, which takes K2, Fs, isc, finfo, tSym, gfree and cidx
    ! from here, and tAna, this routine's wall time, which Fill adds to s2tBuildSec. ddS2tBuild runs later, so the pair displacement dsp and ncol are
    ! computed here as ddS2tBuild sets s2tDsp and s2tNcol (6*nOwnF rows a rank, prefix
    ! sum). fvec is workspace for the cidx ghost exchange only. Every failure aborts.
    use globalvar, only: dp, me, nprocs, IERR, ndof, nee, numnp, ien
    use petscksp
    use mpi
    implicit none
    Mat :: Amat, K2, Fs
    ISLocalToGlobalMapping :: l2g
    Vec :: fvec
    PetscInt, intent(in) :: pnOwn, pneq, pnLoc
    PetscInt, intent(in) :: allLoc(:)
    integer (kind = 4), intent(in) :: nOwnEq, nOwnF, nLocF, locFlt(:,:), nBE, beEl(:), beIdx(:,:)
    real (kind = dp), intent(in) :: beEs(:,:,:)
    IS :: isc
    MatFactorInfo :: finfo
    real (kind = dp), intent(out) :: tSym
    integer (kind = 4), intent(out) :: n0
    PetscInt, allocatable, intent(inout) :: gfree(:)
    real (kind = dp), allocatable, intent(inout) :: cidx(:,:)
    real (kind = dp), intent(out) :: tAna
    Vec :: floc
    PetscErrorCode :: perr
    PetscInt :: pnl2, pN2, prow, pnc, pnis, rs, re, g1, g2, p1, pinfo
    PetscCount :: pncoo
    PetscInt, pointer :: pcols(:)
    PetscScalar, pointer :: pvals(:), parr(:)
    PetscInt, allocatable :: ci(:), cj(:), cis(:)
    PetscScalar, allocatable :: cv(:)
    integer (kind = 4), allocatable :: cnt(:), dsp(:)
    integer (kind = 4) :: b, m1, m2, n1, n2, j1, j2, ipass, ie, ii, nr, r, ncol
    integer (kind = 8) :: ncoo
    logical :: c1, c2
    tAna = MPI_Wtime()
    ! pair displacement and ncol exactly as ddS2tBuild
    allocate(cnt(0:nprocs-1), dsp(0:nprocs-1))
    nr = 6*nOwnF
    call MPI_Allgather(nr, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, MPI_COMM_WORLD, IERR)
    dsp(0) = 0
    do r = 1, nprocs-1
        dsp(r) = dsp(r-1) + cnt(r-1)
    enddo
    ncol = dsp(nprocs-1) + cnt(nprocs-1)
    ! ddS2tBuild's check, which ran first in 1.28.1
    if (ncol < 1) then
        if (me == 0) write(*,*) 'EQ_S2T: no fault pair to build the operator on'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    ! ---- K2 ------------------------------------------------------------------
    n0 = nOwnEq
    call MPI_Bcast(n0, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, IERR)
    allocate(gfree(max(1,size(allLoc))))
    call ISLocalToGlobalMappingApply(l2g, pnLoc, allLoc, gfree, perr)
    CHKERRA(perr)
    ! global pair column (0-based, order of s2tDsp) of every local fault-pair dof, else -1
    allocate(cidx(ndof,numnp))
    cidx = -1.0d0
    call VecGhostGetLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call VecGetArray(floc, parr, perr)
    CHKERRA(perr)
    parr = -1.0d0
    do ii = 1, 6*nOwnF
        parr(ii) = dble(dsp(me) + ii - 1)
    enddo
    call VecRestoreArray(floc, parr, perr)
    CHKERRA(perr)
    call VecGhostRestoreLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call VecGhostUpdateBegin(fvec, INSERT_VALUES, SCATTER_FORWARD, perr)
    CHKERRA(perr)
    call VecGhostUpdateEnd(fvec, INSERT_VALUES, SCATTER_FORWARD, perr)
    CHKERRA(perr)
    call ddFltUnpack(cidx, 1, nLocF, fvec, locFlt)
    call MatGetOwnershipRange(Amat, rs, re, perr)
    CHKERRA(perr)
    do ipass = 1, 2
        ncoo = 0
        do prow = rs, re - 1
            call MatGetRow(Amat, prow, pnc, pcols, pvals, perr)
            CHKERRA(perr)
            if (ipass == 2) then
                do ii = 1, int(pnc)
                    ci(ncoo+ii) = k2Free(prow)
                    cj(ncoo+ii) = k2Free(pcols(ii))
                    cv(ncoo+ii) = pvals(ii)
                enddo
            endif
            ncoo = ncoo + pnc
            call MatRestoreRow(Amat, prow, pnc, pcols, pvals, perr)
            CHKERRA(perr)
        enddo
        do b = 1, nBE
            do m1 = 1, nee
                n1 = ien((m1-1)/ndof+1, beEl(b))
                j1 = mod(m1-1,ndof) + 1
                if (beIdx(m1,b) > 0) then
                    g1 = k2Free(gfree(beIdx(m1,b)))
                    c1 = .false.
                elseif (cidx(j1,n1) >= 0.0d0) then
                    g1 = n0 + int(cidx(j1,n1) + 0.5d0)
                    c1 = .true.
                else
                    cycle
                endif
                do m2 = 1, nee
                    n2 = ien((m2-1)/ndof+1, beEl(b))
                    j2 = mod(m2-1,ndof) + 1
                    if (beIdx(m2,b) > 0) then
                        g2 = k2Free(gfree(beIdx(m2,b)))
                        c2 = .false.
                    elseif (cidx(j2,n2) >= 0.0d0) then
                        g2 = n0 + int(cidx(j2,n2) + 0.5d0)
                        c2 = .true.
                    else
                        cycle
                    endif
                    if (.not. (c1 .or. c2)) cycle
                    ncoo = ncoo + 1
                    if (ipass == 2) then
                        ci(ncoo) = g1
                        cj(ncoo) = g2
                        cv(ncoo) = beEs(m1,m2,b)
                    endif
                enddo
            enddo
        enddo
        if (ipass == 1) then
            allocate(ci(max(1_8,ncoo)), cj(max(1_8,ncoo)), cv(max(1_8,ncoo)), stat = ie)
            if (ie /= 0) call schurAbort('cannot allocate the K2 triplets')
        endif
    enddo
    pncoo = ncoo
    pnl2 = pnOwn
    if (me == 0) pnl2 = pnOwn + ncol
    pN2 = pneq + ncol
    call MatCreate(PETSC_COMM_WORLD, K2, perr)
    CHKERRA(perr)
    call MatSetSizes(K2, pnl2, pnl2, pN2, pN2, perr)
    CHKERRA(perr)
    call MatSetType(K2, MATAIJ, perr)
    CHKERRA(perr)
    call MatSetPreallocationCOO(K2, pncoo, ci, cj, perr)
    CHKERRA(perr)
    call MatSetValuesCOO(K2, cv, ADD_VALUES, perr)
    CHKERRA(perr)
    deallocate(ci, cj, cv)
    ! MAT_SPD makes the factor sym = 1, which the triangle rule above depends on.
    call MatSetOption(K2, MAT_SPD, PETSC_TRUE, perr)
    CHKERRA(perr)
    call MatSetOption(K2, MAT_SYMMETRIC, PETSC_TRUE, perr)
    CHKERRA(perr)
    ! ---- one factorization, the fault-pair dofs as the Schur set (rank 0) -----
    pnis = 0
    if (me == 0) pnis = ncol
    allocate(cis(max(1,int(pnis))))
    do ii = 1, int(pnis)
        cis(ii) = n0 + ii - 1
    enddo
    call ISCreateGeneral(PETSC_COMM_WORLD, pnis, cis, PETSC_COPY_VALUES, isc, perr)
    CHKERRA(perr)
    call MatGetFactor(K2, MATSOLVERMUMPS, MAT_FACTOR_CHOLESKY, Fs, perr)
    CHKERRA(perr)
    call MatFactorSetSchurIS(Fs, isc, perr)
    CHKERRA(perr)
    call MatFactorInfoInitialize(finfo, perr)
    CHKERRA(perr)
    tSym = MPI_Wtime()
    call MatCholeskyFactorSymbolic(Fs, K2, PETSC_NULL_IS, finfo, perr)
    CHKERRA(perr)
    tSym = MPI_Wtime() - tSym
    deallocate(cis, cnt, dsp)
    ! a failed MUMPS analysis is only flagged in INFOG(1), not raised
    p1 = 1
    call MatMumpsGetInfog(Fs, p1, pinfo, perr)
    CHKERRA(perr)
    if (pinfo < 0) call schurAbort('the MUMPS Schur analysis failed (INFOG(1) < 0)')
    tAna = MPI_Wtime() - tAna
contains
    PetscInt function k2Free(g)
        ! K2 index of the free dof with Amat global index g: rank 0's free rows keep
        ! their index, the other ranks' move up by the ncol pair rows.
        PetscInt, intent(in) :: g
        k2Free = g
        if (g >= n0) k2Free = g + ncol
    end function k2Free

    subroutine schurAbort(msg)
        character (len = *), intent(in) :: msg
        write(*,'(A,I0,A,A)') 'EQ_S2T_SCHUR: rank ', me, ': ', msg
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    end subroutine schurAbort
end subroutine ddS2tSchurAnalyse

subroutine ddS2tSchurFill(Fmm, xvec, pnOwn, pneq, nOwnF, &
    nBE, beEl, beIdx, beEs, uloc, lbase, stnNode, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, &
    s2tS, s2tC, s2tY, s2tYall, s2tSu, s2tBuildSec, ncolGuard, K2, Fs, isc, finfo, tSym, tAna, gfree, cidx)
    ! The Schur driver's operator (-eq_s2t_schur, ddDriverSchur), after ddS2tBuild with
    ! farOnly (the far-field column s2tC, s2tCu is solved there; s2tS, s2tSu are zero).
    ! K2, the Schur set isc and the MUMPS analysis of Fs come from ddS2tSchurAnalyse
    ! (with finfo, its symbolic time tSym, its wall time tAna, gfree, cidx), run before
    ! ddS2tSchurGuard; this routine starts at the numeric factorization and destroys isc,
    ! Fs and K2.
    !
    ! S block: K2 is the stiffness over the free dofs (Amat) plus the s2tNcol fault-pair
    ! dofs (rows and columns from the cached element stiffness beEs). One MUMPS Cholesky
    ! factorization of K2 with the fault-pair dofs as the Schur set gives the dense
    ! Schur complement Sc = K_CC - K_CF K_FF^-1 K_FC. The solve-built column for unit
    ! pair dof c is u_F = -K_FF^-1 K_FC e_c (ddS2tRhs), traction = -(K_CF u_F + K_CC e_c)
    ! (ddBoundFtKu), i.e. -Sc e_c, so s2tS = -1 x Sc (a sign flip, exact).
    ! K2 layout: rank 0 owns its free rows, then the s2tNcol pair rows (global pair
    ! order of s2tDsp); the other ranks own their free rows, shifted up by s2tNcol. The
    ! Schur index set lives on rank 0 only: PETSc 3.25.5 aborts on a distributed Schur
    ! set (src/mat/impls/aij/mpi/mumps/impl/imumps.c:2710-2712) and returns Sc whole on
    ! rank 0. Rank-0 memory of Sc: s2tNcol^2 x 8 bytes (11346 pair dofs: 1.03 GB), held
    ! while the columns are sent out in chunks of cb.
    !
    ! Which triangle of Sc is valid (PETSc 3.25.5, impl/imumps.c; MUMPS ICNTL(19)):
    ! - 1 rank: PETSc sets ICNTL(19) = 2 for a Cholesky factor (imumps.c:2717); MUMPS
    !   returns the lower triangle by columns, copied as is into the column-major
    !   dense Sc (imumps.c:2555): the LOWER triangle is valid.
    ! - more than 1 rank: PETSc sets ICNTL(19) = 1, Sc centralized on the host
    !   (imumps.c:2709); MUMPS returns the lower triangle by rows (imumps.c:3317), which
    !   read column-major is the upper triangle. PETSc's in-place MatTranspose meant to
    !   fix that (imumps.c:2557-2559) does nothing here: K2 is flagged MAT_SPD, so the
    !   factor has sym = 1 (imumps.c:3804) and F->schur is flagged MAT_SPD
    !   (imumps.c:3274, which sets MAT_SYMMETRIC, matrix.c MatSetOption case MAT_SPD),
    !   and MatTranspose skips an in-place transpose of a symmetric matrix
    !   (src/mat/interface/matrix.c:5449, MatTranspose_Private). The UPPER triangle is valid.
    ! The rule holds only with K2 flagged MAT_SPD, set in ddS2tSchurAnalyse.
    !
    ! Station rows: s2tSu(s,c) = e_s^T K_FF^-1 (-K_FC e_c) = -(K_FF^-1 e_s)^T K_FC e_c
    ! (K_FF symmetric: Amat is assembled from one triangle of each element matrix and
    ! flagged MAT_SPD), so one solve per station dof on the ordinary factor Fmm replaces
    ! one solve per pair dof; K_FC enters as in ddS2tRhs. Every failure aborts.
    use globalvar, only: dp, me, nprocs, IERR, ndof, nee, n4out, id, ien
    use petscksp
    use mpi
    implicit none
    Mat :: Fmm
    Vec :: xvec
    PetscInt, intent(in) :: pnOwn, pneq
    integer (kind = 4), intent(in) :: nOwnF, nBE, beEl(:), beIdx(:,:), lbase(:)
    real (kind = dp), intent(in) :: beEs(:,:,:)
    real (kind = dp), intent(inout) :: uloc(:)
    integer (kind = 4), allocatable, intent(in) :: stnNode(:)
    integer (kind = 4), allocatable, intent(inout) :: s2tCnt(:), s2tDsp(:), s2tCntB(:), s2tDspB(:)
    integer (kind = 4), intent(inout) :: s2tNrB
    integer (kind = 4), intent(in) :: s2tNcol, s2tNst, ncolGuard
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tY(:), s2tYall(:), s2tSu(:,:)
    real (kind = dp), intent(inout) :: s2tBuildSec
    Mat :: K2, Fs
    IS :: isc
    MatFactorInfo :: finfo
    real (kind = dp), intent(in) :: tSym, tAna
    PetscInt, allocatable, intent(inout) :: gfree(:)
    real (kind = dp), allocatable, intent(inout) :: cidx(:,:)
    integer (kind = 4), parameter :: cb = 64
    Mat :: Ssc, Bst, Xst
    MatFactorSchurStatus :: sst
    Vec :: vcol, xloc
    PetscErrorCode :: perr
    PetscInt :: rs, re, pnst, pk, pone, p1, pinfo
    PetscScalar, pointer :: sa(:,:), parr(:)
    PetscScalar :: vv(1)
    PetscInt :: ri(1), cc(1)
    real (kind = dp), allocatable :: sbuf(:,:), su(:,:), suG(:,:)
    integer (kind = 8), allocatable :: gstL(:), gst(:)
    integer (kind = 4) :: b, m1, m2, n2, j2, c0, nc, kk, jg, ig, il, ie, ll, jj, nn, nr, r, c
    logical :: lowerValid, validNZ
    integer (kind = 4) :: nOpp
    real (kind = dp) :: t0, tNum, wv
    t0 = MPI_Wtime()
    if (s2tNcol /= ncolGuard) call schurAbort('the guard sized ncol differently from ddS2tBuild')
    if (me == 0) write(*,'(A,I0,A,F0.3)') 'EQ_S2T_SCHUR ncol=', s2tNcol, ' rank0_dense_GB=', &
        8.0d0*dble(s2tNcol)*dble(s2tNcol)/1.0d9
    flush(6)
    tNum = MPI_Wtime()
    call MatCholeskyFactorNumeric(Fs, K2, finfo, perr)
    CHKERRA(perr)
    tNum = MPI_Wtime() - tNum
    ! a failed MUMPS factorization is only flagged, not raised (imumps.c:2529-2544)
    p1 = 1
    call MatMumpsGetInfog(Fs, p1, pinfo, perr)
    CHKERRA(perr)
    if (pinfo < 0) call schurAbort('the MUMPS Schur factorization failed (INFOG(1) < 0)')
    lowerValid = (nprocs == 1)
    nr = 6*nOwnF
    if (me == 0) then
        call MatFactorGetSchurComplement(Fs, Ssc, sst, perr)
        CHKERRA(perr)
        if (PetscObjectIsNull(Ssc)) call schurAbort('MUMPS returned no Schur complement')
        call MatDenseGetArrayRead(Ssc, sa, perr)
        CHKERRA(perr)
        if (size(sa,1) /= s2tNcol .or. size(sa,2) /= s2tNcol) call schurAbort('the Schur complement is not ncol x ncol')
        ! board 22k: the read triangle must hold a nonzero off the diagonal; on one rank the
        ! triangle not read must be all zero. On bp5 at 4 ranks (upper read) the lower
        ! triangle held nonzeros that are not the transpose, so nothing is checked there.
        call schurTriangle(nOpp, validNZ)
        if (.not. validNZ) call schurAbort('the ' // merge('lower', 'upper', lowerValid) // &
            ' triangle of the Schur complement (the one read) is zero off the diagonal in its first and last 4 columns')
        if (lowerValid .and. nOpp > 0) call schurAbort('the upper triangle of the Schur complement (not read) is not zero '// &
            'in its first and last 4 columns on one rank; the lower-triangle rule does not hold')
    endif
    allocate(sbuf(s2tNcol,cb), stat = ie)
    if (ie /= 0) call schurAbort('cannot allocate the column chunk')
    do c0 = 1, s2tNcol, cb
        nc = min(cb, s2tNcol-c0+1)
        if (me == 0) then
            do kk = 1, nc
                jg = c0 + kk - 1
                if (lowerValid) then
                    do ig = 1, s2tNcol
                        sbuf(ig,kk) = -sa(max(ig,jg), min(ig,jg))
                    enddo
                else
                    do ig = 1, s2tNcol
                        sbuf(ig,kk) = -sa(min(ig,jg), max(ig,jg))
                    enddo
                endif
            enddo
        endif
        call MPI_Bcast(sbuf, s2tNcol*nc, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERR)
        do kk = 1, nc
            jg = c0 + kk - 1
            do il = 1, nr
                s2tS(il,jg) = sbuf(s2tDsp(me)+il,kk)
            enddo
        enddo
    enddo
    deallocate(sbuf)
    if (me == 0) then
        call MatDenseRestoreArrayRead(Ssc, sa, perr)
        CHKERRA(perr)
        call MatFactorRestoreSchurComplement(Fs, Ssc, sst, perr)
        CHKERRA(perr)
    endif
    call ISDestroy(isc, perr)
    CHKERRA(perr)
    call MatDestroy(Fs, perr)
    CHKERRA(perr)
    call MatDestroy(K2, perr)
    CHKERRA(perr)
    ! ---- station rows, one solve per station dof on Fmm ----------------------
    if (s2tNst > 0) then
        allocate(gstL(s2tNst), gst(s2tNst))
        gstL = -1
        do ll = 1, n4out
            jj = stnNode(ll)
            if (jj > 0) then
                if (id(1,jj) > 0) then
                    do nn = 1, ndof
                        gstL(ndof*(ll-1)+nn) = int(gfree(lbase(jj)+nn), 8)
                    enddo
                endif
            endif
        enddo
        call MPI_Allreduce(gstL, gst, s2tNst, MPI_INTEGER8, MPI_MAX, MPI_COMM_WORLD, IERR)
        pnst = s2tNst
        call MatCreateDense(PETSC_COMM_WORLD, pnOwn, PETSC_DECIDE, pneq, pnst, PETSC_NULL_SCALAR_ARRAY, Bst, perr)
        CHKERRA(perr)
        call MatGetOwnershipRange(Bst, rs, re, perr)
        CHKERRA(perr)
        pone = 1
        vv(1) = 1.0d0
        do r = 1, s2tNst
            if (gst(r) >= int(rs, 8) .and. gst(r) < int(re, 8)) then
                ri(1) = gst(r)
                cc(1) = r - 1
                call MatSetValues(Bst, pone, ri, pone, cc, vv, INSERT_VALUES, perr)
                CHKERRA(perr)
            endif
        enddo
        call MatAssemblyBegin(Bst, MAT_FINAL_ASSEMBLY, perr)
        CHKERRA(perr)
        call MatAssemblyEnd(Bst, MAT_FINAL_ASSEMBLY, perr)
        CHKERRA(perr)
        call MatDuplicate(Bst, MAT_DO_NOT_COPY_VALUES, Xst, perr)
        CHKERRA(perr)
        call MatMatSolve(Fmm, Bst, Xst, perr)
        CHKERRA(perr)
        allocate(su(s2tNst,s2tNcol), suG(s2tNst,s2tNcol), stat = ie)
        if (ie /= 0) call schurAbort('cannot allocate the station rows')
        su = 0.0d0
        do r = 1, s2tNst
            if (gst(r) < 0) cycle
            pk = r - 1
            call MatDenseGetColumnVecRead(Xst, pk, vcol, perr)
            CHKERRA(perr)
            call VecCopy(vcol, xvec, perr)
            CHKERRA(perr)
            call MatDenseRestoreColumnVecRead(Xst, pk, vcol, perr)
            CHKERRA(perr)
            call VecGhostUpdateBegin(xvec, INSERT_VALUES, SCATTER_FORWARD, perr)
            CHKERRA(perr)
            call VecGhostUpdateEnd(xvec, INSERT_VALUES, SCATTER_FORWARD, perr)
            CHKERRA(perr)
            call VecGhostGetLocalForm(xvec, xloc, perr)
            CHKERRA(perr)
            call VecGetArray(xloc, parr, perr)
            CHKERRA(perr)
            do b = 1, nBE
                do m1 = 1, nee
                    if (beIdx(m1,b) <= 0) cycle
                    wv = parr(beIdx(m1,b))
                    do m2 = 1, nee
                        if (beIdx(m2,b) /= 0) cycle
                        n2 = ien((m2-1)/ndof+1, beEl(b))
                        j2 = mod(m2-1,ndof) + 1
                        if (cidx(j2,n2) < 0.0d0) cycle
                        c = int(cidx(j2,n2) + 0.5d0) + 1
                        su(r,c) = su(r,c) - wv*beEs(m1,m2,b)
                    enddo
                enddo
            enddo
            call VecRestoreArray(xloc, parr, perr)
            CHKERRA(perr)
            call VecGhostRestoreLocalForm(xvec, xloc, perr)
            CHKERRA(perr)
        enddo
        call MPI_Allreduce(su, suG, s2tNst*s2tNcol, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
        ! the rows ddS2tBuild fills on this rank: local station nodes with free dofs
        do r = 1, s2tNst
            if (gstL(r) >= 0) s2tSu(r,1:s2tNcol) = suG(r,1:s2tNcol)
        enddo
        deallocate(su, suG, gstL, gst)
        call MatDestroy(Bst, perr)
        CHKERRA(perr)
        call MatDestroy(Xst, perr)
        CHKERRA(perr)
    endif
    deallocate(gfree, cidx)
    ! step 1 takes its velocity from uloc - uprev, which must start from zero
    uloc = 0.0d0
    call ddS2tRedistribute(s2tNcol, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tS, s2tC, s2tY, s2tYall)
    ! the total covers K2 build + MUMPS analysis (tAna) + numeric + fill, as in 1.28.1;
    ! the guard's own time between them is negligible and not counted
    s2tBuildSec = s2tBuildSec + tAna + (MPI_Wtime() - t0)
    if (me == 0) write(*,'(A,ES13.5,A,ES13.5,A,A)') 'EQ_S2T_SCHUR sym_s=', tSym, ' num_s=', tNum, &
        ' triangle=', merge('lower', 'upper', lowerValid)
    if (me == 0) write(*,'(A,ES13.5,2I8)') 'EQ_S2T built sec ncol nbat ', s2tBuildSec, s2tNcol, 1
    flush(6)
contains
    subroutine schurTriangle(nOpp, validNZ)
        ! board 22k: the first and last 4 columns of sa, all rows. nOpp counts the
        ! nonzeros of the triangle not read, validNZ says the read triangle has a
        ! nonzero off the diagonal.
        integer (kind = 4), intent(out) :: nOpp
        logical, intent(out) :: validNZ
        integer (kind = 4) :: k, i, j
        nOpp = 0
        validNZ = .false.
        do k = 1, 8
            j = merge(k, s2tNcol - 8 + k, k <= 4)
            if (j < 1 .or. j > s2tNcol) cycle
            do i = 1, s2tNcol
                if (i == j) cycle
                if ((i < j) .eqv. lowerValid) then
                    if (sa(i,j) /= 0.0d0) nOpp = nOpp + 1
                else
                    if (sa(i,j) /= 0.0d0) validNZ = .true.
                endif
            enddo
        enddo
    end subroutine schurTriangle

    subroutine schurAbort(msg)
        character (len = *), intent(in) :: msg
        write(*,'(A,I0,A,A)') 'EQ_S2T_SCHUR: rank ', me, ': ', msg
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    end subroutine schurAbort
end subroutine ddS2tSchurFill

subroutine ddS2tApply(fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, &
    s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, s2tSu, s2tCu, s2tU)
    ! consf at the owned fault pairs = S g + alpha c, g the constmp
    ! of the fault pairs, alpha the far-field amplitude (checked).
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use globalvar, only: dp, me, IERR, ndof, numnp, id, it, itag, consf, constmp, far_load_rate, far_norm_load_vel, s2t_far_nacc
    use petscksp
    use mpi
    implicit none
    Vec :: fvec
    integer (kind = 4), intent(in) :: nOwnF, nLocF, locFlt(:,:), s2tNrB, s2tNcol, s2tNst
    integer (kind = 4), allocatable, intent(in) :: s2tCnt(:), s2tDsp(:), s2tCntB(:), s2tDspB(:)
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tGall(:), s2tOwn(:), s2tY(:), s2tYall(:)
    logical, allocatable, intent(in) :: s2tPair(:)
    real (kind = dp), allocatable, intent(inout) :: s2tSu(:,:), s2tCu(:), s2tU(:)
    external :: dgemv
    Vec :: floc
    PetscErrorCode :: perr
    PetscScalar, pointer :: parr(:)
    integer (kind = 4) :: nn, jj, nr
    real (kind = dp) :: amin, amax, zmax, wv, a, wmx, scale, lo, hi, nanf, tol
    nr = 6*nOwnF
    nanf = 0.0d0
    amin = huge(1.0d0)
    amax = -huge(1.0d0)
    zmax = 0.0d0
    wmx = max(abs(far_load_rate), abs(far_norm_load_vel))
    do nn = 1, numnp
        if (id(1,nn) > 0) cycle
        if (s2tPair(nn)) cycle
        do jj = 1, ndof
            wv = ddS2tW(id(jj,nn))
            if (ieee_is_nan(constmp(jj,nn)) .or. ieee_is_nan(wv)) nanf = 1.0d0
            if (wv /= 0.0d0) then
                a = constmp(jj,nn)/wv
                amin = min(amin, a)
                amax = max(amax, a)
            else
                zmax = max(zmax, abs(constmp(jj,nn)))
            endif
        enddo
    enddo
    lo = amin
    call MPI_Allreduce(lo, hi, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, IERR)
    amin = hi
    lo = amax
    call MPI_Allreduce(lo, hi, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
    amax = hi
    lo = zmax
    call MPI_Allreduce(lo, hi, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
    zmax = hi
    lo = nanf
    call MPI_Allreduce(lo, hi, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
    ! min/max and MPI_MAX may drop a NaN, so each value is tested where it is made.
    if (hi > 0.0d0 .or. ieee_is_nan(wmx)) then
        if (me == 0) write(*,*) 'EQ_S2T: NaN in the far-field prescribed displacement or load'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    scale = max(abs(amin), abs(amax))*wmx
    if (amin > amax .and. wmx == 0.0d0) then
        ! no far-field load at all: alpha = 0, the amax*s2tC term vanishes
        amin = 0.0d0
        amax = 0.0d0
    endif
    if (amin > amax) then
        if (me == 0) write(*,*) 'EQ_S2T: no far-field constrained dof with a prescribed velocity'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    ! round-off in cons grows like n*eps (one accumulation per step), so the bound scales with it
    tol = max(1.0d-12, 4.0d0*epsilon(1.0d0)*dble(s2t_far_nacc))
    if (amax - amin > tol*max(abs(amin), abs(amax)) .or. zmax > tol*scale) then
        if (me == 0) write(*,*) 'EQ_S2T: far-field part of the prescribed displacement is not ', &
            'proportional to the velocity pattern: amin amax zmax tol steps', amin, amax, zmax, tol, s2t_far_nacc
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    call ddFltPack(constmp, fvec, nLocF, locFlt)
    call VecGhostGetLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call VecGetArray(floc, parr, perr)
    CHKERRA(perr)
    s2tOwn(1:nr) = parr(1:nr)
    call VecRestoreArray(floc, parr, perr)
    CHKERRA(perr)
    call VecGhostRestoreLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call MPI_Allgatherv(s2tOwn, nr, MPI_DOUBLE_PRECISION, s2tGall, s2tCnt, s2tDsp, &
        MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, IERR)
    ! s2tGall (the pair displacement g, every pair, every step) is the same
    ! on every rank after the gather, so every rank reaches the same decision
    ! and none skips a collective.
    if (any(.not. ieee_is_finite(s2tGall(1:s2tNcol)))) then
        if (me == 0) write(*,*) 'EQ_S2T: NaN or Inf in the fault-pair displacement fed to the operator, step', it
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    consf = 0.0d0
    if (s2tNrB > 0) then
        call dgemv('N', s2tNrB, s2tNcol, 1.0d0, s2tS, s2tNrB, s2tGall, 1, 0.0d0, s2tY, 1)
        s2tY(1:s2tNrB) = s2tY(1:s2tNrB) + amax*s2tC(1:s2tNrB)
    endif
    call MPI_Allgatherv(s2tY, s2tNrB, MPI_DOUBLE_PRECISION, s2tYall, s2tCntB, s2tDspB, &
        MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, IERR)
    ! s2tYall = S g + alpha c, gathered: identical on every rank.
    if (any(.not. ieee_is_finite(s2tYall(1:sum(s2tCntB))))) then
        if (me == 0) write(*,*) 'EQ_S2T: NaN or Inf in the operator product S g, step', it
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    call VecGhostGetLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call VecGetArray(floc, parr, perr)
    CHKERRA(perr)
    if (nr > 0) parr(1:nr) = s2tYall(s2tDsp(me)+1:s2tDsp(me)+nr)
    call VecRestoreArray(floc, parr, perr)
    CHKERRA(perr)
    call VecGhostRestoreLocalForm(fvec, floc, perr)
    CHKERRA(perr)
    call ddFltUnpack(consf, 1, nOwnF, fvec, locFlt)
    if (itag == 1 .and. s2tNst > 0) then
        call dgemv('N', s2tNst, s2tNcol, 1.0d0, s2tSu, s2tNst, s2tGall, 1, 0.0d0, s2tU, 1)
        s2tU = s2tU + amax*s2tCu
    endif
end subroutine ddS2tApply

subroutine ddS2tStations(full, fvec, nOwnF, nLocF, locFlt, nBE, beEl, beEs, uloc, lbase, stnNode, &
    s2tNrB, s2tNst, s2tS, s2tSu, s2tU)
    ! Station cons from the operator (last apply of the step). On a step
    ! with the full solve, operator vs solve: traction at the owned fault
    ! pairs against ddBoundFtKu, station displacement against uloc.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use globalvar, only: dp, me, IERR, ndof, numnp, n4out, nsmp, id, it, cons, consf
    use petscksp
    use mpi
    implicit none
    PetscBool, intent(in) :: full
    Vec :: fvec
    integer (kind = 4), intent(in) :: nOwnF, nLocF, locFlt(:,:), nBE, beEl(:), lbase(:), s2tNrB, s2tNst
    real (kind = dp), intent(in) :: beEs(:,:,:), uloc(:)
    integer (kind = 4), allocatable, intent(in) :: stnNode(:)
    real (kind = dp), allocatable, intent(in) :: s2tS(:,:), s2tSu(:,:), s2tU(:)
    integer (kind = 4) :: ll, ss, jj, kk, w, nn
    real (kind = dp) :: v(7), vg(7), bt, bu
    character (len = 8) :: wt, wu
    real (kind = dp), parameter :: s2tCheckRtol = 1.0d-8
    real (kind = dp), allocatable :: fop(:,:)
    if (full) then
        allocate(fop(ndof,numnp))
        fop = consf
        call ddBoundFtKu(nBE, beEl, beEs, fvec, nOwnF, nLocF, locFlt)
        v = 0.0d0
        if (s2tNrB > 0) v(5) = maxval(abs(s2tS))
        if (s2tNst > 0) v(6) = maxval(abs(s2tSu))
        if (s2tNrB > 0) then
            if (any(ieee_is_nan(s2tS))) v(7) = 1.0d0
        endif
        if (s2tNst > 0) then
            if (any(ieee_is_nan(s2tSu))) v(7) = 1.0d0
        endif
        do ll = 1, nOwnF
            do w = 1, 2
                nn = nsmp(w,locFlt(1,ll),locFlt(2,ll))
                if (any(ieee_is_nan(fop(:,nn))) .or. any(ieee_is_nan(consf(:,nn)))) v(7) = 1.0d0
                v(1) = max(v(1), maxval(abs(fop(:,nn) - consf(:,nn))))
                v(2) = max(v(2), maxval(abs(consf(:,nn))))
            enddo
        enddo
        consf = fop
        if (s2tNst > 0) then
            do ss = 1, n4out
                jj = stnNode(ss)
                if (jj > 0) then
                    if (id(1,jj) > 0) then
                        do kk = 1, ndof
                            if (ieee_is_nan(s2tU(ndof*(ss-1)+kk)) .or. ieee_is_nan(uloc(lbase(jj)+kk))) v(7) = 1.0d0
                            v(3) = max(v(3), abs(s2tU(ndof*(ss-1)+kk) - uloc(lbase(jj)+kk)))
                            v(4) = max(v(4), abs(uloc(lbase(jj)+kk)))
                        enddo
                    endif
                endif
            enddo
        endif
        call MPI_Allreduce(v, vg, 7, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
        if (me == 0) write(*,'(A,I8,6ES14.6)') 'EQ_S2T check step maxdiff_traction maxabs_traction maxdiff_u maxabs_u maxabs_S maxabs_Su ', it, vg(1:6)
        ! The operator is a different arithmetic from the solve, so the two agree to
        ! round-off, not bit for bit. Measured on the e2e cases and bp5/bp1002: traction
        ! difference at most 1e-1 against a largest 2e13 (5e-15 relative), displacement
        ! difference at most 7e-17 against 5e-2 (1e-15 relative); the e2e bar is 1e-9.
        ! A bound of 1e-8 of each field's largest value is 3 orders above the measured
        ! round-off and still far below any wrong operator column. Every rank holds
        ! the same vg, so every rank stops. A NaN is flagged where it is made (v(7)): max, maxval and
        ! MPI_MAX may drop it, so the comparison below alone would not stop on a partial NaN.
        ! A field that is zero by physics (bp7 step 1: traction 8e-15, pure round-off)
        ! has no scale to be relative to: the bound is floored at 1e-14 of the
        ! operator's largest entry, the response to 1 m of slip.
        ! The test (tests/e2e/test_benchmarks.py, _s2t_violations) holds this same bound;
        ! the 1e-14 floor is the owner's (2026-11-19). -eq_s2t_plant_row proves a wrong
        ! operator row still stops the run (test_slip_to_traction_planted_operator_row_aborts).
        bt = max(s2tCheckRtol*vg(2), 1.0d-14*vg(5))
        bu = max(s2tCheckRtol*vg(4), 1.0d-14*vg(6))
        wt = 'relative'
        if (1.0d-14*vg(5) > s2tCheckRtol*vg(2)) wt = 'floor'
        wu = 'relative'
        if (1.0d-14*vg(6) > s2tCheckRtol*vg(4)) wu = 'floor'
        if (vg(7) > 0.0d0 .or. .not. (vg(1) <= bt .and. vg(3) <= bu)) then
            if (me == 0) then
                write(*,'(A,A,I8,4ES14.6)') &
                    'EQ_S2T: operator disagrees with the solve beyond max(1e-8 of the field maximum, ' // &
                    '1e-14 of the operator maximum): ', &
                    'step maxdiff_traction maxabs_traction maxdiff_u maxabs_u ', it, vg(1:4)
                write(*,'(A,ES14.6,A,A,A,ES14.6,A,A,A,F4.1)') 'EQ_S2T: bound traction ', bt, ' (', trim(wt), &
                    '), displacement ', bu, ' (', trim(wu), '); NaN flag ', vg(7)
            endif
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
        endif
    endif
    ! A step without the full solve has no solve to check the station
    ! displacement against: a non-finite value stops the run on the rank that
    ! holds it (MPI_ABORT ends every rank, no collective needed).
    if (.not. full .and. s2tNst > 0) then
        if (any(.not. ieee_is_finite(s2tU(1:s2tNst)))) then
            write(*,'(A,I0,A,I8)') 'EQ_S2T: NaN or Inf in the operator station displacement, rank ', me, ', step', it
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
        endif
    endif
    if (s2tNst > 0) then
        do ss = 1, n4out
            jj = stnNode(ss)
            if (jj > 0) then
                if (id(1,jj) > 0) then
                    do kk = 1, ndof
                        cons(kk,jj) = s2tU(ndof*(ss-1)+kk)
                    enddo
                endif
            endif
        enddo
    endif
end subroutine ddS2tStations

subroutine ddFltForward(a, fvec, nOwnF, nLocF, locFlt)
    use globalvar, only: dp, ndof, numnp
    use petscksp
    implicit none
    Vec :: fvec
    integer (kind = 4), intent(in) :: nOwnF, nLocF, locFlt(:,:)
    PetscErrorCode :: perr
    ! Copy a fault-pair quantity from its owner to the ranks that touch it.
    real (kind = dp), intent(inout) :: a(ndof,numnp)
    call ddFltPack(a, fvec, nLocF, locFlt)
    call VecGhostUpdateBegin(fvec, INSERT_VALUES, SCATTER_FORWARD, perr)
    CHKERRA(perr)
    call VecGhostUpdateEnd(fvec, INSERT_VALUES, SCATTER_FORWARD, perr)
    CHKERRA(perr)
    call ddFltUnpack(a, nOwnF+1, nLocF, fvec, locFlt)
end subroutine ddFltForward

end module ddS2tOperator

! Time integration of par.solver = 4 with par.time_integrator = 2 (RK45), module
! procedures since refactor step 3d: rkRhs, rkStep, rkFinish. Each names the globalvar
! entities it uses (use ... only) and takes what the loop owns as arguments; the RK45
! state arrays and counters stay owned by the loop and are arguments.
#include <petsc/finclude/petscksp.h>
module ddRK45
use ddS2tOperator
contains

subroutine rkRhs(tstage, dtfar, ys, k, wantU, fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, &
    s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, s2tSu, s2tCu, s2tU, rkFr, rkPlantNow, &
    rkProd)
    use globalvar, only: cons, constmp, consvtmp, dp, fr_pore_dp, fr_rsf_a, fr_rsf_b, fr_rsf_dc, fr_rsf_f0, fr_rsf_v0, &
        fr_state, fr_v_trial, fric, friclaw, id, itag, ndof, nsmp, numnp, time
    use petscksp
    use mpi
    implicit none
    Vec :: fvec
    integer (kind = 4), intent(in) :: nOwnF, nLocF, locFlt(:,:), s2tNrB, s2tNcol, s2tNst
    integer (kind = 4), allocatable, intent(in) :: s2tCnt(:), s2tDsp(:), s2tCntB(:), s2tDspB(:)
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tGall(:), s2tOwn(:), s2tY(:), s2tYall(:)
    logical, allocatable, intent(in) :: s2tPair(:)
    real (kind = dp), allocatable, intent(inout) :: s2tSu(:,:), s2tCu(:), s2tU(:)
    logical, intent(in) :: rkFr(:), rkPlantNow
    integer (kind = 4), intent(inout) :: rkProd
    real (kind = dp), allocatable :: rkPore(:,:)
    ! Stage derivative of par.time_integrator = 2 at time tstage and state ys:
    ! k(1:6) the split-node velocities, k(7) the state rate. The far-field
    ! prescribed displacement is that of the step start plus its velocity times
    ! dtfar. One operator product (ddS2tApply), then the existing nodal solve
    ! (faulting, first pass: it writes the velocities to consvtmp and the slip
    ! rate to fric(FR_V_TRIAL) and does not advance the state). The caller
    ! (rkStep) restores what that pass accumulates (fnft, slp4fri, FR_V_PEAK).
    ! wantU: also the station displacement of this state (ddS2tApply, itag 1).
    real (kind = dp), intent(in) :: tstage, dtfar, ys(:,:)
    real (kind = dp), intent(out) :: k(:,:)
    logical, intent(in) :: wantU
    integer (kind = 4) :: ll, ii, jf, nn, jj
    real (kind = dp) :: v, dc, v0, a, b, fss, psiss
    do nn = 1, numnp
        if (id(1,nn) > 0) cycle
        if (s2tPair(nn)) cycle
        do jj = 1, ndof
            constmp(jj,nn) = cons(jj,nn) + ddS2tW(id(jj,nn))*dtfar
        enddo
    enddo
    do ll = 1, nOwnF
        ii = locFlt(1,ll)
        jf = locFlt(2,ll)
        constmp(1:3,nsmp(1,ii,jf)) = ys(1:3,ll)
        constmp(1:3,nsmp(2,ii,jf)) = ys(4:6,ll)
        if (rkFr(ll)) then
            if (friclaw == 3) then
                fric(FR_STATE,ii,jf) = fric(FR_RSF_DC,ii,jf)/fric(FR_RSF_V0,ii,jf)*dexp(ys(7,ll))
            else
                fric(FR_STATE,ii,jf) = ys(7,ll)
            endif
        endif
    enddo
    time = tstage
    itag = 0
    if (wantU) itag = 1
    call ddS2tApply(fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, &
        s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, s2tSu, s2tCu, s2tU)
    itag = 0
    if (rkPlantNow) then
        rkPore = fric(FR_PORE_DP,:,:)
        fric(FR_PORE_DP,:,:) = 1.0d9
    endif
    call faulting
    if (rkPlantNow) fric(FR_PORE_DP,:,:) = rkPore
    rkProd = rkProd + 1
    do ll = 1, nOwnF
        ii = locFlt(1,ll)
        jf = locFlt(2,ll)
        k(1:3,ll) = consvtmp(1:3,nsmp(1,ii,jf))
        k(4:6,ll) = consvtmp(1:3,nsmp(2,ii,jf))
        k(7,ll) = 0.0d0
        if (rkFr(ll)) then
            v = fric(FR_V_TRIAL,ii,jf)
            dc = fric(FR_RSF_DC,ii,jf)
            v0 = fric(FR_RSF_V0,ii,jf)
            if (friclaw == 3) then
                ! aging law, d/dt ln(V0*theta/Dc) = V0/Dc*exp(-phi) - V/Dc
                k(7,ll) = v0/dc*dexp(-ys(7,ll)) - v/dc
            else
                ! slip law, dpsi/dt = -V/Dc*(psi - psi_ss(V)), psi_ss as in fric.f90
                a = fric(FR_RSF_A,ii,jf)
                b = fric(FR_RSF_B,ii,jf)
                fss = fric(FR_RSF_F0,ii,jf) - (b - a)*dlog(v/v0)
                psiss = a*dlog(2.0d0*v0/v*dsinh(fss/a))
                k(7,ll) = -v/dc*(ys(7,ll) - psiss)
            endif
        endif
    enddo
end subroutine rkRhs

subroutine rkStep(fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, &
    s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, s2tSu, s2tCu, s2tU, rkY, rkYs, rkK, rkSave, rkFr, rkFnft, rkSlp, &
    rkVpk, rkReady, rkH, rkErr, rkHmin, rkHmax, rkAcc, rkRej, rkProd, rkBelowDt, rkRejStep, rkSig, rkPlantNow, &
    rkPlant)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use globalvar, only: cons, dp, dt, dtev1, dtmax, fnft, fr_rsf_dc, fr_rsf_v0, fr_state, fr_v_peak, fric, friclaw, &
        id, ierr, it, me, ndof, nsmp, numnp, rk45_fac_max, rk45_fac_min, rk_atol_slip, rk_atol_state, rk_rtol, &
        rk_safety, rktrialflag, s2t_far_nacc, slp4fri, stoptag, time, tmax, x, xmaxc, xminc, zminc
    use petscksp
    use mpi
    implicit none
    Vec :: fvec
    integer (kind = 4), intent(in) :: nOwnF, nLocF, locFlt(:,:), s2tNrB, s2tNcol, s2tNst
    integer (kind = 4), allocatable, intent(in) :: s2tCnt(:), s2tDsp(:), s2tCntB(:), s2tDspB(:)
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tGall(:), s2tOwn(:), s2tY(:), s2tYall(:)
    logical, allocatable, intent(in) :: s2tPair(:)
    real (kind = dp), allocatable, intent(inout) :: s2tSu(:,:), s2tCu(:), s2tU(:)
    real (kind = dp), allocatable, intent(inout) :: rkY(:,:), rkYs(:,:), rkK(:,:,:), rkSave(:), rkFnft(:,:), rkSlp(:,:), rkVpk(:,:)
    logical, allocatable, intent(inout) :: rkFr(:)
    logical, intent(inout) :: rkReady, rkSig, rkPlantNow
    real (kind = dp), intent(inout) :: rkH, rkErr, rkHmin, rkHmax
    integer (kind = 4), intent(inout) :: rkAcc, rkRej, rkProd, rkBelowDt, rkRejStep, rkPlant
    PetscErrorCode :: perr
    PetscInt :: rkPlantN
    PetscBool :: rkPlantSet
    ! par.time_integrator = 2: one accepted step of the Dormand-Prince 5(4) pair
    ! (Dormand & Prince 1980), first-same-as-last, 6 operator products per attempt.
    ! Unknowns: displacement of the owned split-node pairs and the state; the slip
    ! rate is algebraic (the nodal Newton solve of faulting at each stage). Error
    ! norm and controller: par.rk_rtol, rk_atol_slip, rk_atol_state, rk_safety.
    ! The step-size limiter xi*Dc/V is NOT applied; par.dtmax caps h, par.tmax
    ! cuts the last step. A rejected attempt leaves time, cons and the state as
    ! they were. Stops the run (514) on a non-finite error estimate or when h
    ! no longer advances the time. Not 512: the exit status is the code modulo
    ! 256, and a multiple of 256 reads as success to run.sh.
    real (kind = dp), parameter :: c(7) = (/ 0.0d0, 1.0d0/5.0d0, 3.0d0/10.0d0, 4.0d0/5.0d0, 8.0d0/9.0d0, 1.0d0, 1.0d0 /)
    ! a(j,s): weight of stage j in the state of stage s
    real (kind = dp), parameter :: a(6,7) = reshape((/ &
        0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
        1.0d0/5.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
        3.0d0/40.0d0, 9.0d0/40.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
        44.0d0/45.0d0, -56.0d0/15.0d0, 32.0d0/9.0d0, 0.0d0, 0.0d0, 0.0d0, &
        19372.0d0/6561.0d0, -25360.0d0/2187.0d0, 64448.0d0/6561.0d0, -212.0d0/729.0d0, 0.0d0, 0.0d0, &
        9017.0d0/3168.0d0, -355.0d0/33.0d0, 46732.0d0/5247.0d0, 49.0d0/176.0d0, -5103.0d0/18656.0d0, 0.0d0, &
        35.0d0/384.0d0, 0.0d0, 500.0d0/1113.0d0, 125.0d0/192.0d0, -2187.0d0/6784.0d0, 11.0d0/84.0d0 /), (/ 6, 7 /))
    ! fifth-order minus fourth-order weights
    real (kind = dp), parameter :: e(7) = (/ 71.0d0/57600.0d0, 0.0d0, -71.0d0/16695.0d0, 71.0d0/1920.0d0, &
        -17253.0d0/339200.0d0, 22.0d0/525.0d0, -1.0d0/40.0d0 /)
    integer (kind = 4) :: ll, ii, jf, nn, jj, s, j, m
    real (kind = dp) :: t0, h, fac, ev, sc, lo(3), hi(3)
    logical :: clip
    if (.not. rkReady) then
        allocate(rkY(7,max(1,nOwnF)), rkYs(7,max(1,nOwnF)), rkK(7,max(1,nOwnF),7), &
            rkSave(max(1,nOwnF)), rkFr(max(1,nOwnF)))
        rkY = 0.0d0
        rkYs = 0.0d0
        rkK = 0.0d0
        rkFr = .false.
        rkPlantN = 0
        call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, '-eq_rk_plant_508', &
            rkPlantN, rkPlantSet, perr)
        CHKERRA(perr)
        rkPlant = int(rkPlantN, 4)
        if (rkPlant /= 0 .and. me == 0) write(*,'(A,I0,A)') 'RK45: -eq_rk_plant_508 ', rkPlant, ' (test hook)'
        do ll = 1, nOwnF
            ii = locFlt(1,ll)
            jf = locFlt(2,ll)
            nn = nsmp(1,ii,jf)
            ! the rate-and-state box, the test of faulting
            rkFr(ll) = (abs(x(3,nn)) <= abs(zminc) .and. x(1,nn) <= xmaxc .and. x(1,nn) >= xminc)
            rkY(1:3,ll) = cons(1:3,nsmp(1,ii,jf))
            rkY(4:6,ll) = cons(1:3,nsmp(2,ii,jf))
            if (rkFr(ll)) then
                if (friclaw == 3) then
                    rkY(7,ll) = dlog(fric(FR_RSF_V0,ii,jf)*fric(FR_STATE,ii,jf)/fric(FR_RSF_DC,ii,jf))
                else
                    rkY(7,ll) = fric(FR_STATE,ii,jf)
                endif
            endif
        enddo
    endif
    rkFnft = fnft
    rkSlp = slp4fri
    rkVpk = fric(FR_V_PEAK,:,:)
    t0 = time
    if (.not. rkReady) then
        call rkRhs(t0, 0.0d0, rkY, rkK(:,:,1), .false., fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, s2tCntB, &
            s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, s2tSu, s2tCu, &
            s2tU, rkFr, rkPlantNow, rkProd)
        rkReady = .true.
        ! The 1e-6 s fallbacks and the 100*h0 cap below are step heuristics, not tolerances: they only seed rkH, the error test decides.
        ! First step: the starting-step algorithm of Hairer, Norsett & Wanner
        ! (1993, II.4), in the norm of the error test. h0 = 0.01*|y0|/|f0|
        ! (1e-6 s when either is below 1e-5); one explicit Euler step of h0 and
        ! a second evaluation there give d2 = |f1 - f0|/h0; then
        ! h1 = (0.01/max(|f0|, d2))**(1/5) and h = min(100*h0, h1). Not
        ! xi*Dc/V: that limiter is not applied here. The second evaluation is
        ! what sees a load that switches on after t = 0 (bp 7 nucleation); a
        ! first step far beyond the state's own time scale sends the stages to
        ! slip rates that end in a non-finite product.
        lo = 0.0d0
        do ll = 1, nOwnF
            do m = 1, 7
                sc = rk_atol_slip
                if (m == 7) sc = rk_atol_state
                sc = sc + rk_rtol*abs(rkY(m,ll))
                lo(1) = max(lo(1), abs(rkY(m,ll))/sc)
                lo(2) = max(lo(2), abs(rkK(m,ll,1))/sc)
            enddo
        enddo
        call MPI_Allreduce(lo, hi, 2, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
        if (hi(1) < 1.0d-5 .or. hi(2) < 1.0d-5) then
            h = 1.0d-6
        else
            h = 0.01d0*hi(1)/hi(2)
        endif
        fac = hi(2)
        do ll = 1, nOwnF
            do m = 1, 7
                rkYs(m,ll) = rkY(m,ll) + h*rkK(m,ll,1)
            enddo
        enddo
        call rkRhs(t0 + h, h, rkYs, rkK(:,:,2), .false., fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, s2tCntB, &
            s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, s2tSu, s2tCu, &
            s2tU, rkFr, rkPlantNow, rkProd)
        lo = 0.0d0
        do ll = 1, nOwnF
            do m = 1, 7
                sc = rk_atol_slip
                if (m == 7) sc = rk_atol_state
                sc = sc + rk_rtol*abs(rkY(m,ll))
                ev = abs(rkK(m,ll,2) - rkK(m,ll,1))/sc/h
                if (.not. ieee_is_finite(ev)) lo(2) = 1.0d0
                lo(1) = max(lo(1), ev)
            enddo
        enddo
        call MPI_Allreduce(lo, hi, 2, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
        if (hi(2) > 0.0d0) then
            if (me == 0) write(*,'(A,ES15.7,A)') &
                'RK45: non-finite rate in the starting-step estimate, trial step ', h, ' s'
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 514, IERR)
        endif
        if (max(fac, hi(1)) <= 1.0d-15) then
            rkH = max(1.0d-6, h*1.0d-3)
        else
            rkH = (0.01d0/max(fac, hi(1)))**0.2d0
        endif
        rkH = min(100.0d0*h, rkH)
        if (me == 0) write(*,'(A,ES12.5,A)') 'RK45 first step size ', rkH, ' s'
    endif
    rkRejStep = 0
    rkSig = .false.
    do
        h = rkH
        if (dtmax > 0.0d0) h = min(h, dtmax)
        clip = .false.
        if (tmax > 0.0d0) then
            if (t0 + h >= tmax) then
                h = tmax - t0
                clip = .true.
            endif
        endif
        if (.not. clip .and. .not. (t0 + h > t0)) then
            if (me == 0) write(*,'(A,ES15.7,A,ES15.7,A,I0,A,I0,A,ES12.5)') &
                'RK45: the step size h = ', h, ' s no longer advances the time t = ', t0, &
                ' s, step ', it, ', after ', rkRejStep, ' rejections; last error norm ', rkErr
            if (rkSig .and. me == 0) write(*,'(A)') 'RK45: the last rejection was an effective normal stress that is ' // &
                'not compressive at a trial stage; no step size avoids it. Stopping (code 508).'
            flush(6)
            if (rkSig) call MPI_ABORT(MPI_COMM_WORLD, 508, IERR)
            call MPI_ABORT(MPI_COMM_WORLD, 514, IERR)
        endif
        dtev1 = h
        rkTrialFlag = 1
        do s = 2, 7
            do ll = 1, nOwnF
                do m = 1, 7
                    rkYs(m,ll) = rkY(m,ll)
                    do j = 1, s - 1
                        rkYs(m,ll) = rkYs(m,ll) + h*a(j,s)*rkK(m,ll,j)
                    enddo
                enddo
            enddo
            rkPlantNow = (s == 4 .and. rkPlant > 0)
            if (rkPlantNow) rkPlantNow = (mod(rkAcc + rkRej + 1, rkPlant) == 0)
            if (s == 4 .and. rkPlant < 0) rkPlantNow = (rkAcc + rkRej + 1 >= -rkPlant)
            call rkRhs(t0 + c(s)*h, c(s)*h, rkYs, rkK(:,:,s), s == 7, fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, &
                s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, &
                s2tSu, s2tCu, s2tU, rkFr, rkPlantNow, rkProd)
            rkPlantNow = .false.
        enddo
        ! rkYs is now the fifth-order solution at t0 + h (the state of stage 7).
        lo = 0.0d0
        if (rkTrialFlag == 2) lo(3) = 1.0d0
        rkTrialFlag = 0
        do ll = 1, nOwnF
            do m = 1, 7
                ev = 0.0d0
                do j = 1, 7
                    ev = ev + h*e(j)*rkK(m,ll,j)
                enddo
                sc = rk_atol_slip
                if (m == 7) sc = rk_atol_state
                sc = sc + rk_rtol*max(abs(rkY(m,ll)), abs(rkYs(m,ll)))
                ! max() may drop a NaN: flag it where it is made
                if (.not. ieee_is_finite(ev) .or. .not. ieee_is_finite(rkYs(m,ll))) lo(2) = 1.0d0
                lo(1) = max(lo(1), abs(ev)/sc)
            enddo
        enddo
        call MPI_Allreduce(lo, hi, 3, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
        rkErr = hi(1)
        rkSig = (hi(3) > 0.0d0)
        if (.not. rkSig) then
            if (hi(2) > 0.0d0) then
                if (me == 0) write(*,'(A,ES15.7,A,ES15.7,A,I0)') &
                    'RK45: non-finite error estimate or stage state at t = ', t0, ' s, h = ', h, ' s, step ', it
                flush(6)
                call MPI_ABORT(MPI_COMM_WORLD, 514, IERR)
            endif
            if (rkErr > 0.0d0) then
                fac = min(RK45_FAC_MAX, max(RK45_FAC_MIN, rk_safety*rkErr**(-0.2d0)))
            else
                fac = RK45_FAC_MAX
            endif
            if (rkErr <= 1.0d0) then
                rkH = h*fac
                exit
            endif
        endif
        rkRej = rkRej + 1
        rkRejStep = rkRejStep + 1
        if (rkSig) then
            ! The effective normal stress was not compressive at a trial stage: a
            ! smaller step may avoid it, so the attempt is rejected. It is fatal
            ! (508) only when the step can shrink no further, or (faulting) at the
            ! initial state and at the recording pass of an accepted step.
            rkH = h*RK45_FAC_MIN
            if (me == 0) write(*,'(A,ES22.15,A,ES12.5,A)') 'RK45: step rejected, effective normal stress ' // &
                'not compressive at a trial stage, t = ', t0, ' s, h = ', h, ' s'
        else
            rkH = h*min(fac, 1.0d0)
        endif
        ! More than 30 % of at least 50 attempted steps rejected: the controller
        ! is not converging on a step size, and the run stops instead of grinding.
        if (rkAcc + rkRej >= 50 .and. dble(rkRej) > 0.3d0*dble(rkAcc + rkRej)) then
            if (me == 0) write(*,'(A,I0,A,I0,A,ES15.7,A,ES12.5,A)') 'RK45: ', rkRej, ' of ', rkAcc + rkRej, &
                ' attempted steps were rejected (more than 30 %) at t = ', t0, ' s, h = ', h, &
                ' s. Stopping (code 514).'
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 514, IERR)
        endif
    enddo
    rkAcc = rkAcc + 1
    if (h < dt) rkBelowDt = rkBelowDt + 1
    rkHmin = min(rkHmin, h)
    rkHmax = max(rkHmax, h)
    ! Accepted: what the stage passes accumulated is put back (rkFinish makes the
    ! step's own update), then time, displacement and state move to t0 + h.
    fnft = rkFnft
    slp4fri = rkSlp
    fric(FR_V_PEAK,:,:) = rkVpk
    rkY = rkYs
    rkK(:,:,1) = rkK(:,:,7)
    time = t0 + h
    if (clip) stoptag = 1
    ! One far-field accumulation into cons per accepted step, as in the existing
    ! loop: the round-off bound of ddS2tApply scales with this count. The stage
    ! values (rkRhs: cons + W*dtfar into constmp) are not accumulated.
    s2t_far_nacc = s2t_far_nacc + 1
    do nn = 1, numnp
        if (id(1,nn) > 0) cycle
        if (s2tPair(nn)) cycle
        do jj = 1, ndof
            cons(jj,nn) = cons(jj,nn) + ddS2tW(id(jj,nn))*h
        enddo
    enddo
    do ll = 1, nOwnF
        ii = locFlt(1,ll)
        jf = locFlt(2,ll)
        cons(1:3,nsmp(1,ii,jf)) = rkY(1:3,ll)
        cons(1:3,nsmp(2,ii,jf)) = rkY(4:6,ll)
        if (rkFr(ll)) then
            if (friclaw == 3) then
                fric(FR_STATE,ii,jf) = fric(FR_RSF_DC,ii,jf)/fric(FR_RSF_V0,ii,jf)*dexp(rkY(7,ll))
            else
                fric(FR_STATE,ii,jf) = rkY(7,ll)
            endif
        endif
    enddo
end subroutine rkStep

subroutine rkFinish(fvec, bvec, xvec, ksp, nOwnF, nLocF, locFlt, nBE, beEl, beIdx, beEs, rloc, pnLoc, allLoc, uloc, &
    lbase, nLocDof, stnNode, s2tNrB, s2tNst, s2tS, s2tSu, s2tU, s2tFull, rkK, rkSave, rkErr, rkRejStep, rkRej, &
    rkBelowDt, totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts)
    use globalvar, only: anonfs, cons, constmp, consv, consvtmp, dp, dtev, dtev1, fltmine, fltsta, fr_state, &
        fr_tract_end, fr_tract_start, fric, id, ierr, it, itag, maxsliprate, me, n4onf, ndof, nee, nftnd, nsmp, nstep, &
        nt_output_stress, ntotft, numnp, peaksliprateperfault, pma, stoptag, tdynaend, tdynastart, time, totmomrate, &
        totmomratevw, totruptarea, totslipruptarea, tottaoruptarea
    use petscksp
    use mpi
    implicit none
    Vec :: fvec, bvec, xvec, xloc
    KSP :: ksp
    integer (kind = 4), intent(in) :: nOwnF, nLocF, locFlt(:,:), nBE, beEl(:), beIdx(:,:), nLocDof, lbase(:), s2tNrB, s2tNst
    real (kind = dp), intent(in) :: beEs(:,:,:)
    real (kind = dp), intent(inout) :: rloc(:), uloc(:)
    PetscInt, intent(in) :: pnLoc, allLoc(:)
    integer (kind = 4), allocatable, intent(in) :: stnNode(:)
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tSu(:,:), s2tU(:)
    PetscBool, intent(inout) :: s2tFull
    real (kind = dp), intent(in) :: rkK(:,:,:), rkErr
    real (kind = dp), allocatable, intent(inout) :: rkSave(:)
    integer (kind = 4), intent(in) :: rkRejStep, rkRej, rkBelowDt
    PetscInt, intent(inout) :: totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts
    PetscErrorCode :: perr
    PetscScalar, pointer :: parr(:)
    PetscInt :: kspIts
    KSPConvergedReason :: kspReason
    integer (kind = 4) :: ntag
    real (kind = dp) :: elemu(nee), rmax(2+ntotft), rmaxG(2+ntotft), rsum(5), rsumG(5), dtevG
    real (kind = dp), allocatable :: rkTr(:,:,:)
    ! par.time_integrator = 2: what the second pass of the existing loop does
    ! after its operator product, for the step rkStep accepted. consf and the
    ! station displacement are those of the last stage (the accepted state), so
    ! no further product is made. On a step whose displacement is read
    ! (s2tFull) the free nodes are solved on the factor and the operator is
    ! checked against the solve (ddS2tStations), as in the existing loop.
    ! faulting (second pass) then records the step: slip rate, tractions,
    ! stations, peak and moment rates, rupture time, dtev = min xi*Dc/V (logged,
    ! not used). Its state update over dtev1 is undone: the state is rkStep's.
    ! pma, the acceleration measure, is formed from two solves of the same
    ! state here and is not meaningful under this integrator.
    integer (kind = 4) :: ll, ii, jf, nn, jj
    itag = 1
    s2tFull = (mod(it,nt_output_stress) == 1 .or. it == nstep .or. stoptag == 1)
    if (s2tFull) then
        call ddFltForward(cons, fvec, nOwnF, nLocF, locFlt)
        do nn = 1, numnp
            if (id(1,nn) > 0) then
                constmp(:,nn) = 0.0d0
            else
                constmp(:,nn) = cons(:,nn)
            endif
        enddo
        call ddS2tRhs(nBE, beEl, beIdx, beEs, rloc, ntag, elemu)
        call VecZeroEntries(bvec, perr)
        CHKERRA(perr)
        call VecSetValuesLocal(bvec, pnLoc, allLoc, rloc, ADD_VALUES, perr)
        CHKERRA(perr)
        call VecAssemblyBegin(bvec, perr)
        CHKERRA(perr)
        call VecAssemblyEnd(bvec, perr)
        CHKERRA(perr)
        call KSPSolve(ksp, bvec, xvec, perr)
        CHKERRA(perr)
        call KSPGetConvergedReason(ksp, kspReason, perr)
        CHKERRA(perr)
        if (kspReason%v < 0) then
            if (me == 0) write(*,*) 'par.solver=4, RK45: KSPSolve did NOT converge ', &
                '(KSPConvergedReason =', kspReason%v, ') at step', it
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
        endif
        call KSPGetIterationNumber(ksp, kspIts, perr)
        CHKERRA(perr)
        totalKSPIts = totalKSPIts + kspIts
        nKSPSolves = nKSPSolves + 1
        minKSPIts = min(minKSPIts, kspIts)
        maxKSPIts = max(maxKSPIts, kspIts)
        call VecGhostUpdateBegin(xvec, INSERT_VALUES, SCATTER_FORWARD, perr)
        CHKERRA(perr)
        call VecGhostUpdateEnd(xvec, INSERT_VALUES, SCATTER_FORWARD, perr)
        CHKERRA(perr)
        call VecGhostGetLocalForm(xvec, xloc, perr)
        CHKERRA(perr)
        call VecGetArray(xloc, parr, perr)
        CHKERRA(perr)
        do ii = 1, nLocDof
            uloc(ii) = parr(ii)
        enddo
        call VecRestoreArray(xloc, parr, perr)
        CHKERRA(perr)
        call VecGhostRestoreLocalForm(xvec, xloc, perr)
        CHKERRA(perr)
        do nn = 1, numnp
            if (id(1,nn) > 0) then
                do jj = 1, ndof
                    cons(jj,nn) = uloc(lbase(nn)+jj)
                enddo
            endif
        enddo
    endif
    call ddS2tStations(s2tFull, fvec, nOwnF, nLocF, locFlt, nBE, beEl, beEs, uloc, lbase, stnNode, &
        s2tNrB, s2tNst, s2tS, s2tSu, s2tU)
    do ll = 1, nOwnF
        ii = locFlt(1,ll)
        jf = locFlt(2,ll)
        consvtmp(1:3,nsmp(1,ii,jf)) = rkK(1:3,ll,1)
        consvtmp(1:3,nsmp(2,ii,jf)) = rkK(4:6,ll,1)
        rkSave(ll) = fric(FR_STATE,ii,jf)
    enddo
    rkTr = fric(FR_TRACT_START:FR_TRACT_END,:,:)
    call faulting
    ! faulting records the traction at rupture start and end when the time is
    ! within dt/100 of tdynastart or tdynaend (exitCriteria sets them to this
    ! step's time). h may be below dt/100, so a later step could fall inside
    ! that window and overwrite the record: only the step that set the time keeps it.
    if (time /= tdynastart) fric(FR_TRACT_START,:,:) = rkTr(1,:,:)
    if (time /= tdynaend) fric(FR_TRACT_END,:,:) = rkTr(2,:,:)
    do ll = 1, nOwnF
        fric(FR_STATE,locFlt(1,ll),locFlt(2,ll)) = rkSave(ll)
    enddo
    do jj = 1, n4onf
        ii = anonfs(1,jj)
        jf = anonfs(3,jj)
        if (jf < 1 .or. jf > ntotft) cycle
        if (ii < 1 .or. ii > nftnd(jf)) cycle
        if (fltMine(ii,jf)) fltsta(4,it,jj) = fric(FR_STATE,ii,jf)
    enddo
    call ddFltForward(consv, fvec, nOwnF, nLocF, locFlt)
    call ddFltForward(consvtmp, fvec, nOwnF, nLocF, locFlt)
    call MPI_Allreduce(dtev, dtevG, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, IERR)
    dtev = dtevG
    rmax(1) = pma
    rmax(2) = maxSlipRate
    rmax(3:2+ntotft) = peakSlipRatePerFault(1:ntotft,it)
    call MPI_Allreduce(rmax, rmaxG, 2+ntotft, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
    pma = rmaxG(1)
    maxSlipRate = rmaxG(2)
    peakSlipRatePerFault(1:ntotft,it) = rmaxG(3:2+ntotft)
    rsum = (/ totMomRate, totMomRateVW, totRuptArea, totTaoRuptArea, totSlipRuptArea /)
    call MPI_Allreduce(rsum, rsumG, 5, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    totMomRate = rsumG(1)
    totMomRateVW = rsumG(2)
    totRuptArea = rsumG(3)
    totTaoRuptArea = rsumG(4)
    totSlipRuptArea = rsumG(5)
    if (me == 0) write(*,'(A,I8,A,ES22.15,A,ES12.5,A,ES12.5,A,ES10.3,A,ES12.5,A,I0,A,I0,A,I0)') &
        'RK45 step=', it, ' t=', time, ' h=', dtev1, ' dtev=', dtev, ' err=', rkErr, &
        ' Vmax=', maxSlipRate, ' rej_step=', rkRejStep, ' rej_total=', rkRej, ' below_dt_total=', rkBelowDt
end subroutine rkFinish

end module ddRK45

! Solver driver of the distributed time loop (refactor steps 4a and 4b): the setup of the
! system matrix and its solver (seven bindings), then the after-factor handle, the
! per-step solve, the traction pair and the solve statistics (four bindings), so a driver
! with a second matrix and a second factor can later extend ddDriver and override some of
! them (an extension may hold its own PETSc objects as components, solve through its own
! factor instead of the KSP, and release them in teardown).
! ddDriverDefault is today's setup: KSPPREONLY + PCCHOLESKY through MUMPS. The PETSc
! objects stay owned by the loop and are arguments; l2g belongs to xvec and Amat only
! borrows it. Each binding is called on every rank, in the same order. The assembly loop
! (MatSetValuesLocal, MatAssembly*), KSPSetUp, the right-hand side and the use of the
! solution stay in solveTimeLoopPETScDD. The solver-4 slip-to-traction branch (ddS2tBuild,
! ddS2tApply, ddS2tStations) also stays in the loop: a driver that replaces the solve and
! the traction pair overrides both bindings.
! Factor contract: the after-factor binding returns the factor handle as an out argument
! (Fmm, intent(inout)); the driver owns no factor component. Decided under the 2026-12-02
! delegation, option A (out argument) over option B (a driver-owned component with a
! getter); B is taken when a second driver needs it. The Schur driver (ddDriverSchur)
! keeps A: its Schur factor is created, read and destroyed inside buildS2t, and the
! time loop solves through the ordinary factor in both drivers.
#include <petsc/finclude/petscksp.h>
module ddDriver
use petscksp
use mpi
implicit none
private
public :: ddDriverBase, ddDriverDefault, ddDriverSchur

type, abstract :: ddDriverBase
contains
    procedure(options_i), deferred :: options
    procedure(setupMatrix_i), deferred :: setupMatrix
    procedure(afterAssembly_i), deferred :: afterAssembly
    procedure(setupKSP_i), deferred :: setupKSP
    procedure(guard_i), deferred :: guard
    procedure(labels_i), deferred :: labels
    procedure(teardown_i), deferred :: teardown
    procedure(afterFactor_i), deferred :: afterFactor
    procedure(solve_i), deferred :: solve
    procedure(traction_i), deferred :: traction
    procedure(recordSolve_i), deferred :: recordSolve
    procedure(buildS2t_i), deferred :: buildS2t
end type ddDriverBase

type, extends(ddDriverBase) :: ddDriverDefault
contains
    procedure :: options => defaultOptions
    procedure :: setupMatrix => defaultSetupMatrix
    procedure :: afterAssembly => defaultAfterAssembly
    procedure :: setupKSP => defaultSetupKSP
    procedure :: guard => defaultGuard
    procedure :: labels => defaultLabels
    procedure :: teardown => defaultTeardown
    procedure :: afterFactor => defaultAfterFactor
    procedure :: solve => defaultSolve
    procedure :: traction => defaultTraction
    procedure :: recordSolve => defaultRecordSolve
    procedure :: buildS2t => defaultBuildS2t
end type ddDriverDefault

! -eq_s2t_schur, solver 4: the default driver with the slip-to-traction operator built
! from one MUMPS Schur-complement factorization (ddS2tSchurFill) instead of one solve
! per fault-pair dof; only buildS2t is overridden.
type, extends(ddDriverDefault) :: ddDriverSchur
contains
    procedure :: buildS2t => schurBuildS2t
end type ddDriverSchur

abstract interface
    subroutine options_i(self)
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
    end subroutine options_i

    subroutine setupMatrix_i(self, Amat, l2g, pnOwn, pneq, nOwnEq)
        use petscksp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        Mat, intent(inout) :: Amat
        ISLocalToGlobalMapping, intent(in) :: l2g
        PetscInt, intent(in) :: pnOwn, pneq
        integer (kind = 4), intent(in) :: nOwnEq
    end subroutine setupMatrix_i

    subroutine afterAssembly_i(self, Amat)
        use petscksp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        Mat, intent(inout) :: Amat
    end subroutine afterAssembly_i

    subroutine setupKSP_i(self, Amat, ksp, pc)
        use petscksp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        Mat, intent(inout) :: Amat
        KSP, intent(inout) :: ksp
        PC, intent(inout) :: pc
    end subroutine setupKSP_i

    subroutine guard_i(self, ksp, pc, kspRtol)
        use petscksp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        KSP, intent(in) :: ksp
        PC, intent(in) :: pc
        PetscReal, intent(out) :: kspRtol
    end subroutine guard_i

    subroutine labels_i(self, kspTypeStr, pcTypeStr)
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        character (len = 16), intent(out) :: kspTypeStr, pcTypeStr
    end subroutine labels_i

    subroutine teardown_i(self, ksp, Amat)
        use petscksp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        KSP, intent(inout) :: ksp
        Mat, intent(inout) :: Amat
    end subroutine teardown_i

    subroutine afterFactor_i(self, pc, Fmm)
        use petscksp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        PC, intent(inout) :: pc
        Mat, intent(inout) :: Fmm
    end subroutine afterFactor_i

    subroutine solve_i(self, ksp, bvec, xvec, kspReason, kspIts)
        ! kspIts is set only when the solve converged (kspReason%v >= 0).
        use petscksp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        KSP, intent(inout) :: ksp
        Vec, intent(inout) :: bvec, xvec
        KSPConvergedReason, intent(out) :: kspReason
        PetscInt, intent(out) :: kspIts
    end subroutine solve_i

    subroutine traction_i(self, nBE, beEl, beEs, fvec, nOwnF, nLocF, locFlt)
        use petscksp
        use globalvar, only: dp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        integer (kind = 4), intent(in) :: nBE, beEl(:), nOwnF, nLocF, locFlt(:,:)
        real (kind = dp), intent(in) :: beEs(:,:,:)
        Vec, intent(inout) :: fvec
    end subroutine traction_i

    subroutine recordSolve_i(self, kspIts, totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts)
        use petscksp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        PetscInt, intent(in) :: kspIts
        PetscInt, intent(inout) :: totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts
    end subroutine recordSolve_i

    subroutine buildS2t_i(self, pc, fvec, bvec, xvec, Fmm, Amat, l2g, pnOwn, pneq, pnLoc, allLoc, nOwnEq, nOwnF, nLocF, locFlt, &
        nBE, beEl, beIdx, beEs, rloc, uloc, lbase, nLocDof, stnNode, &
        s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, &
        s2tSu, s2tCu, s2tU, s2tUprev, s2tBuildSec)
        ! The solver-4 slip-to-traction operator, after afterFactor (Fmm is its factor).
        use petscksp
        use globalvar, only: dp
        import :: ddDriverBase
        class(ddDriverBase), intent(inout) :: self
        PC :: pc
        Vec :: fvec, bvec, xvec
        Mat :: Fmm, Amat
        ISLocalToGlobalMapping :: l2g
        PetscInt, intent(in) :: pnOwn, pneq, pnLoc
        PetscInt, intent(in) :: allLoc(:)
        integer (kind = 4), intent(in) :: nOwnEq, nOwnF, nLocF, locFlt(:,:), nBE, beEl(:), beIdx(:,:), nLocDof, lbase(:)
        real (kind = dp), intent(in) :: beEs(:,:,:)
        real (kind = dp), intent(inout) :: rloc(:), uloc(:)
        integer (kind = 4), allocatable, intent(in) :: stnNode(:)
        integer (kind = 4), allocatable, intent(inout) :: s2tCnt(:), s2tDsp(:), s2tCntB(:), s2tDspB(:)
        integer (kind = 4), intent(inout) :: s2tNrB, s2tNcol, s2tNst
        real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tGall(:), s2tOwn(:), s2tY(:), s2tYall(:)
        logical, allocatable, intent(inout) :: s2tPair(:)
        real (kind = dp), allocatable, intent(inout) :: s2tSu(:,:), s2tCu(:), s2tU(:), s2tUprev(:)
        real (kind = dp), intent(inout) :: s2tBuildSec
    end subroutine buildS2t_i
end interface

contains

subroutine defaultOptions(self)
    ! Intentionally empty: the default driver has no options; later drivers override this binding.
    class(ddDriverDefault), intent(inout) :: self
end subroutine defaultOptions

subroutine defaultSetupMatrix(self, Amat, l2g, pnOwn, pneq, nOwnEq)
    use globalvar, only: ddGlobal
    class(ddDriverDefault), intent(inout) :: self
    Mat, intent(inout) :: Amat
    ISLocalToGlobalMapping, intent(in) :: l2g
    PetscInt, intent(in) :: pnOwn, pneq
    integer (kind = 4), intent(in) :: nOwnEq
    PetscInt, allocatable :: nnzD(:), nnzO(:)
    PetscErrorCode :: perr
    call MatCreate(PETSC_COMM_WORLD, Amat, perr)
    CHKERRA(perr)
    call MatSetSizes(Amat, pnOwn, pnOwn, pneq, pneq, perr)
    CHKERRA(perr)
    call MatSetType(Amat, MATAIJ, perr)
    CHKERRA(perr)
    ! A hex8 row couples to at most 27 nodes = 81 dofs. Uniform bound, not
    ! exact; an insufficient bound fails loudly in MatSetValuesLocal.
    allocate(nnzD(max(1,nOwnEq)), nnzO(max(1,nOwnEq)))
    nnzD = min(81, nOwnEq)
    nnzO = min(81, ddGlobal(3) - nOwnEq)
    call MatSeqAIJSetPreallocation(Amat, 0, nnzD, perr)
    CHKERRA(perr)
    call MatMPIAIJSetPreallocation(Amat, 0, nnzD, 0, nnzO, perr)
    CHKERRA(perr)
    deallocate(nnzD, nnzO)
    call MatSetLocalToGlobalMapping(Amat, l2g, l2g, perr)
    CHKERRA(perr)
end subroutine defaultSetupMatrix

subroutine defaultAfterAssembly(self, Amat)
    class(ddDriverDefault), intent(inout) :: self
    Mat, intent(inout) :: Amat
    PetscErrorCode :: perr
    call MatSetOption(Amat, MAT_SPD, PETSC_TRUE, perr)
    CHKERRA(perr)
    call MatSetOption(Amat, MAT_SYMMETRIC, PETSC_TRUE, perr)
    CHKERRA(perr)
end subroutine defaultAfterAssembly

subroutine defaultSetupKSP(self, Amat, ksp, pc)
    class(ddDriverDefault), intent(inout) :: self
    Mat, intent(inout) :: Amat
    KSP, intent(inout) :: ksp
    PC, intent(inout) :: pc
    PetscBool :: icntl14Set
    PetscErrorCode :: perr
    call KSPCreate(PETSC_COMM_WORLD, ksp, perr)
    CHKERRA(perr)
    call KSPSetOperators(ksp, Amat, Amat, perr)
    CHKERRA(perr)
    call KSPSetType(ksp, KSPPREONLY, perr)
    CHKERRA(perr)
    call KSPGetPC(ksp, pc, perr)
    CHKERRA(perr)
    call PCSetType(pc, PCCHOLESKY, perr)
    CHKERRA(perr)
    call PCFactorSetMatSolverType(pc, MATSOLVERMUMPS, perr)
    CHKERRA(perr)
    ! Owner decision 2A: MUMPS workspace ICNTL(14) defaults to 100 (MUMPS
    ! itself: 20, as measured on 1.24.5); Vista fails at the MUMPS default from 64 ranks. A user
    ! -mat_mumps_icntl_14 (command line or PETSC_OPTIONS) wins.
    call PetscOptionsHasName(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, '-mat_mumps_icntl_14', icntl14Set, perr)
    CHKERRA(perr)
    if (.not. icntl14Set) then
        call PetscOptionsSetValue(PETSC_NULL_OPTIONS, '-mat_mumps_icntl_14', '100', perr)
        CHKERRA(perr)
    end if
    call KSPSetFromOptions(ksp, perr)
    CHKERRA(perr)
end subroutine defaultSetupKSP

subroutine defaultGuard(self, ksp, pc, kspRtol)
    ! The command line can change the solver (KSPSetFromOptions): refuse anything but
    ! the verified one.
    use globalvar, only: me, sol_op, ierr
    class(ddDriverDefault), intent(inout) :: self
    KSP, intent(in) :: ksp
    PC, intent(in) :: pc
    PetscReal, intent(out) :: kspRtol
    PetscBool :: isPreonly, isCholesky
    PetscReal :: kspAtol, kspDtol
    PetscInt :: kspMaxIts
    PetscErrorCode :: perr
    call PetscObjectTypeCompare(ksp, KSPPREONLY, isPreonly, perr)
    CHKERRA(perr)
    call PetscObjectTypeCompare(pc, PCCHOLESKY, isCholesky, perr)
    CHKERRA(perr)
    call KSPGetTolerances(ksp, kspRtol, kspAtol, kspDtol, kspMaxIts, perr)
    CHKERRA(perr)
    if (.not. (isPreonly .and. isCholesky)) then
        if (me == 0) write(*,'(A,I0,A)') 'par.solver=', sol_op, &
            ': only KSPPREONLY + PCCHOLESKY (MUMPS) is verified for the distributed loop. Refusing.'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
end subroutine defaultGuard

subroutine defaultLabels(self, kspTypeStr, pcTypeStr)
    class(ddDriverDefault), intent(inout) :: self
    character (len = 16), intent(out) :: kspTypeStr, pcTypeStr
    kspTypeStr = 'preonly'
    pcTypeStr = 'cholesky'
end subroutine defaultLabels

subroutine defaultTeardown(self, ksp, Amat)
    class(ddDriverDefault), intent(inout) :: self
    KSP, intent(inout) :: ksp
    Mat, intent(inout) :: Amat
    PetscErrorCode :: perr
    call KSPDestroy(ksp, perr)
    CHKERRA(perr)
    call MatDestroy(Amat, perr)
    CHKERRA(perr)
end subroutine defaultTeardown

subroutine defaultAfterFactor(self, pc, Fmm)
    class(ddDriverDefault), intent(inout) :: self
    PC, intent(inout) :: pc
    Mat, intent(inout) :: Fmm
    PetscErrorCode :: perr
    call PCFactorGetMatrix(pc, Fmm, perr)
    CHKERRA(perr)
end subroutine defaultAfterFactor

subroutine defaultSolve(self, ksp, bvec, xvec, kspReason, kspIts)
    class(ddDriverDefault), intent(inout) :: self
    KSP, intent(inout) :: ksp
    Vec, intent(inout) :: bvec, xvec
    KSPConvergedReason, intent(out) :: kspReason
    PetscInt, intent(out) :: kspIts
    PetscErrorCode :: perr
    call KSPSolve(ksp, bvec, xvec, perr)
    CHKERRA(perr)
    call KSPGetConvergedReason(ksp, kspReason, perr)
    CHKERRA(perr)
    kspIts = 0
    if (kspReason%v < 0) return
    call KSPGetIterationNumber(ksp, kspIts, perr)
    CHKERRA(perr)
end subroutine defaultSolve

subroutine defaultTraction(self, nBE, beEl, beEs, fvec, nOwnF, nLocF, locFlt)
    use globalvar, only: dp
    use ddS2tOperator, only: ddBoundFtKu
    class(ddDriverDefault), intent(inout) :: self
    integer (kind = 4), intent(in) :: nBE, beEl(:), nOwnF, nLocF, locFlt(:,:)
    real (kind = dp), intent(in) :: beEs(:,:,:)
    Vec, intent(inout) :: fvec
    call ddBoundFtKu(nBE, beEl, beEs, fvec, nOwnF, nLocF, locFlt)
end subroutine defaultTraction

subroutine defaultRecordSolve(self, kspIts, totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts)
    class(ddDriverDefault), intent(inout) :: self
    PetscInt, intent(in) :: kspIts
    PetscInt, intent(inout) :: totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts
    totalKSPIts = totalKSPIts + kspIts
    nKSPSolves = nKSPSolves + 1
    minKSPIts = min(minKSPIts, kspIts)
    maxKSPIts = max(maxKSPIts, kspIts)
end subroutine defaultRecordSolve

subroutine defaultBuildS2t(self, pc, fvec, bvec, xvec, Fmm, Amat, l2g, pnOwn, pneq, pnLoc, allLoc, nOwnEq, nOwnF, nLocF, locFlt, &
        nBE, beEl, beIdx, beEs, rloc, uloc, lbase, nLocDof, stnNode, &
        s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, &
        s2tSu, s2tCu, s2tU, s2tUprev, s2tBuildSec)
    use globalvar, only: dp
    use ddS2tOperator, only: ddS2tBuild
    class(ddDriverDefault), intent(inout) :: self
    PC :: pc
    Vec :: fvec, bvec, xvec
    Mat :: Fmm, Amat
    ISLocalToGlobalMapping :: l2g
    PetscInt, intent(in) :: pnOwn, pneq, pnLoc
    PetscInt, intent(in) :: allLoc(:)
    integer (kind = 4), intent(in) :: nOwnEq, nOwnF, nLocF, locFlt(:,:), nBE, beEl(:), beIdx(:,:), nLocDof, lbase(:)
    real (kind = dp), intent(in) :: beEs(:,:,:)
    real (kind = dp), intent(inout) :: rloc(:), uloc(:)
    integer (kind = 4), allocatable, intent(in) :: stnNode(:)
    integer (kind = 4), allocatable, intent(inout) :: s2tCnt(:), s2tDsp(:), s2tCntB(:), s2tDspB(:)
    integer (kind = 4), intent(inout) :: s2tNrB, s2tNcol, s2tNst
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tGall(:), s2tOwn(:), s2tY(:), s2tYall(:)
    logical, allocatable, intent(inout) :: s2tPair(:)
    real (kind = dp), allocatable, intent(inout) :: s2tSu(:,:), s2tCu(:), s2tU(:), s2tUprev(:)
    real (kind = dp), intent(inout) :: s2tBuildSec
    call ddS2tBuild(pc, fvec, bvec, xvec, Fmm, pnOwn, pneq, pnLoc, allLoc, nOwnF, nLocF, locFlt, nBE, beEl, beIdx, beEs, &
        rloc, uloc, lbase, nLocDof, stnNode, &
        s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, &
        s2tSu, s2tCu, s2tU, s2tUprev, s2tBuildSec, .false.)
end subroutine defaultBuildS2t

subroutine schurBuildS2t(self, pc, fvec, bvec, xvec, Fmm, Amat, l2g, pnOwn, pneq, pnLoc, allLoc, nOwnEq, nOwnF, nLocF, locFlt, &
        nBE, beEl, beIdx, beEs, rloc, uloc, lbase, nLocDof, stnNode, &
        s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, &
        s2tSu, s2tCu, s2tU, s2tUprev, s2tBuildSec)
    use globalvar, only: dp, ndof, n4out
    use ddS2tOperator, only: ddS2tBuild, ddS2tSchurAnalyse, ddS2tSchurFill, ddS2tSchurGuard
    class(ddDriverSchur), intent(inout) :: self
    PC :: pc
    Vec :: fvec, bvec, xvec
    Mat :: Fmm, Amat
    ISLocalToGlobalMapping :: l2g
    PetscInt, intent(in) :: pnOwn, pneq, pnLoc
    PetscInt, intent(in) :: allLoc(:)
    integer (kind = 4), intent(in) :: nOwnEq, nOwnF, nLocF, locFlt(:,:), nBE, beEl(:), beIdx(:,:), nLocDof, lbase(:)
    real (kind = dp), intent(in) :: beEs(:,:,:)
    real (kind = dp), intent(inout) :: rloc(:), uloc(:)
    integer (kind = 4), allocatable, intent(in) :: stnNode(:)
    integer (kind = 4), allocatable, intent(inout) :: s2tCnt(:), s2tDsp(:), s2tCntB(:), s2tDspB(:)
    integer (kind = 4), intent(inout) :: s2tNrB, s2tNcol, s2tNst
    real (kind = dp), allocatable, intent(inout) :: s2tS(:,:), s2tC(:), s2tGall(:), s2tOwn(:), s2tY(:), s2tYall(:)
    logical, allocatable, intent(inout) :: s2tPair(:)
    real (kind = dp), allocatable, intent(inout) :: s2tSu(:,:), s2tCu(:), s2tU(:), s2tUprev(:)
    real (kind = dp), intent(inout) :: s2tBuildSec
    integer (kind = 4) :: ncolG, nst, n0
    Mat :: K2, Fs
    IS :: isc
    MatFactorInfo :: finfo
    real (kind = dp) :: tSym, tAna
    PetscInt, allocatable :: gfree(:)
    real (kind = dp), allocatable :: cidx(:,:)
    ! the sized guard runs after the MUMPS analysis of the Schur factorization and before
    ! its numeric factorization and ddS2tBuild's dense blocks; nst as ddS2tBuild sets s2tNst
    nst = 0
    if (allocated(stnNode)) nst = ndof*n4out
    call ddS2tSchurAnalyse(Amat, l2g, fvec, pnOwn, pneq, pnLoc, allLoc, nOwnEq, nOwnF, nLocF, locFlt, &
        nBE, beEl, beIdx, beEs, K2, Fs, isc, finfo, tSym, n0, gfree, cidx, tAna)
    call ddS2tSchurGuard(nOwnF, nst, pnOwn, pneq, Fs, ncolG)
    call ddS2tBuild(pc, fvec, bvec, xvec, Fmm, pnOwn, pneq, pnLoc, allLoc, nOwnF, nLocF, locFlt, nBE, beEl, beIdx, beEs, &
        rloc, uloc, lbase, nLocDof, stnNode, &
        s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, &
        s2tSu, s2tCu, s2tU, s2tUprev, s2tBuildSec, .true.)
    call ddS2tSchurFill(Fmm, xvec, pnOwn, pneq, nOwnF, &
        nBE, beEl, beIdx, beEs, uloc, lbase, stnNode, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, &
        s2tS, s2tC, s2tY, s2tYall, s2tSu, s2tBuildSec, ncolG, K2, Fs, isc, finfo, tSym, tAna, gfree, cidx)
end subroutine schurBuildS2t

end module ddDriver



subroutine solveTimeLoopPETScDD
! Distributed-ownership time loop, par.solver = 3 (PATHWAY_FORWARD row 1,
! step (e)). Beside solveTimeLoopMUMPS / solveTimeLoopPETSc, which it does
! not touch.
!
! Each rank owns one block of a regular x-y-z decomposition of the analytic
! grid (cells split evenly per direction; no partitioner) and holds only that
! block's mesh: ddMeshBox (below) sets the block before allocAndInit, meshgen
! then generates the block's own nodes and elements, and the initial
! conditions are read for the fault nodes the rank owns. A rank
!   - assembles the stiffness of its own elements through the local-to-global
!     mapping (MatSetValuesLocal), so the same loop can later fill a MATIS;
!   - builds its own part of the right-hand side each step (VecSetValuesLocal);
!   - reads back only the displacements of its own elements' nodes (ghosted
!     Vec, no scatter-to-zero);
!   - runs friction on the fault nodes it owns. A split-node pair belongs to
!     the block of its grid point; elements of other ranks that touch it send
!     their part of the nodal force to the owner (reverse ghost update), and
!     the owner returns the new split-node velocities (forward ghost update).
! bp 8: a rank advances the pore pressure of the fault nodes it owns
! (pore_pressure_update); the line of nodes its stencil reaches in each
! neighbouring block is exchanged rank to rank every sub-step (ddPfHalo in
! porepressure.f90). The nodes of the two section 4.3 profile lines are
! recorded by their owners and summed over ranks once, after the loop
! (ddProfLines), for rank 0 to write.
! Scalars that steer the step (dtev, max slip rate, moment rate) are
! MPI_Allreduce'd, so every rank advances time itself; nothing is broadcast
! from rank 0.
!
! Output, the same files as solvers 1 and 2:
!   - a station file (fltst_, srfst_) is written by the rank that owns the
!     station (writeResults);
!   - the whole-fault text files (cplot_*, p1output, p2output) have lines of
!     one fixed length, so every rank writes its own nodes' lines at their
!     byte offsets (MPI-IO, ddTextRecords);
!   - the netCDF files (mesh, disp, fault) are netCDF classic and written by
!     rank 0, serially: every rank sends only its own nodes', elements' or
!     fault nodes' values, and rank 0 writes one rank's part at a time
!     (ddColsToFile, netcdf_write_on_fault), so it never holds a whole field;
!   - global.dat and the other step series are scalars every rank already
!     holds (MPI_Allreduce above); rank 0 writes them.
! The writers named above (ddColsToFile, ddWriteNodal, ddWriteMeshFiles,
! ddIOCheck, ddTextRecords, ddProfSetup, ddWriteProf, ddWriteCplot, ddProfLines)
! are module procedures of ddOutputWriters at the top of this file; ddS2tW, ddS2tRhs,
! ddS2tRedistribute, ddS2tA2A, ddS2tSetState, ddS2tBuild, ddS2tApply, ddS2tStations,
! ddFltPack, ddFltUnpack, ddFltReverse, ddBoundFtKu and ddFltForward (par.solver = 4) are those of ddS2tOperator;
! rkRhs, rkStep and rkFinish (par.time_integrator = 2) are those of ddRK45; the setup of
! Amat and ksp, the after-factor handle, the solve and the traction pair (drv%...) are those of ddDriver.
!
! Numbering. A grid point is owned by the block of the cell it is the lower
! corner of. Equations are contiguous per rank, in the rank's own node order;
! a rank asks the owners for the equation numbers of its ghost nodes, once.
! Whole-mesh node and element numbers (meshgen's, for the output files) are
! closed-form in the grid indices.
!
! Built once and reused (K is constant): the factorization, the stiffness of
! every boundary/fault element (et = 2, 3) that the RHS and the fault force
! need each step, the fault-node mass and the fault-node area.
!
! The solve is unchanged from solveTimeLoopPETSc: KSPPREONLY + PCCHOLESKY
! through MUMPS, so the two agree to round-off (equations are renumbered so
! each rank's are contiguous, which changes the MUMPS ordering, not the
! system).
!
! What is NOT distributed yet:
!   - the fault arrays (fric, nsmp, un, ...) keep the whole fault's index
!     range on every rank; a rank fills only its own block's entries;
!   - the netCDF files pass through rank 0 (above): no whole field in
!     memory, but one writer;
!   - mesh4num still counts the whole grid on every rank (a loop, no arrays).

#include <petsc/finclude/petscksp.h>
    use petscksp
    use globalvar, gv_mat => mat
    use onFaultHelpers
    use ddOutputWriters
    use ddS2tOperator
    use ddRK45
    use ddDriver
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none

    Mat                        :: Amat
    Vec                        :: bvec, xvec, xloc, fvec, floc
    KSP                        :: ksp
    class(ddDriverBase), allocatable :: drv
    PC                         :: pc
    ISLocalToGlobalMapping     :: l2g
    PetscErrorCode             :: perr
    PetscInt                   :: pnOwn, pnGhost, pneq, pnLoc, pnOwnF, pnGhostF, p6, p24
    PetscInt, allocatable      :: ghostIdx(:), ghostF(:), allLoc(:)
    PetscInt                   :: lidx(24)
    PetscScalar                :: vals(576)
    PetscScalar, pointer       :: parr(:)
    PetscInt                   :: kspIts, totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts
    PetscInt                   :: itsAtLastProgress, solvesAtLastProgress
    PetscBool                  :: s2tPlantSet
    PetscBool                  :: s2tSchurOn, s2tSchurSet, s2tHas, s2tMaxHas
    PetscInt                   :: s2tPlantRow
    integer (kind = 4)         :: s2tPlantLoc
    PetscBool                  :: s2tNanSet
    PetscInt                   :: s2tNanRow
    integer (kind = 4)         :: s2tNanLoc
    KSPConvergedReason         :: kspReason
    PetscReal                  :: kspRtol
    character (len = 16)       :: kspTypeStr, pcTypeStr
    ! par.solver = 4 (slip to traction): the operator from the fault pairs' slip to
    ! their traction, built once on the MUMPS factor, then one matrix-vector product
    ! per solve. s2tS/s2tC hold rows s2tDspB(me)+1 .. s2tDspB(me)+s2tNrB of the global
    ! pair order (the order of s2tDsp); s2tSu/s2tCu are the rows of the station dofs.
    PetscBool                  :: useS2t, s2tFull
    Mat                        :: Fmm
    real (kind = dp), allocatable :: s2tS(:,:), s2tC(:), s2tGall(:), s2tOwn(:)
    integer (kind = 4), allocatable :: s2tCnt(:), s2tDsp(:)
    integer (kind = 4), allocatable :: s2tCntB(:), s2tDspB(:)
    integer (kind = 4)         :: s2tNrB = 0
    real (kind = dp), allocatable :: s2tY(:), s2tYall(:)
    logical, allocatable       :: s2tPair(:)
    integer (kind = 4)         :: s2tNcol, s2tNst = 0
    real (kind = dp), allocatable :: s2tSu(:,:), s2tCu(:), s2tU(:), s2tUprev(:)
    real (kind = dp)            :: s2tBuildSec
    external :: dgemv

    integer (kind = 4) :: pdim(3), ncell(3), icnt(6), icntG(6), nloc(3), profN(2)
    integer (kind = 4), allocatable :: nodeAt(:,:,:), nodeOwner(:), gnode(:), lbase(:), &
        pidn(:), beEl(:), beIdx(:,:), locFlt(:,:), fpid(:,:), cntR(:), offR(:), &
        cntF(:), offF(:), scnt(:), sdsp(:), rcnt(:), rdsp(:), sbuf(:), rbuf(:), &
        reqNode(:), stnNode(:), stnOwn(:), stnOwnG(:), profI(:,:), profP(:,:)
    logical, allocatable :: fltLocal(:,:)
    real (kind = dp), allocatable :: beEs(:,:,:), uloc(:), uprev(:), rloc(:)
    integer (kind = 4) :: nBE, nOwnEq, nGhostNodes, nLocDof, nOwnF, nGhostF, nLocF, &
        nOwnNodes, nOwnFree

    integer (kind = 4) :: i, j, k, l, n, r, ix, iy, iz, ift, ib, nel, &
        node_num, ntag, iiTag
    real (kind = dp) :: elemmat(5), elemx(ndof,nen), es(nee,nee), em(nee), ef(nee), &
        elemu(nee), Vol, rmax(2+ntotft), rmaxG(2+ntotft), rsum(5), rsumG(5), dtevG, &
        hwm(2), hwmG(2)
    real (kind = dp) :: startTime, endTime, timeUsedInFactorization, &
        timeUsedInComputing, progressStartTime
    character (len = 50) :: netcdf_outfile, output_type
    logical :: wantProf
    ! par.time_integrator = 2 (RK45, rkStep/rkRhs/rkFinish of module ddRK45). State per owned
    ! fault pair: rkY(1:3) slave and rkY(4:6) master displacement (m), rkY(7) the
    ! state, ln(V0*theta/Dc) for friclaw 3 and psi for friclaw 4. rkK(:,:,1:7) the
    ! seven stage derivatives; stage 1 of a step is stage 7 of the last accepted one.
    real (kind = dp), allocatable :: rkY(:,:), rkYs(:,:), rkK(:,:,:), rkSave(:), &
        rkFnft(:,:), rkSlp(:,:), rkVpk(:,:)
    logical, allocatable :: rkFr(:)
    logical :: rkReady = .false.
    real (kind = dp) :: rkH = 0.0d0, rkErr = 0.0d0, rkHmin = huge(1.0d0), rkHmax = 0.0d0
    integer (kind = 4) :: rkAcc = 0, rkRej = 0, rkProd = 0, rkBelowDt = 0, rkRejStep = 0
    ! rkSig: the last rejection was a non-compressive normal stress at a trial stage.
    ! Test hook -eq_rk_plant_508 <n> (tests/e2e/test_benchmarks.py): stage 4 of
    ! attempt k is given a non-compressive normal stress, for every k that is a
    ! multiple of n (n > 0), or every k >= -n (n < 0).
    logical :: rkSig = .false., rkPlantNow = .false.
    integer (kind = 4) :: rkPlant = 0

    call PetscInitialize(PETSC_NULL_CHARACTER, perr)
    CHKERRA(perr)
    ! -eq_s2t_schur belongs to par.solver = 4, -eq_s2t_schur_max_gb to -eq_s2t_schur (board 22i)
    call PetscOptionsHasName(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, '-eq_s2t_schur', s2tHas, perr)
    CHKERRA(perr)
    call PetscOptionsHasName(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, '-eq_s2t_schur_max_gb', s2tMaxHas, perr)
    CHKERRA(perr)
    if ((s2tHas .or. s2tMaxHas) .and. sol_op /= 4) then
        if (me == 0) write(*,'(A,I0,A)') 'PETSc option -eq_s2t_schur (or -eq_s2t_schur_max_gb) is set but par.solver = ', &
            sol_op, '; it applies to par.solver = 4 only. Remove it or set par.solver = 4. Refusing.'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    if (s2tMaxHas .and. .not. s2tHas) then
        if (me == 0) write(*,*) 'PETSc option -eq_s2t_schur_max_gb is set without -eq_s2t_schur; it sizes the ', &
            'Schur driver only. Remove it or add -eq_s2t_schur. Refusing.'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif

    if (.not. ddActive) then
        if (me == 0) write(*,*) 'par.solver=3: the per-rank mesh was not set up ', &
            '(ddMeshBox did not run).'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif

    ! Peak resident memory of this rank with its mesh and initial conditions
    ! in place, before anything this routine allocates.
    hwm(1) = dble(ddPeakRSSkB())/1024.0d0
    hwm(2) = hwm(1)

    ! ---- 1. This block's nodes: owner and whole-mesh number ----------------
    ! Replays meshgen's numbering over the block (ix, iz, iy; a master node
    ! follows its slave immediately).
    call ddBlocks(pdim, ncell)
    if (dble(nxt)*dble(nyt)*dble(nzt) + 2.0d0*sum(nftnd(1:ntotft)) > dble(huge(1))) then
        if (me == 0) write(*,*) 'par.solver=3: more grid points than a 4-byte node number holds.'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    allocate(nodeAt(ddBox(1,1):ddBox(2,1), ddBox(1,2):ddBox(2,2), ddBox(1,3):ddBox(2,3)), &
        nodeOwner(numnp), gnode(numnp))
    nodeOwner = -1
    gnode = 0
    n = 0
    nOwnNodes = 0
    do ix = ddBox(1,1), ddBox(2,1)
        do iz = ddBox(1,3), ddBox(2,3)
            do iy = ddBox(1,2), ddBox(2,2)
                r = blockRank(min(ix,ncell(1)), min(iy,ncell(2)), min(iz,ncell(3)))
                l = 1
                if (faultAt(ix, iy, iz) > 0) l = 2
                do k = 1, l
                    n = n + 1
                    nodeOwner(n) = r
                    gnode(n) = ((ix-1)*nzt + (iz-1))*nyt + iy + splitsBefore(ix, iy, iz) + k - 1
                    if (r == me) nOwnNodes = nOwnNodes + 1
                enddo
                nodeAt(ix,iy,iz) = n - l + 1
            enddo
        enddo
    enddo
    if (n /= numnp) then
        write(*,*) 'par.solver=3: rank', me, 'numbering replay disagrees with meshgen', n, numnp
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif

    ! Every node and element of the whole mesh on exactly one rank; element
    ! types summed over ranks (report_element_types leaves this to us).
    icnt = (/ nOwnNodes, numel, count(et(1:numel) == 1), count(et(1:numel) == 2), &
        count(et(1:numel) == 3), 0 /)
    call MPI_Allreduce(icnt, icntG, 6, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, IERR)
    if (icntG(1) /= ddGlobal(1) .or. icntG(2) /= ddGlobal(2)) then
        if (me == 0) write(*,*) 'par.solver=3: the blocks do not add up to the mesh. nodes', &
            icntG(1), ddGlobal(1), ' elements', icntG(2), ddGlobal(2)
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    nloc = (/ numnp, numel, neq /)
    call MPI_Allreduce(nloc, icnt, 3, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(hwm(1), hwmG(1), 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(hwm(2), hwmG(2), 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)
    if (me == 0) then
        write(*,'(X,A,40X,i7,4X,A)') '= Interior elements (et=1)  = ', icntG(3), '='
        write(*,'(X,A,40X,i7,4X,A)') '= Fault elements    (et=2)  = ', icntG(4), '='
        write(*,'(X,A,40X,i7,4X,A)') '= Far-field elements(et=3)  = ', icntG(5), '='
        write(*,'(X,A,2i12)')   '= Nodes on the largest rank, in the mesh    = ', icnt(1), ddGlobal(1)
        write(*,'(X,A,2i12)')   '= Elements on the largest rank, in the mesh = ', icnt(2), ddGlobal(2)
        ! No line where /proc/self/status is not there (ddPeakRSSkB = -1).
        if (hwmG(1) > 0.0d0) write(*,'(X,A,2f12.1)') &
            '= Peak RSS after mesh setup, MB: largest rank, sum = ', hwmG(1), hwmG(2)
    endif
    if (icntG(4) == 0 .and. any(nftnd(1:ntotft) > 0)) then
        if (me == 0) write(*,*) 'par.solver=3: no fault-adjacent elements (et=2) were tagged, ', &
            'so every fault node would carry zero mass. Reduce dx or widen the model along y.'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 3, IERR)
    endif

    ! ---- 2. Equation and fault-pair numbering, contiguous per rank --------
    allocate(cntR(0:nprocs-1), offR(0:nprocs-1), cntF(0:nprocs-1), offF(0:nprocs-1), &
        pidn(numnp), lbase(numnp), fpid(nftmx,ntotft), fltLocal(nftmx,ntotft), &
        scnt(0:nprocs-1), sdsp(0:nprocs-1), rcnt(0:nprocs-1), rdsp(0:nprocs-1))
    nOwnFree = 0
    scnt = 0
    do n = 1, numnp
        if (id(1,n) > 0) then
            if (id(2,n) /= id(1,n)+1 .or. id(3,n) /= id(1,n)+2) then
                write(*,*) 'par.solver=3: a free node without 3 consecutive equations, node', n
                flush(6)
                call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
            endif
            if (nodeOwner(n) == me) then
                nOwnFree = nOwnFree + 1
            else
                scnt(nodeOwner(n)) = scnt(nodeOwner(n)) + 1
            endif
        elseif (id(2,n) > 0 .or. id(3,n) > 0) then
            write(*,*) 'par.solver=3: a partly constrained node, node', n
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
        endif
    enddo
    call MPI_Allgather(nOwnFree, 1, MPI_INTEGER, cntR, 1, MPI_INTEGER, MPI_COMM_WORLD, IERR)
    if (3*sum(cntR) /= ddGlobal(3)) then
        if (me == 0) write(*,*) 'par.solver=3: equation count mismatch', 3*sum(cntR), ddGlobal(3)
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif
    offR(0) = 0
    do r = 1, nprocs-1
        offR(r) = offR(r-1) + cntR(r-1)
    enddo
    nOwnEq = 3*nOwnFree
    pidn = -1
    k = 0
    do n = 1, numnp
        if (id(1,n) > 0 .and. nodeOwner(n) == me) then
            pidn(n) = 3*(offR(me) + k)
            k = k + 1
        endif
    enddo

    ! Ghost nodes: ask each owner, by grid point, for the equation number.
    nGhostNodes = sum(scnt)
    call MPI_Alltoall(scnt, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, MPI_COMM_WORLD, IERR)
    sdsp(0) = 0
    rdsp(0) = 0
    do r = 1, nprocs-1
        sdsp(r) = sdsp(r-1) + scnt(r-1)
        rdsp(r) = rdsp(r-1) + rcnt(r-1)
    enddo
    allocate(sbuf(max(1,nGhostNodes)), reqNode(max(1,nGhostNodes)), rbuf(max(1,sum(rcnt))))
    scnt = 0
    do ix = ddBox(1,1), ddBox(2,1)
        do iz = ddBox(1,3), ddBox(2,3)
            do iy = ddBox(1,2), ddBox(2,2)
                n = nodeAt(ix,iy,iz)
                if (id(1,n) > 0 .and. nodeOwner(n) /= me) then
                    r = nodeOwner(n)
                    scnt(r) = scnt(r) + 1
                    sbuf(sdsp(r)+scnt(r)) = ((ix-1)*nzt + (iz-1))*nyt + iy
                    reqNode(sdsp(r)+scnt(r)) = n
                endif
            enddo
        enddo
    enddo
    call MPI_Alltoallv(sbuf, scnt, sdsp, MPI_INTEGER, rbuf, rcnt, rdsp, MPI_INTEGER, &
        MPI_COMM_WORLD, IERR)
    do i = 1, sum(rcnt)
        k = rbuf(i) - 1
        iy = mod(k, nyt) + 1
        k = k/nyt
        iz = mod(k, nzt) + 1
        ix = k/nzt + 1
        n = 0
        if (ix >= ddBox(1,1) .and. ix <= ddBox(2,1) .and. iy >= ddBox(1,2) .and. &
            iy <= ddBox(2,2) .and. iz >= ddBox(1,3) .and. iz <= ddBox(2,3)) n = nodeAt(ix,iy,iz)
        rbuf(i) = -1
        if (n > 0) rbuf(i) = pidn(n)
    enddo
    call MPI_Alltoallv(rbuf, rcnt, rdsp, MPI_INTEGER, sbuf, scnt, sdsp, MPI_INTEGER, &
        MPI_COMM_WORLD, IERR)
    do i = 1, nGhostNodes
        if (sbuf(i) < 0) then
            write(*,*) 'par.solver=3: rank', me, 'has a ghost node its owner does not solve for'
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
        endif
        pidn(reqNode(i)) = sbuf(i)
    enddo
    deallocate(sbuf, rbuf, reqNode, scnt, sdsp, rcnt, rdsp)

    ! Fault pairs. fltMine was set with the mesh (ddMeshFinish); a pair is
    ! local when its grid point is in this block.
    fltLocal = .false.
    do ift = 1, ntotft
        iy = ddFlt(1,2,ift)
        if (iy < ddBox(1,2) .or. iy > ddBox(2,2)) cycle
        do ix = max(ddFlt(1,1,ift), ddBox(1,1)), min(ddFlt(2,1,ift), ddBox(2,1))
            do iz = max(ddFlt(1,3,ift), ddBox(1,3)), min(ddFlt(2,3,ift), ddBox(2,3))
                fltLocal(fltIndex(ix, iz, ift), ift) = .true.
            enddo
        enddo
    enddo
    nOwnF = 0
    nGhostF = 0
    do ift = 1, ntotft
        do i = 1, nftnd(ift)
            if (fltMine(i,ift)) then
                nOwnF = nOwnF + 1
                if (.not. fltLocal(i,ift)) then
                    write(*,*) 'par.solver=3: rank', me, 'owns a fault node outside its block'
                    flush(6)
                    call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
                endif
            elseif (fltLocal(i,ift)) then
                nGhostF = nGhostF + 1
            endif
        enddo
    enddo
    call MPI_Allgather(nOwnF, 1, MPI_INTEGER, cntF, 1, MPI_INTEGER, MPI_COMM_WORLD, IERR)
    offF(0) = 0
    do r = 1, nprocs-1
        offF(r) = offF(r-1) + cntF(r-1)
    enddo
    fpid = -1
    k = 0
    do ift = 1, ntotft
        do i = 1, nftnd(ift)
            if (fltMine(i,ift)) then
                fpid(i,ift) = offF(me) + k
                k = k + 1
            endif
        enddo
    enddo
    call MPI_Allreduce(MPI_IN_PLACE, fpid, nftmx*ntotft, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, IERR)
    do ift = 1, ntotft
        if (sum(cntF) /= sum(nftnd(1:ntotft)) .or. any(fpid(1:nftnd(ift),ift) < 0)) then
            if (me == 0) write(*,*) 'par.solver=3: a fault node without exactly one owner, fault', ift
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
        endif
    enddo

    ! ---- 3. Local sets ----------------------------------------------------
    nLocF = nOwnF + nGhostF
    allocate(locFlt(2,max(1,nLocF)), ghostF(max(1,nGhostF)))
    l = 0
    do ift = 1, ntotft
        do i = 1, nftnd(ift)
            if (fltMine(i,ift)) then
                k = fpid(i,ift) - offF(me) + 1
                locFlt(1,k) = i
                locFlt(2,k) = ift
            elseif (fltLocal(i,ift)) then
                l = l + 1
                locFlt(1,nOwnF+l) = i
                locFlt(2,nOwnF+l) = ift
                ghostF(l) = fpid(i,ift)
            endif
        enddo
    enddo

    lbase = -1
    allocate(ghostIdx(max(1,3*nGhostNodes)))
    l = 0
    do n = 1, numnp
        if (id(1,n) > 0) then
            if (nodeOwner(n) == me) then
                lbase(n) = pidn(n) - 3*offR(me)
            else
                lbase(n) = nOwnEq + 3*l
                do j = 1, ndof
                    ghostIdx(3*l+j) = pidn(n) + j - 1
                enddo
                l = l + 1
            endif
        endif
    enddo
    nLocDof = nOwnEq + 3*nGhostNodes
    allocate(uloc(max(1,nLocDof)), uprev(max(1,nLocDof)), rloc(max(1,nLocDof)), &
        allLoc(max(1,nLocDof)))
    uloc = 0.0d0
    uprev = 0.0d0
    do i = 1, nLocDof
        allLoc(i) = i - 1
    enddo

    nBE = count(et(1:numel) == 2 .or. et(1:numel) == 3)
    allocate(beEl(max(1,nBE)), beIdx(nee,max(1,nBE)), beEs(nee,nee,max(1,nBE)))

    ! Off-fault stations: each is recorded by the rank that owns its node, and
    ! a station no rank owns stops the run here.
    if (allocated(dout)) then
        allocate(stnNode(n4out), stnOwn(n4out), stnOwnG(n4out))
        stnNode = 0
        do i = 1, n4out
            j = an4nds(2,i)
            if (j > 0) then
                if (nodeOwner(j) == me) stnNode(i) = j
            endif
        enddo
        stnOwn = merge(1, 0, stnNode > 0)
        call MPI_Allreduce(stnOwn, stnOwnG, n4out, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, IERR)
        if (any(stnOwnG /= 1)) then
            if (me == 0) write(*,*) 'par.solver=3: an off-fault station without exactly one ', &
                'owning rank. owners per station =', stnOwnG
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
        endif
        deallocate(stnOwn, stnOwnG)
        ! output_offfault_st writes a station on the rank that owns it.
        an4nds(2,1:n4out) = stnNode
    endif

    ! ---- 4. PETSc objects -------------------------------------------------
    pnOwn = nOwnEq
    pnGhost = 3*nGhostNodes
    pneq = ddGlobal(3)
    pnLoc = nLocDof
    pnOwnF = 6*nOwnF
    pnGhostF = nGhostF
    p6 = 6
    p24 = nee
    call VecCreateGhost(PETSC_COMM_WORLD, pnOwn, pneq, pnGhost, ghostIdx, xvec, perr)
    CHKERRA(perr)
    call VecDuplicate(xvec, bvec, perr)
    CHKERRA(perr)
    call VecGetLocalToGlobalMapping(xvec, l2g, perr)
    CHKERRA(perr)
    call VecSetLocalToGlobalMapping(bvec, l2g, perr)
    CHKERRA(perr)
    call VecZeroEntries(xvec, perr)
    CHKERRA(perr)
    ! Fault-pair exchange vector: 6 values per pair (slave xyz, master xyz).
    call VecCreateGhostBlock(PETSC_COMM_WORLD, p6, pnOwnF, PETSC_DECIDE, pnGhostF, &
        ghostF, fvec, perr)
    CHKERRA(perr)

    ! Initial state. The largest initial slip rate sets the first time step on
    ! every rank; each owner sets its pairs' velocities and sends them to the
    ! ranks whose elements touch them.
    call getScalarOnFaultQuant
    call MPI_Allreduce(maxSlipRate, dtevG, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
    maxSlipRate = dtevG
    call initOnFaultKinematics
    call ddFltForward(consv, fvec, nOwnF, nLocF, locFlt)
    ! Fault-node area: meshgen left each rank's own quads' parts; sum them at
    ! the owner.
    call ddFltArea

    if (bp == 8) call pore_pressure_init
    if (bp == 8) call bp8_profile_init

    ! Mesh files, whole-mesh numbering; which lines of p1/p2output are this
    ! rank's.
    call ddWriteMeshFiles(nodeOwner, gnode, nOwnNodes)
    if (bp == 5 .or. bp == 7) call ddProfSetup(profN, profI, profP)
    deallocate(nodeAt)

    ! The default driver is allocated here. -eq_s2t_schur (PETSc option, read only when
    ! par.solver = 4; off when absent) allocates the Schur driver instead (ddDriverSchur).
    s2tSchurOn = .false.
    s2tSchurSet = .false.
    if (sol_op == 4) then
        call PetscOptionsGetBool(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, '-eq_s2t_schur', s2tSchurOn, s2tSchurSet, perr)
        CHKERRA(perr)
    endif
    if (s2tSchurSet .and. s2tSchurOn) then
        allocate(ddDriverSchur :: drv)
    else
        allocate(ddDriverDefault :: drv)
    endif
    call drv%options
    call drv%setupMatrix(Amat, l2g, pnOwn, pneq, nOwnEq)

    ! ---- 5. Assembly of own elements; cache what each step reuses ----------
    if (me == 0) write(*,*) '= Assembling own elements on every rank        ='
    consm = 0.0d0
    ib = 0
    do nel = 1, numel
        do j = 1, nen
            node_num = ien(j,nel)
            do i = 1, ndof
                elemx(i,j) = x(i,node_num)
            enddo
        enddo
        do j = 1, 5
            elemmat(j) = gv_mat(nel,j)
        enddo
        call c8g2(elemx, elemmat, es, em, ef, Vol)
        ntag = 0
        do i = 1, nen
            node_num = ien(i,nel)
            do j = 1, ndof
                ntag = ntag + 1
                if (id(j,node_num) > 0) then
                    lidx(ntag) = lbase(node_num) + j - 1
                else
                    lidx(ntag) = -1
                endif
            enddo
        enddo
        ! Both triangles from the upper one, as the CRS path stores it.
        do i = 1, nee
            do j = 1, nee
                vals((i-1)*nee+j) = es(min(i,j), max(i,j))
            enddo
        enddo
        call MatSetValuesLocal(Amat, p24, lidx, p24, lidx, vals, ADD_VALUES, perr)
        CHKERRA(perr)
        if (et(nel) == 2 .or. et(nel) == 3) then
            ib = ib + 1
            beEl(ib) = nel
            beEs(:,:,ib) = es
            do i = 1, nee
                beIdx(i,ib) = lidx(i) + 1   ! 1-based local dof, 0 if constrained
            enddo
            if (et(nel) == 2) then
                do i = 1, nen
                    node_num = ien(i,nel)
                    do j = 1, ndof
                        if (id(j,node_num) < 0) consm(j,node_num) = consm(j,node_num) + em((i-1)*3+j)
                    enddo
                enddo
            endif
        endif
    enddo
    call MatAssemblyBegin(Amat, MAT_FINAL_ASSEMBLY, perr)
    CHKERRA(perr)
    call MatAssemblyEnd(Amat, MAT_FINAL_ASSEMBLY, perr)
    CHKERRA(perr)
    call drv%afterAssembly(Amat)
    ! Fault-node mass is constant: sum the per-rank parts at the owner, once.
    call ddFltReverse(consm, fvec, nOwnF, nLocF, locFlt)

    call drv%setupKSP(Amat, ksp, pc)
    call drv%guard(ksp, pc, kspRtol)
    call drv%labels(kspTypeStr, pcTypeStr)

    call cpu_time(startTime)
    call KSPSetUp(ksp, perr)
    CHKERRA(perr)
    call cpu_time(endTime)
    timeUsedInFactorization = endTime - startTime

    useS2t = (sol_op == 4)
    if (useS2t) then
        call drv%afterFactor(pc, Fmm)
        call drv%buildS2t(pc, fvec, bvec, xvec, Fmm, Amat, l2g, pnOwn, pneq, pnLoc, allLoc, nOwnEq, nOwnF, nLocF, locFlt, &
            nBE, beEl, beIdx, beEs, rloc, uloc, lbase, nLocDof, stnNode, &
            s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, &
            s2tSu, s2tCu, s2tU, s2tUprev, s2tBuildSec)
        ! Test hook (tests/e2e/test_benchmarks.py): -eq_s2t_plant_row <global row>
        ! doubles that row of the operator [S c] after the build, so the operator
        ! check of the next full-solve step (ddS2tStations) must stop the run.
        ! Without the option nothing below changes the operator.
        call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, '-eq_s2t_plant_row', &
            s2tPlantRow, s2tPlantSet, perr)
        CHKERRA(perr)
        if (s2tPlantSet) then
            if (s2tPlantRow < 0 .or. s2tPlantRow >= s2tNcol) then
                if (me == 0) write(*,'(A,I0,A,I0,A)') 'EQ_S2T: -eq_s2t_plant_row ', s2tPlantRow, &
                    ' is outside the operator rows [0, ', s2tNcol, ')'
                flush(6)
                call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
            endif
            s2tPlantLoc = int(s2tPlantRow, 4) - s2tDspB(me)
            if (s2tPlantLoc >= 0 .and. s2tPlantLoc < s2tNrB) then
                s2tS(s2tPlantLoc+1, :) = 2.0d0*s2tS(s2tPlantLoc+1, :)
                s2tC(s2tPlantLoc+1) = 2.0d0*s2tC(s2tPlantLoc+1)
            endif
            if (me == 0) write(*,'(A,I0,A)') 'EQ_S2T: -eq_s2t_plant_row ', s2tPlantRow, &
                ': that operator row is doubled (test hook)'
            flush(6)
        endif
        ! Test hook (tests/e2e/test_benchmarks.py): -eq_s2t_plant_nan <global row> sets
        ! that row of the operator S to NaN after the build, so the finite check of the
        ! operator product S g of step 1 must stop the run (it runs before the NaN flag
        ! of the operator check, ddS2tStations v(7), which a row plant never reaches).
        call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, '-eq_s2t_plant_nan', &
            s2tNanRow, s2tNanSet, perr)
        CHKERRA(perr)
        if (s2tNanSet) then
            if (s2tNanRow < 0 .or. s2tNanRow >= s2tNcol) then
                if (me == 0) write(*,'(A,I0,A,I0,A)') 'EQ_S2T: -eq_s2t_plant_nan ', s2tNanRow, &
                    ' is outside the operator rows [0, ', s2tNcol, ')'
                flush(6)
                call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
            endif
            s2tNanLoc = int(s2tNanRow, 4) - s2tDspB(me)
            if (s2tNanLoc >= 0 .and. s2tNanLoc < s2tNrB) then
                s2tS(s2tNanLoc+1, :) = ieee_value(0.0d0, ieee_quiet_nan)
            endif
            if (me == 0) write(*,'(A,I0,A)') 'EQ_S2T: -eq_s2t_plant_nan ', s2tNanRow, &
                ': that operator row is set to NaN (test hook)'
            flush(6)
        endif
    endif

    stoptag = 0
    totalKSPIts = 0
    nKSPSolves = 0
    minKSPIts = huge(minKSPIts)
    maxKSPIts = 0
    itsAtLastProgress = 0
    solvesAtLastProgress = 0

    call cpu_time(startTime)
    progressStartTime = startTime
    do it = 1, nstep
        if (stoptag == 1) exit

        uprev = uloc
        if (s2tNst > 0) s2tUprev = s2tU

        if (time_integrator == 2) then
            ! RK45: one accepted step; sets time, dtev1 (the step taken), cons at
            ! the constrained nodes and the state; stoptag at par.tmax.
            call rkStep(fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, &
                s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, s2tSu, s2tCu, s2tU, rkY, rkYs, rkK, rkSave, &
                rkFr, rkFnft, rkSlp, rkVpk, rkReady, rkH, rkErr, rkHmin, rkHmax, rkAcc, rkRej, rkProd, rkBelowDt, &
                rkRejStep, rkSig, rkPlantNow, rkPlant)
        else
        if (bp == 7 .and. icstart == 1) then
            if (it < (nuct/dt)) then
                dtev1 = dt
            endif
        endif
        if (dtmax > 0.0d0) dtev1 = min(dtev1, dtmax)
        ! par.tmax: the last step is cut to end there, and is the stop step.
        if (tmax > 0.0d0) then
            if (time + dtev1 >= tmax) then
                dtev1 = tmax - time
                stoptag = 1
            endif
        endif
        time = time + dtev1
        endif

        ! bp8: every rank advances the pore pressure of its own fault nodes
        ! to t+dtev1 before faulting consumes it through fric(FR_PORE_DP,:,:).
        if (bp == 8) call pore_pressure_update(dtev1)

        if (mod(it,nhplt) == 1 .and. me == 0) then
            write(*,*) '=                                                                   ='
            write(*,*) '=     Current time =                                                ='
            write(*,'(X,A,40X,E15.7,4X,A)') '=',  time/60.0d0/60.0d0/24.0d0/365.0d0, 'year'
            write(*,*) '=     time step =                                                   ='
            write(*,'(X,A,40X,i7,4X,A)') '=',  it
            write(*,*) '=     dt =                                                          ='
            write(*,'(X,A,40X,E15.7,4X,A)') '=',  dtev1, 'seconds'
            write(*,*) '=     pma = MA/KU =                                                 ='
            write(*,'(X,A,40X,E15.7,4X,A)') '=',  pma
            write(*,*) '=     maximum sliprate =                                            ='
            write(*,'(X,A,40X,E15.7,4X,A)') '=',  maxSlipRate, 'm/s'
        endif

        call exitCriteria

        ! Off-fault stations: recorded, and written after the loop, by the
        ! rank that owns the node.
        if (allocated(dout)) then
            dout(1,it) = time
            do i = 1, ndout
                j = stnNode((i-1)/(ndof*noid) + 1)
                if (j > 0) then
                    k = idhist(2,i)
                    l = idhist(3,i)
                    if (l == 1) then
                        dout(i+1,it) = cons(k,j)
                    elseif (l == 2) then
                        dout(i+1,it) = consv(k,j)
                    elseif (l == 3) then
                        dout(i+1,it) = consa(k,j)
                    endif
                endif
            enddo
        endif

        if (time_integrator == 2) then
            call rkFinish(fvec, bvec, xvec, ksp, nOwnF, nLocF, locFlt, nBE, beEl, beIdx, beEs, rloc, pnLoc, allLoc, &
                uloc, lbase, nLocDof, stnNode, s2tNrB, s2tNst, s2tS, s2tSu, s2tU, s2tFull, rkK, rkSave, rkErr, &
                rkRejStep, rkRej, rkBelowDt, totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts)
        else
        do iiTag = 0, 1
            itag = iiTag
            call ddBoundLoad
            ! s2t: the displacement of the free nodes is solved (exact path, same
            ! factor) in the last solve of a step when it is read: stations record
            ! cons and consv every step, disp files at output steps.
            s2tFull = useS2t .and. iiTag == 1 .and. &
                (mod(it,nt_output_stress) == 1 .or. it == nstep .or. stoptag == 1)
            if (.not. useS2t .or. s2tFull) then
            call VecZeroEntries(bvec, perr)
            CHKERRA(perr)
            call VecSetValuesLocal(bvec, pnLoc, allLoc, rloc, ADD_VALUES, perr)
            CHKERRA(perr)
            call VecAssemblyBegin(bvec, perr)
            CHKERRA(perr)
            call VecAssemblyEnd(bvec, perr)
            CHKERRA(perr)

            call drv%solve(ksp, bvec, xvec, kspReason, kspIts)
            if (kspReason%v < 0) then
                if (me == 0) write(*,*) 'par.solver=3: KSPSolve did NOT converge ', &
                    '(KSPConvergedReason =', kspReason%v, ') at step', it, 'iiTag', iiTag
                flush(6)
                call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
            endif
            call drv%recordSolve(kspIts, totalKSPIts, nKSPSolves, minKSPIts, maxKSPIts)

            ! Displacements of own elements' nodes: owned + ghost values.
            call VecGhostUpdateBegin(xvec, INSERT_VALUES, SCATTER_FORWARD, perr)
            CHKERRA(perr)
            call VecGhostUpdateEnd(xvec, INSERT_VALUES, SCATTER_FORWARD, perr)
            CHKERRA(perr)
            call VecGhostGetLocalForm(xvec, xloc, perr)
            CHKERRA(perr)
            call VecGetArray(xloc, parr, perr)
            CHKERRA(perr)
            do i = 1, nLocDof
                uloc(i) = parr(i)
            enddo
            call VecRestoreArray(xloc, parr, perr)
            CHKERRA(perr)
            call VecGhostRestoreLocalForm(xvec, xloc, perr)
            CHKERRA(perr)

            if (iiTag == 0) then
                do n = 1, numnp
                    if (id(1,n) > 0) then
                        do j = 1, ndof
                            constmp(j,n) = uloc(lbase(n)+j)
                        enddo
                    endif
                enddo
            else
                s2t_far_nacc = s2t_far_nacc + 1
                do n = 1, numnp
                    if (id(1,n) > 0) then
                        do j = 1, ndof
                            cons(j,n) = uloc(lbase(n)+j)
                        enddo
                    else
                        do j = 1, ndof
                            cons(j,n) = constmp(j,n)
                        enddo
                    endif
                enddo
            endif

            endif
            if (useS2t) then
                if (iiTag == 1) then
                    do n = 1, numnp
                        if (id(1,n) <= 0) cons(:,n) = constmp(:,n)
                    enddo
                endif
                call ddS2tApply(fvec, nOwnF, nLocF, locFlt, s2tCnt, s2tDsp, s2tCntB, s2tDspB, s2tNrB, s2tNcol, s2tNst, &
                    s2tS, s2tC, s2tGall, s2tOwn, s2tY, s2tYall, s2tPair, s2tSu, s2tCu, s2tU)
                if (iiTag == 1) call ddS2tStations(s2tFull, fvec, nOwnF, nLocF, locFlt, nBE, beEl, beEs, uloc, lbase, stnNode, &
                    s2tNrB, s2tNst, s2tS, s2tSu, s2tU)
            else
                call drv%traction(nBE, beEl, beEs, fvec, nOwnF, nLocF, locFlt)
            endif
            call faulting
            ! Owner -> ghost copies of the split-node velocities the next
            ! RHS needs.
            call ddFltForward(consv, fvec, nOwnF, nLocF, locFlt)
            call ddFltForward(consvtmp, fvec, nOwnF, nLocF, locFlt)

            call MPI_Allreduce(dtev, dtevG, 1, MPI_DOUBLE_PRECISION, MPI_MIN, &
                MPI_COMM_WORLD, IERR)
            dtev = dtevG
            if (itag == 1) then
                rmax(1) = pma
                rmax(2) = maxSlipRate
                rmax(3:2+ntotft) = peakSlipRatePerFault(1:ntotft,it)
                call MPI_Allreduce(rmax, rmaxG, 2+ntotft, MPI_DOUBLE_PRECISION, MPI_MAX, &
                    MPI_COMM_WORLD, IERR)
                pma = rmaxG(1)
                maxSlipRate = rmaxG(2)
                peakSlipRatePerFault(1:ntotft,it) = rmaxG(3:2+ntotft)
                rsum = (/ totMomRate, totMomRateVW, totRuptArea, totTaoRuptArea, totSlipRuptArea /)
                call MPI_Allreduce(rsum, rsumG, 5, MPI_DOUBLE_PRECISION, MPI_SUM, &
                    MPI_COMM_WORLD, IERR)
                totMomRate = rsumG(1)
                totMomRateVW = rsumG(2)
                totRuptArea = rsumG(3)
                totTaoRuptArea = rsumG(4)
                totSlipRuptArea = rsumG(5)
            endif
        enddo
        endif

        if (bp == 8) call bp8_profile_record

        ! bp5/bp7 profile files (output_prof, same schedule as inside faulting).
        wantProf = (bp == 5 .or. bp == 7) .and. ((status1 == 0 .and. mod(it,20) == 1) .or. &
            (status1 == 1 .and. mod(it,10) == 0))
        if (wantProf) call ddWriteProf(profN, profI, profP)

        status0 = status1
        do n = 1, numnp
            if (id(1,n) > 0) then
                do j = 1, ndof
                    consv(j,n) = (uloc(lbase(n)+j) - uprev(lbase(n)+j))/dtev1
                enddo
            endif
        enddo
        if (s2tNst > 0) then
            do i = 1, n4out
                j = stnNode(i)
                if (j > 0) then
                    if (id(1,j) > 0) then
                        do k = 1, ndof
                            consv(k,j) = (s2tU(ndof*(i-1)+k) - s2tUprev(ndof*(i-1)+k))/dtev1
                        enddo
                    endif
                endif
            enddo
        endif
        ! consv above divides by the step just taken (dtev1 as set at the top of the step);
        ! the next step size is chosen only now.
        ! RK45 keeps dtev1 = the step taken (its next step size is rkH).
        if (time_integrator /= 2) dtev1 = max(dt,int8(dtev/dt)*dt)

        call recordStepGlobaldat(it)

        if (isSnapshotStep(it)) then
            ! Every rank sends its own nodes' and fault nodes' values; rank 0
            ! writes them as they arrive.
            write(proc_str,'(I5.5)') it
            output_type = 'disp'
            netcdf_outfile = trim(outDir)//'disp.'//trim(proc_str)//'.nc'
            call ddWriteNodal(netcdf_outfile, output_type, 'disp', cons, nodeOwner, gnode, nOwnNodes)
            netcdf_outfile = trim(outDir)//'fault.'//trim(proc_str)//'.nc'
            call netcdf_write_on_fault(netcdf_outfile)
            if (isFinalStep(it)) then
                netcdf_outfile = trim(outDir)//'disp.r.nc'
                call ddWriteNodal(netcdf_outfile, output_type, 'disp', cons, nodeOwner, gnode, nOwnNodes)
                netcdf_outfile = trim(outDir)//'fault.r.nc'
                call netcdf_write_on_fault(netcdf_outfile)
            endif
        endif

        if (mod(it, 100) == 0 .and. me == 0) then
            call writeProgressLine(it, progressStartTime, &
                dble(totalKSPIts - itsAtLastProgress) / &
                    dble(max(1, nKSPSolves - solvesAtLastProgress)))
            itsAtLastProgress = totalKSPIts
            solvesAtLastProgress = nKSPSolves
        endif
    enddo
    call cpu_time(endTime)
    timeUsedInComputing = endTime-startTime

    ! RK45 with a final time: par.nstep running out first is an incomplete run,
    ! not a result (rule 2).
    if (time_integrator == 2 .and. tmax > 0.0d0 .and. stoptag /= 1) then
        if (me == 0) write(*,'(A,I0,A,ES15.7,A,ES15.7,A,I0,A,I0,A)') 'RK45: par.nstep = ', nstep, &
            ' steps ran out at t = ', time, ' s, before par.tmax = ', tmax, ' s (accepted ', rkAcc, &
            ', rejected ', rkRej, '). The run is incomplete: raise par.nstep. Stopping (code 513).'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 513, IERR)
    endif

    ! The whole-fault text files, each rank its own nodes' lines. ddActive
    ! stays set: writeResults then has every rank write the stations it owns.
    call ddWriteCplot
    if (bp == 8) call ddProfLines

    hwm(1) = dble(ddPeakRSSkB())/1024.0d0
    hwm(2) = hwm(1)
    call MPI_Allreduce(hwm(1), hwmG(1), 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERR)
    call MPI_Allreduce(hwm(2), hwmG(2), 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERR)

    if (me == 0) then
        call printRunSummary(it, ddGlobal(1), ddGlobal(2), ddGlobal(3), timeUsedInComputing, &
            timeUsedInFactorization, blocks = pdim, &
            avgKspIts = dble(totalKSPIts)/dble(max(1,nKSPSolves)), kspRtolIn = kspRtol)
        if (hwmG(1) > 0.0d0) write(*,'(X,A,2f12.1)') &
            '= Peak RSS at the end, MB: largest rank, sum       = ', hwmG(1), hwmG(2)
        if (time_integrator == 2) write(*,'(A,I0,A,I0,A,F8.5,A,I0,A,I0,A,ES12.5,A,ES12.5,A,ES12.5)') &
            'RK45 summary accepted=', rkAcc, ' rejected=', rkRej, ' rejected_fraction=', &
            dble(rkRej)/dble(max(1, rkAcc + rkRej)), ' operator_products=', rkProd, &
            ' accepted_below_dt=', rkBelowDt, ' dt=', dt, ' h_min=', rkHmin, ' h_max=', rkHmax
        write(*,*) RUN_SUMMARY_RULE
        ! The run metadata reports the whole mesh, not rank 0's block.
        nloc = (/ numnp, numel, neq /)
        numnp = ddGlobal(1)
        numel = ddGlobal(2)
        neq = ddGlobal(3)
        call writeRunMetadata(it, timeUsedInComputing, timeUsedInFactorization, &
            kspTypeStr, pcTypeStr, minKSPIts, &
            dble(totalKSPIts)/dble(max(1,nKSPSolves)), maxKSPIts)
        numnp = nloc(1)
        numel = nloc(2)
        neq = nloc(3)
    endif

    call VecDestroy(fvec, perr)
    CHKERRA(perr)
    call VecDestroy(bvec, perr)
    CHKERRA(perr)
    call VecDestroy(xvec, perr)
    CHKERRA(perr)
    call drv%teardown(ksp, Amat)
    deallocate(drv)
    call PetscFinalize(perr)
    CHKERRA(perr)

contains

    integer (kind = 4) function blockRank(cx, cy, cz)
        ! Rank of the block that holds cell (cx, cy, cz), 1-based cell indices.
        integer (kind = 4), intent(in) :: cx, cy, cz
        blockRank = ((cx-1)*pdim(1))/ncell(1) + pdim(1)*(((cy-1)*pdim(2))/ncell(2) &
            + pdim(2)*(((cz-1)*pdim(3))/ncell(3)))
    end function blockRank

    integer (kind = 4) function faultAt(jx, jy, jz)
        ! The fault whose node rectangle holds grid point (jx, jy, jz), or 0.
        integer (kind = 4), intent(in) :: jx, jy, jz
        integer (kind = 4) :: jft
        faultAt = 0
        do jft = 1, ntotft
            if (jy == ddFlt(1,2,jft) .and. jx >= ddFlt(1,1,jft) .and. jx <= ddFlt(2,1,jft) &
                .and. jz >= ddFlt(1,3,jft) .and. jz <= ddFlt(2,3,jft)) then
                faultAt = jft
                return
            endif
        enddo
    end function faultAt

    integer (kind = 4) function fltIndex(jx, jz, jft)
        ! Index of fault jft's node at grid lines (jx, jz): strike outer, dip
        ! inner, as meshgen counts them.
        integer (kind = 4), intent(in) :: jx, jz, jft
        fltIndex = (jx-ddFlt(1,1,jft))*(ddFlt(2,3,jft)-ddFlt(1,3,jft)+1) + jz-ddFlt(1,3,jft)+1
    end function fltIndex

    integer (kind = 4) function splitsBefore(jx, jy, jz)
        ! Number of fault nodes meshgen meets before grid point (jx, jy, jz) in
        ! its ix, iz, iy order: each adds one master node to the numbering.
        integer (kind = 4), intent(in) :: jx, jy, jz
        integer (kind = 4) :: jft, nzf
        splitsBefore = 0
        do jft = 1, ntotft
            nzf = ddFlt(2,3,jft) - ddFlt(1,3,jft) + 1
            splitsBefore = splitsBefore + nzf*max(0, min(jx-1, ddFlt(2,1,jft)) - ddFlt(1,1,jft) + 1)
            if (jx >= ddFlt(1,1,jft) .and. jx <= ddFlt(2,1,jft)) then
                splitsBefore = splitsBefore + max(0, min(jz-1, ddFlt(2,3,jft)) - ddFlt(1,3,jft) + 1)
                if (jz >= ddFlt(1,3,jft) .and. jz <= ddFlt(2,3,jft) .and. ddFlt(1,2,jft) < jy) &
                    splitsBefore = splitsBefore + 1
            endif
        enddo
    end function splitsBefore

    integer (kind = 4) function ddPeakRSSkB()
        ! This process's peak resident set size (VmHWM of /proc/self/status),
        ! in kB; -1 where the file is not there.
        character (len = 128) :: line
        integer (kind = 4) :: u, ios
        ddPeakRSSkB = -1
        open(newunit = u, file = '/proc/self/status', status = 'old', action = 'read', iostat = ios)
        if (ios /= 0) return
        do
            read(u, '(A)', iostat = ios) line
            if (ios /= 0) exit
            if (line(1:6) == 'VmHWM:') then
                read(line(7:), *, iostat = ios) ddPeakRSSkB
                exit
            endif
        enddo
        close(u)
    end function ddPeakRSSkB

    subroutine ddBoundLoad
        ! bound_load on this rank: prescribed displacements of the local
        ! constrained nodes, then this rank's part of the RHS into rloc.
        integer (kind = 4) :: ii, jj, nn, code, b
        rloc = 0.0d0
        do nn = 1, numnp
            if (id(1,nn) > 0) then
                constmp(:,nn) = 0.0d0
                cycle
            endif
            do jj = 1, ndof
                code = id(jj,nn)
                if (code == -2) then
                    consv(jj,nn) = -far_load_rate
                elseif (code == -3) then
                    consv(jj,nn) = far_load_rate
                elseif (code == -21) then
                    consv(jj,nn) = -far_norm_load_vel
                elseif (code == -31) then
                    consv(jj,nn) = far_norm_load_vel
                elseif (code == -1) then
                    consv(jj,nn) = 0.0d0
                endif
                consa(jj,nn) = 0.0d0
                if (itag == 0) then
                    consvtmp(jj,nn) = consv(jj,nn)
                    constmp(jj,nn) = cons(jj,nn) + consv(jj,nn)*dtev1
                else
                    constmp(jj,nn) = cons(jj,nn) + 0.5d0*(consv(jj,nn)+consvtmp(jj,nn))*dtev1
                endif
            enddo
        enddo
        do b = 1, nBE
            ntag = 0
            do ii = 1, nen
                nn = ien(ii,beEl(b))
                do jj = 1, ndof
                    ntag = ntag + 1
                    elemu(ntag) = constmp(jj,nn)
                enddo
            enddo
            do jj = 1, nee
                if (beIdx(jj,b) == 0) then
                    do ii = 1, nee
                        if (beIdx(ii,b) > 0) then
                            rloc(beIdx(ii,b)) = rloc(beIdx(ii,b)) - beEs(ii,jj,b)*elemu(jj)
                        endif
                    enddo
                endif
            enddo
        enddo
    end subroutine ddBoundLoad

    subroutine ddFltArea
        ! Sum every rank's part of the fault-node area arn at the node's owner
        ! (first of the six exchange slots; the rest travel as zero).
        integer (kind = 4) :: ll
        call VecGhostGetLocalForm(fvec, floc, perr)
        CHKERRA(perr)
        call VecGetArray(floc, parr, perr)
        CHKERRA(perr)
        do ll = 1, nLocF
            parr(6*(ll-1)+1:6*ll) = 0.0d0
            parr(6*(ll-1)+1) = arn(locFlt(1,ll),locFlt(2,ll))
        enddo
        call VecRestoreArray(floc, parr, perr)
        CHKERRA(perr)
        call VecGhostRestoreLocalForm(fvec, floc, perr)
        CHKERRA(perr)
        call VecGhostUpdateBegin(fvec, ADD_VALUES, SCATTER_REVERSE, perr)
        CHKERRA(perr)
        call VecGhostUpdateEnd(fvec, ADD_VALUES, SCATTER_REVERSE, perr)
        CHKERRA(perr)
        call VecGhostGetLocalForm(fvec, floc, perr)
        CHKERRA(perr)
        call VecGetArray(floc, parr, perr)
        CHKERRA(perr)
        do ll = 1, nOwnF
            arn(locFlt(1,ll),locFlt(2,ll)) = parr(6*(ll-1)+1)
        enddo
        call VecRestoreArray(floc, parr, perr)
        CHKERRA(perr)
        call VecGhostRestoreLocalForm(fvec, floc, perr)
        CHKERRA(perr)
    end subroutine ddFltArea

end subroutine solveTimeLoopPETScDD

subroutine ddMeshBox
! par.solver = 3, after mesh4num and before allocAndInit: sets this rank's
! block (ddBox), every fault's node rectangle (ddFlt), and replaces numnp,
! numel, neq by the block's own counts (the whole mesh's go to ddGlobal), so
! allocAndInit and meshgen size and fill this rank's part only. meshgen's
! consistency check then holds the counts made here against what it generates.
!
! The block's grid lines along a direction are its cells' lower lines plus
! the one line above (the ghost layer); a grid point is owned by the block of
! the cell it is the lower corner of.
    use globalvar
    implicit none
    include 'mpif.h'

    interface
        subroutine build_yline_belt(ylinet, nyt)
            use globalvar, only: dp
            real (kind = dp), allocatable, intent(out) :: ylinet(:)
            integer (kind = 4), intent(out) :: nyt
        end subroutine build_yline_belt
        subroutine build_xzlines(fltx1, fltx2, fltz1, fltz2, xlinet, nxt, zlinet, nzt)
            use globalvar, only: dp
            real (kind = dp), intent(in) :: fltx1, fltx2, fltz1, fltz2
            real (kind = dp), allocatable, intent(out) :: xlinet(:), zlinet(:)
            integer (kind = 4), intent(out) :: nxt, nzt
        end subroutine build_xzlines
    end interface

    integer (kind = 4) :: pdim(3), ncell(3), b(3), npt(3), idir, ift, jft, k, n1, n2, n3, &
        nb, nfb, nbnd
    real (kind = dp), allocatable :: xl(:), yl(:), zl(:)
    real (kind = dp) :: tol, fltx1, fltx2, fltz1, fltz2
    logical :: bad

    call ddBlocks(pdim, ncell)
    b = (/ mod(me, pdim(1)), mod(me/pdim(1), pdim(2)), me/(pdim(1)*pdim(2)) /)
    do idir = 1, 3
        ddBox(1,idir) = (b(idir)*ncell(idir) + pdim(idir) - 1)/pdim(idir) + 1
        ddBox(2,idir) = ((b(idir)+1)*ncell(idir) + pdim(idir) - 1)/pdim(idir) + 1
    enddo

    ! The node lines, as mesh4num and meshgen build them.
    fltx1 = minval(fltxyz(1,1,:))
    fltx2 = maxval(fltxyz(2,1,:))
    fltz1 = minval(fltxyz(1,3,:))
    fltz2 = maxval(fltxyz(2,3,:))
    call build_xzlines(fltx1, fltx2, fltz1, fltz2, xl, n1, zl, n3)
    call build_yline_belt(yl, n2)
    npt = (/ nxt, nyt, nzt /)
    if (n1 /= nxt .or. n2 /= nyt .or. n3 /= nzt) then
        if (me == 0) write(*,*) 'par.solver=3: node lines disagree with mesh4num', n1, n2, n3, npt
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
    endif

    ! Each fault's node rectangle, by meshgen's own coordinate test. The
    ! closed-form numbering needs a fault to lie on one interior y line and
    ! no two faults to share a node; anything else is refused.
    tol = dx/100.d0
    allocate(ddFlt(2,3,ntotft))
    bad = .false.
    do ift = 1, ntotft
        ddFlt(1,:,ift) = huge(1)
        ddFlt(2,:,ift) = 0
        do k = 1, nxt
            if (xl(k) >= fltxyz(1,1,ift)-tol .and. xl(k) <= fltxyz(2,1,ift)+tol) then
                ddFlt(1,1,ift) = min(ddFlt(1,1,ift), k)
                ddFlt(2,1,ift) = max(ddFlt(2,1,ift), k)
            endif
        enddo
        do k = 1, nyt
            if (yl(k) >= fltxyz(1,2,ift)-tol .and. yl(k) <= fltxyz(2,2,ift)+tol) then
                ddFlt(1,2,ift) = min(ddFlt(1,2,ift), k)
                ddFlt(2,2,ift) = max(ddFlt(2,2,ift), k)
            endif
        enddo
        do k = 1, nzt
            if (zl(k) >= fltxyz(1,3,ift)-tol .and. zl(k) <= fltxyz(2,3,ift)+tol) then
                ddFlt(1,3,ift) = min(ddFlt(1,3,ift), k)
                ddFlt(2,3,ift) = max(ddFlt(2,3,ift), k)
            endif
        enddo
        if (ddFlt(1,2,ift) /= ddFlt(2,2,ift) .or. ddFlt(1,2,ift) <= 1 .or. ddFlt(1,2,ift) >= nyt) then
            bad = .true.
        elseif (abs(yl(ddFlt(1,2,ift)) - fltxyz(1,2,ift)) >= tol) then
            bad = .true.
        elseif ((ddFlt(2,1,ift)-ddFlt(1,1,ift)+1)*(ddFlt(2,3,ift)-ddFlt(1,3,ift)+1) /= nftnd(ift)) then
            bad = .true.
        endif
        do jft = 1, ift-1
            if (ddFlt(1,2,jft) == ddFlt(1,2,ift) .and. &
                ddFlt(1,1,jft) <= ddFlt(2,1,ift) .and. ddFlt(1,1,ift) <= ddFlt(2,1,jft) .and. &
                ddFlt(1,3,jft) <= ddFlt(2,3,ift) .and. ddFlt(1,3,ift) <= ddFlt(2,3,jft)) bad = .true.
        enddo
        if (bad) then
            if (me == 0) write(*,*) 'par.solver=3: fault', ift, 'is not one rectangle of nodes on ', &
                'a single interior y line, or shares nodes with another fault. Node lines (x, y, z):', &
                ddFlt(:,:,ift), ' nodes counted by mesh4num:', nftnd(ift), '. Use par.solver = 1 or 2.'
            flush(6)
            call MPI_ABORT(MPI_COMM_WORLD, 1, IERR)
        endif
    enddo

    ! This block's counts.
    nb = product(ddBox(2,:) - ddBox(1,:) + 1)
    nbnd = 0   ! grid points on the y edges of the model: no equations
    if (ddBox(1,2) == 1) nbnd = nbnd + 1
    if (ddBox(2,2) == nyt) nbnd = nbnd + 1
    nbnd = nbnd*(ddBox(2,1)-ddBox(1,1)+1)*(ddBox(2,3)-ddBox(1,3)+1)
    nfb = 0    ! fault nodes in the block
    do ift = 1, ntotft
        k = 1
        do idir = 1, 3
            k = k*max(0, min(ddFlt(2,idir,ift), ddBox(2,idir)) - max(ddFlt(1,idir,ift), ddBox(1,idir)) + 1)
        enddo
        nfb = nfb + k
    enddo
    ddGlobal = (/ numnp, numel, neq /)
    numnp = nb + nfb
    numel = product(ddBox(2,:) - ddBox(1,:))
    neq = 3*(nb - nbnd - nfb)
    ddActive = .true.
end subroutine ddMeshBox

subroutine ddMeshFinish
! par.solver = 3, after meshgen: what the block-wise mesh pass cannot settle
! on its own. Which fault nodes this rank owns (fltMine), and one station
! numbering for all ranks -- meshgen matched stations within each block, so
! the lists are merged here and every rank gets the same slots.
    use globalvar
    implicit none
    include 'mpif.h'
    integer (kind = 4) :: own(2,3), npt(3), idir, ift, i, k, l, ix, iz, nzf, mx, ns
    integer (kind = 4), allocatable :: hit(:), hitG(:), node4(:)
    real (kind = dp), allocatable :: key(:)
    real (kind = dp) :: kk

    ! Grid lines whose points this rank owns.
    npt = (/ nxt, nyt, nzt /)
    do idir = 1, 3
        own(1,idir) = ddBox(1,idir)
        own(2,idir) = ddBox(2,idir) - 1
        if (ddBox(2,idir) == npt(idir)) own(2,idir) = npt(idir)
    enddo
    allocate(fltMine(nftmx,ntotft))
    fltMine = .false.
    do ift = 1, ntotft
        if (ddFlt(1,2,ift) < own(1,2) .or. ddFlt(1,2,ift) > own(2,2)) cycle
        nzf = ddFlt(2,3,ift) - ddFlt(1,3,ift) + 1
        do ix = max(ddFlt(1,1,ift), own(1,1)), min(ddFlt(2,1,ift), own(2,1))
            do iz = max(ddFlt(1,3,ift), own(1,3)), min(ddFlt(2,3,ift), own(2,3))
                fltMine((ix-ddFlt(1,1,ift))*nzf + iz-ddFlt(1,3,ift)+1, ift) = .true.
            enddo
        enddo
    enddo

    ! On-fault stations: anonfs(1,k) is already the node's index on the whole
    ! fault. Merge the ranks' matches, then order the slots as the whole-mesh
    ! pass meets the nodes (ix, iz, iy), which is the order solvers 1 and 2 use.
    mx = maxval(nonfs)
    ns = max(1, mx*ntotft)
    allocate(hit(ns), hitG(ns), key(ns))
    hit = 0
    do k = 1, n4onf
        hit((anonfs(3,k)-1)*mx + anonfs(2,k)) = anonfs(1,k)
    enddo
    call MPI_Allreduce(hit, hitG, ns, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, IERR)
    n4onf = 0
    do ift = 1, ntotft
        nzf = ddFlt(2,3,ift) - ddFlt(1,3,ift) + 1
        do i = 1, nonfs(ift)
            l = hitG((ift-1)*mx + i)
            if (l == 0) cycle
            ix = ddFlt(1,1,ift) + (l-1)/nzf
            iz = ddFlt(1,3,ift) + mod(l-1, nzf)
            kk = (dble(ix-1)*nzt + dble(iz-1))*nyt + dble(ddFlt(1,2,ift))
            k = n4onf
            do while (k >= 1)
                if (key(k) <= kk) exit
                key(k+1) = key(k)
                anonfs(:,k+1) = anonfs(:,k)
                k = k - 1
            enddo
            key(k+1) = kk
            anonfs(1,k+1) = l
            anonfs(2,k+1) = i
            anonfs(3,k+1) = ift
            n4onf = n4onf + 1
        enddo
    enddo
    deallocate(hit, hitG, key)

    ! Off-fault stations: one slot per matched station, in station order, on
    ! every rank. an4nds(2,k) is this rank's node for it, 0 when the node is
    ! not in this block; solveTimeLoopPETScDD checks that exactly one rank
    ! owns each.
    if (n4nds > 0) then
        allocate(node4(n4nds), hitG(n4nds))
        node4 = 0
        do k = 1, n4out
            node4(an4nds(1,k)) = an4nds(2,k)
        enddo
        call MPI_Allreduce(n4yn, hitG, n4nds, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, IERR)
        n4out = 0
        do i = 1, n4nds
            if (hitG(i) > 0) then
                n4out = n4out + 1
                an4nds(1,n4out) = i
                an4nds(2,n4out) = node4(i)
            endif
        enddo
        deallocate(node4, hitG)
    endif
end subroutine ddMeshFinish
