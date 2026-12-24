!-----------------------------------------------------------------------
!  Snapshots by MPI-IO. The file layout is OpenMHD's (its readers work):
!  t, ix, jx, kx, x, y, z, then U(1:9) and V(1:4) with the outer ghost cells.
!
!  Rewritten for UMBRA (2026-12-23) after OpenMHD 3D_basic/mpiio.f90, 5ac10be.
!  There every rank on an edge wrote its part of x, y, z next to the header
!  through a strided view, and a header came out as zeros in a test with two
!  ranks. Here rank 0 writes the header and the coordinates alone.
!-----------------------------------------------------------------------
module output
  use umbra_param
  use parallel
  use boxes, only : b1, b2
  use config, only : n
  implicit none

contains

  subroutine local_part(ix,jx,kx,nf,sub,fstart,mstart)
    integer, intent(in)  :: ix, jx, kx
    integer, intent(out) :: nf(3), sub(3), fstart(3), mstart(3)
    integer :: m(3), d, l, h
    m = (/ix,jx,kx/)
    do d=1,3
       ! the file keeps one of the ghost layers around the whole domain
       l = merge( ng, ng+1, b1(d,myrank) == 1 )
       h = merge( m(d)-ng+1, m(d)-ng, b2(d,myrank) == n(d) )
       nf(d)     = n(d)+2
       sub(d)    = h-l+1
       mstart(d) = l-1
       fstart(d) = b1(d,myrank)-1 + l-ng
    enddo
  end subroutine local_part

  subroutine write_snapshot(filename,ix,jx,kx,t,lo,dx,U,V)
    character(*), intent(in) :: filename
    integer, intent(in) :: ix, jx, kx
    real(8), intent(in) :: t, lo(3), dx, U(ix,jx,kx,var1), V(ix,jx,kx,var2)
    integer :: nf(3), sub(3), fs(3), ms(3), m, i, d, err
    type(mpi_file) :: fh
    type(mpi_datatype) :: ftype, mtype
    integer(mpi_offset_kind) :: disp, at
    real(8), allocatable :: c(:)

    call local_part(ix,jx,kx,nf,sub,fs,ms)
    ! An old file goes first. mpi_file_set_size(fh,0) would do, but there all ranks truncate the file
    ! at once, which took a minute or two now and then on Lustre.
    if( myrank == 0 ) call mpi_file_delete(filename, mpi_info_null, err)
    call mpi_barrier(mpi_comm_world)
    call mpi_file_open(mpi_comm_world, filename, mpi_mode_wronly+mpi_mode_create, mpi_info_null, fh)
    disp = 20 + 8_mpi_offset_kind*sum(nf)

    call mpi_type_create_subarray(3,nf,sub,fs,mpi_order_fortran,mpi_real8,ftype)
    call mpi_type_create_subarray(3,(/ix,jx,kx/),sub,ms,mpi_order_fortran,mpi_real8,mtype)
    call mpi_type_commit(ftype);  call mpi_type_commit(mtype)
    do m=1,var1+var2
       call mpi_file_set_view(fh, disp, mpi_real8, ftype, 'native', mpi_info_null)
       if( m <= var1 ) then
          call mpi_file_write_all(fh, U(1,1,1,m), 1, mtype, mpi_status_ignore)
       else
          call mpi_file_write_all(fh, V(1,1,1,m-var1), 1, mtype, mpi_status_ignore)
       endif
       disp = disp + 8_mpi_offset_kind*nf(1)*nf(2)*nf(3)
    enddo
    call mpi_type_free(ftype);  call mpi_type_free(mtype)
    call mpi_file_close(fh)

    ! after the collective writes, by one rank, so nothing else touches these bytes
    if( myrank == 0 ) then
       allocate( c(sum(nf)) )
       i = 0
       do d=1,3
          c(i+1:i+nf(d)) = coordinates(nf(d),lo(d),dx)
          i = i + nf(d)
       enddo
       call mpi_file_open(mpi_comm_self, filename, mpi_mode_wronly, mpi_info_null, fh)
       at = 0;   call mpi_file_write_at(fh, at, t, 1, mpi_real8, mpi_status_ignore)
       at = 8;   call mpi_file_write_at(fh, at, nf, 3, mpi_integer, mpi_status_ignore)
       at = 20;  call mpi_file_write_at(fh, at, c, size(c), mpi_real8, mpi_status_ignore)
       call mpi_file_close(fh)
    endif
    call mpi_barrier(mpi_comm_world)
  end subroutine write_snapshot

  ! The caller fills the ghost cells.
  subroutine read_snapshot(filename,ix,jx,kx,t,U)
    character(*), intent(in) :: filename
    integer, intent(in) :: ix, jx, kx
    real(8), intent(out)   :: t
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    integer :: nf(3), g0(3), sub(3), fs(3), ms(3), m, err
    type(mpi_file) :: fh
    type(mpi_datatype) :: ftype, mtype
    integer(mpi_offset_kind) :: disp

    call local_part(ix,jx,kx,nf,sub,fs,ms)
    call mpi_file_open(mpi_comm_world, filename, mpi_mode_rdonly, mpi_info_null, fh, err)
    if( err /= mpi_success ) call stop_all('cannot open '//trim(filename))
    disp = 0;  call mpi_file_read_at_all(fh, disp, t, 1, mpi_real8, mpi_status_ignore)
    disp = 8;  call mpi_file_read_at_all(fh, disp, g0, 3, mpi_integer, mpi_status_ignore)
    if( any( g0 /= nf ) ) call stop_all('grid of '//trim(filename)//' does not match the input')

    call mpi_type_create_subarray(3,nf,sub,fs,mpi_order_fortran,mpi_real8,ftype)
    call mpi_type_create_subarray(3,(/ix,jx,kx/),sub,ms,mpi_order_fortran,mpi_real8,mtype)
    call mpi_type_commit(ftype);  call mpi_type_commit(mtype)
    disp = 20 + 8_mpi_offset_kind*sum(nf)
    do m=1,var1
       call mpi_file_set_view(fh, disp, mpi_real8, ftype, 'native', mpi_info_null)
       call mpi_file_read_all(fh, U(1,1,1,m), 1, mtype, mpi_status_ignore)
       disp = disp + 8_mpi_offset_kind*nf(1)*nf(2)*nf(3)
    enddo
    call mpi_type_free(mtype)
    call mpi_type_free(ftype)
    call mpi_file_close(fh)
  end subroutine read_snapshot

  ! Cell centres including one ghost cell on each side, summed as OpenMHD does.
  pure function coordinates(m,lo,dx) result(c)
    integer, intent(in) :: m
    real(8), intent(in) :: lo, dx
    real(8) :: c(m)
    integer :: i
    c(1) = lo - dx/2
    do i=2,m
       c(i) = c(i-1) + dx
    enddo
  end function coordinates

  subroutine stop_all(msg)
    character(*), intent(in) :: msg
    write(6,*) 'umbra: ', msg
    flush(6)
    call mpi_abort(mpi_comm_world, 1)
  end subroutine stop_all

end module output
