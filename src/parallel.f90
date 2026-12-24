!-----------------------------------------------------------------------
!  Ranks on a Cartesian grid and the exchange of ghost cells.
!  The rank grid follows OpenMHD (S. Zenitani, 3D_basic/parallel.f90, 5ac10be).
!-----------------------------------------------------------------------
module parallel
  use mpi_f08
  use umbra_param, only : ng
  implicit none
  integer, parameter :: ndims = 3

  type :: mycoords
     type(mpi_comm) :: comm
     integer :: sizes(ndims), coords(ndims)
     logical :: periods(ndims)
  end type mycoords
  type(mycoords) :: cart3d
  integer :: myrank = 0
  integer :: nbr(2,ndims)          ! ranks on the low and the high side of each direction

contains

  subroutine parallel_init(sizes,periods)
    integer, intent(in) :: sizes(ndims)
    logical, intent(in) :: periods(ndims)
    integer :: d
    cart3d%sizes = sizes;  cart3d%periods = periods
    call mpi_cart_create(mpi_comm_world, ndims, sizes, periods, .true., cart3d%comm)
    call mpi_comm_rank(cart3d%comm, myrank)
    call mpi_cart_coords(cart3d%comm, myrank, ndims, cart3d%coords)
    do d=1,ndims
       call mpi_cart_shift(cart3d%comm, d-1, 1, nbr(1,d), nbr(2,d))
    enddo
  end subroutine parallel_init

  !---------------------------------------------------------------------
  !  Fill w ghost layers of A(:,:,:,1:nv) on both sides of direction d from
  !  the neighbours. m: cells of the block with its ghosts. A holds the cells
  !  l:h of it, all of which are taken across the other two directions.
  !  on(1:2) switches the low and the high side.
  !---------------------------------------------------------------------
  subroutine exchange(A,l,h,nv,m,d,w,on)
    integer, intent(in) :: l(3), h(3), nv, m(3), d, w
    real(8), intent(inout) :: A(l(1):h(1),l(2):h(2),l(3):h(3),nv)
    logical, intent(in) :: on(2)
    real(8), allocatable, save :: buf(:,:)        ! send low, send high, receive low, receive high
    type(mpi_request) :: r(4)
    integer :: s, a1(3), a2(3), ncell

    a1 = l;  a2 = h;  a1(d) = 1;  a2(d) = w
    ncell = nv*product( a2-a1+1 )
    if( ncell <= 0 .or. .not. any(on) ) return
    if( allocated(buf) ) then
       if( size(buf,1) < ncell ) deallocate(buf)
    endif
    if( .not. allocated(buf) ) allocate( buf(ncell,4) )

    r = mpi_request_null
    do s=1,2
       if( on(s) ) call mpi_irecv(buf(1,2+s),ncell,mpi_real8,nbr(s,d),10+s,cart3d%comm,r(s))
    enddo
    do s=1,2
       if( .not. on(s) ) cycle
       if( nbr(s,d) /= mpi_proc_null ) then
          a1(d) = merge( ng+1, m(d)-ng-w+1, s==1 );  a2(d) = a1(d)+w-1
          call pack(buf(1,s),A,l,h,nv,a1,a2)
       endif
       call mpi_isend(buf(1,s),ncell,mpi_real8,nbr(s,d),13-s,cart3d%comm,r(2+s))  ! arrives on the other side
    enddo
    call mpi_waitall(4,r,mpi_statuses_ignore)
    do s=1,2
       if( .not. on(s) .or. nbr(s,d) == mpi_proc_null ) cycle
       a1(d) = merge( ng-w+1, m(d)-ng+1, s==1 );  a2(d) = a1(d)+w-1
       call unpack(buf(1,2+s),A,l,h,nv,a1,a2)
    enddo

  end subroutine exchange

  ! The cells a1:a2 of A, to and from a contiguous buffer.
  subroutine pack(b,A,l,h,nv,a1,a2)
    integer, intent(in)  :: l(3), h(3), nv, a1(3), a2(3)
    real(8), intent(out) :: b(*)
    real(8), intent(in)  :: A(l(1):h(1),l(2):h(2),l(3):h(3),nv)
    integer :: i, j, k, v, n, i0, c
    i0 = a1(1)-1;  n = a2(1)-i0;  c = 0
    do v=1,nv; do k=a1(3),a2(3); do j=a1(2),a2(2)
!$omp simd
       do i=1,n
          b(c+i) = A(i0+i,j,k,v)
       enddo
       c = c+n
    enddo; enddo; enddo
  end subroutine pack

  subroutine unpack(b,A,l,h,nv,a1,a2)
    integer, intent(in)    :: l(3), h(3), nv, a1(3), a2(3)
    real(8), intent(in)    :: b(*)
    real(8), intent(inout) :: A(l(1):h(1),l(2):h(2),l(3):h(3),nv)
    integer :: i, j, k, v, n, i0, c
    i0 = a1(1)-1;  n = a2(1)-i0;  c = 0
    do v=1,nv; do k=a1(3),a2(3); do j=a1(2),a2(2)
!$omp simd
       do i=1,n
          A(i0+i,j,k,v) = b(c+i)
       enddo
       c = c+n
    enddo; enddo; enddo
  end subroutine unpack

end module parallel
