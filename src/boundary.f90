!-----------------------------------------------------------------------
!  Ghost cells: exchange between ranks, then the outer boundaries.
!-----------------------------------------------------------------------
module boundary
  use umbra_param
  use config, only : bc_lo, bc_hi, p_wind, b_wind
  use parallel
  implicit none

contains

  ! All ghost cells of the state, edges and corners included.
  subroutine fill_ghosts(U,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    integer :: d
    do d=1,3
       call exchange(U,(/1,1,1/),(/ix,jx,kx/),var1,(/ix,jx,kx/),d,ng,(/.true.,.true./))
       if( cart3d%coords(d) == 0 )                 call outer(U,ix,jx,kx,d,1,bc_lo(d))
       if( cart3d%coords(d) == cart3d%sizes(d)-1 ) call outer(U,ix,jx,kx,d,2,bc_hi(d))
    enddo
  end subroutine fill_ghosts

  subroutine outer(U,ix,jx,kx,d,side,kind)
    integer, intent(in) :: ix, jx, kx, d, side
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    character(*), intent(in) :: kind
    integer :: v, i, j, k, j0, k0, a(3), b(3), c(3)
    real(8) :: w(var1)
    if( kind == 'periodic' ) return
    w = wind_state()
    a = 1;  b = (/ix,jx,kx/)
    c = merge( ng+1, b-ng, side==1 )              ! the last interior layer
    if( side == 1 ) then
       b(d) = ng
    else
       a(d) = b(d)-ng+1
    endif
    do v=1,var1; do k=a(3),b(3); do j=a(2),b(2)
       j0 = merge( c(2), j, d==2 );  k0 = merge( c(3), k, d==3 )
       if( kind /= 'outflow' ) then
          do i=a(1),b(1)
             U(i,j,k,v) = w(v)
          enddo
       elseif( d == 1 ) then
          do i=a(1),b(1)
             U(i,j,k,v) = U(c(1),j,k,v)
          enddo
       else
          do i=a(1),b(1)
             U(i,j,k,v) = U(i,j0,k0,v)
          enddo
       endif
    enddo; enddo; enddo
  end subroutine outer

  pure function wind_state() result(w)
    real(8) :: w(var1)
    w = 0.d0
    w(ro)    = 1.d0
    w(mx)    = 1.d0
    w(bx:bz) = b_wind
    w(en)    = 0.5d0 + p_wind/(gamma-1.d0) + 0.5d0*sum(b_wind**2)
  end function wind_state

end module boundary
