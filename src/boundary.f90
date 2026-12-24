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
    integer :: g, c, m, l
    real(8) :: w(var1)
    if( kind == 'periodic' ) return
    w = wind_state()
    m = size(U,d)
    c = merge(ng+1, m-ng, side==1)
    do l=1,ng
       g = merge(l, m+1-l, side==1)
       if( kind == 'outflow' ) then
          select case(d)
          case(1); U(g,:,:,:) = U(c,:,:,:)
          case(2); U(:,g,:,:) = U(:,c,:,:)
          case(3); U(:,:,g,:) = U(:,:,c,:)
          end select
       else
          select case(d)
          case(1); U(g,:,:,:) = spread(spread(w,1,jx),2,kx)
          case(2); U(:,g,:,:) = spread(spread(w,1,ix),2,kx)
          case(3); U(:,:,g,:) = spread(spread(w,1,ix),2,jx)
          end select
       endif
    enddo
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
