!-----------------------------------------------------------------------
!  Conserved -> primitive variables, with density and pressure floors.
!  Follows OpenMHD (S. Zenitani, 3D_basic/u2v.f90, 5ac10be).
!-----------------------------------------------------------------------
module u2v_mod
  use umbra_param
  use grid, only : ix, jx, kx
  use text, only : fail
  implicit none
contains

  ! Cells below the floors are raised to them in U as well, keeping the velocity; the
  ! mass this adds is returned (sum of the density increments over interior cells) so
  ! that a run can report it.
  subroutine u2v(U,V,nfloor,rho_added)
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    real(8), intent(out)   :: V(ix,jx,kx,var2)
    integer, intent(inout) :: nfloor
    real(8), intent(inout) :: rho_added
    integer :: i, j, k, nbad, low
    real(8) :: f1, r, w
    character(80) :: msg

    f1 = gamma - 1.d0;  nbad = 0
    do k=1,kx; do j=1,jx
       low = 0
!$omp simd private(r,w) reduction(+:low)
       do i=1,ix
          r = U(i,j,k,ro)
          w = 1.d0/r
          V(i,j,k,vx) = U(i,j,k,mx)*w
          V(i,j,k,vy) = U(i,j,k,my)*w
          V(i,j,k,vz) = U(i,j,k,mz)*w
          V(i,j,k,pr) = f1*( U(i,j,k,en) - 0.5d0*( &
               ( U(i,j,k,mx)*U(i,j,k,mx) + U(i,j,k,my)*U(i,j,k,my) + U(i,j,k,mz)*U(i,j,k,mz) )*w &
               + U(i,j,k,bx)*U(i,j,k,bx) + U(i,j,k,by)*U(i,j,k,by) + U(i,j,k,bz)*U(i,j,k,bz) ) )
          if( .not. ( r > 0.d0 .and. V(i,j,k,pr) > 0.d0 .and. r >= rho_floor .and. V(i,j,k,pr) >= p_floor ) ) low = low+1
       enddo
       if( low > 0 ) call raise(j,k)
    enddo; enddo

    if( nbad > 0 ) then
       write(msg,'(a,i0,a)') 'u2v: non-positive or NaN density/pressure in ', nbad, ' cells'
       call fail(msg)
    endif

  contains

    subroutine raise(j,k)
      integer, intent(in) :: j, k
      integer :: i
      logical :: inner
      real(8) :: r, p
      do i=1,ix
         r = U(i,j,k,ro);  p = V(i,j,k,pr)
         if( r <= 0.1d0*rho_floor .and. all( abs( U(i,j,k,mx:mz) ) < huge(r) ) ) then
            ! nearly empty or worse: m/r is no velocity to keep, and what the field leaves of the energy is heat
            V(i,j,k,vx:vz) = 0.d0
            p = f1*( U(i,j,k,en) - 0.5d0*dot_product( U(i,j,k,bx:bz), U(i,j,k,bx:bz) ) )
         endif
         if( r > 0.d0 .and. p > 0.d0 .and. r >= rho_floor .and. p >= p_floor ) cycle
         if( rho_floor <= 0.d0 .or. p_floor <= 0.d0 .or. r /= r .or. p /= p ) then
            nbad = nbad + 1
            cycle
         endif
         inner = i>ng .and. i<=ix-ng .and. j>ng .and. j<=jx-ng .and. k>ng .and. k<=kx-ng
         if( r < rho_floor ) then
            if( inner ) rho_added = rho_added + ( rho_floor - r )
            U(i,j,k,ro)    = rho_floor
            U(i,j,k,mx:mz) = rho_floor * V(i,j,k,vx:vz)
         endif
         V(i,j,k,pr) = max( p, p_floor )
         U(i,j,k,en) = V(i,j,k,pr)/f1 + 0.5d0*( dot_product( V(i,j,k,vx:vz), U(i,j,k,mx:mz) ) &
                                              + dot_product( U(i,j,k,bx:bz), U(i,j,k,bx:bz) ) )
         if( inner ) nfloor = nfloor + 1
      enddo
    end subroutine raise

  end subroutine u2v

end module u2v_mod
