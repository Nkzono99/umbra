!-----------------------------------------------------------------------
!  A plasma-absorbing sphere of radius 1 at the origin (staircase surface).
!
!  Outside a surface face the body acts as a vacuum: the plasma flux is the
!  exact solution at x/t = 0 of a gas expanding into vacuum with the normal
!  velocity and the sound speed of the adjacent plasma cell. A flow that
!  hits the surface faster than sound is absorbed as it is, a slower one is
!  drawn in at the sonic point of the rarefaction, and nothing is emitted.
!  The magnetic field has no plasma to be frozen to inside: it is carried
!  through the surface by the ideal field of the absorbed flow and diffuses
!  in the body (diffusion.f90).
!-----------------------------------------------------------------------
module body_mod
  use umbra_param
  implicit none
  logical, allocatable :: solid(:,:,:)
  logical :: has_solid = .false.          ! some cell of this rank (ghosts included) is solid
  real(8), protected :: rho_in = 1.d-3, p_in = 1.d-6  ! placeholder plasma of solid cells
  real(8) :: absorbed = 0.d0              ! mass absorbed per unit time by this rank, last stage

contains

  subroutine body_init(on,x,y,z,ix,jx,kx,p_ref)
    logical, intent(in) :: on
    integer, intent(in) :: ix, jx, kx
    real(8), intent(in) :: x(ix), y(jx), z(kx), p_ref
    integer :: i, j, k
    allocate( solid(ix,jx,kx) )
    solid = .false.
    if( on ) then
       do k=1,kx; do j=1,jx; do i=1,ix
          solid(i,j,k) = x(i)**2 + y(j)**2 + z(k)**2 < 1.d0
       enddo; enddo; enddo
    endif
    has_solid = any(solid)
    rho_in = max( rho_floor, 1.d-3 )
    p_in   = max( 2.d0*p_floor, 1.d-3*p_ref )  ! above the floor by more than round-off
  end subroutine body_init

  ! Solid cells hold only the magnetic field and psi.
  subroutine body_reset(U,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    integer :: i, j, k
    if( .not. has_solid ) return
!$omp parallel do private(i,j,k)
    do k=1,kx; do j=1,jx; do i=1,ix
       if( solid(i,j,k) ) then
          U(i,j,k,ro)    = rho_in
          U(i,j,k,mx:mz) = 0.d0
          U(i,j,k,en)    = p_in/(gamma-1.d0) + 0.5d0*sum( U(i,j,k,bx:bz)**2 )
       endif
    enddo; enddo; enddo
!$omp end parallel do
  end subroutine body_reset

  ! First-order states in the plasma cells that touch the surface.
  subroutine body_states(U,V,VL,VR,ix,jx,kx,dir)
    integer, intent(in) :: ix, jx, kx, dir
    real(8), intent(in)    :: U(ix,jx,kx,var1), V(ix,jx,kx,var2)
    real(8), intent(inout) :: VL(ix,jx,kx,var1), VR(ix,jx,kx,var1)
    integer :: i, j, k, d(3)
    if( .not. has_solid ) return
    d = 0; d(dir) = 1
!$omp parallel do private(i,j,k)
    do k=2,kx-1; do j=2,jx-1; do i=2,ix-1
       if( solid(i-d(1),j-d(2),k-d(3)) .or. solid(i+d(1),j+d(2),k+d(3)) .or. solid(i,j,k) ) then
          VL(i,j,k,vx:pr) = V(i,j,k,vx:pr)
          VL(i,j,k,ro:ps) = U(i,j,k,ro:ps)
          VR(i-d(1),j-d(2),k-d(3),vx:pr) = V(i,j,k,vx:pr)
          VR(i-d(1),j-d(2),k-d(3),ro:ps) = U(i,j,k,ro:ps)
       endif
    enddo; enddo; enddo
!$omp end parallel do
  end subroutine body_states

  ! Replace the fluxes on faces of solid cells. F(bn) and F(ps) stay those of the GLM system.
  subroutine body_flux(F,U,V,ix,jx,kx,dir,dx)
    integer, intent(in) :: ix, jx, kx, dir
    real(8), intent(inout) :: F(ix,jx,kx,var1)
    real(8), intent(in)    :: U(ix,jx,kx,var1), V(ix,jx,kx,var2), dx
    integer :: i, j, k, d(3), lo(3), vn, vt1, vt2, bn, bt1, bt2, mn, mt1, mt2
    logical :: sl, sr
    if( .not. has_solid ) return
    d = 0; d(dir) = 1
    vn = vx+dir-1; vt1 = vx+mod(dir,3); vt2 = vx+mod(dir+1,3)
    mn = mx+dir-1; mt1 = mx+mod(dir,3); mt2 = mx+mod(dir+1,3)
    bn = bx+dir-1; bt1 = bx+mod(dir,3); bt2 = bx+mod(dir+1,3)
    lo = 2 - d
!$omp parallel do private(i,j,k,sl,sr) reduction(+:absorbed)
    do k=lo(3),kx-1; do j=lo(2),jx-1; do i=lo(1),ix-1
       sl = solid(i,j,k)
       sr = solid(i+d(1),j+d(2),k+d(3))
       if( sl .and. sr ) then
          F(i,j,k,mx:ro) = 0.d0
          F(i,j,k,bt1)   = 0.d0
          F(i,j,k,bt2)   = 0.d0
       elseif( sr ) then
          call absorb( F(i,j,k,:), U(i,j,k,:), V(i,j,k,:), U(i+d(1),j+d(2),k+d(3),:), +1.d0 )
          ! a face shared by two ranks is counted by the one owning its plasma cell
          if( all( (/i,j,k/) >= 2 ) ) absorbed = absorbed + F(i,j,k,ro)*dx**2
       elseif( sl ) then
          call absorb( F(i,j,k,:), U(i+d(1),j+d(2),k+d(3),:), V(i+d(1),j+d(2),k+d(3),:), U(i,j,k,:), -1.d0 )
          if( all( (/i,j,k/)+d <= (/ix,jx,kx/)-1 ) ) absorbed = absorbed - F(i,j,k,ro)*dx**2
       endif
    enddo; enddo; enddo
!$omp end parallel do

  contains

    subroutine absorb(Fs,Ug,Vg,Us,s)
      real(8), intent(inout) :: Fs(var1)
      real(8), intent(in)    :: Ug(var1), Vg(var2), Us(var1)  ! plasma cell, solid cell
      real(8), intent(in)    :: s                             ! +1: the solid is on the right
      real(8) :: v, c, w, r, p, a, B(bx:bz), q
      v = s * Vg(vn)
      c = sqrt( gamma * Vg(pr) / Ug(ro) )
      if( v >= c ) then
         w = v;  r = Ug(ro);  p = Vg(pr)
      elseif( v > -2.d0*c/(gamma-1.d0) ) then
         w = ( (gamma-1.d0)*v + 2.d0*c ) / ( gamma+1.d0 )
         a = w / c
         r = Ug(ro) * a**( 2.d0/(gamma-1.d0) )
         p = Vg(pr) * a**( 2.d0*gamma/(gamma-1.d0) )
      else
         w = 0.d0;  r = 0.d0;  p = 0.d0
      endif
      B = 0.5d0 * ( Ug(bx:bz) + Us(bx:bz) )
      q = r * ( w**2 + Vg(vt1)**2 + Vg(vt2)**2 )
      Fs(ro)  = s * r * w
      Fs(mn)  = r*w**2 + p + 0.5d0*( B(bt1)**2 + B(bt2)**2 - B(bn)**2 )
      Fs(mt1) = s*r*w*Vg(vt1) - B(bn)*B(bt1)
      Fs(mt2) = s*r*w*Vg(vt2) - B(bn)*B(bt2)
      Fs(en)  = s*w*( 0.5d0*q + gamma/(gamma-1.d0)*p + B(bt1)**2 + B(bt2)**2 ) &
              - B(bn)*( Vg(vt1)*B(bt1) + Vg(vt2)*B(bt2) )
      Fs(bt1) = s*w*Ug(bt1) - Ug(bn)*Vg(vt1)
      Fs(bt2) = s*w*Ug(bt2) - Ug(bn)*Vg(vt2)
    end subroutine absorb

  end subroutine body_flux

end module body_mod
