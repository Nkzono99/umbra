!-----------------------------------------------------------------------
!  Resistive diffusion of B inside the body, dB/dt = -curl( eta curl B ),
!  over one hyperbolic time step by first-order Runge-Kutta-Legendre super
!  time stepping (RKL1; Meyer, Balsara & Aslam 2014, J. Comput. Phys. 257).
!
!  eta is eta_body between two solid cells, half of it on the surface and
!  zero in the plasma, so the field stays continuous across the surface.
!  The gas pressure is left unchanged: Joule heat goes to the body.
!-----------------------------------------------------------------------
module diffusion
  use umbra_param
  use boundary, only : exchange_vector
  use body_mod, only : solid
  implicit none
  integer, private :: ilo(3), ihi(3)
  logical, private :: active = .false.
  integer :: stages = 0

contains

  subroutine diffusion_init(ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    integer :: i, j, k
    ilo = huge(1);  ihi = 0
    do k=1,kx; do j=1,jx; do i=1,ix
       if( solid(i,j,k) ) then
          ilo = min( ilo, (/i,j,k/)-1 );  ihi = max( ihi, (/i,j,k/)+1 )
       endif
    enddo; enddo; enddo
    active = any(solid)
    ilo = max( ilo, 2 );  ihi = min( ihi, (/ix,jx,kx/)-1 )
  end subroutine diffusion_init

  subroutine diffuse(U,eta,dt,dx,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    real(8), intent(in) :: eta, dt, dx
    real(8), allocatable, save :: Y0(:,:,:,:), Y1(:,:,:,:), Y2(:,:,:,:), R(:,:,:,:)
    real(8) :: dt_expl, w1, mu, nu
    integer :: s, m

    if( eta <= 0.d0 ) return
    if( .not. allocated(Y1) ) allocate( Y0(ix,jx,kx,3), Y1(ix,jx,kx,3), Y2(ix,jx,kx,3), R(ix,jx,kx,3) )

    ! largest eigenvalue of the operator: 8 eta/dx^2
    dt_expl = 0.25d0*dx**2/eta
    s = max( 1, ceiling( 0.5d0*( sqrt( 1.d0 + 8.d0*dt/dt_expl ) - 1.d0 ) ) )
    stages = s
    w1 = 2.d0 / dble( s*s + s )

    Y0 = U(:,:,:,bx:bz)
    Y2 = Y0
    call curl_eta_curl(Y0,R,eta,dx,ix,jx,kx)
    Y1 = Y0 + w1*dt*R
    call exchange_vector(Y1,ix,jx,kx)
    do m=2,s
       mu = dble(2*m-1)/dble(m);  nu = dble(1-m)/dble(m)
       call curl_eta_curl(Y1,R,eta,dx,ix,jx,kx)
       Y2 = mu*Y1 + nu*Y2 + mu*w1*dt*R
       call exchange_vector(Y2,ix,jx,kx)
       call swap(Y1,Y2)
    enddo

    U(:,:,:,en) = U(:,:,:,en) + 0.5d0*( sum(Y1**2,4) - sum(Y0**2,4) )
    U(:,:,:,bx:bz) = Y1
  contains
    subroutine swap(a,b)
      real(8), allocatable, intent(inout) :: a(:,:,:,:), b(:,:,:,:)
      real(8), allocatable :: t(:,:,:,:)
      call move_alloc(a,t); call move_alloc(b,a); call move_alloc(t,b)
    end subroutine swap
  end subroutine diffuse

  ! R = -curl( eta curl B ) from the tangential electric field on cell faces.
  subroutine curl_eta_curl(B,R,eta,dx,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(in)  :: B(ix,jx,kx,3), eta, dx
    real(8), intent(out) :: R(ix,jx,kx,3)
    integer :: i, j, k, d, p, q, e(3), a(3), c(3), l(3)
    real(8) :: h, Ep, Eq, f

    R = 0.d0
    if( .not. active ) return
    f = eta / dx**2
    do d=1,3
       ! (d,p,q) is a cyclic permutation of (x,y,z)
       p = mod(d,3)+1;  q = mod(d+1,3)+1
       e = 0; e(d) = 1;  a = 0; a(p) = 1;  c = 0; c(q) = 1
       l = ilo - e
       do k=l(3),ihi(3); do j=l(2),ihi(2); do i=l(1),ihi(1)
          h = 0.5d0*f*( count( (/ solid(i,j,k), solid(i+e(1),j+e(2),k+e(3)) /) ) )
          if( h == 0.d0 ) cycle
          ! E_p = eta (d_q B_d - d_d B_q),  E_q = eta (d_d B_p - d_p B_d)
          Ep = h*( 0.25d0*( B(i+c(1),j+c(2),k+c(3),d)           - B(i-c(1),j-c(2),k-c(3),d) &
                          + B(i+e(1)+c(1),j+e(2)+c(2),k+e(3)+c(3),d) - B(i+e(1)-c(1),j+e(2)-c(2),k+e(3)-c(3),d) ) &
                 - ( B(i+e(1),j+e(2),k+e(3),q) - B(i,j,k,q) ) )
          Eq = h*( ( B(i+e(1),j+e(2),k+e(3),p) - B(i,j,k,p) ) &
                 - 0.25d0*( B(i+a(1),j+a(2),k+a(3),d)           - B(i-a(1),j-a(2),k-a(3),d) &
                          + B(i+e(1)+a(1),j+e(2)+a(2),k+e(3)+a(3),d) - B(i+e(1)-a(1),j+e(2)-a(2),k+e(3)-a(3),d) ) )
          ! dB_p/dt = + d_d E_q,  dB_q/dt = - d_d E_p
          R(i,j,k,p) = R(i,j,k,p) + Eq
          R(i,j,k,q) = R(i,j,k,q) - Ep
          R(i+e(1),j+e(2),k+e(3),p) = R(i+e(1),j+e(2),k+e(3),p) - Eq
          R(i+e(1),j+e(2),k+e(3),q) = R(i+e(1),j+e(2),k+e(3),q) + Ep
       enddo; enddo; enddo
    enddo
  end subroutine curl_eta_curl

end module diffusion
