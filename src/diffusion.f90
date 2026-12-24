!-----------------------------------------------------------------------
!  Resistive diffusion of B inside the body, dB/dt = -curl( eta curl B ),
!  over one hyperbolic time step by first-order Runge-Kutta-Legendre super
!  time stepping (RKL1; Meyer, Balsara & Aslam 2014, J. Comput. Phys. 257).
!
!  eta is eta_body between two solid cells, half of it on the surface and
!  zero in the plasma, so the field stays continuous across the surface.
!  The gas pressure is left unchanged: Joule heat goes to the body.
!
!  Only the box around the body is touched, and only ranks that hold a part
!  of it (or of the layer next to it) exchange ghost cells.
!-----------------------------------------------------------------------
module diffusion
  use umbra_param
  use parallel
  use body_mod, only : solid
  implicit none
  integer, private :: b1(3), b2(3)     ! cells of this rank the diffusion changes
  integer, private :: g1(3), g2(3)     ! the same with the ghost cells it reads
  logical, private :: on(2,3), active = .false.
  real(8), allocatable, private, dimension(:,:,:,:) :: w, Y0, Y1, Y2, R   ! over the box g1:g2
  real(8), allocatable, private, dimension(:,:,:)   :: Ep, Eq
  integer, allocatable, private :: r1(:,:), r2(:,:)                       ! part of a row that changes
  integer :: stages = 0

contains

  subroutine diffusion_init(ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    integer :: i, j, k, d, m(3), off(3), l(3), h(3), e(3)
    m = (/ix,jx,kx/);  off = cart3d%coords*(m-2*ng) - ng
    l = huge(1);  h = -huge(1)
    do k=1,kx; do j=1,jx; do i=1,ix
       if( solid(i,j,k) ) then
          l = min( l, (/i,j,k/)+off );  h = max( h, (/i,j,k/)+off )
       endif
    enddo; enddo; enddo
    call mpi_allreduce(mpi_in_place,l,3,mpi_integer,mpi_min,cart3d%comm)
    call mpi_allreduce(mpi_in_place,h,3,mpi_integer,mpi_max,cart3d%comm)
    if( any( l > h ) ) return
    l = l-1-off;  h = h+1-off                    ! the body and one cell around it, local indices
    b1 = max( l, ng+1 );  b2 = min( h, m-ng )
    g1 = max( l-1, ng );  g2 = min( h+1, m-ng+1 )
    active = all( b1 <= b2 )
    if( any( g1 > g2 ) ) return                  ! nor does a neighbour need cells from here
    do d=1,3
       on(1,d) = l(d)-1 <= ng     .and. h(d)+1 >= ng+1
       on(2,d) = h(d)+1 >= m(d)-ng+1 .and. l(d)-1 <= m(d)-ng
    enddo
    allocate( w(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3) )
    allocate( Y0, Y1, Y2, R, mold=w )
    allocate( Ep(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3)) );  allocate( Eq, mold=Ep )
    allocate( r1(g1(2):g2(2),g1(3):g2(3)), r2(g1(2):g2(2),g1(3):g2(3)) )
    w = 0.d0;  Ep = 0.d0;  Eq = 0.d0;  r1 = g2(1)+1;  r2 = g1(1)-1   ! empty rows
    do d=1,3                                     ! eta/eta_body on the high face of a cell
       e = 0;  e(d) = 1
       do k=g1(3),min(g2(3),kx-e(3)); do j=g1(2),min(g2(2),jx-e(2)); do i=g1(1),min(g2(1),ix-e(1))
          w(i,j,k,d) = 0.5d0*count( (/ solid(i,j,k), solid(i+e(1),j+e(2),k+e(3)) /) )
       enddo; enddo; enddo
    enddo
    do k=b1(3),b2(3); do j=b1(2),b2(2); do i=b1(1),b2(1)
       if( w(i,j,k,1)+w(i-1,j,k,1)+w(i,j,k,2)+w(i,j-1,k,2)+w(i,j,k,3)+w(i,j,k-1,3) > 0.d0 ) then
          r1(j,k) = min( r1(j,k), i );  r2(j,k) = max( r2(j,k), i )
       endif
    enddo; enddo; enddo
  end subroutine diffusion_init

  ! The ghost cells of U are out of date afterwards; those of B need not be valid before.
  subroutine diffuse(U,eta,dt,dx,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    real(8), intent(in) :: eta, dt, dx
    real(8) :: dt_expl, w1, mu, nu, c
    integer :: s, m, i, j, k, v

    if( eta <= 0.d0 ) return
    ! largest eigenvalue of the operator: 8 eta/dx^2
    dt_expl = 0.25d0*dx**2/eta
    s = max( 1, ceiling( 0.5d0*( sqrt( 1.d0 + 8.d0*dt/dt_expl ) - 1.d0 ) ) )
    stages = s
    if( .not. allocated(w) ) return
    w1 = 2.d0 / dble( s*s + s )

    do v=1,3; do k=g1(3),g2(3); do j=g1(2),g2(2); do i=g1(1),g2(1)
       Y0(i,j,k,v) = U(i,j,k,bx-1+v)
    enddo; enddo; enddo; enddo
    call ghosts(Y0)
    do v=1,3; do k=g1(3),g2(3); do j=g1(2),g2(2); do i=g1(1),g2(1)
       Y1(i,j,k,v) = Y0(i,j,k,v);  Y2(i,j,k,v) = Y0(i,j,k,v)
    enddo; enddo; enddo; enddo
    c = w1*dt*eta/dx**2
    call curl_curl(Y0)
    do v=1,3; do k=b1(3),b2(3); do j=b1(2),b2(2); do i=r1(j,k),r2(j,k)
       Y1(i,j,k,v) = Y0(i,j,k,v) + c*R(i,j,k,v)
    enddo; enddo; enddo; enddo
    call ghosts(Y1)
    do m=2,s
       mu = dble(2*m-1)/dble(m);  nu = dble(1-m)/dble(m)
       call curl_curl(Y1)
       do v=1,3; do k=b1(3),b2(3); do j=b1(2),b2(2); do i=r1(j,k),r2(j,k)
          Y2(i,j,k,v) = mu*Y1(i,j,k,v) + nu*Y2(i,j,k,v) + mu*c*R(i,j,k,v)
       enddo; enddo; enddo; enddo
       call ghosts(Y2)
       call swap(Y1,Y2)
    enddo

    do k=b1(3),b2(3); do j=b1(2),b2(2)
       do i=r1(j,k),r2(j,k)
          U(i,j,k,en) = U(i,j,k,en) + 0.5d0*( Y1(i,j,k,1)**2 + Y1(i,j,k,2)**2 + Y1(i,j,k,3)**2 &
                                            - Y0(i,j,k,1)**2 - Y0(i,j,k,2)**2 - Y0(i,j,k,3)**2 )
       enddo
       do v=1,3
          do i=r1(j,k),r2(j,k)
             U(i,j,k,bx-1+v) = Y1(i,j,k,v)
          enddo
       enddo
    enddo; enddo

  contains

    subroutine swap(a,b)
      real(8), allocatable, intent(inout) :: a(:,:,:,:), b(:,:,:,:)
      real(8), allocatable :: t(:,:,:,:)
      call move_alloc(a,t); call move_alloc(b,a); call move_alloc(t,b)
    end subroutine swap

    subroutine ghosts(B)
      real(8), intent(inout) :: B(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3)
      integer :: d
      do d=1,3
         call exchange(B,g1,g2,3,(/ix,jx,kx/),d,1,on(:,d))
      enddo
    end subroutine ghosts

    ! R = -dx^2 curl( w curl B ) from the tangential electric field on cell faces.
    subroutine curl_curl(B)
      real(8), intent(in) :: B(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3)
      integer :: i, j, k, d, p, q, l, h, e1, e2, e3, a1, a2, a3, c1, c2, c3
      if( .not. active ) return
      do d=1,3
         ! (d,p,q) is a cyclic permutation of (x,y,z)
         p = mod(d,3)+1;  q = mod(d+1,3)+1
         e1 = merge(1,0,d==1);  e2 = merge(1,0,d==2);  e3 = merge(1,0,d==3)
         a1 = merge(1,0,p==1);  a2 = merge(1,0,p==2);  a3 = merge(1,0,p==3)
         c1 = merge(1,0,q==1);  c2 = merge(1,0,q==2);  c3 = merge(1,0,q==3)
         ! E_p = eta (d_q B_d - d_d B_q),  E_q = eta (d_d B_p - d_p B_d)
         do k=b1(3)-e3,b2(3); do j=b1(2)-e2,b2(2)
            l = min( r1(j,k), r1(j+e2,k+e3) ) - e1;  h = max( r2(j,k), r2(j+e2,k+e3) )
!$omp simd
            do i=l,h
               Ep(i,j,k) = w(i,j,k,d)*( 0.25d0*( B(i+c1,j+c2,k+c3,d)          - B(i-c1,j-c2,k-c3,d) &
                                      + B(i+e1+c1,j+e2+c2,k+e3+c3,d) - B(i+e1-c1,j+e2-c2,k+e3-c3,d) ) &
                             - ( B(i+e1,j+e2,k+e3,q) - B(i,j,k,q) ) )
               Eq(i,j,k) = w(i,j,k,d)*( ( B(i+e1,j+e2,k+e3,p) - B(i,j,k,p) ) &
                             - 0.25d0*( B(i+a1,j+a2,k+a3,d)          - B(i-a1,j-a2,k-a3,d) &
                                      + B(i+e1+a1,j+e2+a2,k+e3+a3,d) - B(i+e1-a1,j+e2-a2,k+e3-a3,d) ) )
            enddo
         enddo; enddo
         ! dB_p/dt = + d_d E_q,  dB_q/dt = - d_d E_p; each component gets two of the three directions
         do k=b1(3),b2(3); do j=b1(2),b2(2)
            if( d == 1 ) R(r1(j,k):r2(j,k),j,k,:) = 0.d0
!$omp simd
            do i=r1(j,k),r2(j,k)
               R(i,j,k,p) = R(i,j,k,p) + Eq(i,j,k) - Eq(i-e1,j-e2,k-e3)
               R(i,j,k,q) = R(i,j,k,q) - Ep(i,j,k) + Ep(i-e1,j-e2,k-e3)
            enddo
         enddo; enddo
      enddo
    end subroutine curl_curl

  end subroutine diffuse

end module diffusion
