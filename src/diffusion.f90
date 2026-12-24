!-----------------------------------------------------------------------
!  Resistive diffusion of B inside the body, dB/dt = -curl( eta curl B ),
!  over one hyperbolic time step by first-order Runge-Kutta-Legendre super
!  time stepping (RKL1; Meyer, Balsara & Aslam 2014, J. Comput. Phys. 257).
!
!  eta is eta_body between two solid cells, half of it on the surface and
!  zero in the plasma, so the field stays continuous across the surface.
!  The gas pressure is left unchanged: Joule heat goes to the body.
!
!  The ranks of the crew share the box around the body in boxes of their
!  own (boxes.f90), get B from the ranks that hold the plasma there and
!  send the result back. All indices are those of the whole domain.
!-----------------------------------------------------------------------
module diffusion
  use umbra_param
  use parallel
  use boxes
  use body_mod, only : solid
  implicit none
  type(plan), private :: fetch, ghosts, bring   ! B with ghost cells to the crew; among the crew; back
  integer, private :: l(3), h(3)       ! arrays of the plasma on this rank, with ghost cells
  integer, private :: c1(3), c2(3)     ! cells of this rank that the diffusion changes, in its plasma box
  integer, private :: a1(3), a2(3)     ! cells it computes for the diffusion
  integer, private :: g1(3), g2(3)     ! the same with one layer of ghost cells
  real(8), allocatable, private, dimension(:,:,:,:) :: w, Y0, Y1, Y2      ! over the box g1:g2
  real(8), allocatable, private :: change(:,:,:,:), news(:,:,:,:)         ! the new B and the energy to add
  ! E_p and -E_q on the high faces of a row across x, of two rows across y and of two planes across z
  real(8), allocatable, private :: Ex(:,:), Ey(:,:,:), Ez(:,:,:,:)
  integer, allocatable, private :: r1(:,:), r2(:,:)                       ! part of a row that changes
  integer :: stages = 0

contains

  subroutine diffusion_init(ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    integer :: i, j, k, d, e(3)
    real(8), allocatable :: mark(:,:,:), s(:,:,:)
    if( crew == 0 ) return
    call make_plan(fetch, b1,b2,d1,d2,1,n,periodic,ghosts=.false.,corners=.true.)
    call make_plan(ghosts,d1,d2,d1,d2,1,n,periodic,ghosts=.true., corners=.false.)
    call make_plan(bring, d1,d2,b1,b2,0,n,periodic,ghosts=.false.,corners=.true.)
    l = b1(:,myrank)-ng;  h = b2(:,myrank)+ng
    c1 = max( k1, b1(:,myrank) );  c2 = min( k2, b2(:,myrank) )
    if( any( c1 > c2 ) ) then
       c1 = 1;  c2 = 0
    endif
    a1 = d1(:,myrank);  a2 = d2(:,myrank);  g1 = a1-1;  g2 = a2+1
    allocate( w(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3) )
    allocate( Y0, Y1, Y2, mold=w )
    allocate( change(a1(1):a2(1),a1(2):a2(2),a1(3):a2(3),4), news(c1(1):c2(1),c1(2):c2(2),c1(3):c2(3),4) )
    allocate( Ex(g1(1):g2(1),2), Ey(g1(1):g2(1),2,0:1), Ez(g1(1):g2(1),2,g1(2):g2(2),0:1) )
    allocate( r1(g1(2):g2(2),g1(3):g2(3)), r2(g1(2):g2(2),g1(3):g2(3)) )
    w = 0.d0;  Ex = 0.d0;  Ey = 0.d0;  Ez = 0.d0;  r1 = g2(1)+1;  r2 = g1(1)-1   ! empty rows
    Y0 = 0.d0;  Y1 = 0.d0;  Y2 = 0.d0

    allocate( mark(ix,jx,kx), s(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3)) )
    mark = merge( 1.d0, 0.d0, solid );  s = 0.d0
    call send(fetch,mark,l,h,1)
    call receive(fetch,s,g1,g2,1)
    do d=1,3                                     ! eta/eta_body on the high face of a cell
       e = 0;  e(d) = 1
       do k=g1(3),g2(3)-e(3); do j=g1(2),g2(2)-e(2); do i=g1(1),g2(1)-e(1)
          w(i,j,k,d) = 0.5d0*( s(i,j,k) + s(i+e(1),j+e(2),k+e(3)) )
       enddo; enddo; enddo
    enddo
    do k=a1(3),a2(3); do j=a1(2),a2(2); do i=a1(1),a2(1)
       if( w(i,j,k,1)+w(i-1,j,k,1)+w(i,j,k,2)+w(i,j-1,k,2)+w(i,j,k,3)+w(i,j,k-1,3) > 0.d0 ) then
          r1(j,k) = min( r1(j,k), i );  r2(j,k) = max( r2(j,k), i )
       endif
    enddo; enddo; enddo
  end subroutine diffusion_init

  ! Stages that a time step dt takes; the largest eigenvalue of the operator is 8 eta/dx^2.
  pure integer function stages_for(dt,eta,dx)
    real(8), intent(in) :: dt, eta, dx
    real(8) :: dt_expl
    stages_for = 0
    if( eta <= 0.d0 ) return
    dt_expl = 0.25d0*dx**2/eta
    stages_for = max( 1, ceiling( 0.5d0*( sqrt( 1.d0 + 8.d0*dt/dt_expl ) - 1.d0 ) ) )
  end function stages_for

  ! The ghost cells of U are out of date afterwards; those of B need not be valid before.
  subroutine diffuse(U,eta,dt,dx,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    real(8), intent(in) :: eta, dt, dx
    real(8) :: w1, mu, nu, c
    integer :: s, m, i, j, k, v, o(3)

    stages = stages_for(dt,eta,dx)
    if( stages == 0 .or. crew == 0 ) return
    s = stages
    w1 = 2.d0 / dble( s*s + s )

    call send(fetch,U(1,1,1,bx),l,h,3)
    call receive(fetch,Y0,g1,g2,3)
    if( all( a1 <= a2 ) ) then
       do v=1,3; do k=g1(3),g2(3); do j=g1(2),g2(2); do i=g1(1),g2(1)
          Y1(i,j,k,v) = Y0(i,j,k,v);  Y2(i,j,k,v) = Y0(i,j,k,v)
       enddo; enddo; enddo; enddo
       c = w1*dt*eta/dx**2
       call advance(Y1,Y0,1.d0,0.d0,c)
       call fill(Y1)
       do m=2,s
          mu = dble(2*m-1)/dble(m);  nu = dble(1-m)/dble(m)
          call advance(Y2,Y1,mu,nu,mu*c)
          if( m < s ) call fill(Y2)
          call swap(Y1,Y2)
       enddo
       do k=a1(3),a2(3); do j=a1(2),a2(2)
          do v=1,3
             do i=a1(1),a2(1)
                change(i,j,k,v) = Y1(i,j,k,v)
             enddo
          enddo
          do i=a1(1),a2(1)
             change(i,j,k,4) = 0.d0
          enddo
          do i=r1(j,k),r2(j,k)
             change(i,j,k,4) = 0.5d0*( Y1(i,j,k,1)**2 + Y1(i,j,k,2)**2 + Y1(i,j,k,3)**2 &
                                     - Y0(i,j,k,1)**2 - Y0(i,j,k,2)**2 - Y0(i,j,k,3)**2 )
          enddo
       enddo; enddo
    endif
    call send(bring,change,a1,a2,4)
    call receive(bring,news,c1,c2,4)

    o = 1-l                                      ! from the indices of the domain to those of U
    do k=c1(3),c2(3); do j=c1(2),c2(2)
       do v=1,3
          do i=c1(1),c2(1)
             U(i+o(1),j+o(2),k+o(3),bx-1+v) = news(i,j,k,v)
          enddo
       enddo
       do i=c1(1),c2(1)
          U(i+o(1),j+o(2),k+o(3),en) = U(i+o(1),j+o(2),k+o(3),en) + news(i,j,k,4)
       enddo
    enddo; enddo

  contains

    subroutine swap(a,b)
      real(8), allocatable, intent(inout) :: a(:,:,:,:), b(:,:,:,:)
      real(8), allocatable :: t(:,:,:,:)
      call move_alloc(a,t); call move_alloc(b,a); call move_alloc(t,b)
    end subroutine swap

    subroutine fill(B)
      real(8), intent(inout) :: B(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3)
      call send(ghosts,B,g1,g2,3)
      call receive(ghosts,B,g1,g2,3)
    end subroutine fill

    ! T <- f B + g T - c dx^2 curl( w curl B ), from the tangential electric field on cell faces: across d,
    ! with (d,p,q) cyclic,  E_p = w (d_q B_d - d_d B_q)  and  F = -E_q = w (d_p B_d - d_d B_p),  times dx, and
    ! dB_p/dt = -d_d F,  dB_q/dt = -d_d E_p.  The rows are short, so each has as few loops as possible.
    subroutine advance(T,B,f,g,c)
      real(8), intent(inout) :: T(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3)
      real(8), intent(in)    :: B(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3), f, g, c
      integer :: i, j, k, y, z                  ! y, z: the slots of the high faces; the low ones are in 1-y, 1-z
      z = 0
      do j=a1(2),a2(2)
         call z_faces(B,Ez(:,:,j,z),j,a1(3)-1)
      enddo
      do k=a1(3),a2(3)
         z = 1-z;  y = 0
         call y_faces(B,Ey(:,:,y),a1(2)-1,k)
         do j=a1(2),a2(2)
            y = 1-y
            call y_faces(B,Ey(:,:,y),j,k)
            call z_faces(B,Ez(:,:,j,z),j,k)
            if( r1(j,k) > r2(j,k) ) cycle
!$omp simd
            do i=r1(j,k)-1,r2(j,k)              ! E_y and -E_z on the high x faces
               Ex(i,1) = w(i,j,k,1)*( 0.25d0*( B(i,j,k+1,1) - B(i,j,k-1,1) + B(i+1,j,k+1,1) - B(i+1,j,k-1,1) ) &
                                      - ( B(i+1,j,k,3) - B(i,j,k,3) ) )
               Ex(i,2) = w(i,j,k,1)*( 0.25d0*( B(i,j+1,k,1) - B(i,j-1,k,1) + B(i+1,j+1,k,1) - B(i+1,j-1,k,1) ) &
                                      - ( B(i+1,j,k,2) - B(i,j,k,2) ) )
            enddo
!$omp simd
            do i=r1(j,k),r2(j,k)
               T(i,j,k,1) = f*B(i,j,k,1) + g*T(i,j,k,1) + c*( Ey(i,1,1-y) - Ey(i,1,y) - Ez(i,2,j,z) + Ez(i,2,j,1-z) )
               T(i,j,k,2) = f*B(i,j,k,2) + g*T(i,j,k,2) + c*( Ex(i-1,2)   - Ex(i,2)   - Ez(i,1,j,z) + Ez(i,1,j,1-z) )
               T(i,j,k,3) = f*B(i,j,k,3) + g*T(i,j,k,3) + c*( Ex(i-1,1)   - Ex(i,1)   - Ey(i,2,y)   + Ey(i,2,1-y) )
            enddo
         enddo
      enddo
    end subroutine advance

    ! E_z and -E_x on the high y faces of row (j,k).
    subroutine y_faces(B,E,j,k)
      real(8), intent(in)    :: B(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3)
      real(8), intent(inout) :: E(g1(1):g2(1),2)
      integer, intent(in)    :: j, k
      integer :: i
!$omp simd
      do i=min( r1(j,k), r1(j+1,k) ),max( r2(j,k), r2(j+1,k) )
         E(i,1) = w(i,j,k,2)*( 0.25d0*( B(i+1,j,k,2) - B(i-1,j,k,2) + B(i+1,j+1,k,2) - B(i-1,j+1,k,2) ) &
                               - ( B(i,j+1,k,1) - B(i,j,k,1) ) )
         E(i,2) = w(i,j,k,2)*( 0.25d0*( B(i,j,k+1,2) - B(i,j,k-1,2) + B(i,j+1,k+1,2) - B(i,j+1,k-1,2) ) &
                               - ( B(i,j+1,k,3) - B(i,j,k,3) ) )
      enddo
    end subroutine y_faces

    ! E_x and -E_y on the high z faces of row (j,k).
    subroutine z_faces(B,E,j,k)
      real(8), intent(in)    :: B(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3)
      real(8), intent(inout) :: E(g1(1):g2(1),2)
      integer, intent(in)    :: j, k
      integer :: i
!$omp simd
      do i=min( r1(j,k), r1(j,k+1) ),max( r2(j,k), r2(j,k+1) )
         E(i,1) = w(i,j,k,3)*( 0.25d0*( B(i,j+1,k,3) - B(i,j-1,k,3) + B(i,j+1,k+1,3) - B(i,j-1,k+1,3) ) &
                               - ( B(i,j,k+1,2) - B(i,j,k,2) ) )
         E(i,2) = w(i,j,k,3)*( 0.25d0*( B(i+1,j,k,3) - B(i-1,j,k,3) + B(i+1,j,k+1,3) - B(i-1,j,k+1,3) ) &
                               - ( B(i,j,k+1,1) - B(i,j,k,1) ) )
      enddo
    end subroutine z_faces

  end subroutine diffuse

end module diffusion
