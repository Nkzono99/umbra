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
  real(8), allocatable, private, dimension(:,:,:,:) :: w, Y0, Y1, Y2      ! over the box g1:g2
  ! E_p and -E_q on the high faces of a row across x, of two rows across y and of two planes across z
  real(8), allocatable, private :: Ex(:,:), Ey(:,:,:), Ez(:,:,:,:)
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
    allocate( Y0, Y1, Y2, mold=w )
    allocate( Ex(g1(1):g2(1),2), Ey(g1(1):g2(1),2,0:1), Ez(g1(1):g2(1),2,g1(2):g2(2),0:1) )
    allocate( r1(g1(2):g2(2),g1(3):g2(3)), r2(g1(2):g2(2),g1(3):g2(3)) )
    w = 0.d0;  Ex = 0.d0;  Ey = 0.d0;  Ez = 0.d0;  r1 = g2(1)+1;  r2 = g1(1)-1   ! empty rows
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
    call advance(Y1,Y0,1.d0,0.d0,c)
    call ghosts(Y1)
    do m=2,s
       mu = dble(2*m-1)/dble(m);  nu = dble(1-m)/dble(m)
       call advance(Y2,Y1,mu,nu,mu*c)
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

    ! T <- f B + g T - c dx^2 curl( w curl B ), from the tangential electric field on cell faces: across d,
    ! with (d,p,q) cyclic,  E_p = w (d_q B_d - d_d B_q)  and  F = -E_q = w (d_p B_d - d_d B_p),  times dx, and
    ! dB_p/dt = -d_d F,  dB_q/dt = -d_d E_p.  The rows are short, so each has as few loops as possible.
    subroutine advance(T,B,f,g,c)
      real(8), intent(inout) :: T(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3)
      real(8), intent(in)    :: B(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3),3), f, g, c
      integer :: i, j, k, y, z                  ! y, z: the slots of the high faces; the low ones are in 1-y, 1-z
      if( .not. active ) return
      z = 0
      do j=b1(2),b2(2)
         call z_faces(B,Ez(:,:,j,z),j,b1(3)-1)
      enddo
      do k=b1(3),b2(3)
         z = 1-z;  y = 0
         call y_faces(B,Ey(:,:,y),b1(2)-1,k)
         do j=b1(2),b2(2)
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
