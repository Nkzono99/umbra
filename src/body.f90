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
  use config, only : body, all_solid, p_wind, dx
  use grid, only : ix, jx, kx, x, y, z
  implicit none
  logical, allocatable :: solid(:,:,:)
  logical :: has_solid = .false.          ! some cell of this rank (ghosts included) is solid
  logical, allocatable :: touches(:,:,:)  ! (j,k,dir): the row or a row next to it in dir has solid cells
  type runs                               ! runs a:b of cells or faces along i; first:last are those of row (j,k,dir)
     integer, allocatable :: first(:,:,:), last(:,:,:), a(:), b(:)
     integer :: n = 0
  end type runs
  type(runs) :: open_faces     ! high faces with plasma on one side at least: they need a Riemann solver
  type(runs) :: shut_faces     ! the others, inside the body
  type(runs) :: low_order      ! cells that touch the surface in dir or lie inside
  type(runs) :: surface        ! single faces between plasma and body; b = 1: the body is on the right, 0: left
  real(8), protected :: rho_in = 1.d-3, p_in = 1.d-6  ! placeholder plasma of solid cells
  real(8), parameter :: r2_body = 1.d0 - 1.d-9         ! centres of solid cells are closer than this, squared
  real(8) :: absorbed = 0.d0              ! mass absorbed per unit time by this rank, last stage

contains

  ! Centres at a distance of one radius are outside, whatever the round-off of the coordinates says:
  ! otherwise a body with cell centres on the axes is not symmetric. The same in tools/umbra_io.py.
  elemental logical function in_body(x,y,z)
    real(8), intent(in) :: x, y, z
    in_body = x**2 + y**2 + z**2 < r2_body
  end function in_body

  subroutine body_init()
    integer :: i, j, k
    allocate( solid(ix,jx,kx), touches(jx,kx,3) )
    solid = all_solid
    if( body .and. .not. all_solid ) then
       do k=1,kx; do j=1,jx; do i=1,ix
          solid(i,j,k) = in_body(x(i),y(j),z(k))
       enddo; enddo; enddo
    endif
    call find_surface()
    rho_in = max( rho_floor, 1.d-3 )
    p_in   = max( 2.d0*p_floor, 1.d-3*p_wind )  ! above the floor by more than round-off
  end subroutine body_init

  ! The rows, faces and cells that the solver treats apart.
  subroutine find_surface()
    integer :: i, j, k, dir, e(3), f1, f2
    logical, dimension(ix) :: near, sl, sr
    has_solid = any(solid)
    do k=1,kx; do j=1,jx
       touches(j,k,1) = any( solid(:,j,k) )
       touches(j,k,2) = any( solid(:,max(j-1,1):min(j+1,jx),k) )
       touches(j,k,3) = any( solid(:,j,max(k-1,1):min(k+1,kx)) )
    enddo; enddo

    call clear(open_faces);  call clear(shut_faces);  call clear(low_order);  call clear(surface)
    if( .not. has_solid ) return
    do dir=1,3
       e = 0;  e(dir) = 1
       f1 = merge( ng, ng+1, dir==1 );  f2 = ix-ng          ! the faces the sweep needs
       do k=1,kx-e(3); do j=1,jx-e(2)
          if( .not. touches(j,k,dir) ) cycle
          sl = solid(:,j,k);  sr = .false.
          sr(1:ix-e(1)) = solid(1+e(1):ix,j+e(2),k+e(3))
          call add( open_faces, .not. ( sl .and. sr ), f1, f2, j, k, dir )
          call add( shut_faces,         sl .and. sr,   f1, f2, j, k, dir )
          surface%first(j,k,dir) = surface%n+1
          do i=f1,f2
             if( sl(i) .neqv. sr(i) ) call append( surface, i, merge(1,0,sr(i)) )
          enddo
          surface%last(j,k,dir) = surface%n
          if( j-e(2) < 1 .or. k-e(3) < 1 ) cycle
          near = sl .or. sr
          near(1+e(1):ix) = near(1+e(1):ix) .or. solid(1:ix-e(1),j-e(2),k-e(3))
          call add( low_order, near, 2, ix-1, j, k, dir )
       enddo; enddo
    enddo

  contains

    subroutine clear(q)
      type(runs), intent(inout) :: q
      if( .not. allocated(q%a) ) allocate( q%a(64), q%b(64), q%first(jx,kx,3), q%last(jx,kx,3) )
      q%n = 0;  q%first = 1;  q%last = 0
    end subroutine clear

    subroutine append(q,a,b)
      type(runs), intent(inout) :: q
      integer, intent(in) :: a, b
      if( q%n == size(q%a) ) then
         q%a = [ q%a, q%a ];  q%b = [ q%b, q%b ]
      endif
      q%n = q%n+1;  q%a(q%n) = a;  q%b(q%n) = b
    end subroutine append

    ! The runs of true in mask(i1:i2).
    subroutine add(q,mask,i1,i2,j,k,dir)
      type(runs), intent(inout) :: q
      logical, intent(in) :: mask(:)
      integer, intent(in) :: i1, i2, j, k, dir
      integer :: i, i0
      q%first(j,k,dir) = q%n+1
      i0 = 0
      do i=i1,i2
         if( mask(i) .and. i0 == 0 ) i0 = i
         if( i0 > 0 ) then
            if( .not. mask(i) ) then
               call append( q, i0, i-1 );  i0 = 0
            elseif( i == i2 ) then
               call append( q, i0, i2 )
            endif
         endif
      enddo
      q%last(j,k,dir) = q%n
    end subroutine add

  end subroutine find_surface

  ! Solid cells hold only the magnetic field and psi.
  subroutine body_reset(U)
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    integer :: i, j, k
    if( .not. has_solid ) return
    do k=1,kx; do j=1,jx
       if( .not. touches(j,k,1) ) cycle
       do i=1,ix
          if( .not. solid(i,j,k) ) cycle
          U(i,j,k,ro)    = rho_in
          U(i,j,k,mx:mz) = 0.d0
          U(i,j,k,en)    = p_in/(gamma-1.d0) + 0.5d0*sum( U(i,j,k,bx:bz)**2 )
       enddo
    enddo; enddo
  end subroutine body_reset

  ! First-order face values in the cells i = 2:ix-1 of a row that touch the surface in dir.
  subroutine surface_states(lo,hi,U,V,j,k,dir)
    integer, intent(in) :: j, k, dir
    real(8), intent(inout) :: lo(ix,var1), hi(ix,var1)
    real(8), intent(in)    :: U(ix,jx,kx,var1), V(ix,jx,kx,var2)
    integer :: i, m, n
    do n=low_order%first(j,k,dir),low_order%last(j,k,dir)
       do m=vx,pr
!$omp simd
          do i=low_order%a(n),low_order%b(n)
             lo(i,m) = V(i,j,k,m);  hi(i,m) = V(i,j,k,m)
          enddo
       enddo
       do m=ro,ps
!$omp simd
          do i=low_order%a(n),low_order%b(n)
             lo(i,m) = U(i,j,k,m);  hi(i,m) = U(i,j,k,m)
          enddo
       enddo
    enddo
  end subroutine surface_states

  ! The fluxes of a row through its high faces inside the body and on the surface.
  ! F(bn) and F(ps) stay those of the GLM system.
  subroutine surface_flux(F,U,V,j,k,dir)
    integer, intent(in) :: j, k, dir
    real(8), intent(inout) :: F(ix,var1)
    real(8), intent(in)    :: U(ix,jx,kx,var1), V(ix,jx,kx,var2)
    integer :: i, n, m, e(3), a(3), b(3), bn
    real(8) :: s
    e = 0;  e(dir) = 1;  bn = bx+dir-1
    do m=mx,bz
       if( m == bn ) cycle
       do n=shut_faces%first(j,k,dir),shut_faces%last(j,k,dir)
          F(shut_faces%a(n):shut_faces%b(n),m) = 0.d0
       enddo
    enddo
    do n=surface%first(j,k,dir),surface%last(j,k,dir)
       i = surface%a(n)
       if( surface%b(n) == 1 ) then     ! a: the plasma cell, b: the solid one
          s = +1.d0;  a = (/i,j,k/);  b = a+e
       else
          s = -1.d0;  b = (/i,j,k/);  a = b+e
       endif
       call absorb( F(i,1), U(a(1),a(2),a(3),1), V(a(1),a(2),a(3),1), U(b(1),b(2),b(3),1), ix, ix*jx*kx, s, dir )
       ! a face shared by two ranks is counted by the one owning its plasma cell
       if( all( a > ng .and. a <= (/ix,jx,kx/)-ng ) ) absorbed = absorbed + s*F(i,ro)*dx**2
    enddo
  end subroutine surface_flux

  ! The flux Fs into the solid cell Us from the plasma cell Ug, Vg next to it; s = +1: the solid is on the right.
  ! The variables of a face are nf apart, those of a cell nc.
  subroutine absorb(Fs,Ug,Vg,Us,nf,nc,s,dir)
    integer, intent(in)    :: nf, nc, dir
    real(8), intent(inout) :: Fs(nf,var1)
    real(8), intent(in)    :: Ug(nc,var1), Vg(nc,var2), Us(nc,var1), s
    real(8) :: v, v1, v2, c, w, r, p, a, B0, B1, B2, q
    integer :: vn, vt1, vt2, bn, bt1, bt2, mn, mt1, mt2
    vn = vx+dir-1; vt1 = vx+mod(dir,3); vt2 = vx+mod(dir+1,3)
    mn = mx+dir-1; mt1 = mx+mod(dir,3); mt2 = mx+mod(dir+1,3)
    bn = bx+dir-1; bt1 = bx+mod(dir,3); bt2 = bx+mod(dir+1,3)
    v = s * Vg(1,vn);  v1 = Vg(1,vt1);  v2 = Vg(1,vt2)
    c = sqrt( gamma * Vg(1,pr) / Ug(1,ro) )
    if( v >= c ) then
       w = v;  r = Ug(1,ro);  p = Vg(1,pr)
    elseif( v > -2.d0*c/(gamma-1.d0) ) then
       w = ( (gamma-1.d0)*v + 2.d0*c ) / ( gamma+1.d0 )
       a = w / c
       r = Ug(1,ro) * a**( 2.d0/(gamma-1.d0) )
       p = Vg(1,pr) * a**( 2.d0*gamma/(gamma-1.d0) )
    else
       w = 0.d0;  r = 0.d0;  p = 0.d0
    endif
    B0 = 0.5d0 * ( Ug(1,bn)  + Us(1,bn) )
    B1 = 0.5d0 * ( Ug(1,bt1) + Us(1,bt1) )
    B2 = 0.5d0 * ( Ug(1,bt2) + Us(1,bt2) )
    q = r * ( w**2 + v1**2 + v2**2 )
    Fs(1,ro)  = s * r * w
    Fs(1,mn)  = r*w**2 + p + 0.5d0*( B1**2 + B2**2 - B0**2 )
    Fs(1,mt1) = s*r*w*v1 - B0*B1
    Fs(1,mt2) = s*r*w*v2 - B0*B2
    Fs(1,en)  = s*w*( 0.5d0*q + gamma/(gamma-1.d0)*p + B1**2 + B2**2 ) - B0*( v1*B1 + v2*B2 )
    Fs(1,bt1) = s*w*Ug(1,bt1) - Ug(1,bn)*v1
    Fs(1,bt2) = s*w*Ug(1,bt2) - Ug(1,bn)*v2
  end subroutine absorb

end module body_mod
