!-----------------------------------------------------------------------
!  Initial conditions.
!    wind       uniform solar wind along +x (with &obstacle body=.true.: the Moon)
!    loop       field loop advection of OpenMHD 3D_basic (regression test)
!    shocktube  Brio-Wu shock tube along `axis`
!    alfven     circularly polarized Alfven wave along `axis` (exact solution)
!    decay      B diffusing in a solid that fills the box (exact solution)
!-----------------------------------------------------------------------
module problems
  use umbra_param
  use config
  use body_mod, only : solid, body_rows
  implicit none
  real(8), parameter, private :: pi = 4.d0*atan(1.d0)

contains

  subroutine initial_state(U,x,y,z,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(in) :: x(ix), y(jx), z(kx)
    real(8), intent(out) :: U(ix,jx,kx,var1)
    integer :: i, j, k, p, q
    real(8) :: v(3), B(3), r, pg, s, fx, fz, h, c(3)

    p = mod(axis,3)+1;  q = mod(axis+1,3)+1
    fx = - (0.001d0/dx) * (1.d0/sqrt(5.d0))
    fz = + (0.001d0/dx) * (2.d0/sqrt(5.d0))
    h  = dx/2

    do k=1,kx; do j=1,jx; do i=1,ix
       c = (/x(i),y(j),z(k)/)
       s = c(axis)
       r = 1.d0;  pg = 1.d0;  v = 0.d0;  B = 0.d0
       select case(problem)
       case('wind')
          v(1) = 1.d0;  pg = p_wind;  B = b_wind
       case('loop')
          v = (/1.d0, 1.d0, 2.d0/)
          B(1) =  fz * ( loop_a(c(1),c(2)+h,c(3)) - loop_a(c(1),c(2)-h,c(3)) )
          B(2) =  fx * ( loop_a(c(1),c(2),c(3)+h) - loop_a(c(1),c(2),c(3)-h) ) &
                - fz * ( loop_a(c(1)+h,c(2),c(3)) - loop_a(c(1)-h,c(2),c(3)) )
          B(3) = -fx * ( loop_a(c(1),c(2)+h,c(3)) - loop_a(c(1),c(2)-h,c(3)) )
       case('shocktube')
          r  = merge( 1.d0, 0.125d0, s < 0.d0 )
          pg = merge( 1.d0, 0.1d0,   s < 0.d0 )
          B(axis) = 0.75d0;  B(p) = merge( 1.d0, -1.d0, s < 0.d0 )
       case('alfven')
          pg = 0.1d0;  B(axis) = 1.d0
          B(p) = 0.1d0*sin(2*pi*s);  B(q) = 0.1d0*cos(2*pi*s)
          v(p) = B(p);               v(q) = B(q)      ! travels towards -axis at unit speed
       case('decay')
          B(p) = sin(2*pi*s);  B(q) = cos(2*pi*s)
          solid(i,j,k) = .true.
       case default
          call fail('unknown problem '//trim(problem))
       end select
       U(i,j,k,ro)    = r
       U(i,j,k,mx:mz) = r*v
       U(i,j,k,bx:bz) = B
       U(i,j,k,ps)    = 0.d0
       U(i,j,k,en)    = 0.5d0*( r*dot_product(v,v) + dot_product(B,B) ) + (1.d0/(gamma-1.d0))*pg
    enddo; enddo; enddo
    call body_rows(ix,jx,kx)
  end subroutine initial_state

  pure real(8) function loop_a(xx,yy,zz)
    real(8), intent(in) :: xx, yy, zz
    loop_a = max( 0.d0, 0.3d0 - sqrt( yy**2 + min( (2*xx+zz-2)**2, (2*xx+zz)**2, (2*xx+zz+2)**2 )/5.d0 ) )
  end function loop_a

end module problems
