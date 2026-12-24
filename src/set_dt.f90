!-----------------------------------------------------------------------
!  Fastest signal speed, max over directions of |v_d| + fast speed along d.
!  Follows OpenMHD (S. Zenitani, 3D_basic/set_dt.f90, 5ac10be).
!-----------------------------------------------------------------------
module set_dt_mod
  use umbra_param
  implicit none
contains

  real(8) function fastest(U,V,solid,ix,jx,kx) result(vmax)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(in) :: U(ix,jx,kx,var1), V(ix,jx,kx,var2)
    logical, intent(in) :: solid(ix,jx,kx)  ! cells of the body carry no plasma waves
    integer :: i, j, k
    real(8) :: gp, s, h, c1, c2, c3, w
    vmax = 1.d-30
    do k=ng+1,kx-ng; do j=ng+1,jx-ng
!$omp simd private(gp,s,h,c1,c2,c3,w) reduction(max:vmax)
       do i=ng+1,ix-ng
          gp = gamma*V(i,j,k,pr)
          s  = gp + U(i,j,k,bx)*U(i,j,k,bx) + U(i,j,k,by)*U(i,j,k,by) + U(i,j,k,bz)*U(i,j,k,bz)
          h  = 0.5d0/U(i,j,k,ro)
          c1 = sqrt( h*( s + sqrt( max( s*s - 4*gp*U(i,j,k,bx)*U(i,j,k,bx), 0.d0 ) ) ) )
          c2 = sqrt( h*( s + sqrt( max( s*s - 4*gp*U(i,j,k,by)*U(i,j,k,by), 0.d0 ) ) ) )
          c3 = sqrt( h*( s + sqrt( max( s*s - 4*gp*U(i,j,k,bz)*U(i,j,k,bz), 0.d0 ) ) ) )
          w  = max( abs(V(i,j,k,vx))+c1, abs(V(i,j,k,vy))+c2, abs(V(i,j,k,vz))+c3 )
          if( solid(i,j,k) ) w = 0.d0
          vmax = max( vmax, w )
       enddo
    enddo; enddo
  end function fastest

end module set_dt_mod
