! Modified for UMBRA (2026-12-23): module, run-time gamma, density and pressure floors.
! Origin: OpenMHD 3D_basic/u2v.f90, 5ac10be.
module u2v_mod
  use umbra_param
  implicit none
contains

!-----------------------------------------------------------------------
!  Conserved -> primitive.  Cells below the floors are raised to them in U
!  as well, keeping the velocity; the mass this adds is returned (sum of
!  the density increments over interior cells) so that a run can report it.
!-----------------------------------------------------------------------
subroutine u2v(U,V,ix,jx,kx,nfloor,rho_added)
  use mpi_f08, only : mpi_abort, mpi_comm_world
  integer, intent(in)    :: ix, jx, kx
  real(8), intent(inout) :: U(ix,jx,kx,var1)
  real(8), intent(out)   :: V(ix,jx,kx,var2)
  integer, intent(inout) :: nfloor
  real(8), intent(inout) :: rho_added
!-----------------------------------------------------------------------
  integer :: i, j, k, nbad
  real(8) :: B2, rv2, f1, p, r
  logical :: inner

  f1   = gamma - 1.d0
  nbad = 0

!$omp parallel do private(i,j,k,rv2,B2,p,r,inner) reduction(+:nbad,nfloor,rho_added)
  do k=1,kx
  do j=1,jx
  do i=1,ix

     r = U(i,j,k,ro)
     V(i,j,k,vx:vz) = U(i,j,k,mx:mz) / r
     rv2 = dot_product( V(i,j,k,vx:vz), U(i,j,k,mx:mz) )
     B2  = dot_product( U(i,j,k,bx:bz), U(i,j,k,bx:bz) )
     p   = f1 * ( U(i,j,k,en) - 0.5d0*(rv2+B2) )
     V(i,j,k,pr) = p

     if( .not. ( r > 0.d0 .and. p > 0.d0 .and. r >= rho_floor .and. p >= p_floor ) ) then
        if( rho_floor <= 0.d0 .or. p_floor <= 0.d0 .or. r /= r .or. p /= p ) then
           nbad = nbad + 1
           cycle
        endif
        inner = i>1 .and. i<ix .and. j>1 .and. j<jx .and. k>1 .and. k<kx
        if( r < rho_floor ) then
           if( r <= 0.d0 ) V(i,j,k,vx:vz) = 0.d0
           if( inner ) rho_added = rho_added + ( rho_floor - r )
           U(i,j,k,ro)    = rho_floor
           U(i,j,k,mx:mz) = rho_floor * V(i,j,k,vx:vz)
        endif
        V(i,j,k,pr) = max( p, p_floor )
        rv2 = dot_product( V(i,j,k,vx:vz), U(i,j,k,mx:mz) )
        U(i,j,k,en) = V(i,j,k,pr)/f1 + 0.5d0*(rv2+B2)
        if( inner ) nfloor = nfloor + 1
     endif

  enddo
  enddo
  enddo
!$omp end parallel do

  if( nbad > 0 ) then
     write(6,*) 'u2v: non-positive or NaN density/pressure in ', nbad, ' cells'
     flush(6)
     call mpi_abort(mpi_comm_world, 2)
  endif

end subroutine u2v

end module u2v_mod
