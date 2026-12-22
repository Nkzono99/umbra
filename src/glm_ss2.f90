! Modified for UMBRA (2026-12-23): wrapped in a module, gamma read at run time. Origin: OpenMHD 3D_basic/glm_ss2.f90, 5ac10be.
module glm_ss2_mod
  implicit none
contains

subroutine glm_ss2(U,ch,dt,ix,jx,kx)
!-----------------------------------------------------------------------
!     GLM source term solver
!-----------------------------------------------------------------------
  use umbra_param
  implicit none
!-----------------------------------------------------------------------
! The ratio of the hyperbolic and parabolic effects
!   c_r = ( c_p**2 / c_h ) ~ 0.18
! Ref: Dedner et al. (2002)  p.657, p.661
  real(8), parameter :: cr = 0.2d0
!-----------------------------------------------------------------------
  integer, intent(in) :: ix, jx, kx
  real(8), intent(inout) :: U(ix,jx,kx,var1)  ! conserved variables (U)
  real(8), intent(in) :: ch, dt  ! div cleaning wave speed and the timestep
!-----------------------------------------------------------------------
  real(8) :: f1 = 1.d0
  real(8) :: tmp(ix,jx,kx)

  f1 = exp( -0.5d0*dt*ch/cr )
!$omp parallel
!$omp workshare
  tmp(:,:,:) = f1 * U(:,:,:,ps)
!$omp end workshare
!$omp barrier
!$omp workshare
  U(:,:,:,ps) = tmp(:,:,:)
!$omp end workshare
!$omp end parallel

  return
end subroutine glm_ss2

!-----------------------------------------------------------------------
!  Interface values of B_n and psi: the exact Riemann solution of the 2x2
!  GLM system, which decouples from the plasma (Dedner et al. 2002, sect. 4).
!  Both sides of a face get them, so the plasma fluxes see a single B_n.
!  With the two sides' own B_n, the HLLC and HLLD fluxes left and right of
!  the contact differ by the jump of B_n^2 and round-off picks the side
!  wherever the normal velocity is zero. F(bn) and F(ps) are not changed.
!-----------------------------------------------------------------------
subroutine glm_face(VL,VR,ch,ix,jx,kx,dir)
  use umbra_param
  integer, intent(in) :: ix, jx, kx, dir
  real(8), intent(inout) :: VL(ix,jx,kx,var1), VR(ix,jx,kx,var1)
  real(8), intent(in) :: ch
  integer :: i, j, k, bn, l(3), h(3)
  real(8) :: b, p
  bn = bx+dir-1
  l = 2;  l(dir) = 1
  h = (/ix,jx,kx/)-1
!$omp parallel do private(i,j,k,b,p)
  do k=l(3),h(3)
  do j=l(2),h(2)
  do i=l(1),h(1)
     b = 0.5d0*( VL(i,j,k,bn)+VR(i,j,k,bn) - ( VR(i,j,k,ps)-VL(i,j,k,ps) )/ch )
     p = 0.5d0*( VL(i,j,k,ps)+VR(i,j,k,ps) - ch*( VR(i,j,k,bn)-VL(i,j,k,bn) ) )
     VL(i,j,k,bn) = b;  VR(i,j,k,bn) = b
     VL(i,j,k,ps) = p;  VR(i,j,k,ps) = p
  enddo
  enddo
  enddo
!$omp end parallel do
end subroutine glm_face

end module glm_ss2_mod
