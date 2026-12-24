!-----------------------------------------------------------------------
!  Index layout of the state arrays and constants shared by every module.
!  The layout is OpenMHD's (param.h, Zenitani); gamma and the floors are
!  set once at run time.
!-----------------------------------------------------------------------
module umbra_param
  implicit none
  integer, parameter :: var1 = 9, var2 = 4  ! number of conserved / primitive variables
  integer, parameter :: mx = 1, vx = 1
  integer, parameter :: my = 2, vy = 2
  integer, parameter :: mz = 3, vz = 3
  integer, parameter :: en = 4, pr = 4      ! total energy / pressure
  integer, parameter :: ro = 5
  integer, parameter :: bx = 6
  integer, parameter :: by = 7
  integer, parameter :: bz = 8
  integer, parameter :: ps = 9              ! GLM potential
  integer, parameter :: ng = 2              ! ghost layers; interior cells are ng+1 : m-ng

  real(8), protected :: gamma     = 5.d0 / 3.d0
  real(8), protected :: rho_floor = 0.d0    ! 0: no floor, a non-positive value is an error
  real(8), protected :: p_floor   = 0.d0

contains

  subroutine set_param(gamma_in, rho_floor_in, p_floor_in)
    real(8), intent(in) :: gamma_in, rho_floor_in, p_floor_in
    gamma     = gamma_in
    rho_floor = rho_floor_in
    p_floor   = p_floor_in
  end subroutine set_param

end module umbra_param
