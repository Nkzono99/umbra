!-----------------------------------------------------------------------
!  Run-time input (Fortran namelist) and the solar wind normalization.
!
!  Units of the simulation: length = body radius, density = upstream mass
!  density, velocity = upstream flow speed. Pressure and B^2 are in
!  rho U^2 (B is divided by sqrt(mu0 rho U^2)); time is R/U.
!-----------------------------------------------------------------------
module config
  implicit none

  ! &grid
  integer :: n(3)  = (/64, 64, 64/)      ! interior cells of the whole domain
  integer :: np(3) = 0                   ! ranks per direction (0: chosen automatically)
  real(8) :: lo(3) = (/-1.d0,-1.d0,-1.d0/), xmax = 1.d0  ! dx = (xmax-lo(1))/n(1), cubic cells
  character(8) :: bc_lo(3) = 'periodic', bc_hi(3) = 'periodic'  ! periodic | inflow | outflow

  ! &time
  real(8) :: tend = 1.d0, dtout = 0.1d0, cfl = 0.3d0
  integer :: step_max = 100000000, log_every = 20
  integer :: restart = 0                 ! output number to continue from
  character(200) :: outdir = 'data'

  ! &scheme
  integer :: limiter_type = 1            ! 0 flat, 1 minmod, 2 MC, 3 van Leer, 4 Koren
  integer :: flux_type = 3               ! 0 LLF, 1 HLL, 2 HLLC, 3 HLLD, 4 LHLLD
  integer :: time_type = 0               ! 0 TVD RK2, 1 RK2
  logical :: common_bn = .true.          ! one B_n per face for the plasma fluxes (glm_face); .false.: as OpenMHD
  real(8) :: gamma_gas = 5.d0/3.d0
  real(8) :: rho_min = 0.d0, p_min = 0.d0 ! floors; p_min in units of the upstream pressure for 'wind'

  ! &problem
  character(16) :: problem = 'wind'      ! wind | loop | shocktube | alfven | decay
  integer :: axis = 1                    ! direction of the 1-D problems

  ! &wind   (flow along +x)
  real(8) :: n_cc = 5.d0, u_kms = 400.d0, te_ev = 10.d0, ti_ev = 10.d0
  real(8) :: b_nt(3) = (/0.d0, 0.d0, 5.d0/)
  real(8) :: ion_mass = 1.d0             ! mean mass per ion [m_p]

  ! &body
  logical :: body = .false.
  real(8) :: radius_km = 1737.4d0        ! only sets the time unit printed in the log
  real(8) :: rm_body = 0.05d0            ! U R / eta inside the body

  ! derived
  real(8) :: dx, p_wind = 1.d0, b_wind(3) = 0.d0, eta_body = 0.d0, eta_gas = 0.d0

contains

  subroutine read_config(file)
    character(*), intent(in) :: file
    integer :: lun, ios
    character(256) :: msg
    real(8), parameter :: mp = 1.67262192d-27, qe = 1.602176634d-19, mu0 = 1.25663706212d-6
    real(8) :: rho, u
    namelist /grid/ n, np, lo, xmax, bc_lo, bc_hi
    namelist /time/ tend, dtout, cfl, step_max, log_every, restart, outdir
    namelist /scheme/ limiter_type, flux_type, time_type, common_bn, gamma_gas, rho_min, p_min
    namelist /problem_type/ problem, axis
    namelist /wind/ n_cc, u_kms, te_ev, ti_ev, b_nt, ion_mass
    namelist /obstacle/ body, radius_km, rm_body

    open(newunit=lun, file=file, status='old', action='read', iostat=ios, iomsg=msg)
    if( ios /= 0 ) call fail('cannot open '//trim(file)//': '//trim(msg))
    read(lun, nml=grid, iostat=ios, iomsg=msg);         call check('grid');         rewind(lun)
    read(lun, nml=time, iostat=ios, iomsg=msg);         call check('time');         rewind(lun)
    read(lun, nml=scheme, iostat=ios, iomsg=msg);       call check('scheme');       rewind(lun)
    read(lun, nml=problem_type, iostat=ios, iomsg=msg); call check('problem_type'); rewind(lun)
    read(lun, nml=wind, iostat=ios, iomsg=msg);         call check('wind');         rewind(lun)
    read(lun, nml=obstacle, iostat=ios, iomsg=msg);     call check('obstacle')
    close(lun)

    dx = ( xmax - lo(1) ) / dble(n(1))
    if( dx <= 0.d0 ) call fail('xmax must be larger than lo(1)')
    if( any( (bc_lo == 'periodic') .neqv. (bc_hi == 'periodic') ) ) &
         call fail('periodic must be set on both sides of a direction')
    if( any(.not.valid(bc_lo)) .or. any(.not.valid(bc_hi)) ) &
         call fail('bc_lo/bc_hi: periodic, inflow or outflow')
    if( axis < 1 .or. axis > 3 ) call fail('axis: 1, 2 or 3')

    if( problem == 'wind' ) then
       rho    = n_cc * 1.d6 * ion_mass * mp
       u      = u_kms * 1.d3
       p_wind = n_cc * 1.d6 * ( te_ev + ti_ev ) * qe / ( rho * u**2 )
       b_wind = b_nt * 1.d-9 / sqrt( mu0 * rho * u**2 )
       p_min  = p_min * p_wind
    endif
    if( body .and. problem == 'wind' ) then
       if( rm_body <= 0.d0 ) call fail('rm_body must be positive')
       eta_body = 1.d0 / rm_body
    endif
    if( problem == 'decay' ) eta_body = 1.d0 / rm_body

  contains

    subroutine check(name)
      character(*), intent(in) :: name
      if( ios > 0 ) call fail('&'//name//': '//trim(msg))  ! ios < 0: group absent, defaults
    end subroutine check

    elemental logical function valid(s)
      character(*), intent(in) :: s
      valid = s == 'periodic' .or. s == 'inflow' .or. s == 'outflow'
    end function valid

  end subroutine read_config

  subroutine fail(msg)
    use mpi_f08, only : mpi_abort, mpi_comm_world
    character(*), intent(in) :: msg
    write(6,*) 'umbra: ', msg
    flush(6)
    call mpi_abort(mpi_comm_world, 1)
  end subroutine fail

end module config
