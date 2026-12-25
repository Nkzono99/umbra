!-----------------------------------------------------------------------
!  Run-time input (Fortran namelist) and the solar wind normalization.
!
!  Units of the simulation: length = body radius, density = upstream mass
!  density, velocity = upstream flow speed. Pressure and B^2 are in
!  rho U^2 (B is divided by sqrt(mu0 rho U^2)); time is R/U.
!-----------------------------------------------------------------------
module config
  use text, only : fail
  implicit none
  private :: fail

  ! &grid
  integer :: n(3)  = (/64, 64, 64/)      ! interior cells of the whole domain
  integer :: np(3) = 0                   ! ranks per direction (all 0: chosen automatically)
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
  real(8) :: rho_min = 0.d0, p_min = 0.d0 ! floors, both or none; p_min in units of the upstream pressure for 'wind'

  ! &problem_type
  character(16) :: problem = 'wind'      ! wind | loop | shocktube | alfven | decay
  integer :: axis = 1                    ! direction of the 1-D problems

  ! &wind   (flow along +x)
  real(8) :: n_cc = 5.d0, u_kms = 400.d0, te_ev = 10.d0, ti_ev = 10.d0
  real(8) :: b_nt(3) = (/0.d0, 0.d0, 5.d0/)
  real(8) :: ion_mass = 1.d0             ! mean mass per ion [m_p]

  ! &obstacle
  logical :: body = .false.
  real(8) :: radius_km = 1737.4d0        ! only sets the time unit printed in the log
  real(8) :: rm_body = 0.05d0            ! U R / eta inside the body

  ! derived
  real(8) :: dx, p_wind = 1.d0, b_wind(3) = 0.d0, eta_body = 0.d0
  logical :: all_solid = .false.         ! the body fills the domain: no plasma, only the diffusion of B

  character(12), parameter, private :: groups(6) = &
       (/'grid        ', 'time        ', 'scheme      ', 'problem_type', 'wind        ', 'obstacle    '/)

contains

  subroutine read_config(file)
    character(*), intent(in) :: file
    integer :: lun, ios
    character(256) :: msg
    logical :: given(size(groups))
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
    call find_groups();  rewind(lun)
    read(lun, nml=grid, iostat=ios, iomsg=msg);         call check('grid');         rewind(lun)
    read(lun, nml=time, iostat=ios, iomsg=msg);         call check('time');         rewind(lun)
    read(lun, nml=scheme, iostat=ios, iomsg=msg);       call check('scheme');       rewind(lun)
    read(lun, nml=problem_type, iostat=ios, iomsg=msg); call check('problem_type'); rewind(lun)
    read(lun, nml=wind, iostat=ios, iomsg=msg);         call check('wind');         rewind(lun)
    read(lun, nml=obstacle, iostat=ios, iomsg=msg);     call check('obstacle')
    close(lun)

    call need( all( n >= 1 ), 'n must be positive' )
    call need( xmax > lo(1), 'xmax must be larger than lo(1)' )
    dx = ( xmax - lo(1) ) / dble(n(1))
    call need( all( np == 0 ) .or. all( np > 0 ), 'np: the ranks in all three directions, or none' )
    if( all( np > 0 ) ) call need( all( np == 1 .or. n/np >= 2 ), 'np: a box needs two cells or more in every direction that is cut' )
    call need( cfl > 0.d0 .and. ( cfl <= 1.d0 .or. problem == 'decay' ), 'cfl must lie between 0 and 1' )
    call need( step_max >= 0, 'step_max must not be negative' )
    step_max = min( step_max, huge(step_max)-1 )       ! the loop counts one step more
    call need( log_every >= 1, 'log_every must be positive' )
    call need( restart >= 0, 'restart must not be negative' )
    call need( limiter_type >= 0 .and. limiter_type <= 4, 'limiter_type: 0 to 4' )
    call need( flux_type >= 0 .and. flux_type <= 4, 'flux_type: 0 to 4' )
    call need( time_type == 0 .or. time_type == 1, 'time_type: 0 or 1' )
    call need( gamma_gas > 1.d0, 'gamma_gas must be larger than 1' )
    call need( ( rho_min > 0.d0 .and. p_min > 0.d0 ) .or. ( rho_min == 0.d0 .and. p_min == 0.d0 ), &
         'rho_min and p_min: both positive, or both 0 for no floors' )
    if( any( (bc_lo == 'periodic') .neqv. (bc_hi == 'periodic') ) ) &
         call fail('periodic must be set on both sides of a direction')
    if( any(.not.valid(bc_lo)) .or. any(.not.valid(bc_hi)) ) &
         call fail('bc_lo/bc_hi: periodic, inflow or outflow')
    if( axis < 1 .or. axis > 3 ) call fail('axis: 1, 2 or 3')

    if( problem == 'wind' ) then
       call need( n_cc > 0.d0 .and. u_kms > 0.d0 .and. ion_mass > 0.d0 .and. te_ev+ti_ev > 0.d0, &
            'n_cc, u_kms, ion_mass and te_ev + ti_ev must be positive' )
       rho    = n_cc * 1.d6 * ion_mass * mp
       u      = u_kms * 1.d3
       p_wind = n_cc * 1.d6 * ( te_ev + ti_ev ) * qe / ( rho * u**2 )
       b_wind = b_nt * 1.d-9 / sqrt( mu0 * rho * u**2 )
       p_min  = p_min * p_wind
    endif
    all_solid = problem == 'decay'
    if( ( body .and. problem == 'wind' ) .or. all_solid ) then
       call need( rm_body > 0.d0, 'rm_body must be positive' )
       eta_body = 1.d0 / rm_body
    endif

  contains

    subroutine need(ok,what)
      logical, intent(in) :: ok
      character(*), intent(in) :: what
      if( .not. ok ) call fail(what)
    end subroutine need

    subroutine check(name)
      character(*), intent(in) :: name
      if( ios > 0 ) call fail('&'//name//': '//trim(msg))  ! ios < 0: group absent, defaults
    end subroutine check

    ! The reads above skip a group with another name without a word, a second one of the same name, one that begins
    ! behind another on the same line, and all text between the groups; without a / at the end of the file they may crash.
    subroutine find_groups()
      character(8192) :: text
      character(*), parameter :: blank = ' '//achar(9)//achar(13)
      character(1) :: quote
      character(32) :: name
      integer :: i, now, before                    ! now: the group we are in; before: the one that ended in this line
      given = .false.;  now = 0;  quote = ' '
      do
         read(lun,'(a)',iostat=ios) text
         if( ios /= 0 ) exit
         i = 0;  before = 0
         do while( i < len_trim(text) )
            i = i+1
            if( quote /= ' ' ) then
               if( text(i:i) == quote ) quote = ' '
            elseif( index( blank, text(i:i) ) > 0 ) then
               cycle
            elseif( text(i:i) == '!' ) then
               exit
            elseif( text(i:i) == '&' .and. before == 0 ) then
               name = name_at( text(i+1:) );  i = i+len_trim(name)
               if( now > 0 .and. name == 'end' ) then     ! an old way to write /
                  before = now;  now = 0;  cycle
               endif
               if( now > 0 ) call fail('&'//trim(groups(now))//': no / at its end')
               now = findloc( groups == name, .true., 1 )
               if( now == 0 ) call fail('unknown group &'//trim(name))
               if( given(now) ) call fail('&'//trim(name)//' is there twice')
               given(now) = .true.
            elseif( before > 0 ) then
               call fail('behind the end of &'//trim(groups(before))//', in the same line: '//trim(text(i:)))
            elseif( now == 0 ) then
               call fail('not in a group: '//trim(text(i:)))
            elseif( text(i:i) == '"' .or. text(i:i) == "'" ) then
               quote = text(i:i)
            elseif( text(i:i) == '/' ) then
               before = now;  now = 0
            endif
         enddo
      enddo
      if( now > 0 ) call fail('&'//trim(groups(now))//': no / at its end')
    end subroutine find_groups

    ! The name that the text begins with, in small letters.
    pure character(32) function name_at(text)
      character(*), intent(in) :: text
      character(*), parameter :: small = 'abcdefghijklmnopqrstuvwxyz_0123456789', large = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
      integer :: i, m
      name_at = ' '
      do i=1,min( len(text), len(name_at) )
         m = max( index( small, text(i:i) ), index( large, text(i:i) ) )
         if( m == 0 ) exit
         name_at(i:i) = small(m:m)
      enddo
    end function name_at

    elemental logical function valid(s)
      character(*), intent(in) :: s
      valid = s == 'periodic' .or. s == 'inflow' .or. s == 'outflow'
    end function valid

  end subroutine read_config

end module config
