!-----------------------------------------------------------------------
!  UMBRA: magnetohydrodynamics of a stellar wind around an absorbing body.
!
!  Derived from OpenMHD (S. Zenitani, https://github.com/zenitani/OpenMHD),
!  3D_basic/mainp.f90 at 5ac10be. GNU GPL version 3 or later, see LICENSE.
!  Modified 2026-12-23: run-time input, outer boundaries, body, diffusion.
!  Modified 2026-12-24: two ghost layers, row-wise fluxes (sweep.f90).
!  Modified 2026-12-24: boxes of any size, cut by the work in them (boxes.f90).
!
!  usage: umbra input.nml
!-----------------------------------------------------------------------
program umbra
  use umbra_param
  use text
  use config
  use parallel
  use boxes
  use boundary
  use body_mod
  use diffusion
  use problems
  use output
  use u2v_mod
  use set_dt_mod
  use sweep
  implicit none

  integer :: ix, jx, kx, m(3), step, n_output, nfloor
  real(8) :: t, dt, dt0, ch, t_output, t_rate, rho_added, wall0
  logical :: root, snapshot, busy   ! busy: a rank still writes a snapshot
  character(256) :: arg, line   ! line: of the standard output
  real(8), allocatable :: x(:), y(:), z(:)
  real(8), allocatable, dimension(:,:,:,:) :: U, U1, V

  ! where the time goes, per rank
  integer, parameter :: c_flux = 1, c_prim = 2, c_ghost = 3, c_body = 4, c_wait = 5, c_file = 6
  character(10), parameter :: clock_name(6) = (/'fluxes    ','primitives','ghosts    ','body      ','dt, log   ','output    '/)
  real(8) :: clock(6) = 0.d0, clock0

  call parallel_init()
  root = myrank == 0
  call get_command_argument(1, arg)
  if( len_trim(arg) == 0 ) call fail('usage: umbra input.nml')
  call read_config(arg)
  call set_param(gamma_gas, rho_min, p_min)

  call divide_domain()
  call boundary_init()
  m = b2(:,myrank)-b1(:,myrank)+1 + 2*ng
  ix = m(1);  jx = m(2);  kx = m(3)

  x = my_centres(1);  y = my_centres(2);  z = my_centres(3)
  allocate( U(ix,jx,kx,var1), U1(ix,jx,kx,var1), V(ix,jx,kx,var2) )
  V = 0.d0
  call sweep_init(ix,jx,limiter_type,flux_type,common_bn)

  call body_init(body,x,y,z,ix,jx,kx,p_wind)
  call initial_state(U,x,y,z,ix,jx,kx)
  if( problem /= 'decay' ) call body_reset(U,ix,jx,kx)
  call diffusion_init(ix,jx,kx)
  call fill_ghosts(U,ix,jx,kx,edges=.true.)
  U1 = U   ! u2v wants a state in every ghost cell

  t = 0.d0;  nfloor = 0;  rho_added = 0.d0
  call u2v(U,V,ix,jx,kx,nfloor,rho_added)
  call new_dt()
  dt0 = dt   ! sets the output times, also after a restart
  if( root ) call print_header()

  if( restart == 0 ) then
     n_output = 0;  t_output = -dt0/3.d0
  else
     call read_snapshot(snapshot_name(restart),ix,jx,kx,t,U)
     call fill_ghosts(U,ix,jx,kx,edges=.true.)
     n_output = restart+1;  t_output = -dt0/3.d0 + n_output*dtout
  endif
  t_rate = t;  nfloor = 0;  rho_added = 0.d0;  wall0 = mpi_wtime();  clock0 = wall0;  clock = 0.d0

  snapshot = dtout > 0.d0 .and. t >= t_output
  do step=1,step_max+1
     call u2v(U,V,ix,jx,kx,nfloor,rho_added)
     call lap(c_prim)
     if( snapshot ) then
        write(line,'(a,i6,a,f12.5)') ' output ', n_output, '  t =', t
        call write_snapshot(snapshot_name(n_output),line,ix,jx,kx,t,lo,dx,U,V)
        n_output = n_output+1;  t_output = -dt0/3.d0 + n_output*dtout
        call lap(c_file)
     endif
     if( mod(step-1,log_every) == 0 .or. t >= tend ) call log_line()
     if( t >= tend .or. step > step_max ) exit

     call new_dt()
     call lap(c_wait)
     if( writing .and. .not. busy ) call end_snapshot()
     call lap(c_file)
     call damp_psi()

     ! two stages: U1 from U, then U from both
     if( time_type == 0 ) then
        call stage(U1,U,V,0.d0,1.d0,dt/dx,ch,dx,ix,jx,kx)
     else
        call stage(U1,U,V,0.d0,1.d0,0.5d0*dt/dx,ch,dx,ix,jx,kx)
     endif
     call lap(c_flux)
     call body_reset(U1,ix,jx,kx)
     call fill_ghosts(U1,ix,jx,kx,edges=.false.)
     call lap(c_ghost)
     call u2v(U1,V,ix,jx,kx,nfloor,rho_added)
     call lap(c_prim)
     if( time_type == 0 ) then
        call stage(U,U1,V,0.5d0,0.5d0,0.5d0*dt/dx,ch,dx,ix,jx,kx)
     else
        call stage(U,U1,V,1.d0,0.d0,dt/dx,ch,dx,ix,jx,kx)
     endif
     call damp_psi()
     call lap(c_flux)
     call body_reset(U,ix,jx,kx)
     call diffuse(U,eta_body,dt,dx,ix,jx,kx)
     call lap(c_body)
     t = t+dt
     snapshot = dtout > 0.d0 .and. t >= t_output   ! dtout = 0: no snapshots
     call fill_ghosts(U,ix,jx,kx,edges=snapshot)
     call lap(c_ghost)
  enddo
  call end_snapshot()
  call lap(c_file)

  if( root ) then
     write(line,'(a,i9,a,f10.2,a,es10.3)') ' done: steps ', step-1, '  wall [s]', mpi_wtime()-wall0, &
          '  cell-steps/s/rank ', dble(product(n))*(step-1)/(mpi_wtime()-wall0)/nproc
     call say(line)
  endif
  call print_clock()
  call finish_text()
  call mpi_finalize()

contains

  ! Cell centres i1:i2 in direction d, the values written to the snapshots; from -1 to n+2.
  function centres(d,i1,i2) result(c)
    integer, intent(in) :: d, i1, i2
    real(8) :: c(i1:i2), g(-1:n(d)+2)
    g(0:n(d)+1) = coordinates(n(d)+2,lo(d),dx)
    g(-1) = g(0)-dx;  g(n(d)+2) = g(n(d)+1)+dx
    c = g(i1:i2)
  end function centres

  ! Where the body is, and with that the boxes of all ranks.
  subroutine divide_domain()
    logical, allocatable :: inside(:,:,:)
    real(8), allocatable :: xg(:), yg(:), zg(:)
    real(8) :: near(3)
    integer :: g1(3), g2(3), j, k, s
    allocate( xg(-1:n(1)+2), yg(-1:n(2)+2), zg(-1:n(3)+2) )
    xg = centres(1,-1,n(1)+2);  yg = centres(2,-1,n(2)+2);  zg = centres(3,-1,n(3)+2)
    g1 = 1;  g2 = 0;  s = 0
    if( problem == 'decay' ) then                ! solid everywhere
       g1 = 0;  g2 = n+1
       s = stages_for(cfl*dx,eta_body,dx)
    elseif( body ) then
       near = (/ minval(xg**2), minval(yg**2), minval(zg**2) /)
       call extent(xg,near(2)+near(3),g1(1),g2(1))
       call extent(yg,near(3)+near(1),g1(2),g2(2))
       call extent(zg,near(1)+near(2),g1(3),g2(3))
       if( all( g1 <= g2 ) ) then
          if( any( .not.( bc_lo == 'periodic' ) .and. ( g1 < 3 .or. g2 > n-2 ) ) ) &
               call fail('the body needs two cells of plasma between it and the outer boundaries')
          g1 = max( g1-2, 0 );  g2 = min( g2+2, n+1 )
          ! waves in the thin wake are faster than in the wind: dt falls to about 0.4 of that at the start
          s = stages_for(0.4d0*cfl*dx/(1.d0+sqrt(gamma*p_wind+sum(b_wind**2))),eta_body,dx)
       endif
    endif
    allocate( inside(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3)) )
    if( root ) then
       do k=g1(3),g2(3); do j=g1(2),g2(2)
          inside(:,j,k) = in_body(xg(g1(1):g2(1)),yg(j),zg(k)) .or. problem == 'decay'
       enddo; enddo
    endif
    call make_boxes(inside,g1,g2,s)
  end subroutine divide_domain

  ! First and last cell in one direction that has solid cells; rest: the least of the other two squares.
  subroutine extent(c,rest,first,last)
    real(8), intent(in) :: c(-1:), rest
    integer, intent(out) :: first, last
    integer :: i
    first = 1;  last = 0
    do i=1,ubound(c,1)-2
       if( c(i)**2 + rest >= 1.d0 + 1.d-12 ) cycle   ! round-off may only make the box larger
       if( last == 0 ) first = i
       last = i
    enddo
  end subroutine extent

  function my_centres(d) result(c)
    integer, intent(in) :: d
    real(8), allocatable :: c(:)
    c = centres(d,b1(d,myrank)-ng,b2(d,myrank)+ng)
  end function my_centres

  subroutine new_dt()
    real(8), parameter :: dtmin = 1.d-7
    real(8) :: s(2)
    s = (/ fastest(U,V,solid,ix,jx,kx), dble(file_busy()) /)
    call lap(c_prim)
    call mpi_allreduce(mpi_in_place,s,2,mpi_real8,mpi_max,mpi_comm_world)
    ch = s(1);  busy = s(2) > 0.d0
    dt = cfl*dx/ch
    if( problem == 'decay' ) then   ! no waves in a box of solid cells
       dt = cfl*dx;  ch = 1.d0
    elseif( dt < dtmin ) then
       call fail('the time step fell below 1e-7')
    endif
  end subroutine new_dt

  ! Damping of the GLM potential over half a step, with c_r = c_p^2/c_h = 0.2 (Dedner et al. 2002, p.657, 661).
  subroutine damp_psi()
    real(8) :: f
    f = exp( -0.5d0*dt*ch/0.2d0 )
    U(:,:,:,ps) = f*U(:,:,:,ps)
  end subroutine damp_psi

  subroutine lap(c)
    integer, intent(in) :: c
    real(8) :: now
    now = mpi_wtime()
    clock(c) = clock(c) + now-clock0;  clock0 = now
  end subroutine lap

  ! Shares of the wall time: mean over the ranks, and the least and the most of any rank.
  subroutine print_clock()
    real(8) :: mean(6), low(6), high(6), all
    integer :: i
    call mpi_reduce(clock,mean,6,mpi_real8,mpi_sum,0,mpi_comm_world)
    call mpi_reduce(clock,low, 6,mpi_real8,mpi_min,0,mpi_comm_world)
    call mpi_reduce(clock,high,6,mpi_real8,mpi_max,0,mpi_comm_world)
    if( .not. root ) return
    all = sum(mean)/nproc/100.d0
    write(line,'(a,6(2x,a,f5.1,a,f5.1,a,f5.1,a))') ' time [%], mean (least-most):', &
         ( trim(clock_name(i)), mean(i)/nproc/all, ' (', low(i)/all, '-', high(i)/all, ')', i=1,6 )
    call say(line)
  end subroutine print_clock

  ! step, t, dt, density range of the plasma, floored cells and the mass they add per
  ! unit time since the last line, absorbed mass per unit time (both / (rho U pi R^2))
  subroutine log_line()
    real(8) :: s(3), rmin, area
    rmin = minval( U(ng+1:ix-ng,ng+1:jx-ng,ng+1:kx-ng,ro), mask=.not.solid(ng+1:ix-ng,ng+1:jx-ng,ng+1:kx-ng) )
    s = (/ dble(nfloor), rho_added*dx**3/max(t-t_rate,1.d-30), absorbed /)
    call mpi_allreduce(mpi_in_place,s,3,mpi_real8,mpi_sum,mpi_comm_world)
    call mpi_allreduce(mpi_in_place,rmin,1,mpi_real8,mpi_min,mpi_comm_world)
    area = 4.d0*atan(1.d0)
    if( root ) then
       write(line,'(a,i8,a,f11.5,a,es10.3,a,es9.2,a,i9,a,es9.2,a,f8.5,a,i4)') ' step', step-1, ' t', t, ' dt', dt, &
            ' rho_min', rmin, ' floored', nint(s(1)), ' added', s(2)/area, ' absorbed', s(3)/area, ' sts', stages
       call say(line)
    endif
    nfloor = 0;  rho_added = 0.d0;  t_rate = t
  end subroutine log_line

  subroutine print_header()
    integer :: cells_of(0:nproc-1)
    cells_of = product( b2-b1+1, 1 )
    call say(' UMBRA (derived from OpenMHD; GPLv3)')
    write(line,'(a,3i6,a,es11.4)') ' cells', n, '   dx', dx
    call say(line)
    write(line,'(a,i6,a,i9,a,i9,a,i5)') ' ranks', nproc, '   cells of a rank', minval(cells_of), ' -', maxval(cells_of), &
         '   ranks for the diffusion', crew
    call say(line)
    call say(' problem '//trim(problem)//'   output in '//trim(outdir))
    if( problem == 'wind' ) then
       write(line,'(a,3f9.5,a,f9.5)') ' upstream B/sqrt(mu0 rho U^2)', b_wind, '   p/(rho U^2)', p_wind
       call say(line)
       write(line,'(a,f7.2,a,f7.2,a,f8.3)') ' Mach numbers: sonic', 1.d0/sqrt(gamma*p_wind), &
            '  Alfven', 1.d0/sqrt(max(sum(b_wind**2),1.d-30)), '   time unit R/U [s]', radius_km/u_kms
       call say(line)
    endif
    write(line,'(a,es10.3)') ' eta/(U R) inside the body', eta_body
    if( eta_body > 0.d0 ) call say(line)
  end subroutine print_header

  character(256) function snapshot_name(m)
    integer, intent(in) :: m
    write(snapshot_name,'(2a,i5.5,a)') trim(outdir), '/field-', m, '.dat'
  end function snapshot_name

end program umbra
