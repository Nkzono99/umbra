!-----------------------------------------------------------------------
!  UMBRA: magnetohydrodynamics of a stellar wind around an absorbing body.
!
!  Derived from OpenMHD (S. Zenitani, https://github.com/zenitani/OpenMHD),
!  3D_basic/mainp.f90 at 5ac10be. GNU GPL version 3 or later, see LICENSE.
!  Modified 2026-12-23: run-time input, outer boundaries, body, diffusion.
!  Modified 2026-12-24: two ghost layers, row-wise fluxes (sweep.f90).
!
!  usage: umbra input.nml
!-----------------------------------------------------------------------
program umbra
  use umbra_param
  use config
  use parallel
  use boundary
  use body_mod
  use diffusion
  use problems
  use output
  use u2v_mod
  use set_dt_mod
  use sweep
  implicit none

  integer :: ix, jx, kx, sizes(3), nproc, step, n_output, nfloor
  real(8) :: t, dt, dt0, ch, t_output, t_rate, rho_added, wall0
  logical :: root
  character(256) :: arg
  real(8), allocatable :: x(:), y(:), z(:)
  real(8), allocatable, dimension(:,:,:,:) :: U, U1, V

  ! where the time goes, per rank
  integer, parameter :: c_flux = 1, c_prim = 2, c_ghost = 3, c_body = 4, c_wait = 5, c_file = 6
  character(10), parameter :: clock_name(6) = (/'fluxes    ','primitives','ghosts    ','body      ','dt, log   ','output    '/)
  real(8) :: clock(6) = 0.d0, clock0

  call mpi_init()
  call mpi_comm_size(mpi_comm_world, nproc)
  call get_command_argument(1, arg)
  if( len_trim(arg) == 0 ) call fail('usage: umbra input.nml')
  call read_config(arg)
  call set_param(gamma_gas, rho_min, p_min)

  sizes = np
  if( any( sizes <= 0 ) ) call choose_ranks(nproc,n,sizes)
  if( product(sizes) /= nproc ) call fail('np does not match the number of MPI ranks')
  if( any( mod(n,sizes) /= 0 ) ) call fail('n must be divisible by np')
  if( any( n/sizes < ng ) ) call fail('fewer cells per rank than ghost layers')
  ix = n(1)/sizes(1)+2*ng;  jx = n(2)/sizes(2)+2*ng;  kx = n(3)/sizes(3)+2*ng
  call parallel_init(sizes, bc_lo == 'periodic')
  root = myrank == 0

  x = cell_centres(1,ix);  y = cell_centres(2,jx);  z = cell_centres(3,kx)
  allocate( U(ix,jx,kx,var1), U1(ix,jx,kx,var1), V(ix,jx,kx,var2) )
  V = 0.d0;  U1 = 0.d0
  call sweep_init(ix,jx,limiter_type,flux_type,common_bn)

  call body_init(body,x,y,z,ix,jx,kx,p_wind)
  call initial_state(U,x,y,z,ix,jx,kx)
  if( problem /= 'decay' ) call body_reset(U,ix,jx,kx)
  call diffusion_init(ix,jx,kx)
  call fill_ghosts(U,ix,jx,kx)

  t = 0.d0;  nfloor = 0;  rho_added = 0.d0
  call u2v(U,V,ix,jx,kx,nfloor,rho_added)
  call new_dt()
  dt0 = dt   ! sets the output times, also after a restart
  if( root ) call print_header()

  if( restart == 0 ) then
     n_output = 0;  t_output = -dt0/3.d0
  else
     call read_snapshot(snapshot_name(restart),ix,jx,kx,t,U)
     call fill_ghosts(U,ix,jx,kx)
     n_output = restart+1;  t_output = -dt0/3.d0 + n_output*dtout
  endif
  t_rate = t;  nfloor = 0;  rho_added = 0.d0;  wall0 = mpi_wtime();  clock0 = wall0;  clock = 0.d0

  do step=1,step_max+1
     call u2v(U,V,ix,jx,kx,nfloor,rho_added)
     call lap(c_prim)
     if( dtout > 0.d0 .and. t >= t_output ) then   ! dtout = 0: no snapshots
        call write_snapshot(snapshot_name(n_output),ix,jx,kx,t,lo,dx,U,V)
        if( root ) write(6,'(a,i6,a,f12.5)') ' output ', n_output, '  t =', t
        n_output = n_output+1;  t_output = -dt0/3.d0 + n_output*dtout
        call lap(c_file)
     endif
     if( mod(step-1,log_every) == 0 .or. t >= tend ) call log_line()
     if( t >= tend .or. step > step_max ) exit

     call new_dt()
     call lap(c_wait)
     call damp_psi()

     ! two stages: U1 from U, then U from both
     if( time_type == 0 ) then
        call stage(U1,U,V,0.d0,1.d0,dt/dx,ch,dx,ix,jx,kx)
     else
        call stage(U1,U,V,0.d0,1.d0,0.5d0*dt/dx,ch,dx,ix,jx,kx)
     endif
     call lap(c_flux)
     call body_reset(U1,ix,jx,kx)
     call fill_ghosts(U1,ix,jx,kx)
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
     call fill_ghosts(U,ix,jx,kx)
     call lap(c_ghost)

     t = t+dt
  enddo

  if( root ) write(6,'(a,i9,a,f10.2,a,es10.3)') ' done: steps ', step-1, '  wall [s]', mpi_wtime()-wall0, &
       '  cell-steps/s/rank ', dble(product(n))*(step-1)/(mpi_wtime()-wall0)/nproc
  call print_clock()
  call mpi_finalize()

contains

  ! Cell centres of this rank with its ghost cells, the values written to the snapshots.
  function cell_centres(d,m) result(c)
    integer, intent(in) :: d, m
    real(8) :: c(m), g(0:n(d)+3)
    integer :: i0
    g(1:n(d)+2) = coordinates(n(d)+2,lo(d),dx)
    g(0) = g(1)-dx;  g(n(d)+3) = g(n(d)+2)+dx
    i0 = cart3d%coords(d)*(m-2*ng)
    c = g(i0:i0+m-1)
  end function cell_centres

  subroutine new_dt()
    real(8), parameter :: dtmin = 1.d-7
    ch = fastest(U,V,solid,ix,jx,kx)
    call lap(c_prim)
    call mpi_allreduce(mpi_in_place,ch,1,mpi_real8,mpi_max,cart3d%comm)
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
    call mpi_reduce(clock,mean,6,mpi_real8,mpi_sum,0,cart3d%comm)
    call mpi_reduce(clock,low, 6,mpi_real8,mpi_min,0,cart3d%comm)
    call mpi_reduce(clock,high,6,mpi_real8,mpi_max,0,cart3d%comm)
    all = sum(mean)/nproc/100.d0
    if( root ) write(6,'(a,6(2x,a,f5.1,a,f5.1,a,f5.1,a))') ' time [%], mean (least-most):', &
         ( trim(clock_name(i)), mean(i)/nproc/all, ' (', low(i)/all, '-', high(i)/all, ')', i=1,6 )
  end subroutine print_clock

  ! step, t, dt, density range of the plasma, floored cells and the mass they add per
  ! unit time since the last line, absorbed mass per unit time (both / (rho U pi R^2))
  subroutine log_line()
    real(8) :: s(3), rmin, area
    rmin = minval( U(ng+1:ix-ng,ng+1:jx-ng,ng+1:kx-ng,ro), mask=.not.solid(ng+1:ix-ng,ng+1:jx-ng,ng+1:kx-ng) )
    s = (/ dble(nfloor), rho_added*dx**3/max(t-t_rate,1.d-30), absorbed /)
    call mpi_allreduce(mpi_in_place,s,3,mpi_real8,mpi_sum,cart3d%comm)
    call mpi_allreduce(mpi_in_place,rmin,1,mpi_real8,mpi_min,cart3d%comm)
    area = 4.d0*atan(1.d0)
    if( root ) then
       write(6,'(a,i8,a,f11.5,a,es10.3,a,es9.2,a,i9,a,es9.2,a,f8.5,a,i4)') ' step', step-1, ' t', t, ' dt', dt, &
            ' rho_min', rmin, ' floored', nint(s(1)), ' added', s(2)/area, ' absorbed', s(3)/area, ' sts', stages
       flush(6)
    endif
    nfloor = 0;  rho_added = 0.d0;  t_rate = t
  end subroutine log_line

  subroutine print_header()
    write(6,'(a)') ' UMBRA (derived from OpenMHD; GPLv3)'
    write(6,'(a,3i6,a,3i4,a,es11.4)') ' cells', n, '   ranks', sizes, '   dx', dx
    write(6,'(4a)') ' problem ', trim(problem), '   output in ', trim(outdir)
    if( problem == 'wind' ) then
       write(6,'(a,3f9.5,a,f9.5)') ' upstream B/sqrt(mu0 rho U^2)', b_wind, '   p/(rho U^2)', p_wind
       write(6,'(a,f7.2,a,f7.2,a,f8.3)') ' Mach numbers: sonic', 1.d0/sqrt(gamma*p_wind), &
            '  Alfven', 1.d0/sqrt(max(sum(b_wind**2),1.d-30)), '   time unit R/U [s]', radius_km/u_kms
    endif
    if( eta_body > 0.d0 ) write(6,'(a,es10.3)') ' eta/(U R) inside the body', eta_body
  end subroutine print_header

  character(256) function snapshot_name(m)
    integer, intent(in) :: m
    write(snapshot_name,'(2a,i5.5,a)') trim(outdir), '/field-', m, '.dat'
  end function snapshot_name

  ! The factorization of nproc that divides n and has the smallest block surface.
  subroutine choose_ranks(nproc,n,s)
    integer, intent(in)  :: nproc, n(3)
    integer, intent(out) :: s(3)
    integer :: a, b, c
    real(8) :: best, e(3)
    best = huge(1.d0);  s = 0
    do a=1,nproc
       if( mod(nproc,a) /= 0 .or. mod(n(1),a) /= 0 .or. n(1)/a < ng ) cycle
       do b=1,nproc/a
          if( mod(nproc/a,b) /= 0 .or. mod(n(2),b) /= 0 .or. n(2)/b < ng ) cycle
          c = nproc/a/b
          if( mod(n(3),c) /= 0 .or. n(3)/c < ng ) cycle
          e = dble(n)/(/a,b,c/)
          if( e(1)*e(2)+e(2)*e(3)+e(3)*e(1) < best ) then
             best = e(1)*e(2)+e(2)*e(3)+e(3)*e(1);  s = (/a,b,c/)
          endif
       enddo
    enddo
    if( s(1) == 0 ) call fail('no decomposition of n fits this number of ranks')
  end subroutine choose_ranks

end program umbra
