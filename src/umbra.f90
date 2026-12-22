!-----------------------------------------------------------------------
!  UMBRA: magnetohydrodynamics of a stellar wind around an absorbing body.
!
!  Derived from OpenMHD (S. Zenitani, https://github.com/zenitani/OpenMHD),
!  3D_basic/mainp.f90 at 5ac10be. GNU GPL version 3 or later, see LICENSE.
!  Modified 2026-12-23: run-time input, outer boundaries, body, diffusion.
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
  use limiter_mod
  use flux_solver_mod
  use rk_mod
  use glm_ss2_mod
  implicit none

  integer :: ix, jx, kx, sizes(3), nproc, step, n_output, nfloor
  real(8) :: t, dt, dt0, ch, t_output, t_rate, rho_added, wall0
  logical :: root
  character(256) :: arg
  real(8), allocatable :: x(:), y(:), z(:), g(:)
  real(8), allocatable, dimension(:,:,:,:) :: U, U1, V, VL, VR, F, GG, H
  type(mpi_request) :: req(2)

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
  ix = n(1)/sizes(1)+2;  jx = n(2)/sizes(2)+2;  kx = n(3)/sizes(3)+2
  call parallel_init(sizes, bc_lo == 'periodic', ix, jx, kx)
  call boundary_init(ix,jx,kx)
  root = ranks%myrank == 0

  allocate( x(ix), y(jx), z(kx) )
  g = coordinates(n(1)+2,lo(1),dx);  x = g( cart3d%coords(1)*(ix-2)+1 : cart3d%coords(1)*(ix-2)+ix )
  g = coordinates(n(2)+2,lo(2),dx);  y = g( cart3d%coords(2)*(jx-2)+1 : cart3d%coords(2)*(jx-2)+jx )
  g = coordinates(n(3)+2,lo(3),dx);  z = g( cart3d%coords(3)*(kx-2)+1 : cart3d%coords(3)*(kx-2)+kx )
  allocate( U(ix,jx,kx,var1), U1(ix,jx,kx,var1), V(ix,jx,kx,var2), VL(ix,jx,kx,var1), VR(ix,jx,kx,var1) )
  allocate( F(ix,jx,kx,var1), GG(ix,jx,kx,var1), H(ix,jx,kx,var1) )
  V = 0.d0;  VL = 0.d0;  VR = 0.d0;  U1 = 0.d0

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
     n_output = restart+1;  t_output = -dt0/3.d0 + n_output*dtout
  endif
  t_rate = t;  nfloor = 0;  rho_added = 0.d0;  wall0 = mpi_wtime()

  do step=1,step_max+1
     call u2v(U,V,ix,jx,kx,nfloor,rho_added)
     if( t >= t_output ) then
        call write_snapshot(snapshot_name(n_output),ix,jx,kx,t,lo,dx,U,V)
        if( root ) write(6,'(a,i6,a,f12.5)') ' output ', n_output, '  t =', t
        n_output = n_output+1;  t_output = -dt0/3.d0 + n_output*dtout
     endif
     if( mod(step-1,log_every) == 0 .or. t >= tend ) call log_line()
     if( t >= tend .or. step > step_max ) exit

     call new_dt()
     call glm_ss2(U,ch,dt,ix,jx,kx)

     call fluxes(U)
     if( time_type == 0 ) then
        call rk_tvd21(U,U1,F,GG,H,dt,dx,ix,jx,kx)
     else
        call rk_std21(U,U1,F,GG,H,dt,dx,ix,jx,kx)
     endif
     call body_reset(U1,ix,jx,kx)
     call fill_ghosts(U1,ix,jx,kx)
     call u2v(U1,V,ix,jx,kx,nfloor,rho_added)

     call fluxes(U1)
     if( time_type == 0 ) then
        call rk_tvd22(U,U1,F,GG,H,dt,dx,ix,jx,kx)
     else
        call rk_std22(U,F,GG,H,dt,dx,ix,jx,kx)
     endif
     call body_reset(U,ix,jx,kx)
     call fill_ghosts(U,ix,jx,kx)
     call glm_ss2(U,ch,dt,ix,jx,kx)
     call diffuse(U,eta_body,dt,dx,ix,jx,kx)

     t = t+dt
  enddo

  if( root ) write(6,'(a,i9,a,f10.2,a,es10.3)') ' done: steps ', step-1, '  wall [s]', mpi_wtime()-wall0, &
       '  cell-steps/s/rank ', dble(product(n))*(step-1)/(mpi_wtime()-wall0)/nproc
  call parallel_finalize()
  call mpi_finalize()

contains

  ! Interpolation and numerical fluxes in the three directions; V belongs to W.
  subroutine fluxes(W)
    real(8), intent(in) :: W(ix,jx,kx,var1)
    absorbed = 0.d0
    call flux_1d(F, W,1)
    call flux_1d(GG,W,2)
    call flux_1d(H, W,3)
  end subroutine fluxes

  subroutine flux_1d(Fd,W,dir)
    real(8), intent(out) :: Fd(ix,jx,kx,var1)
    real(8), intent(in)  :: W(ix,jx,kx,var1)
    integer, intent(in)  :: dir
    integer :: m
    do m=vx,pr
       call limiter(V(:,:,:,m),VL(:,:,:,m),VR(:,:,:,m),ix,jx,kx,dir,limiter_type)
    enddo
    do m=ro,ps
       call limiter(W(:,:,:,m),VL(:,:,:,m),VR(:,:,:,m),ix,jx,kx,dir,limiter_type)
    enddo
    call body_states(W,V,VL,VR,ix,jx,kx,dir)
    call parallel_exchange2(VL,VR,ix,jx,kx,dir)
    if( common_bn ) call glm_face(VL,VR,ch,ix,jx,kx,dir)
    call flux_solver(Fd,VL,VR,ch,ix,jx,kx,dir,flux_type)
    call body_flux(Fd,W,V,ix,jx,kx,dir,dx)
  end subroutine flux_1d

  subroutine new_dt()
    call set_dt(U,V,solid,ch,dt,dx,cfl,ix,jx,kx)
    call mpi_iallreduce(mpi_in_place,ch,1,mpi_real8,mpi_max,cart3d%comm,req(1))
    call mpi_iallreduce(mpi_in_place,dt,1,mpi_real8,mpi_min,cart3d%comm,req(2))
    call mpi_waitall(2,req,mpi_statuses_ignore)
    if( problem == 'decay' ) then   ! no waves in a box of solid cells
       dt = cfl*dx;  ch = 1.d0
    endif
  end subroutine new_dt

  ! step, t, dt, density range of the plasma, floored cells and the mass they add per
  ! unit time since the last line, absorbed mass per unit time (both / (rho U pi R^2))
  subroutine log_line()
    real(8) :: s(3), rmin, area
    rmin = minval( U(2:ix-1,2:jx-1,2:kx-1,ro), mask=.not.solid(2:ix-1,2:jx-1,2:kx-1) )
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
       if( mod(nproc,a) /= 0 .or. mod(n(1),a) /= 0 ) cycle
       do b=1,nproc/a
          if( mod(nproc/a,b) /= 0 .or. mod(n(2),b) /= 0 ) cycle
          c = nproc/a/b
          if( mod(n(3),c) /= 0 ) cycle
          e = dble(n)/(/a,b,c/)
          if( e(1)*e(2)+e(2)*e(3)+e(3)*e(1) < best ) then
             best = e(1)*e(2)+e(2)*e(3)+e(3)*e(1);  s = (/a,b,c/)
          endif
       enddo
    enddo
    if( s(1) == 0 ) call fail('no decomposition of n fits this number of ranks')
  end subroutine choose_ranks

end program umbra
