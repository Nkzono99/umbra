!-----------------------------------------------------------------------
!  Which cells every rank computes.
!
!  A step has two kinds of work: the plasma everywhere and the diffusion
!  of B in the body, many short stages that only start when the plasma
!  around the body is done. The ranks wait for each other in between, so
!  an equal sum of work is not enough. The two kinds have boxes of their
!  own, and a group of ranks around the body (the crew) gets smaller
!  boxes for the plasma: it does the diffusion while the others are still
!  busy with the second half of their step.
!
!  Boxes come from cutting in two, again and again (bisection.f90). The
!  cuts and the size of the crew are the ones with the shortest step by a
!  simple count of the work. The result of the simulation does not depend
!  on them.
!-----------------------------------------------------------------------
module boxes
  use config, only : n, np, bc_lo
  use text, only : fail
  use parallel
  use bisection
  implicit none
  integer, allocatable :: box1(:,:), box2(:,:)   ! first and last cell of every rank: plasma (3,0:nproc-1)
  integer, allocatable :: dbox1(:,:), dbox2(:,:) ! the same for the diffusion; dbox1 > dbox2: none
  integer :: core1(3) = 1, core2(3) = 0          ! the cells the diffusion changes lie in this box
  integer :: crew = 0                            ! ranks that share the diffusion
  real(8) :: step_time                           ! the estimate for these boxes, in ns (rank 0)
  logical :: periodic(3)

  ! Time in ns, measured on all cores of a Xeon Max 9480 (2026-12). Only the ratios matter.
  real(8), parameter, private :: per_cell  = 210.d0   ! a cell of the plasma in a step
  real(8), parameter, private :: per_long  = 0.6d0    ! the same, for every cell of its row: rows that leave the cache
  real(8), parameter, private :: per_plane = 0.0033d0 ! the same, for every cell of its x-y plane
  real(8), parameter, private :: per_xface = 1470.d0  ! a cell on the two sides of a box across x: ghost cells, short loops
  real(8), parameter, private :: per_face  = 250.d0   ! a cell on the other four sides
  real(8), parameter, private :: per_solid = -165.d0  ! a cell inside the body: no Riemann problems
  real(8), parameter, private :: per_diff  = 20.d0    ! a cell in one stage of the diffusion
  real(8), parameter, private :: per_dface = 10.d0    ! a cell on the surface of a box in one stage
  real(8), parameter, private :: per_stage = 40.d3    ! the messages of one stage, up to 18 each way
  real(8), parameter, private :: wait      = 0.05d0   ! part of the step lost when all ranks wait for each other once more
  integer, parameter, private :: rounds = 10          ! of cutting again with other shares

  type(counter), private :: solids, changed           ! cells inside the body; those the diffusion changes

contains

  !---------------------------------------------------------------------
  !  solid: over the box g1:g2 around the body, with two cells to spare
  !  (used on rank 0 only). stages: of the diffusion in a step (0: none).
  !---------------------------------------------------------------------
  subroutine make_boxes(solid,g1,g2,stages)
    integer, intent(in) :: g1(3), g2(3), stages
    logical, intent(in) :: solid(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3))
    allocate( box1(3,0:nproc-1), box2(3,0:nproc-1), dbox1(3,0:nproc-1), dbox2(3,0:nproc-1) )
    periodic = bc_lo == 'periodic'
    dbox1 = 1;  dbox2 = 0
    if( stages > 0 ) then
       core1 = max( g1+1, 1 );  core2 = min( g2-1, n )
    endif
    if( myrank == 0 ) then
       call choose(solid,g1,g2,stages)
       call check()
    endif
    call mpi_bcast(box1,3*nproc,mpi_integer,0,mpi_comm_world)
    call mpi_bcast(box2,3*nproc,mpi_integer,0,mpi_comm_world)
    call mpi_bcast(dbox1,3*nproc,mpi_integer,0,mpi_comm_world)
    call mpi_bcast(dbox2,3*nproc,mpi_integer,0,mpi_comm_world)
    call mpi_bcast(crew,1,mpi_integer,0,mpi_comm_world)
  end subroutine make_boxes

  ! Tries equal blocks, cuts by the work and cuts with a crew; consider() keeps the boxes with the shortest step.
  subroutine choose(solid,g1,g2,stages)
    integer, intent(in) :: g1(3), g2(3), stages
    logical, intent(in) :: solid(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3))
    integer, dimension(3,0:nproc-1) :: p1, p2, q1, q2    ! boxes on trial: plasma, diffusion
    real(8), dimension(0:nproc-1) :: share, time         ! of every rank: its part of the work; the time that takes
    real(8) :: shape(3)                                  ! the best box of the average size
    integer, parameter :: orders(3,6) = reshape( (/1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1/), (/3,6/) )
    integer :: best_order                                ! of the directions, the best with a crew (0: none), and its load
    real(8) :: best_load
    logical :: ok

    if( stages > 0 ) call mark_cells()
    step_time = huge(1.d0)
    shape = best_box( product(dble(n))/nproc )
    call equal_blocks()
    if( all( np > 0 ) ) return
    call cuts_for_all()
    if( stages > 0 .and. nproc > 1 .and. .not. any( periodic ) ) call cuts_with_crew()
    if( step_time == huge(1.d0) ) call fail('no way to give every rank a box: too many ranks for these cells')

  contains

    ! The diffusion changes B in the body and in the cells next to it.
    subroutine mark_cells()
      logical :: near(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3))
      integer :: i, j, k
      near = solid
      do k=g1(3)+1,g2(3)-1; do j=g1(2)+1,g2(2)-1; do i=g1(1)+1,g2(1)-1
         near(i,j,k) = solid(i,j,k) .or. solid(i-1,j,k) .or. solid(i+1,j,k) .or. solid(i,j-1,k) &
                       .or. solid(i,j+1,k) .or. solid(i,j,k-1) .or. solid(i,j,k+1)
      enddo; enddo; enddo
      call count_cells(solids,solid,g1,g2)
      call count_cells(changed,near,g1,g2)
    end subroutine mark_cells

    ! The same block for every rank, or nearly so: np of the input, or the fastest that divides the domain.
    subroutine equal_blocks()
      integer :: m, sizes(3), c(3)
      sizes = np
      if( all( np > 0 ) .and. product(np) /= nproc ) call fail('np does not match the number of MPI ranks')
      if( any( np <= 0 ) ) call factorize(sizes)
      if( any( sizes <= 0 ) ) return
      do m=0,nproc-1
         c = (/ m/(sizes(2)*sizes(3)), mod(m/sizes(3),sizes(2)), mod(m,sizes(3)) /)
         p1(:,m) = int( int(n,8)*c/sizes ) + 1;  p2(:,m) = int( int(n,8)*(c+1)/sizes )
      enddo
      call consider(0,nproc)
    end subroutine equal_blocks

    ! Boxes with the same time for every rank, all of which share the diffusion.
    subroutine cuts_for_all()
      integer :: m
      ok = .true.;  share = 1.d0
      do m=1,rounds
         call cut(solids,per_solid,per_cell,shape,share,(/1,1,1/),n,0,nproc,p1,p2,ok)
         if( .not. ok ) exit
         call consider(0,nproc)
         call adjust_shares()
      enddo
    end subroutine cuts_for_all

    ! Six orders of the slabs around the body and 61 loads of the ranks in them, then the best of these in detail.
    subroutine cuts_with_crew()
      integer :: o, m
      real(8) :: load
      share = 1.d0;  best_order = 0;  best_load = 0.d0
      do o=1,6
         do m=0,60
            call with_crew( o, plasma_time(shape)*( 1.d0 + 0.01d0*m ) )
         enddo
      enddo
      if( best_order == 0 ) return
      o = best_order;  load = best_load
      do m=1,rounds
         call with_crew( o, load )
         if( .not. ok ) exit
         call adjust_shares()
      enddo
    end subroutine cuts_with_crew

    ! Less for the boxes that take longer than their cells tell.
    subroutine adjust_shares()
      share = share*sum(time)/( nproc*time )
    end subroutine adjust_shares

    ! Slabs of boxes around the body, the last ranks around it as the crew. load: the time of a rank away from the body.
    subroutine with_crew(o,load)
      integer, intent(in) :: o
      real(8), intent(in) :: load
      integer :: c1(3), c2(3), nc
      real(8) :: before
      before = step_time
      call peel(orders(:,o),load,shape,share,p1,p2,c1,c2,nc,ok)
      if( ok ) call cut(solids,per_solid,per_cell,shape,share,c1,c2,nproc-nc,nc,p1,p2,ok)
      if( ok ) call consider(nproc-nc,nc)
      if( step_time < before ) then
         best_order = o;  best_load = load
      endif
    end subroutine with_crew

    ! Keep the boxes p1:p2 with the diffusion on nc ranks from r0 on, if they make a shorter step.
    subroutine consider(r0,nc)
      integer, intent(in) :: r0, nc
      integer :: r, g
      real(8) :: most, most_crew, diff, step, e(3), even(0:nproc-1)
      logical :: ok
      do r=0,nproc-1
         e = p2(:,r)-p1(:,r)+1
         time(r) = plasma_time(e) + per_solid*marked(solids,p1(:,r),p2(:,r))
      enddo
      most = maxval( time );  most_crew = maxval( time(r0:r0+nc-1) );  diff = 0.d0
      q1 = 1;  q2 = 0;  g = 0
      if( stages > 0 ) then
         even = 1.d0
         g = max( 1, min( nc, marked(changed,core1,core2)/200 ) )
         do
            ok = .true.
            call cut(changed,1.d0,0.d0,(/2.d0,1.d0,1.d0/),even,core1,core2,r0,g,q1,q2,ok)
            if( ok ) exit
            q1 = 1;  q2 = 0;  g = g/2             ! too thin for so many
         enddo
         do r=r0,r0+g-1
            diff = max( diff, stages*( per_stage + per_diff*marked(changed,q1(:,r),q2(:,r)) + per_dface*surface(q1(:,r),q2(:,r)) ) )
         enddo
      endif
      ! half a step, the other half, and the diffusion; the crew starts it when its own half is done
      diff = diff + wait*most*g/nproc
      step = 0.5d0*most + max( 0.5d0*most, 0.5d0*most_crew + diff )
      if( step >= step_time ) return
      step_time = step;  box1 = p1;  box2 = p2;  dbox1 = q1;  dbox2 = q2;  crew = g
    end subroutine consider

  end subroutine choose

  ! The plasma in a box of e(1) x e(2) x e(3) cells, without the body.
  pure real(8) function plasma_time(e)
    real(8), intent(in) :: e(3)
    plasma_time = ( per_cell + per_long*e(1) + per_plane*e(1)*e(2) )*product(e) &
                  + 2.d0*per_xface*e(2)*e(3) + 2.d0*per_face*e(1)*( e(2)+e(3) )
  end function plasma_time

  ! The fastest box with so many cells.
  pure function best_box(cells) result(e)
    real(8), intent(in) :: cells
    real(8) :: e(3), t(3)
    integer :: i, j
    e = cells**(1.d0/3.d0)
    do j=1,n(2); do i=1,n(1)
       t(1) = i;  t(2) = j;  t(3) = cells/(t(1)*t(2))
       if( plasma_time(t) < plasma_time(e) ) e = t
    enddo; enddo
  end function best_box

  pure real(8) function surface(a1,a2)
    integer, intent(in) :: a1(3), a2(3)
    real(8) :: e(3)
    e = a2-a1+1
    surface = 2.d0*( e(1)*e(2) + e(2)*e(3) + e(3)*e(1) )
  end function surface

  !---------------------------------------------------------------------
  !  Slabs around the body, side by side in the given order of directions,
  !  each cut into boxes that take about `load`; what is left, c1:c2, is for
  !  the last nc ranks.
  !---------------------------------------------------------------------
  subroutine peel(order,load,shape,share,p1,p2,c1,c2,nc,ok)
    integer, intent(in) :: order(3)
    real(8), intent(in) :: load, shape(3), share(0:nproc-1)
    integer, intent(inout) :: p1(3,0:nproc-1), p2(3,0:nproc-1)
    integer, intent(out) :: c1(3), c2(3), nc
    logical, intent(out) :: ok
    integer :: o, d, side, t, h, m, used, a1(3), a2(3)
    real(8) :: cells, area, e(3)
    c1 = 1;  c2 = n;  used = 0;  ok = .true.;  nc = 0
    e = shape                                    ! a box like that takes `load`
    do m=1,20
       e = e*( load/plasma_time(e) )**(1.d0/3.d0)
    enddo
    cells = product(e)
    do o=1,3
       d = order(o)
       do side=2,1,-1
          ! up to the cells the diffusion reads, one more than those it changes
          t = merge( core1(d)-1 - c1(d), c2(d) - (core2(d)+1), side==1 )
          if( t < least ) cycle
          area = product( dble(c2-c1+1) )/dble( c2(d)-c1(d)+1 )
          m = ceiling( area*t/cells );  h = t
          if( m > 1.02d0*area*t/cells ) then     ! too much room for m ranks: leave some cells to the crew
             m = m-1;  h = int( m*cells/area )
          endif
          if( m < 1 .or. h < least ) cycle
          if( used+m >= nproc ) then
             ok = .false.;  return
          endif
          a1 = c1;  a2 = c2
          if( side == 1 ) then
             a2(d) = c1(d)+h-1;  c1(d) = c1(d)+h
          else
             a1(d) = c2(d)-h+1;  c2(d) = c2(d)-h
          endif
          call cut(solids,0.d0,1.d0,shape,share,a1,a2,used,m,p1,p2,ok)
          if( .not. ok ) return
          used = used+m
       enddo
    enddo
    nc = nproc-used
  end subroutine peel

  ! The factorization of nproc that divides n and has the fastest block (0: none does).
  subroutine factorize(s)
    integer, intent(out) :: s(3)
    integer :: a, b, c
    real(8) :: best, f, e(3)
    best = huge(1.d0);  s = 0
    do a=1,nproc
       if( mod(nproc,a) /= 0 .or. mod(n(1),a) /= 0 .or. n(1)/a < min(least,n(1)) ) cycle
       do b=1,nproc/a
          if( mod(nproc/a,b) /= 0 .or. mod(n(2),b) /= 0 .or. n(2)/b < min(least,n(2)) ) cycle
          c = nproc/a/b
          if( mod(n(3),c) /= 0 .or. n(3)/c < min(least,n(3)) ) cycle
          e = dble(n)/(/a,b,c/)
          f = plasma_time(e)
          if( f < best ) then
             best = f;  s = (/a,b,c/)
          endif
       enddo
    enddo
  end subroutine factorize

  ! The boxes must fill the domain, and the region of the diffusion, once.
  subroutine check()
    if( any( box1 > box2 ) .or. .not. fills(box1,box2,(/1,1,1/),n) ) call fail('internal error: the boxes do not fill the domain')
    if( crew > 0 ) then
       if( .not. fills(dbox1,dbox2,core1,core2) ) call fail('internal error: the boxes do not fill the body')
    endif
  end subroutine check

end module boxes
