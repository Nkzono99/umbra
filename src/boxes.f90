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
!  Boxes come from cutting in two, again and again, each part getting
!  ranks and work in the same proportion (recursive coordinate bisection;
!  Berger & Bokhari 1987, IEEE Trans. Comput. C-36). The cuts and the size
!  of the crew are the ones with the shortest step by a simple count of
!  the work. The result of the simulation does not depend on them.
!-----------------------------------------------------------------------
module boxes
  use config, only : n, np, bc_lo
  use text, only : fail
  use parallel
  implicit none
  integer, allocatable :: b1(:,:), b2(:,:)   ! first and last cell of every rank: plasma (3,0:nproc-1)
  integer, allocatable :: d1(:,:), d2(:,:)   ! the same for the diffusion; d1 > d2: none
  integer :: k1(3) = 1, k2(3) = 0            ! the cells the diffusion changes lie in this box
  integer :: crew = 0                        ! ranks that share the diffusion
  real(8) :: step_time                       ! the estimate for these boxes, in ns (rank 0)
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
  integer, parameter, private :: least = 4            ! cells across a box, at least
  integer, parameter, private :: rounds = 10          ! of cutting again with other shares

  type, private :: counter                   ! how many cells of a box are marked, from sums over corners
     integer :: a1(3) = 1, a2(3) = 0
     integer, allocatable :: s(:,:,:)
  end type counter
  type(counter), private :: solids, changed

contains

  !---------------------------------------------------------------------
  !  solid: over the box g1:g2 around the body, with two cells to spare
  !  (used on rank 0 only). stages: of the diffusion in a step (0: none).
  !---------------------------------------------------------------------
  subroutine make_boxes(solid,g1,g2,stages)
    integer, intent(in) :: g1(3), g2(3), stages
    logical, intent(in) :: solid(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3))
    allocate( b1(3,0:nproc-1), b2(3,0:nproc-1), d1(3,0:nproc-1), d2(3,0:nproc-1) )
    periodic = bc_lo == 'periodic'
    d1 = 1;  d2 = 0
    if( stages > 0 ) then
       k1 = max( g1+1, 1 );  k2 = min( g2-1, n )
    endif
    if( myrank == 0 ) then
       call choose(solid,g1,g2,stages)
       call check()
    endif
    call mpi_bcast(b1,3*nproc,mpi_integer,0,mpi_comm_world)
    call mpi_bcast(b2,3*nproc,mpi_integer,0,mpi_comm_world)
    call mpi_bcast(d1,3*nproc,mpi_integer,0,mpi_comm_world)
    call mpi_bcast(d2,3*nproc,mpi_integer,0,mpi_comm_world)
    call mpi_bcast(crew,1,mpi_integer,0,mpi_comm_world)
  end subroutine make_boxes

  subroutine choose(solid,g1,g2,stages)
    integer, intent(in) :: g1(3), g2(3), stages
    logical, intent(in) :: solid(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3))
    logical, allocatable :: near(:,:,:)
    integer, dimension(3,0:nproc-1) :: p1, p2, q1, q2
    integer, parameter :: orders(3,6) = reshape( (/1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1/), (/3,6/) )
    integer :: i, j, k, o, m, sizes(3), c1(3), c2(3), nc
    real(8) :: load, best_load, mean, shape(3), share(0:nproc-1), time(0:nproc-1)
    real(8) :: even(0:nproc-1)
    integer :: best_order
    logical :: ok

    if( stages > 0 ) then
       allocate( near(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3)) );  near = solid
       do k=g1(3)+1,g2(3)-1; do j=g1(2)+1,g2(2)-1; do i=g1(1)+1,g2(1)-1
          near(i,j,k) = solid(i,j,k) .or. solid(i-1,j,k) .or. solid(i+1,j,k) .or. solid(i,j-1,k) &
                        .or. solid(i,j+1,k) .or. solid(i,j,k-1) .or. solid(i,j,k+1)
       enddo; enddo; enddo
       call count_cells(solids,solid,g1,g2)
       call count_cells(changed,near,g1,g2)
    endif

    step_time = huge(1.d0);  best_order = 0;  best_load = 0.d0;  even = 1.d0
    shape = best_box( product(dble(n))/nproc )
    mean = plasma_time(shape)
    sizes = np
    if( all( np > 0 ) .and. product(np) /= nproc ) call fail('np does not match the number of MPI ranks')
    if( any( np <= 0 ) ) call equal_blocks(sizes)
    if( all( sizes > 0 ) ) then                  ! the same block for every rank, or nearly so
       do m=0,nproc-1
          c1 = (/ m/(sizes(2)*sizes(3)), mod(m/sizes(3),sizes(2)), mod(m,sizes(3)) /)
          p1(:,m) = int( int(n,8)*c1/sizes ) + 1;  p2(:,m) = int( int(n,8)*(c1+1)/sizes )
       enddo
       call consider(0,nproc)
       if( all( np > 0 ) ) return
    endif

    ok = .true.;  share = 1.d0
    do m=1,rounds
       call cut(solids,per_solid,per_cell,shape,share,(/1,1,1/),n,0,nproc,p1,p2,ok)
       if( .not. ok ) exit
       call consider(0,nproc)
       share = share*sum(time)/( nproc*time )     ! less for the boxes that take longer than their cells tell
    enddo

    if( stages > 0 .and. nproc > 1 .and. .not. any( periodic ) ) then
       share = 1.d0
       do o=1,6
          do m=0,60                              ! the work of a rank away from the body
             call with_crew( o, mean*( 1.d0 + 0.01d0*m ) )
          enddo
       enddo
       load = best_load;  o = best_order
       do m=1,merge( rounds, 0, best_order > 0 )
          call with_crew( o, load )
          if( .not. ok ) exit
          share = share*sum(time)/( nproc*time )
       enddo
    endif
    if( step_time == huge(1.d0) ) call fail('no way to give every rank a box: too many ranks for these cells')

  contains

    ! Slabs of boxes around the body, the last ranks around it as the crew.
    subroutine with_crew(o,load)
      integer, intent(in) :: o
      real(8), intent(in) :: load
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
      real(8) :: most, most_crew, diff, step, e(3)
      logical :: ok
      do r=0,nproc-1
         e = p2(:,r)-p1(:,r)+1
         time(r) = plasma_time(e) + per_solid*marked(solids,p1(:,r),p2(:,r))
      enddo
      most = maxval( time );  most_crew = maxval( time(r0:r0+nc-1) );  diff = 0.d0
      q1 = 1;  q2 = 0;  g = 0
      if( stages > 0 ) then
         g = max( 1, min( nc, marked(changed,k1,k2)/200 ) )
         do
            ok = .true.
            call cut(changed,1.d0,0.d0,(/2.d0,1.d0,1.d0/),even,k1,k2,r0,g,q1,q2,ok)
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
      step_time = step;  b1 = p1;  b2 = p2;  d1 = q1;  d2 = q2;  crew = g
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
          t = merge( k1(d)-1 - c1(d), c2(d) - (k2(d)+1), side==1 )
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

  !---------------------------------------------------------------------
  !  Give the box a1:a2 to the ranks r0 : r0+m-1. The work of a box is
  !  c0 per cell and c per marked cell; a rank gets work in proportion to
  !  its share. The boxes should be similar to `shape`.
  !---------------------------------------------------------------------
  recursive subroutine cut(marks,c,c0,shape,share,a1,a2,r0,m,p1,p2,ok)
    type(counter), intent(in) :: marks
    real(8), intent(in) :: c, c0, shape(3), share(0:nproc-1)
    integer, intent(in) :: a1(3), a2(3), r0, m
    integer, intent(inout) :: p1(3,0:nproc-1), p2(3,0:nproc-1)
    logical, intent(inout) :: ok
    integer :: d, e(3), m1, low, high, mid, z1(3), z2(3)
    real(8) :: length(3), goal
    if( .not. ok ) return
    if( m == 1 ) then
       p1(:,r0) = a1;  p2(:,r0) = a2
       return
    endif
    e = a2-a1+1;  m1 = m/2
    length = e/shape
    where( e < 2*least ) length = 0.d0
    if( all( length == 0.d0 ) ) then
       ok = .false.;  return
    endif
    d = maxloc(length,1)
    goal = work(a1,a2)*sum( share(r0:r0+m1-1) )/sum( share(r0:r0+m-1) )
    low = a1(d)+least-1;  high = a2(d)-least     ! the last cell of the lower part
    do while( low < high )
       mid = (low+high)/2
       z2 = a2;  z2(d) = mid
       if( work(a1,z2) < goal ) then
          low = mid+1
       else
          high = mid
       endif
    enddo
    z2 = a2;  z2(d) = low
    if( low > a1(d)+least-1 ) then               ! or one cell less, if that is closer
       z1 = z2;  z1(d) = low-1
       if( goal-work(a1,z1) < work(a1,z2)-goal ) z2 = z1
    endif
    z1 = a1;  z1(d) = z2(d)+1
    call cut(marks,c,c0,shape,share,a1,z2,r0,m1,p1,p2,ok)
    call cut(marks,c,c0,shape,share,z1,a2,r0+m1,m-m1,p1,p2,ok)

  contains

    real(8) function work(x1,x2)
      integer, intent(in) :: x1(3), x2(3)
      work = c0*product( dble(x2-x1+1) )
      if( c /= 0.d0 ) work = work + c*marked(marks,x1,x2)
    end function work

  end subroutine cut

  ! The factorization of nproc that divides n and has the fastest block (0: none does).
  subroutine equal_blocks(s)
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
  end subroutine equal_blocks

  ! Sums of the marks over all cells below and including (i,j,k).
  subroutine count_cells(t,mark,a1,a2)
    type(counter), intent(out) :: t
    integer, intent(in) :: a1(3), a2(3)
    logical, intent(in) :: mark(a1(1):a2(1),a1(2):a2(2),a1(3):a2(3))
    integer :: i, j, k, row
    t%a1 = a1;  t%a2 = a2
    allocate( t%s(a1(1)-1:a2(1),a1(2)-1:a2(2),a1(3)-1:a2(3)) )
    t%s = 0
    do k=a1(3),a2(3); do j=a1(2),a2(2)
       row = 0
       do i=a1(1),a2(1)
          if( mark(i,j,k) ) row = row+1
          t%s(i,j,k) = row + t%s(i,j-1,k) + t%s(i,j,k-1) - t%s(i,j-1,k-1)
       enddo
    enddo; enddo
  end subroutine count_cells

  integer function marked(t,x1,x2)
    type(counter), intent(in) :: t
    integer, intent(in) :: x1(3), x2(3)
    integer :: l(3), h(3)
    marked = 0
    if( .not. allocated(t%s) ) return
    l = max( x1, t%a1 )-1;  h = min( x2, t%a2 )
    if( any( l >= h ) ) return
    marked = t%s(h(1),h(2),h(3)) - t%s(l(1),h(2),h(3)) - t%s(h(1),l(2),h(3)) - t%s(h(1),h(2),l(3)) &
           + t%s(l(1),l(2),h(3)) + t%s(l(1),h(2),l(3)) + t%s(h(1),l(2),l(3)) - t%s(l(1),l(2),l(3))
  end function marked

  ! The boxes must fill the domain, and the region of the diffusion, once.
  subroutine check()
    if( any( b1 > b2 ) .or. .not. fills(b1,b2,(/1,1,1/),n) ) call fail('internal error: the boxes do not fill the domain')
    if( crew > 0 ) then
       if( .not. fills(d1,d2,k1,k2) ) call fail('internal error: the boxes do not fill the body')
    endif
  end subroutine check

  logical function fills(p1,p2,a1,a2)
    integer, intent(in) :: p1(3,0:nproc-1), p2(3,0:nproc-1), a1(3), a2(3)
    integer :: r, q
    integer(8) :: cells
    cells = 0;  fills = .true.
    do r=0,nproc-1
       if( any( p1(:,r) > p2(:,r) ) ) cycle
       cells = cells + product( int(p2(:,r)-p1(:,r)+1,8) )
       if( any( p1(:,r) < a1 ) .or. any( p2(:,r) > a2 ) ) fills = .false.
       do q=0,r-1
          if( all( max(p1(:,r),p1(:,q)) <= min(p2(:,r),p2(:,q)) ) ) fills = .false.
       enddo
    enddo
    if( cells /= product( int(a2-a1+1,8) ) ) fills = .false.
  end function fills

end module boxes
