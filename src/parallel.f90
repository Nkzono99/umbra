!-----------------------------------------------------------------------
!  Copies between two sets of boxes, each rank holding one box of a set.
!
!  A set is given by the first and the last cell of every rank's box, in
!  indices of the whole domain (1:n). The boxes of a set do not overlap;
!  a rank whose last cell lies before the first holds nothing. A plan lists
!  the pieces that go from one set to another, each a box itself; with the
!  same set on both sides, widened by w cells, it fills ghost cells.
!-----------------------------------------------------------------------
module parallel
  use mpi_f08
  implicit none
  integer :: myrank = 0, nproc = 1

  type piece
     integer :: rank, tag, a1(3), a2(3)        ! the other rank; the cells, in the indices of the array here
     integer :: at                             ! cells in the buffer before it
  end type piece
  type plan
     type(piece), allocatable :: out(:), in(:)
     integer :: n_out = 0, n_in = 0            ! cells in all
  end type plan

  real(8), allocatable, private :: outbox(:), inbox(:)
  type(mpi_request), allocatable, private :: req(:)
  integer, allocatable, private :: from(:)   ! the piece of a receive request
  integer, private :: nreq = 0, nin = 0      ! requests: the first nin receive

contains

  subroutine parallel_init()
    integer :: provided
    call mpi_init_thread(mpi_thread_funneled, provided)   ! the thread of text.c makes no MPI calls
    call mpi_comm_rank(mpi_comm_world, myrank)
    call mpi_comm_size(mpi_comm_world, nproc)
  end subroutine parallel_init

  !---------------------------------------------------------------------
  !  Every rank r wants the cells of d1(:,r):d2(:,r) widened by w, and
  !  holds s1(:,r):s2(:,r). Across a periodic side the cells repeat.
  !  ghosts: both sets are the same, so a rank needs none of its own cells.
  !  sides: in how many directions at once a piece may lie outside; 1 for
  !  the cells across the faces, 2 with the edges, 3 with the corners.
  !---------------------------------------------------------------------
  subroutine make_plan(p,s1,s2,d1,d2,w,n,periodic,ghosts,sides)
    type(plan), intent(out) :: p
    integer, intent(in) :: s1(3,0:nproc-1), s2(3,0:nproc-1), d1(3,0:nproc-1), d2(3,0:nproc-1), w, n(3), sides
    logical, intent(in) :: periodic(3), ghosts
    integer :: t(3), last(3), i, j, k, tag, r
    allocate( p%out(0), p%in(0) )
    last = merge( 1, 0, periodic )
    do k=-last(3),last(3); do j=-last(2),last(2); do i=-last(1),last(1)
       t = (/i,j,k/)*n;  tag = 14 + i + 3*j + 9*k
       do r=0,nproc-1
          if( ghosts .and. r == myrank .and. all( t == 0 ) ) cycle
          call add( p%out, p%n_out, r, myrank, r, -t )   ! in the indices of the sender
          call add( p%in,  p%n_in,  r, r, myrank, 0*t )  ! in those of the receiver
       enddo
    enddo; enddo; enddo

  contains

    ! The cells rank `to` wants of rank `from`, both shifted by v from the indices of the receiver.
    subroutine add(list,cells,other,from,to,v)
      type(piece), allocatable, intent(inout) :: list(:)
      integer, intent(inout) :: cells
      integer, intent(in) :: other, from, to, v(3)
      integer :: a1(3), a2(3)
      if( any( s1(:,from) > s2(:,from) ) .or. any( d1(:,to) > d2(:,to) ) ) return
      a1 = max( s1(:,from)+t, d1(:,to)-w );  a2 = min( s2(:,from)+t, d2(:,to)+w )
      if( any( a1 > a2 ) ) return
      if( count( a1 > d2(:,to) .or. a2 < d1(:,to) ) > sides ) return
      list = [ list, piece( other, tag, a1+v, a2+v, cells ) ]
      cells = cells + product( a2-a1+1 )
    end subroutine add

  end subroutine make_plan

  ! Start a copy of nv variables: A(l:h) holds the sender's box. receive() with the same plan ends it.
  subroutine send(p,A,l,h,nv)
    type(plan), intent(in) :: p
    integer, intent(in) :: l(3), h(3), nv
    real(8), intent(in) :: A(*)
    integer :: i
    call grow( outbox, nv*p%n_out );  call grow( inbox, nv*p%n_in )
    if( allocated(req) ) then
       if( size(req) < size(p%out)+size(p%in) ) deallocate( req, from )
    endif
    if( .not. allocated(req) ) allocate( req(size(p%out)+size(p%in)), from(size(p%out)+size(p%in)) )
    nreq = 0
    do i=1,size(p%in)
       if( p%in(i)%rank == myrank ) cycle
       nreq = nreq+1;  from(nreq) = i
       call mpi_irecv(inbox(nv*p%in(i)%at+1),nv*cells(p%in(i)),mpi_real8,p%in(i)%rank,p%in(i)%tag,mpi_comm_world,req(nreq))
    enddo
    nin = nreq
    do i=1,size(p%out)
       call pack( outbox(nv*p%out(i)%at+1), A, l, h, nv, p%out(i)%a1, p%out(i)%a2 )
       if( p%out(i)%rank == myrank ) cycle
       nreq = nreq+1
       call mpi_isend(outbox(nv*p%out(i)%at+1),nv*cells(p%out(i)),mpi_real8,p%out(i)%rank,p%out(i)%tag,mpi_comm_world,req(nreq))
    enddo
  end subroutine send

  subroutine receive(p,A,l,h,nv)
    type(plan), intent(in) :: p
    integer, intent(in) :: l(3), h(3), nv
    real(8), intent(inout) :: A(*)
    integer :: i, j, m
    do i=1,size(p%in)                            ! from this rank itself
       if( p%in(i)%rank /= myrank ) cycle
       do j=1,size(p%out)
          if( p%out(j)%rank == myrank .and. p%out(j)%tag == p%in(i)%tag ) &
               call unpack( outbox(nv*p%out(j)%at+1), A, l, h, nv, p%in(i)%a1, p%in(i)%a2 )
       enddo
    enddo
    do m=1,nin                                   ! every message as soon as it is there, while it is in the cache
       call mpi_waitany(nin,req,j,mpi_status_ignore)
       i = from(j)
       call unpack( inbox(nv*p%in(i)%at+1), A, l, h, nv, p%in(i)%a1, p%in(i)%a2 )
    enddo
    call mpi_waitall(nreq,req,mpi_statuses_ignore)   ! the sends; the receives have ended
  end subroutine receive

  ! Both at once within one array: ghost cells from the cells of the other ranks.
  subroutine refresh(p,A,l,h,nv)
    type(plan), intent(in) :: p
    integer, intent(in) :: l(3), h(3), nv
    real(8), intent(inout) :: A(*)
    call send(p,A,l,h,nv)
    call receive(p,A,l,h,nv)
  end subroutine refresh

  pure integer function cells(q)
    type(piece), intent(in) :: q
    cells = product( q%a2-q%a1+1 )
  end function cells

  subroutine grow(b,m)
    real(8), allocatable, intent(inout) :: b(:)
    integer, intent(in) :: m
    if( allocated(b) ) then
       if( size(b) >= m ) return
       deallocate( b )
    endif
    allocate( b(max(m,1)) )
  end subroutine grow

  ! The cells a1:a2 of A, to and from a contiguous buffer.
  subroutine pack(b,A,l,h,nv,a1,a2)
    integer, intent(in)  :: l(3), h(3), nv, a1(3), a2(3)
    real(8), intent(out) :: b(*)
    real(8), intent(in)  :: A(l(1):h(1),l(2):h(2),l(3):h(3),nv)
    integer :: i, j, k, v, n, i0, c
    i0 = a1(1)-1;  n = a2(1)-i0;  c = 0
    do v=1,nv; do k=a1(3),a2(3); do j=a1(2),a2(2)
!$omp simd
       do i=1,n
          b(c+i) = A(i0+i,j,k,v)
       enddo
       c = c+n
    enddo; enddo; enddo
  end subroutine pack

  subroutine unpack(b,A,l,h,nv,a1,a2)
    integer, intent(in)    :: l(3), h(3), nv, a1(3), a2(3)
    real(8), intent(in)    :: b(*)
    real(8), intent(inout) :: A(l(1):h(1),l(2):h(2),l(3):h(3),nv)
    integer :: i, j, k, v, n, i0, c
    i0 = a1(1)-1;  n = a2(1)-i0;  c = 0
    do v=1,nv; do k=a1(3),a2(3); do j=a1(2),a2(2)
!$omp simd
       do i=1,n
          A(i0+i,j,k,v) = b(c+i)
       enddo
       c = c+n
    enddo; enddo; enddo
  end subroutine unpack

end module parallel
