!-----------------------------------------------------------------------
!  Snapshots. The file layout is OpenMHD's (its readers work):
!  t, ix, jx, kx, x, y, z, then U(1:9) and V(1:4) with the outer ghost cells.
!
!  Rewritten for UMBRA (2026-12-23) after OpenMHD 3D_basic/mpiio.f90, 5ac10be.
!
!  A file is a row of planes of constant z, nf(3) of them for each of the 13
!  variables. Every node has a run of planes. Some of its ranks, the keepers,
!  collect them in shared memory, and a background thread of its first rank
!  writes them (file.c) while the calculation goes on. Until all nodes are
!  done the file is called *.part.
!-----------------------------------------------------------------------
module output
  use, intrinsic :: iso_c_binding, only : c_char, c_f_pointer, c_int, c_int64_t, c_null_char, c_ptr
  use, intrinsic :: iso_fortran_env, only : int8, int64
  use umbra_param
  use parallel
  use boxes, only : b1, b2
  use config, only : n, fail
  use text, only : say
  implicit none
  integer, parameter, private :: per_node = 16   ! keepers on a node, at most
  logical, protected :: writing = .false.    ! a snapshot is on its way to the disks, on any rank
  integer, parameter, private :: nvar = var1+var2
  integer, allocatable, private :: keeper(:) ! ranks, node after node
  integer, private :: ours(2)                ! keeper(ours(1):ours(2)) are on this node
  type(mpi_comm), private :: node
  type(mpi_win), private :: win              ! the planes of this node; the thread reads them until end_snapshot
  integer(int8), allocatable, target, private :: head(:)
  character(256), private :: name_now, note_now

  interface
     subroutine file_begin(path,head,head_size,data,size,at) bind(C,name='umbra_file_begin')
       import :: c_char, c_int64_t, c_ptr
       character(kind=c_char), intent(in) :: path(*)
       type(*), intent(in) :: head(*)
       type(c_ptr), value :: data
       integer(c_int64_t), value :: head_size, size, at
     end subroutine file_begin
     integer(c_int) function file_busy() bind(C,name='umbra_file_busy')
       import :: c_int
     end function file_busy
     integer(c_int) function file_end() bind(C,name='umbra_file_end')
       import :: c_int
     end function file_end
     integer(c_int) function c_rename(old,new) bind(C,name='rename')
       import :: c_char, c_int
       character(kind=c_char), intent(in) :: old(*), new(*)
     end function c_rename
  end interface
  private :: file_begin, file_end, c_rename

contains

  subroutine local_part(ix,jx,kx,nf,sub,fstart,mstart)
    integer, intent(in)  :: ix, jx, kx
    integer, intent(out) :: nf(3), sub(3), fstart(3), mstart(3)
    integer :: m(3), d, l, h
    m = (/ix,jx,kx/)
    do d=1,3
       ! the file keeps one of the ghost layers around the whole domain
       l = merge( ng, ng+1, b1(d,myrank) == 1 )
       h = merge( m(d)-ng+1, m(d)-ng, b2(d,myrank) == n(d) )
       nf(d)     = n(d)+2
       sub(d)    = h-l+1
       mstart(d) = l-1
       fstart(d) = b1(d,myrank)-1 + l-ng
    enddo
  end subroutine local_part

  ! Returns when the planes are with their keepers. note: a line for the log when the file is complete.
  subroutine write_snapshot(filename,note,ix,jx,kx,t,lo,dx,U,V)
    character(*), intent(in) :: filename, note
    integer, intent(in) :: ix, jx, kx
    real(8), intent(in) :: t, lo(3), dx, U(ix,jx,kx,var1), V(ix,jx,kx,var2)
    integer :: nf(3), m, r, w, me, nreq, p1, p2, unit, err
    type(mpi_request), allocatable :: req(:)
    type(c_ptr) :: here
    real(8), pointer :: planes(:,:,:)
    integer(int64) :: area, before
    integer(mpi_address_kind) :: bytes

    if( writing ) call end_snapshot()
    if( .not. allocated(keeper) ) call choose_keepers()
    name_now = filename;  note_now = note;  writing = .true.
    nf = n+2;  area = 8_int64*nf(1)*nf(2);  before = 20 + 8*sum(nf)   ! bytes: a plane, the header
    if( myrank == 0 ) call mpi_file_delete(trim(filename)//'.part', mpi_info_null, err)   ! of a run that was stopped
    call mpi_barrier(mpi_comm_world)

    allocate( req(nvar*(nproc+size(keeper))) )
    nreq = 0;  bytes = 0
    me = findloc(keeper,myrank,1)
    if( me > 0 ) then
       p1 = first(me);  p2 = first(me+1)-1;  bytes = area*(p2-p1+1)
    endif
    call mpi_win_allocate_shared(bytes,8,mpi_info_null,node,here,win)   ! in one piece, in the order of the ranks
    call mpi_win_fence(0,win)
    if( me > 0 ) then
       call c_f_pointer(here,planes,(/nf(1),nf(2),p2-p1+1/))
       do r=0,nproc-1
          do m=1,nvar
             call exchange(r,me,m,.false.)
          enddo
       enddo
    endif
    do w=1,size(keeper)
       do m=1,nvar
          call exchange(myrank,w,m,.true.)
       enddo
    enddo
    call mpi_waitall(nreq,req,mpi_statuses_ignore)
    call mpi_win_fence(mpi_mode_nosucceed,win)      ! all planes of the node are there

    call mpi_comm_rank(node,r)
    if( r == 0 ) then
       allocate( head(0) )
       if( myrank == 0 ) head = [ transfer(t,head), transfer(nf,head), transfer(coordinates(nf(1),lo(1),dx),head), &
            transfer(coordinates(nf(2),lo(2),dx),head), transfer(coordinates(nf(3),lo(3),dx),head) ]
       p1 = first(ours(1));  p2 = first(ours(2)+1)-1
       call mpi_win_shared_query(win,mpi_proc_null,bytes,unit,here)     ! where the first of them begins
       call file_begin(trim(filename)//'.part'//c_null_char, head, size(head,kind=int64), &
            here, area*(p2-p1+1), before+area*(p1-1))
    endif

  contains

    ! Keeper w has the planes first(w) : first(w+1)-1.
    pure integer function first(w)
      integer, intent(in) :: w
      first = 1 + int( int(nvar*nf(3),8)*(w-1)/size(keeper) )
    end function first

    ! The planes of variable m that rank r has a part of and keeper w wants: a message from r to w.
    subroutine exchange(r,w,m,sending)
      integer, intent(in) :: r, w, m
      logical, intent(in) :: sending
      integer :: a1(3), a2(3), k1, k2, base
      type(mpi_datatype) :: part
      a1 = merge( 1, b1(:,r)+1, b1(:,r) == 1 )        ! its cells in the file, the outer ghost cells with them
      a2 = merge( nf, b2(:,r)+1, b2(:,r) == n )
      base = (m-1)*nf(3)
      k1 = max( base+a1(3), first(w) );  k2 = min( base+a2(3), first(w+1)-1 )
      if( k1 > k2 ) return
      nreq = nreq+1
      if( sending ) then
         a1(3) = k1-base
         call mpi_type_create_subarray(3,(/ix,jx,kx/),(/a2(1:2)-a1(1:2)+1,k2-k1+1/),a1-b1(:,r)-1+ng, &
              mpi_order_fortran,mpi_real8,part)
         call mpi_type_commit(part)
         if( m <= var1 ) then
            call mpi_isend(U(1,1,1,m),1,part,keeper(w),m,mpi_comm_world,req(nreq))
         else
            call mpi_isend(V(1,1,1,m-var1),1,part,keeper(w),m,mpi_comm_world,req(nreq))
         endif
      else
         call mpi_type_create_subarray(3,(/nf(1),nf(2),p2-p1+1/),(/a2(1:2)-a1(1:2)+1,k2-k1+1/),(/a1(1)-1,a1(2)-1,k1-p1/), &
              mpi_order_fortran,mpi_real8,part)
         call mpi_type_commit(part)
         call mpi_irecv(planes(1,1,1),1,part,r,m,mpi_comm_world,req(nreq))
      endif
      call mpi_type_free(part)                        ! the message keeps it until it has arrived
    end subroutine exchange

  end subroutine write_snapshot

  ! Waits for the threads and gives the file its name.
  subroutine end_snapshot()
    integer :: bad, worst
    if( .not. writing ) return
    bad = file_end()
    call mpi_allreduce(bad,worst,1,mpi_integer,mpi_max,mpi_comm_world)
    if( bad /= 0 ) call fail('cannot write '//trim(name_now))
    if( worst /= 0 ) call mpi_barrier(mpi_comm_world)   ! the rank with the error stops the run
    if( myrank == 0 ) then
       if( c_rename(trim(name_now)//'.part'//c_null_char, trim(name_now)//c_null_char) /= 0 ) &
            call fail('cannot rename '//trim(name_now)//'.part')
       call say(note_now)
    endif
    call mpi_win_free(win)
    if( allocated(head) ) deallocate( head )
    writing = .false.
  end subroutine end_snapshot

  ! per_node ranks of every node, evenly spread over it.
  subroutine choose_keepers()
    integer :: host, i, inside, r, node_of(0:nproc-1)
    call mpi_comm_split_type(mpi_comm_world,mpi_comm_type_shared,myrank,mpi_info_null,node)
    call mpi_allreduce(myrank,host,1,mpi_integer,mpi_min,node)
    call mpi_allgather(host,1,mpi_integer,node_of,1,mpi_integer,mpi_comm_world)
    allocate( keeper(0) )
    do host=0,nproc-1                        ! a node goes by its lowest rank
       inside = count( node_of == host );  i = 0
       if( host == node_of(myrank) ) ours = size(keeper) + (/ 1, min(per_node,inside) /)
       do r=0,nproc-1
          if( node_of(r) /= host ) cycle
          if( i*min(per_node,inside)/inside /= (i+1)*min(per_node,inside)/inside ) keeper = [ keeper, r ]
          i = i+1
       enddo
    enddo
  end subroutine choose_keepers

  ! The caller fills the ghost cells.
  subroutine read_snapshot(filename,ix,jx,kx,t,U)
    character(*), intent(in) :: filename
    integer, intent(in) :: ix, jx, kx
    real(8), intent(out)   :: t
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    integer :: nf(3), g0(3), sub(3), fs(3), ms(3), m, err
    type(mpi_file) :: fh
    type(mpi_datatype) :: ftype, mtype
    integer(mpi_offset_kind) :: disp

    call local_part(ix,jx,kx,nf,sub,fs,ms)
    call mpi_file_open(mpi_comm_world, filename, mpi_mode_rdonly, mpi_info_null, fh, err)
    if( err /= mpi_success ) call fail('cannot open '//trim(filename))
    disp = 0;  call mpi_file_read_at_all(fh, disp, t, 1, mpi_real8, mpi_status_ignore)
    disp = 8;  call mpi_file_read_at_all(fh, disp, g0, 3, mpi_integer, mpi_status_ignore)
    if( any( g0 /= nf ) ) call fail('grid of '//trim(filename)//' does not match the input')

    call mpi_type_create_subarray(3,nf,sub,fs,mpi_order_fortran,mpi_real8,ftype)
    call mpi_type_create_subarray(3,(/ix,jx,kx/),sub,ms,mpi_order_fortran,mpi_real8,mtype)
    call mpi_type_commit(ftype);  call mpi_type_commit(mtype)
    disp = 20 + 8_mpi_offset_kind*sum(nf)
    do m=1,var1
       call mpi_file_set_view(fh, disp, mpi_real8, ftype, 'native', mpi_info_null)
       call mpi_file_read_all(fh, U(1,1,1,m), 1, mtype, mpi_status_ignore)
       disp = disp + 8_mpi_offset_kind*nf(1)*nf(2)*nf(3)
    enddo
    call mpi_type_free(mtype)
    call mpi_type_free(ftype)
    call mpi_file_close(fh)
  end subroutine read_snapshot

  ! Cell centres including one ghost cell on each side, summed as OpenMHD does.
  pure function coordinates(m,lo,dx) result(c)
    integer, intent(in) :: m
    real(8), intent(in) :: lo, dx
    real(8) :: c(m)
    integer :: i
    c(1) = lo - dx/2
    do i=2,m
       c(i) = c(i-1) + dx
    enddo
  end function coordinates

end module output
