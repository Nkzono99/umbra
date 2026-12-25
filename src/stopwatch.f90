!-----------------------------------------------------------------------
!  Where the wall time of every rank goes.
!-----------------------------------------------------------------------
module stopwatch
  use parallel
  use text, only : say
  implicit none
  private
  public :: start_watch, lap, elapsed, print_shares

  integer, parameter :: parts = 6
  integer, parameter, public :: c_flux = 1, c_prim = 2, c_ghost = 3, c_body = 4, c_wait = 5, c_file = 6
  character(10), parameter :: name(parts) = (/'fluxes    ','primitives','ghosts    ','body      ','dt, log   ','output    '/)
  real(8) :: spent(parts) = 0.d0, start = 0.d0, last = 0.d0

contains

  subroutine start_watch()
    start = mpi_wtime();  last = start;  spent = 0.d0
  end subroutine start_watch

  ! The time since the last call belongs to part c.
  subroutine lap(c)
    integer, intent(in) :: c
    real(8) :: now
    now = mpi_wtime()
    spent(c) = spent(c) + now-last;  last = now
  end subroutine lap

  real(8) function elapsed()
    elapsed = mpi_wtime()-start
  end function elapsed

  ! Shares of the wall time: mean over the ranks, and the least and the most of any rank.
  subroutine print_shares()
    real(8) :: mean(parts), low(parts), high(parts), percent
    character(256) :: line
    integer :: i
    call mpi_reduce(spent,mean,parts,mpi_real8,mpi_sum,0,mpi_comm_world)
    call mpi_reduce(spent,low, parts,mpi_real8,mpi_min,0,mpi_comm_world)
    call mpi_reduce(spent,high,parts,mpi_real8,mpi_max,0,mpi_comm_world)
    if( myrank /= 0 ) return
    mean = mean/nproc;  percent = sum(mean)/100.d0
    write(line,'(a,*(2x,a,f5.1,a,f5.1,a,f5.1,a))') ' time [%], mean (least-most):', &
         ( trim(name(i)), mean(i)/percent, ' (', low(i)/percent, '-', high(i)/percent, ')', i=1,parts )
    call say(line)
  end subroutine print_shares

end module stopwatch
