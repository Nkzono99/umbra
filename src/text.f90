!-----------------------------------------------------------------------
!  Lines for the standard output. say() returns at once, a background
!  thread writes (text.c), so a slow file system does not hold up the
!  calculation. fail() and the end of the run wait for the lines.
!-----------------------------------------------------------------------
module text
  use, intrinsic :: iso_c_binding, only : c_char, c_size_t, c_new_line
  use mpi_f08, only : mpi_abort, mpi_comm_world
  implicit none
  private
  public :: say, finish_text, fail

  interface
     subroutine add(line,size) bind(C,name='umbra_text_add')
       import :: c_char, c_size_t
       character(kind=c_char), intent(in) :: line(*)
       integer(c_size_t), value :: size
     end subroutine add
     subroutine finish_text() bind(C,name='umbra_text_drain')
     end subroutine finish_text
  end interface

contains

  subroutine say(line)
    character(*), intent(in) :: line
    call add( trim(line)//c_new_line, len_trim(line)+1_c_size_t )
  end subroutine say

  subroutine fail(msg)
    character(*), intent(in) :: msg
    call say(' umbra: '//msg)
    call finish_text()
    call mpi_abort(mpi_comm_world, 1)
  end subroutine fail

end module text
