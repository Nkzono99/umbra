!-----------------------------------------------------------------------
!  Cut a box in two, again and again, each part getting ranks and work in
!  the same proportion (recursive coordinate bisection; Berger & Bokhari
!  1987, IEEE Trans. Comput. C-36). A box is given by its first and its
!  last cell, x1:x2; it is empty if the last lies before the first.
!-----------------------------------------------------------------------
module bisection
  implicit none
  private
  public :: counter, count_cells, marked, cut, fills
  integer, parameter, public :: least = 4    ! cells across a box, at least

  type counter                               ! how many cells of a box are marked, from sums over corners
     private
     integer :: a1(3) = 1, a2(3) = 0
     integer, allocatable :: s(:,:,:)
  end type counter

contains

  !---------------------------------------------------------------------
  !  Give the box a1:a2 to the ranks r0 : r0+m-1. The work of a box is
  !  c0 per cell and c per marked cell; a rank gets work in proportion to
  !  its share. The boxes, p1:p2, should be similar to `shape`. ok = .false.:
  !  the box is too thin for so many ranks.
  !---------------------------------------------------------------------
  recursive subroutine cut(marks,c,c0,shape,share,a1,a2,r0,m,p1,p2,ok)
    type(counter), intent(in) :: marks
    real(8), intent(in) :: c, c0, shape(3), share(0:)
    integer, intent(in) :: a1(3), a2(3), r0, m
    integer, intent(inout) :: p1(:,0:), p2(:,0:)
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

  ! Do the boxes p1:p2, those that are not empty, fill the box a1:a2 once?
  logical function fills(p1,p2,a1,a2)
    integer, intent(in) :: p1(:,0:), p2(:,0:), a1(3), a2(3)
    integer :: r, q
    integer(8) :: cells
    cells = 0;  fills = .true.
    do r=0,ubound(p1,2)
       if( any( p1(:,r) > p2(:,r) ) ) cycle
       cells = cells + product( int(p2(:,r)-p1(:,r)+1,8) )
       if( any( p1(:,r) < a1 ) .or. any( p2(:,r) > a2 ) ) fills = .false.
       do q=0,r-1
          if( all( max(p1(:,r),p1(:,q)) <= min(p2(:,r),p2(:,q)) ) ) fills = .false.
       enddo
    enddo
    if( cells /= product( int(a2-a1+1,8) ) ) fills = .false.
  end function fills

end module bisection
