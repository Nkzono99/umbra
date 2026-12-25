!-----------------------------------------------------------------------
!  The arrays of this rank: its box of the plasma (boxes.f90) with ng
!  ghost layers on every side, and the cell centres.
!-----------------------------------------------------------------------
module grid
  use umbra_param, only : ng
  use config, only : n, lo, dx
  use parallel, only : myrank
  use boxes, only : box1, box2
  implicit none
  integer, protected :: ix, jx, kx           ! size of the arrays; interior cells are ng+1 : ix-ng and so on
  integer, protected :: low(3), high(3)      ! their first and last cell in the indices of the domain (1:n)
  real(8), allocatable, protected :: x(:), y(:), z(:)

contains

  subroutine grid_init()
    low = box1(:,myrank)-ng;  high = box2(:,myrank)+ng
    ix = high(1)-low(1)+1;  jx = high(2)-low(2)+1;  kx = high(3)-low(3)+1
    allocate( x(ix), y(jx), z(kx) )
    x = centres(1,low(1),high(1));  y = centres(2,low(2),high(2));  z = centres(3,low(3),high(3))
  end subroutine grid_init

  ! Centres of the cells i1:i2 of the domain in direction d, from -1 to n(d)+2. They are summed from cell 0 on, as
  ! OpenMHD does, so that every rank and the snapshots have the same numbers.
  pure function centres(d,i1,i2) result(c)
    integer, intent(in) :: d, i1, i2
    real(8) :: c(i1:i2), g(-1:n(d)+2)
    integer :: i
    g(0) = lo(d) - dx/2
    do i=1,n(d)+2
       g(i) = g(i-1) + dx
    enddo
    g(-1) = g(0) - dx
    c = g(i1:i2)
  end function centres

end module grid
