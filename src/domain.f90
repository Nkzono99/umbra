!-----------------------------------------------------------------------
!  Where the body is, and with that the boxes and the arrays of all ranks.
!-----------------------------------------------------------------------
module domain
  use umbra_param, only : gamma
  use config
  use text, only : fail
  use parallel, only : myrank
  use boxes, only : make_boxes
  use grid, only : grid_init, centres
  use body_mod, only : in_body, r2_body
  use diffusion, only : stages_for
  implicit none
  private
  public :: divide_domain

contains

  subroutine divide_domain()
    logical, allocatable :: inside(:,:,:)
    real(8) :: xg(-1:n(1)+2), yg(-1:n(2)+2), zg(-1:n(3)+2), near(3)
    integer :: g1(3), g2(3), j, k, stages
    xg = centres(1,-1,n(1)+2);  yg = centres(2,-1,n(2)+2);  zg = centres(3,-1,n(3)+2)
    g1 = 1;  g2 = 0;  stages = 0                 ! the box around the body, none so far
    if( all_solid ) then
       g1 = 0;  g2 = n+1
       stages = stages_for(cfl*dx,eta_body,dx)
    elseif( body ) then
       near = (/ minval(xg**2), minval(yg**2), minval(zg**2) /)
       call extent(xg,near(2)+near(3),g1(1),g2(1))
       call extent(yg,near(3)+near(1),g1(2),g2(2))
       call extent(zg,near(1)+near(2),g1(3),g2(3))
       if( any( g1 > g2 ) ) call fail('no cell centre lies in the body')
       if( any( g1 < 3 .or. g2 > n-2 ) ) &        ! also at periodic sides: the images of the body are not solid
            call fail('the body needs two cells of plasma between it and the outer boundaries')
       g1 = g1-2;  g2 = g2+2
       ! waves in the thin wake are faster than in the wind: dt falls to about 0.4 of that at the start
       stages = stages_for(0.4d0*cfl*dx/(1.d0+sqrt(gamma*p_wind+sum(b_wind**2))),eta_body,dx)
    endif
    allocate( inside(g1(1):g2(1),g1(2):g2(2),g1(3):g2(3)) )
    if( myrank == 0 ) then
       do k=g1(3),g2(3); do j=g1(2),g2(2)
          inside(:,j,k) = in_body(xg(g1(1):g2(1)),yg(j),zg(k)) .or. all_solid
       enddo; enddo
    endif
    call make_boxes(inside,g1,g2,stages)
    call grid_init()
  end subroutine divide_domain

  ! First and last cell in one direction that has solid cells; rest: the least of the other two squares.
  subroutine extent(c,rest,first,last)
    real(8), intent(in) :: c(-1:), rest
    integer, intent(out) :: first, last
    integer :: i
    first = 1;  last = 0
    do i=1,ubound(c,1)-2
       if( c(i)**2 + rest >= r2_body + 1.d-12 ) cycle   ! round-off may only make the box larger
       if( last == 0 ) first = i
       last = i
    enddo
  end subroutine extent

end module domain
