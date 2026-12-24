!-----------------------------------------------------------------------
!  Values of a cell on its two faces from limited slopes, for one row of
!  cells. The limiters are those of OpenMHD (S. Zenitani, 3D_basic/
!  limiter.f90, 5ac10be), which has one loop nest per direction.
!-----------------------------------------------------------------------
module limiter_mod
  implicit none
contains

  subroutine face_values(n,a,b,c,lo,hi,type)
    integer, intent(in)  :: n
    real(8), intent(in)  :: a(n), b(n), c(n)   ! previous cell, this cell, next cell
    real(8), intent(out) :: lo(n), hi(n)       ! this cell's value on its low and high face
    integer, intent(in)  :: type               ! 0 flat, 1 minmod, 2 MC, 3 van Leer, 4 Koren
    integer :: i
    real(8) :: gA, gB, gC, s
    real(8), parameter :: f1 = 1.d0/6.d0

    select case(type)
    case(0)
       lo = b;  hi = b
    case(1)
!$omp simd private(gA,gB,s)
       do i=1,n
          gA = b(i)-a(i);  gB = c(i)-b(i)
          s = 0.5d0*( max( min(gA,gB), 0.d0 ) + min( max(gA,gB), 0.d0 ) )
          lo(i) = b(i)-s;  hi(i) = b(i)+s
       enddo
    case(2)
!$omp simd private(gA,gB,gC,s)
       do i=1,n
          gA = b(i)-a(i);  gB = c(i)-b(i);  gC = 0.25d0*( c(i)-a(i) )
          s = (sign(0.5d0,gA)+sign(0.5d0,gB))*min(abs(gA),abs(gB),abs(gC))
          lo(i) = b(i)-s;  hi(i) = b(i)+s
       enddo
    case(3)
!$omp simd private(gA,gB,s)
       do i=1,n
          gA = b(i)-a(i);  gB = c(i)-b(i)
          s = 0.d0
          if( gA*gB > 0.d0 ) s = gA*gB/(gA+gB)
          lo(i) = b(i)-s;  hi(i) = b(i)+s
       enddo
    case(4)
!$omp simd private(gA,gB,gC,s)
       do i=1,n
          gA = b(i)-a(i);  gB = c(i)-b(i)
          s  = sign(0.5d0,gA)+sign(0.5d0,gB)
          gC = f1*( 2*gA+gB );  lo(i) = b(i) - s*min(abs(gA),abs(gB),abs(gC))
          gC = f1*( gA+2*gB );  hi(i) = b(i) + s*min(abs(gA),abs(gB),abs(gC))
       enddo
    end select
  end subroutine face_values

end module limiter_mod
