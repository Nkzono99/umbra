!-----------------------------------------------------------------------
!  One Runge-Kutta stage: interpolation, numerical fluxes and update.
!
!  The domain is swept plane by plane in k and row by row in i, so that the
!  work arrays stay in the cache; only the state arrays are as large as the
!  domain. Two ghost layers make every face value available locally.
!-----------------------------------------------------------------------
module sweep
  use umbra_param
  use limiter_mod
  use flux_solver_mod
  use body_mod, only : has_solid, touches, open_faces, surface_states, surface_flux, absorbed
  implicit none
  integer, private :: limiter_type, flux_type
  logical, private :: common_bn
  real(8), private, allocatable, dimension(:,:)   :: lo, hi, G
  real(8), private, allocatable, dimension(:,:,:) :: Ly, Gy, Lz, H0, D

contains

  subroutine sweep_init(ix,jx,limiter_in,flux_in,common_in)
    integer, intent(in) :: ix, jx, limiter_in, flux_in
    logical, intent(in) :: common_in
    limiter_type = limiter_in;  flux_type = flux_in;  common_bn = common_in
    allocate( lo(ix,var1), hi(ix,var1), G(ix,var1), Ly(ix,var1,0:1), Gy(ix,var1,0:1) )
    allocate( Lz(ix,var1,jx), H0(ix,var1,jx), D(ix,var1,jx) )
    lo = 0.d0;  hi = 0.d0;  G = 0.d0;  Ly = 0.d0;  Gy = 0.d0;  Lz = 0.d0;  H0 = 0.d0;  D = 0.d0
  end subroutine sweep_init

  !  Q <- a Q + b W + c dx dW/dt, the change of W from its fluxes; V: primitive variables of W.
  subroutine stage(Q,W,V,a,b,c,ch,dx,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(inout) :: Q(ix,jx,kx,var1)
    real(8), intent(in)    :: W(ix,jx,kx,var1), V(ix,jx,kx,var2), a, b, c, ch, dx
    integer :: i, j, k, m, i1, i2, p

    i1 = ng+1;  i2 = ix-ng
    absorbed = 0.d0

    do j=ng+1,jx-ng               ! low z faces of the first plane
       call cell(hi,ng,  j,3);  Lz(:,:,j) = hi
       call cell(hi,ng+1,j,3);  call face(Lz(:,:,j),H0(:,:,j),i1,i2,j,ng,3)
       Lz(:,:,j) = hi
    enddo

    do k=ng+1,kx-ng
       do j=ng+1,jx-ng
          call cell(hi,k,j,1)
          call face(hi,G,i1-1,i2,j,k,1)
          do m=1,var1
!$omp simd
             do i=i1,i2
                D(i,m,j) = G(i-1,m) - G(i,m)
             enddo
          enddo
       enddo

       p = mod(ng,2)                 ! rows j-1 and j take turns in Ly and Gy
       call cell(Ly(:,:,p),k,ng,2)
       do j=ng+1,jx-ng+1
          p = 1-p
          call cell(Ly(:,:,p),k,j,2)
          call face(Ly(:,:,1-p),Gy(:,:,p),i1,i2,j-1,k,2)
          if( j > ng+1 ) then
             do m=1,var1
!$omp simd
                do i=i1,i2
                   D(i,m,j-1) = D(i,m,j-1) + Gy(i,m,1-p) - Gy(i,m,p)
                enddo
             enddo
          endif
       enddo

       do j=ng+1,jx-ng
          call cell(hi,k+1,j,3)
          call face(Lz(:,:,j),G,i1,i2,j,k,3)
          Lz(:,:,j) = hi
          do m=1,var1
!$omp simd
             do i=i1,i2
                Q(i,j,k,m) = a*Q(i,j,k,m) + b*W(i,j,k,m) + c*( D(i,m,j) + H0(i,m,j) - G(i,m) )
                H0(i,m,j) = G(i,m)
             enddo
          enddo
       enddo
    enddo

  contains

    ! Values on the low (lo) and high (HH) faces, in direction dir, of the cells of row (j,k).
    subroutine cell(HH,k,j,dir)
      real(8), intent(inout) :: HH(ix,var1)
      integer, intent(in) :: k, j, dir
      integer :: m, e(3), n1, n
      e = 0;  e(dir) = 1
      n1 = merge( 2, i1, dir==1 );  n = merge( ix-1, i2, dir==1 ) - n1 + 1
      do m=vx,pr
         call face_values( n, V(n1-e(1),j-e(2),k-e(3),m), V(n1,j,k,m), V(n1+e(1),j+e(2),k+e(3),m), &
              lo(n1,m), HH(n1,m), limiter_type )
      enddo
      do m=ro,ps
         call face_values( n, W(n1-e(1),j-e(2),k-e(3),m), W(n1,j,k,m), W(n1+e(1),j+e(2),k+e(3),m), &
              lo(n1,m), HH(n1,m), limiter_type )
      enddo
      if( has_solid ) then
         if( touches(j,k,dir) ) call surface_states(lo,HH,W,V,ix,jx,kx,j,k,dir)
      endif
    end subroutine cell

    ! Fluxes through the high faces of cells f1:f2 of row (j,k): left values in LL, right ones in lo
    ! (along x those of the next cell). Both sides may be changed.
    subroutine face(LL,F,f1,f2,j,k,dir)
      real(8), intent(inout) :: LL(ix,var1), F(ix,var1)
      integer, intent(in) :: f1, f2, j, k, dir
      integer :: d, n, a
      logical :: body
      d = merge( 1, 0, dir==1 );  body = .false.
      if( has_solid ) body = touches(j,k,dir)
      if( common_bn ) call glm_row(LL(f1,1),lo(f1+d,1),ix,f2-f1+1,ch,dir)
      if( body ) then
         do n=open_faces%first(j,k,dir),open_faces%last(j,k,dir)
            a = open_faces%a(n)
            call flux_row(F(a,1),LL(a,1),lo(a+d,1),ix,open_faces%b(n)-a+1,dir,flux_type)
         enddo
         call surface_flux(F,W,V,ix,jx,kx,j,k,dir,dx)
      else
         call flux_row(F(f1,1),LL(f1,1),lo(f1+d,1),ix,f2-f1+1,dir,flux_type)
      endif
      call glm_flux(F(f1,1),LL(f1,1),lo(f1+d,1),ix,f2-f1+1,ch,dir)
    end subroutine face

  end subroutine stage

end module sweep
