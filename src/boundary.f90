!-----------------------------------------------------------------------
!  Ghost cells: exchange between ranks, then the outer boundaries.
!-----------------------------------------------------------------------
module boundary
  use umbra_param
  use config, only : bc_lo, bc_hi, p_wind, b_wind
  use parallel
  implicit none
  type(mpi_datatype), private :: slab(2,2,3)     ! (send|recv, low|high, direction) of a 3-component field
  integer, private :: nbr(2,3)

contains

  subroutine boundary_init(ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    integer :: d, m(4), s(4), o(4)
    m = (/ix,jx,kx,3/)
    nbr = reshape( (/ranks%west,ranks%east,ranks%south,ranks%north,ranks%down,ranks%up/), (/2,3/) )
    do d=1,3
       s = m; s(d) = 1
       o = 0; o(d) = 1;       call make(slab(1,1,d))
       o = 0; o(d) = m(d)-2;  call make(slab(1,2,d))
       o = 0;                 call make(slab(2,1,d))
       o = 0; o(d) = m(d)-1;  call make(slab(2,2,d))
    enddo
  contains
    subroutine make(t)
      type(mpi_datatype), intent(out) :: t
      call mpi_type_create_subarray(4,m,s,o,mpi_order_fortran,mpi_real8,t)
      call mpi_type_commit(t)
    end subroutine make
  end subroutine boundary_init

  ! All ghost cells of the state, edges and corners included.
  subroutine fill_ghosts(U,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    integer :: d
    do d=1,3
       call parallel_exchange(U,ix,jx,kx,d)
       if( cart3d%coords(d) == 0 )                 call outer(U,ix,jx,kx,d,1,bc_lo(d))
       if( cart3d%coords(d) == cart3d%sizes(d)-1 ) call outer(U,ix,jx,kx,d,2,bc_hi(d))
    enddo
  end subroutine fill_ghosts

  subroutine outer(U,ix,jx,kx,d,side,kind)
    integer, intent(in) :: ix, jx, kx, d, side
    real(8), intent(inout) :: U(ix,jx,kx,var1)
    character(*), intent(in) :: kind
    integer :: g, c, m
    real(8) :: w(var1)
    if( kind == 'periodic' ) return
    m = size(U,d)
    g = merge(1, m, side==1);  c = merge(2, m-1, side==1)
    if( kind == 'outflow' ) then
       select case(d)
       case(1); U(g,:,:,:) = U(c,:,:,:)
       case(2); U(:,g,:,:) = U(:,c,:,:)
       case(3); U(:,:,g,:) = U(:,:,c,:)
       end select
    else
       w = wind_state()
       do m=1,var1
          select case(d)
          case(1); U(g,:,:,m) = w(m)
          case(2); U(:,g,:,m) = w(m)
          case(3); U(:,:,g,m) = w(m)
          end select
       enddo
    endif
  end subroutine outer

  pure function wind_state() result(w)
    real(8) :: w(var1)
    w = 0.d0
    w(ro)    = 1.d0
    w(mx)    = 1.d0
    w(bx:bz) = b_wind
    w(en)    = 0.5d0 + p_wind/(gamma-1.d0) + 0.5d0*sum(b_wind**2)
  end function wind_state

  ! Ghost cells between ranks (and across periodic boundaries) of a vector field.
  subroutine exchange_vector(B,ix,jx,kx)
    integer, intent(in) :: ix, jx, kx
    real(8), intent(inout) :: B(ix,jx,kx,3)
    type(mpi_request) :: r(4)
    integer :: d
    do d=1,3
       call mpi_irecv(B,1,slab(2,1,d),nbr(1,d),11,cart3d%comm,r(1))
       call mpi_irecv(B,1,slab(2,2,d),nbr(2,d),12,cart3d%comm,r(2))
       call mpi_isend(B,1,slab(1,2,d),nbr(2,d),11,cart3d%comm,r(3))
       call mpi_isend(B,1,slab(1,1,d),nbr(1,d),12,cart3d%comm,r(4))
       call mpi_waitall(4,r,mpi_statuses_ignore)
    enddo
  end subroutine exchange_vector

end module boundary
