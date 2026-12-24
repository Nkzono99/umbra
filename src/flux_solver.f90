!-----------------------------------------------------------------------
!  Numerical fluxes for one row of faces.
!    0 LLF, 1 HLL
!    2 HLLC-G  K. F. Gurski, SIAM J. Sci. Comput., 25, 2165 (2004)
!    3 HLLD    T. Miyoshi, K. Kusano, J. Comput. Phys., 208, 315 (2005)
!    4 LHLLD   T. Minoshima, T. Miyoshi, J. Comput. Phys., 446, 110639 (2021)
!  The solvers, B_n of the HLL state in the intermediate states and the switch
!  from HLLD to HLLC-G near its singular limit are those of OpenMHD
!  (S. Zenitani, 3D_basic/flux_solver.f90, 5ac10be). There the fluxes left
!  and right of the contact are separate branches; here the side is chosen
!  first and one expression serves both, so that a row runs in SIMD.
!-----------------------------------------------------------------------
module flux_solver_mod
  use umbra_param
  implicit none
  integer, parameter, private :: nb = 64                 ! faces per pass of the HLLD loops
  real(8), parameter, private :: hllg_factor = 1.001d0   ! threshold of the switch to HLLC-G

contains

  ! L, R: primitive variables (vx:pr) and ro:ps left and right of the faces. F(bn) and F(ps): see glm_flux.
  subroutine flux_row(F,L,R,nd,n,dir,type)
    integer, intent(in)  :: nd, n, dir, type
    real(8), intent(inout) :: F(nd,var1)
    real(8), intent(in)  :: L(nd,var1), R(nd,var1)
    if( type >= 2 ) then
       call contact_row(F,L,R,nd,n,dir,type)
    else
       call hll_row(F,L,R,nd,n,dir,type)
    endif
  end subroutine flux_row

  subroutine glm_flux(F,L,R,nd,n,ch,dir)
    integer, intent(in)  :: nd, n, dir
    real(8), intent(inout) :: F(nd,var1)
    real(8), intent(in)  :: L(nd,var1), R(nd,var1), ch
    integer :: i, bn
    real(8) :: ch2
    bn = bx+dir-1;  ch2 = ch**2
!$omp simd
    do i=1,n
       F(i,bn) = 0.5d0*(     ( L(i,ps)+R(i,ps) ) - ch*( R(i,bn)-L(i,bn) ) )
       F(i,ps) = 0.5d0*( ch2*( L(i,bn)+R(i,bn) ) - ch*( R(i,ps)-L(i,ps) ) )
    enddo
  end subroutine glm_flux

  !---------------------------------------------------------------------
  !  One B_n and psi per face: the exact Riemann solution of the 2x2 GLM
  !  system, which decouples from the plasma (Dedner et al. 2002, sect. 4).
  !  With the two sides' own B_n, the HLLC and HLLD fluxes left and right of
  !  the contact differ by the jump of B_n^2 and round-off picks the side
  !  wherever the normal velocity is zero. F(bn) and F(ps) are not changed.
  !---------------------------------------------------------------------
  subroutine glm_row(L,R,nd,n,ch,dir)
    integer, intent(in) :: nd, n, dir
    real(8), intent(inout) :: L(nd,var1), R(nd,var1)
    real(8), intent(in) :: ch
    integer :: i, bn
    real(8) :: b, p
    bn = bx+dir-1
!$omp simd private(b,p)
    do i=1,n
       b = 0.5d0*( L(i,bn)+R(i,bn) - ( R(i,ps)-L(i,ps) )/ch )
       p = 0.5d0*( L(i,ps)+R(i,ps) - ch*( R(i,bn)-L(i,bn) ) )
       L(i,bn) = b;  R(i,bn) = b
       L(i,ps) = p;  R(i,ps) = p
    enddo
  end subroutine glm_row

  !---------------------------------------------------------------------
  subroutine hll_row(F,L,R,nd,n,dir,type)
    integer, intent(in)  :: nd, n, dir, type
    real(8), intent(inout) :: F(nd,var1)
    real(8), intent(in)  :: L(nd,var1), R(nd,var1)
    integer :: i, vn, vt1, vt2, bn, bt1, bt2
    real(8) :: r1, r2, g, f1, f2, B2
    real(8) :: rL, uL, vL, wL, pgL, nL, yL, zL, eL, cL, qL, sL
    real(8) :: rR, uR, vR, wR, pgR, nR, yR, zR, eR, cR, qR, sR
    logical :: llf
    llf = type == 0
    g = gamma;  r1 = 1.d0/(g-1.d0);  r2 = g/(g-1.d0)
    vn = vx+dir-1;  vt1 = vx+mod(dir,3);  vt2 = vx+mod(dir+1,3)
    bn = bx+dir-1;  bt1 = bx+mod(dir,3);  bt2 = bx+mod(dir+1,3)
!$omp simd private(f1,f2,B2,rL,uL,vL,wL,pgL,nL,yL,zL,eL,cL,qL,sL,rR,uR,vR,wR,pgR,nR,yR,zR,eR,cR,qR,sR)
    do i=1,n
       rL = L(i,ro); uL = L(i,vn); vL = L(i,vt1); wL = L(i,vt2)
       pgL = L(i,pr); nL = L(i,bn); yL = L(i,bt1); zL = L(i,bt2)
       B2 = nL*nL + yL*yL + zL*zL
       qL = 0.5d0*rL*( uL*uL + vL*vL + wL*wL )
       eL = qL + 0.5d0*B2 + r1*pgL
       qL = ( qL + r2*pgL + B2 )*uL - ( uL*nL + vL*yL + wL*zL )*nL    ! energy flux
       f1 = g*pgL;  f2 = f1+B2
       cL = ( f2 + sqrt( max( f2*f2 - 4*f1*nL*nL, 0.d0 ) ) )/( 2*rL )
       sL = pgL + 0.5d0*B2

       rR = R(i,ro); uR = R(i,vn); vR = R(i,vt1); wR = R(i,vt2)
       pgR = R(i,pr); nR = R(i,bn); yR = R(i,bt1); zR = R(i,bt2)
       B2 = nR*nR + yR*yR + zR*zR
       qR = 0.5d0*rR*( uR*uR + vR*vR + wR*wR )
       eR = qR + 0.5d0*B2 + r1*pgR
       qR = ( qR + r2*pgR + B2 )*uR - ( uR*nR + vR*yR + wR*zR )*nR
       f1 = g*pgR;  f2 = f1+B2
       cR = ( f2 + sqrt( max( f2*f2 - 4*f1*nR*nR, 0.d0 ) ) )/( 2*rR )
       sR = pgR + 0.5d0*B2

       ! wave speeds cL < 0 < cR
       if( llf ) then
          cR = max( abs(uL)+sqrt(cL), abs(uR)+sqrt(cR) );  cL = -cR
       else
          f1 = sqrt( max( cL, cR ) )
          cL = min( min(uL,uR)-f1, 0.d0 );  cR = max( max(uL,uR)+f1, 0.d0 )
       endif
       f1 = 1.d0/( cR-cL );  f2 = cL*cR
       F(i,mx+vn-vx)  = f1*( cR*( rL*uL*uL - nL*nL + sL ) - cL*( rR*uR*uR - nR*nR + sR ) + f2*( rR*uR - rL*uL ) )
       F(i,mx+vt1-vx) = f1*( cR*( rL*uL*vL - nL*yL ) - cL*( rR*uR*vR - nR*yR ) + f2*( rR*vR - rL*vL ) )
       F(i,mx+vt2-vx) = f1*( cR*( rL*uL*wL - nL*zL ) - cL*( rR*uR*wR - nR*zR ) + f2*( rR*wR - rL*wL ) )
       F(i,en)  = f1*( cR*qL - cL*qR + f2*( eR - eL ) )
       F(i,ro)  = f1*( cR*rL*uL - cL*rR*uR + f2*( rR - rL ) )
       F(i,bt1) = f1*( cR*( uL*yL - nL*vL ) - cL*( uR*yR - nR*vR ) + f2*( yR - yL ) )
       F(i,bt2) = f1*( cR*( uL*zL - nL*wL ) - cL*( uR*zR - nR*wR ) + f2*( zR - zL ) )
    enddo
  end subroutine hll_row

  !---------------------------------------------------------------------
  !  HLLC-G, HLLD and LHLLD. States: L, R (outer), Ls, Rs (star, behind the
  !  fast wave), 2 (between the Alfven waves). With S the side of the face
  !  the contact leaves it on, the flux is
  !     F = F(S) + aS (Us - U) + a1 (U2 - Us),
  !  aS and a1 being the speeds of S's fast and Alfven waves, set to zero
  !  if the wave does not cross the face.
  !
  !  The square roots and divisions of a face wait for one another, so the
  !  fan speed, which starts that chain, has a loop of its own. Cutting the
  !  chain where more values cross from loop to loop made it slower.
  !---------------------------------------------------------------------
  subroutine contact_row(F,L,R,nd,n,dir,type)
    integer, intent(in)  :: nd, n, dir, type
    real(8), intent(inout) :: F(nd,var1)
    real(8), intent(in)  :: L(nd,var1), R(nd,var1)
    integer :: i0
    do i0=1,n,nb
       call contact_block(F(i0,1),L(i0,1),R(i0,1),nd,min(nb,n-i0+1),dir,type)
    enddo
  end subroutine contact_row

  subroutine contact_block(F,L,R,nd,n,dir,type)
    integer, intent(in)  :: nd, n, dir, type
    real(8), intent(inout) :: F(nd,var1)
    real(8), intent(in)  :: L(nd,var1), R(nd,var1)
    integer :: i, vn, vt1, vt2, bn, bt1, bt2, mn, mt1, mt2
    real(8) :: r1, r2, g, f1, f2, B2, V2, h1, h2
    real(8) :: rL, uL, vL, wL, pgL, nL, yL, zL, eL, bL, aL, tL
    real(8) :: rR, uR, vR, wR, pgR, nR, yR, zR, eR, bR, aR, tR
    real(8) :: fLv, fLw, fLy, fLz, fRv, fRw, fRy, fRz
    real(8) :: rh, aM, Bh, vh, wh, yh, zh, pt, rLs, rRs, qL, qR, cL, cR
    real(8) :: vLs, wLs, yLs, zLs, vRs, wRs, yRs, zRs
    real(8) :: sg, v2s, w2s, y2s, z2s
    real(8) :: s, rS, uS, vS, wS, nS, yS, zS, eS, bS, tS, aS, rSs, vSs, wSs, ySs, zSs, eSs, qS, iL, iR, iS, a1, e2s
    logical :: left, single, hllc, low
    real(8), save :: fan(nb), psi(nb)      ! fan speed, low Mach number factor
!dir$ attributes align : 64 :: fan, psi

    hllc = type == 2;  low = type == 4
    g = gamma;  r1 = 1.d0/(g-1.d0);  r2 = g/(g-1.d0)
    vn = vx+dir-1;  vt1 = vx+mod(dir,3);  vt2 = vx+mod(dir+1,3)
    mn = mx+dir-1;  mt1 = mx+mod(dir,3);  mt2 = mx+mod(dir+1,3)
    bn = bx+dir-1;  bt1 = bx+mod(dir,3);  bt2 = bx+mod(dir+1,3)

!$omp simd private(f1,f2,B2,rL,pgL,nL,rR,pgR,nR,aL,aR,h1,h2)
    do i=1,n
       rL = L(i,ro);  pgL = L(i,pr);  nL = L(i,bn)
       B2 = nL*nL + L(i,bt1)*L(i,bt1) + L(i,bt2)*L(i,bt2)
       f1 = g*pgL;  f2 = f1+B2
       aL = f2 + sqrt( max( f2*f2 - 4*f1*nL*nL, 0.d0 ) )
       rR = R(i,ro);  pgR = R(i,pr);  nR = R(i,bn)
       B2 = nR*nR + R(i,bt1)*R(i,bt1) + R(i,bt2)*R(i,bt2)
       f1 = g*pgR;  f2 = f1+B2
       aR = f2 + sqrt( max( f2*f2 - 4*f1*nR*nR, 0.d0 ) )
       fan(i) = sqrt( max( aL*rR, aR*rL )/( 2*rL*rR ) )
       if( low ) then                              ! correction of the pressure at low Mach numbers
          f1 = rL*( L(i,vn)*L(i,vn) + L(i,vt1)*L(i,vt1) + L(i,vt2)*L(i,vt2) )
          f2 = f1 + nL*nL + L(i,bt1)*L(i,bt1) + L(i,bt2)*L(i,bt2)
          h1 = f2 + sqrt( max( f2*f2 - 4*f1*nL*nL, 0.d0 ) )
          f1 = rR*( R(i,vn)*R(i,vn) + R(i,vt1)*R(i,vt1) + R(i,vt2)*R(i,vt2) )
          f2 = f1 + nR*nR + R(i,bt1)*R(i,bt1) + R(i,bt2)*R(i,bt2)
          h2 = f2 + sqrt( max( f2*f2 - 4*f1*nR*nR, 0.d0 ) )
          f1 = min( 1.d0, max(h1*rR,h2*rL)/max(aL*rR,aR*rL) )
          psi(i) = 2*sqrt(f1) - f1
       endif
    enddo

!$omp simd private(f1,f2,B2,V2,h1,h2,rL,uL,vL,wL,pgL,nL,yL,zL,eL,bL,aL,tL) &
!$omp      private(rR,uR,vR,wR,pgR,nR,yR,zR,eR,bR,aR,tR,fLv,fLw,fLy,fLz,fRv,fRw,fRy,fRz) &
!$omp      private(rh,aM,Bh,vh,wh,yh,zh,pt,rLs,rRs,qL,qR,cL,cR,vLs,wLs,yLs,zLs,vRs,wRs,yRs,zRs) &
!$omp      private(sg,v2s,w2s,y2s,z2s,s,rS,uS,vS,wS,nS,yS,zS,eS,bS,tS,aS,rSs,vSs,wSs,ySs,zSs,eSs,qS,iL,iR,iS,a1,e2s) &
!$omp      private(left,single)
    do i=1,n
       ! outer states: total energy e, v.B b, total pressure t, a = 2 rho (fast speed)^2
       rL = L(i,ro); uL = L(i,vn); vL = L(i,vt1); wL = L(i,vt2)
       pgL = L(i,pr); nL = L(i,bn); yL = L(i,bt1); zL = L(i,bt2)
       V2 = uL*uL + vL*vL + wL*wL;  B2 = nL*nL + yL*yL + zL*zL
       bL = uL*nL + vL*yL + wL*zL
       eL = 0.5d0*( rL*V2 + B2 ) + r1*pgL
       tL = pgL + 0.5d0*B2

       rR = R(i,ro); uR = R(i,vn); vR = R(i,vt1); wR = R(i,vt2)
       pgR = R(i,pr); nR = R(i,bn); yR = R(i,bt1); zR = R(i,bt2)
       V2 = uR*uR + vR*vR + wR*wR;  B2 = nR*nR + yR*yR + zR*zR
       bR = uR*nR + vR*yR + wR*zR
       eR = 0.5d0*( rR*V2 + B2 ) + r1*pgR
       tR = pgR + 0.5d0*B2

       ! fan speed (MK05 eq. 67)
       f1 = fan(i)
       aL = min(uL,uR) - f1;  aR = max(uL,uR) + f1

       ! tangential momentum and induction fluxes, HLL averages
       fLv = rL*uL*vL - nL*yL;  fLw = rL*uL*wL - nL*zL;  fLy = uL*yL - nL*vL;  fLz = uL*zL - nL*wL
       fRv = rR*uR*vR - nR*yR;  fRw = rR*uR*wR - nR*zR;  fRy = uR*yR - nR*vR;  fRz = uR*zR - nR*wR
       rh = aR*rR - aL*rL - rR*uR + rL*uL
       f2 = 1.d0/( rh*( aR-aL ) )
       f1 = f2*rh;  f2 = f2*( aR-aL )            ! 1/(aR-aL), 1/rh
       aM = f2*( aR*rR*uR - aL*rL*uL - ( rR*uR*uR - nR*nR + tR ) + ( rL*uL*uL - nL*nL + tL ) )
       vh = f2*( aR*rR*vR - aL*rL*vL - fRv + fLv )
       wh = f2*( aR*rR*wR - aL*rL*wL - fRw + fLw )
       Bh = f1*( aR*nR - aL*nL )
       yh = f1*( aR*yR - aL*yL - fRy + fLy )
       zh = f1*( aR*zR - aL*zL - fRz + fLz )

       ! star states (divisions are the main cost, so several share one)
       qL = rL*( aL-uL );  qR = rR*( aR-uR )
       if( low ) then
          pt = ( qR*tL - qL*tR + psi(i)*qL*qR*( uR-uL ) )/( qR-qL )
       else
          pt = tL + qL*( aM-uL )
       endif
       f1 = 1.d0/( ( aL-aM )*( aR-aM ) )
       iL = f1*( aR-aM );  iR = f1*( aL-aM )     ! 1/(aL-aM), 1/(aR-aM)
       rLs = qL*iL;  rRs = qR*iR
       cL = sqrt( rLs );  cR = sqrt( rRs )
       single = hllc .or. ( aM-aL )*cL <= hllg_factor*abs(Bh) .or. ( aR-aM )*cR <= hllg_factor*abs(Bh)
       if( single ) then
          vLs = vh;  wLs = wh;  yLs = yh;  zLs = zh
          vRs = vh;  wRs = wh;  yRs = yh;  zRs = zh
       else
          h1 = qL*( aL-aM ) - Bh*Bh;  h2 = qR*( aR-aM ) - Bh*Bh
          f1 = 1.d0/( h1*h2 );  h1 = f1*h1;  h2 = f1*h2       ! h2 = 1/(left one), h1 = 1/(right one)
          f2 = h2*( qL*( aL-uL ) - Bh*Bh );  yLs = yL*f2;  zLs = zL*f2
          f2 = h2*Bh*( aM-uL );              vLs = vL - f2*yL;  wLs = wL - f2*zL
          f2 = h1*( qR*( aR-uR ) - Bh*Bh );  yRs = yR*f2;  zRs = zR*f2
          f2 = h1*Bh*( aM-uR );              vRs = vR - f2*yR;  wRs = wR - f2*zR
       endif

       left = aM >= 0.d0
       if( left ) then
          s = -1.d0
          rS = rL; uS = uL; vS = vL; wS = wL; nS = nL; yS = yL; zS = zL; eS = eL; bS = bL; tS = tL
          aS = aL;  rSs = rLs;  vSs = vLs;  wSs = wLs;  ySs = yLs;  zSs = zLs;  qS = cL;  iS = iL
       else
          s = 1.d0
          rS = rR; uS = uR; vS = vR; wS = wR; nS = nR; yS = yR; zS = zR; eS = eR; bS = bR; tS = tR
          aS = aR;  rSs = rRs;  vSs = vRs;  wSs = wRs;  ySs = yRs;  zSs = zRs;  qS = cR;  iS = iR
       endif
       eSs = iS*( ( aS-uS )*eS - tS*uS + pt*aM + Bh*( bS - aM*Bh - vSs*ySs - wSs*zSs ) )

       ! between the Alfven waves
       sg  = sign( 1.d0, Bh )
       f1  = 1.d0/( ( cL+cR )*qS )
       a1  = aM + s*abs(Bh)*f1*( cL+cR )
       f1  = f1*qS
       v2s = f1*( cL*vLs + cR*vRs + ( yRs-yLs )*sg )
       w2s = f1*( cL*wLs + cR*wRs + ( zRs-zLs )*sg )
       y2s = f1*( cL*yRs + cR*yLs + cL*cR*( vRs-vLs )*sg )
       z2s = f1*( cL*zRs + cR*zLs + cL*cR*( wRs-wLs )*sg )
       e2s = eSs + s*sg*qS*( vSs*ySs + wSs*zSs - v2s*y2s - w2s*z2s )
       if( single ) a1 = 0.d0
       if( left ) then
          aS = min( aS, 0.d0 );  a1 = min( a1, 0.d0 )
       else
          aS = max( aS, 0.d0 );  a1 = max( a1, 0.d0 )
       endif
       if( aS == 0.d0 ) a1 = 0.d0

       F(i,ro)  = rS*uS + aS*( rSs - rS )
       F(i,mn)  = rS*uS*uS - nS*nS + tS + aS*( rSs*aM - rS*uS )
       F(i,mt1) = rS*uS*vS - nS*yS + aS*( rSs*vSs - rS*vS ) + a1*rSs*( v2s-vSs )
       F(i,mt2) = rS*uS*wS - nS*zS + aS*( rSs*wSs - rS*wS ) + a1*rSs*( w2s-wSs )
       F(i,en)  = ( eS + tS )*uS - bS*nS + aS*( eSs - eS ) + a1*( e2s-eSs )
       F(i,bt1) = uS*yS - nS*vS + aS*( ySs - yS ) + a1*( y2s-ySs )
       F(i,bt2) = uS*zS - nS*wS + aS*( zSs - zS ) + a1*( z2s-zSs )
    enddo
  end subroutine contact_block

end module flux_solver_mod
