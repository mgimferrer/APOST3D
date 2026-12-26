!! *********************************************************************** !!
!! ATOM-CENTERED INTEGRATION GRID -- radial (Gauss-Legendre, mapped to      !!
!! [0,inf) via LEGZO below) x angular (Lebedev-Laikov, Lebedev-Laikov.F).   !!
!! Only APOST-3D-specific driver is quad; LEGZO is a standard               !!
!! published algorithm, left untouched (same treatment as util.f's svd).   !!
!!   quad  -- builds one atom's radial/angular grid (xr/wr/th/ph, all in    !!
!!            integration_grid) for the given point counts                 !!
!!   lebedev_angles -- one Lebedev-Laikov grid, as angles and weights    !!
!!   LEGZO -- Legendre-polynomial zeros/weights for Gauss-Legendre          !!
!!            quadrature on [-1,1] (external algorithm, see its own        !!
!!            header)                                                      !!
!! *********************************************************************** !!

!! ***** !!

!! ********************************************************************* !!
!! subroutine: quad                                                      !!
!! purpose: builds the radial (xr/wr) and angular (th/ph, from the       !!
!!   Lebedev-Laikov tables) grid point arrays for one atom, into the      !!
!!   integration_grid module.                                            !!
!! arguments:                                                            !!
!!   Nrad0    (in) -- number of radial points                            !!
!!   Npoints  (in) -- number of angular (Lebedev) points                 !!
!! author:                                                                !!
!! ********************************************************************* !!
       subroutine quad(Nrad0,Npoints)
       use integration_grid
       implicit double precision(a-h,o-z)

       r=rr00

!! parallelization: not worth it -- called a handful of times per job    !!
!! (once per distinct grid setup, not per atom or per grid point), so    !!
!! its cost is negligible regardless of system size.                     !!
!! radial part: Gauss-Legendre zeros/weights on [-1,1] (LEGZO), remapped !!
!! to [0,inf) -- rr00 sets the point at which half the mass has been     !!
!! distributed. Other radial quadratures existed in older development    !!
!! versions, superseded by this one.                                     !!
       CALL LEGZO(Nrad0,XR,WR)
       do i=1,nrad0
         wR(i)=2.0d0*r*wr(i)/(1.0d0-Xr(i))**2.0d0
         XR(i)=R*(Xr(i)+1.0d0)/(1.0d0-Xr(i))
       end do

       call lebedev_angles(npoints,th,ph,w)

       end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: lebedev_angles
!! Points of a Lebedev-Laikov grid as angles, and their weights (sum 1).
!! arguments:
!!   npoints (in)   number of points, one of leved (integration_grid)
!!   th, ph  (out)  (npoints) polar and azimuthal angles
!!   w       (out)  (npoints) weights
!! author: PSalse
!! ----------------------------------------------------------------------
       subroutine lebedev_angles(npoints,th,ph,w)
       use integration_grid, only: maxang
       implicit double precision(a-h,o-z)
       dimension th(npoints),ph(npoints),w(npoints)
       double precision x(maxang),y(maxang),z(maxang)

       if(npoints.eq.6)     CALL LD0006(X,Y,Z,W,N)
       if(npoints.eq.14)    CALL LD0014(X,Y,Z,W,N)
       if(npoints.eq.26)    CALL LD0026(X,Y,Z,W,N)
       if(npoints.eq.38)    CALL LD0038(X,Y,Z,W,N)
       if(npoints.eq.50)    CALL LD0050(X,Y,Z,W,N)
       if(npoints.eq.74)    CALL LD0074(X,Y,Z,W,N)
       if(npoints.eq.86)    CALL LD0086(X,Y,Z,W,N)
       if(npoints.eq.110)   CALL LD0110(X,Y,Z,W,N)
       if(npoints.eq.146)   CALL LD0146(X,Y,Z,W,N)
       if(npoints.eq.170)   CALL LD0170(X,Y,Z,W,N)
       if(npoints.eq.194)   CALL LD0194(X,Y,Z,W,N)
       if(npoints.eq.230)   CALL LD0230(X,Y,Z,W,N)
       if(npoints.eq.266)   CALL LD0266(X,Y,Z,W,N)
       if(npoints.eq.302)   CALL LD0302(X,Y,Z,W,N)
       if(npoints.eq.350)   CALL LD0350(X,Y,Z,W,N)
       if(npoints.eq.434)   CALL LD0434(X,Y,Z,W,N)
       if(npoints.eq.590)   CALL LD0590(X,Y,Z,W,N)
       if(npoints.eq.770)   CALL LD0770(X,Y,Z,W,N)
       if(npoints.eq.974)   CALL LD0974(X,Y,Z,W,N)
       if(npoints.eq.1202)  CALL LD1202(X,Y,Z,W,N)
       if(npoints.eq.1454)  CALL LD1454(X,Y,Z,W,N)
       if(npoints.eq.1730)  CALL LD1730(X,Y,Z,W,N)
       if(npoints.eq.2030)  CALL LD2030(X,Y,Z,W,N)
       if(npoints.eq.2354)  CALL LD2354(X,Y,Z,W,N)
       if(npoints.eq.2702)  CALL LD2702(X,Y,Z,W,N)
       if(npoints.eq.3074)  CALL LD3074(X,Y,Z,W,N)
       if(npoints.eq.3470)  CALL LD3470(X,Y,Z,W,N)
       if(npoints.eq.3890)  CALL LD3890(X,Y,Z,W,N)
       if(npoints.eq.4334)  CALL LD4334(X,Y,Z,W,N)
       if(npoints.eq.4802)  CALL LD4802(X,Y,Z,W,N)
       if(npoints.eq.5294)  CALL LD5294(X,Y,Z,W,N)
       if(npoints.eq.5810)  CALL LD5810(X,Y,Z,W,N)

       do iang=1,npoints
         xx=x(iang)
         yy=y(iang)
         zz=z(iang)
         th(iang)=dacos(zz)
         if(dsin(th(iang)).ne.0.0) then 
           xs=xx/dsin(th(iang))
           if(xs.gt.1.0d0) xs=1.0d0
           if(xs.lt.-1.0d0) xs=-1.0d0
           ph(iang)=dacos(xs)
           if(yy.lt.0.0) ph(iang)=-ph(iang)
         else
         ph(iang)=0.0
         end if
       end do

       end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: LEGZO
!! Zeros of the Legendre polynomial P_n(x) in [-1,1] and the weights of
!! the Gauss-Legendre quadrature of order n (S. Zhang and J. Jin,
!! Computation of Special Functions, Wiley 1996). Kept as published.
!! arguments:
!!   n (in)   order of the Legendre polynomial
!!   x (out)  (n) zeros
!!   w (out)  (n) weights
!! author: S. Zhang, J. Jin
!! ----------------------------------------------------------------------
        SUBROUTINE LEGZO(N,X,W)
        IMPLICIT DOUBLE PRECISION (A-H,O-Z)
        DIMENSION X(N),W(N)
        N0=(N+1)/2
        DO 45 NR=1,N0
           Z=DCOS(3.1415926D0*(NR-0.25D0)/N)
10         Z0=Z
           P=1.0D0
           DO 15 I=1,NR-1
15            P=P*(Z-X(I))
           F0=1.0D0
           IF (NR.EQ.N0.AND.N.NE.2*INT(N/2)) Z=0.0D0
           F1=Z
           DO 20 K=2,N
              PF=(2.0D0-1.0D0/K)*Z*F1-(1.0D0-1.0D0/K)*F0
              PD=K*(F1-Z*PF)/(1.0D0-Z*Z)
              F0=F1
20            F1=PF
           IF (Z.EQ.0.0) GO TO 40
           FD=PF/P
           Q=0.0D0
           DO 35 I=1,NR
              WP=1.0D0
              DO 30 J=1,NR
                 IF (J.NE.I) WP=WP*(Z-X(J))
30            CONTINUE
35            Q=Q+WP
           GD=(PD-Q*FD)/P
           Z=Z-FD/GD
           IF (DABS(Z-Z0).GT.DABS(Z)*1.0D-15) GO TO 10
40         X(NR)=Z
           X(N+1-NR)=-Z
           W(NR)=2.0D0/((1.0D0-Z*Z)*PD*PD)
45         W(N+1-NR)=W(NR)
        RETURN
        END

