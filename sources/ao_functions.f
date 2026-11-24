!! *********************************************************************** !!
!! BASIS FUNCTIONS AT A POINT, for analyses that work point by point      !!
!! instead of on the integration grid (DFT-DM1, OS-CENTROID):             !!
!!   gpoints   -- value and gradient of every basis function at a point   !!
!!   aofunct   -- value of one basis function at a point                  !!
!!   gxfunct, gyfunct, gzfunct -- x, y, z derivative of the basis         !!
!!                function selected in common /actual_bf/ (drho_xyz)      !!
!!   atsphere  -- radius of each atom's trust sphere (OS-CENTROID)        !!
!!   angle     -- cosine of the angle between two vectors                 !!
!!   ao_at_point -- value, gradient and Hessian of every basis function   !!
!!                at a point, primitives screened (QTAIM)                 !!
!!   gauss_1d  -- one Cartesian factor of a primitive and its first two   !!
!!                derivatives (ao_at_point)                               !!
!! *********************************************************************** !!

!! ----------------------------------------------------------------------
!! subroutine: gpoints
!! Value and gradient of every basis function at the point (x,y,z).
!! arguments:
!!   x,y,z             (in)   the point (bohr)
!!   gxchp,gychp,gzchp (out)  (igr) x, y, z derivatives
!!   aochp             (out)  (igr) values
!! author:
!! ----------------------------------------------------------------------
      subroutine gpoints(x,y,z,gxchp,gychp,gzchp,aochp)
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common/actual_bf/iact,jat,icenter
!! DFT-DM1 calls this from an OMP-parallelized loop (dft_dm1.f) -- each   !!
!! thread needs its own iact, not one shared across all of them.         !!
!$OMP THREADPRIVATE(/actual_bf/)
      common /nat/ nat,igr,ifg,idum(4)
      dimension gxchp(igr),gychp(igr),gzchp(igr),aochp(igr)

      do i=1,igr
       iact=i
       gxchp(iact)=gxfunct(x,y,z)
       gychp(iact)=gyfunct(x,y,z)
       gzchp(iact)=gzfunct(x,y,z)
       aochp(iact)=aofunct(iact,x,y,z)
      end do
      return
      end

!! ***** !!

!! ----------------------------------------------------------------------
!! functions: gxfunct, gyfunct, gzfunct
!! x, y and z derivative at (x,y,z) of the basis function selected in
!! common /actual_bf/, through drho_xyz (dft_dm1.f).
!! arguments:
!!   x,y,z (in)  the point (bohr)
!! author:
!! ----------------------------------------------------------------------
      function gxfunct(x,y,z)
      IMPLICIT REAL*8(A-H,O-Z)
      gxfunct=drho_xyz(x,y,z,1)
      return
      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: aofunct
!! Value of basis function iact at the point (x,y,z): its contracted
!! Cartesian Gaussian primitives (basis_set).
!! arguments:
!!   iact  (in)  basis function
!!   x,y,z (in)  the point (bohr)
!! author:
!! ----------------------------------------------------------------------
      function aofunct(iact,x,y,z)
      use basis_set
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /nat/ nat,igr,ifg,idum(4)
      
      iactat=ihold(iact)
      f=0.d0
!! xx/yy/zz, not x/y/z: the arguments are gpoints' own point, which it   !!
!! reuses for every basis function                                      !!
      xx=x-coord(1,iactat)
      yy=y-coord(2,iactat)
      zz=z-coord(3,iactat)
      rr=dsqrt(xx**2+yy**2+zz**2)
      k=1
      do while(nprimbas(k,iact).ne.0)
       ipr=nprimbas(k,iact)
       nn=nlm(ipr,1)
       ll=nlm(ipr,2)
       mm=nlm(ipr,3)
       f=f+(xx**nn)*(yy**ll)*(zz**mm)*dexp(-expp(ipr)*(rr**2))*coefpb(ipr,iact)
       k=k+1
      enddo
      aofunct=f
      
      return
      end

!! ---- !!
      function gyfunct(x,y,z)
      IMPLICIT REAL*8(A-H,O-Z)
      gyfunct=drho_xyz(x,y,z,2)
      return
      end

!! ---- !!
      function gzfunct(x,y,z)
      IMPLICIT REAL*8(A-H,O-Z)
      gzfunct=drho_xyz(x,y,z,3)
      return
      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: atsphere
!! OS-CENTROID: the trust-sphere radius of each atom. Its radial shells
!! (beyond 0.15 bohr) are scanned from the last one; the radius is the
!! shell just before the first one where, at some angular point, the
!! density gradient deviates more than 45 degrees from the direction to
!! the nucleus.
!! arguments: none (grid and geometry via COMMON, radii in /nna/)
!! author:
!! ----------------------------------------------------------------------
      subroutine atsphere()
      use basis_set
      implicit real*8 (a-h,o-z)
      include 'parameter.h'
      common /quadrat/th(1000),ph(1000),w(1000),wr(500),Xr(500)
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /nna/ xnonradi(maxnna),atsphradi(maxat),nna
      common /gridp/Nrad,Nang
      common/pha2/pha,phb,rr00

       xangle=cos(45.0d0*pi/180.0d0)
       tres=0.15d0 
       do i=1,nat
        atsphradi(i)=0.0d0
        do irad=nrad,1,-1
         if(xr(irad).gt.tres)then
          do iang=1,nang
           thx=th(iang)
           fix=ph(iang)
           rr=xr(irad)
           xabs0=rr*dsin(thx)*dcos(fix)
           yabs0=rr*dsin(thx)*dsin(fix)
           zabs0=rr*dcos(thx)
           xabs=dcos(phb)*xabs0+dsin(phb)*yabs0
           yabs=-dcos(pha)*dsin(phb)*xabs0+dcos(pha)*dcos(phb)*yabs0+dsin(pha)*zabs0
           zabs=dsin(pha)*dsin(phb)*xabs0-dsin(pha)*dcos(phb)*yabs0+dcos(pha)*zabs0
           x=xabs+coord(1,i)
           y=yabs+coord(2,i)
           z=zabs+coord(3,i)
           gx=dfunctxyz(1,x,y,z)
           gy=dfunctxyz(2,x,y,z)
           gz=dfunctxyz(3,x,y,z)
           if(angle(-xabs,-yabs,-zabs,gx,gy,gz).lt.xangle) go to 44
          end do  
         end if
        end do   
44     continue
       atsphradi(i)=xr(irad+1)
      end do 
      end 

!! ***** !!

!! ----------------------------------------------------------------------
!! function: angle
!! Cosine of the angle between the vectors (x,y,z) and (xx,yy,zz).
!! arguments:
!!   x,y,z, xx,yy,zz (in)  the two vectors
!! author:
!! ----------------------------------------------------------------------
       function angle(x,y,z,xx,yy,zz)
       implicit none
       double precision x,y,z,xx,yy,zz
       double precision angle

       angle=((x*xx+y*yy+z*zz)/(dsqrt((x)**2.+(y)**2.+(z)**2.)*dsqrt((xx)**2.+(yy)**2.+(zz)**2.)))

       end function angle

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: ao_at_point
!! Value, gradient and Hessian of every basis function at one point, in a
!! single pass over the Cartesian primitives. A primitive whose Gaussian
!! factor exp(-alpha r^2) is below exp(-50) at the point is set to zero.
!! Thread-safe: no COMMON block, no allocation, every work array comes
!! from the caller.
!! arguments:
!!   r    (in)   (3) the point (bohr)
!!   nder (in)   0 values only, 1 also the gradient, 2 also the Hessian
!!   prim (out)  (10,numprim) work array: the primitives at the point
!!   ao   (out)  (10,nbasis) the basis functions at the point, component
!!               1 value, 2-4 d/dx d/dy d/dz, 5-10 d2/dxx dyy dzz dxy
!!               dxz dyz (only the first 1, 4 or 10 are set, by nder)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine ao_at_point(r,nder,prim,ao)
      use basis_set, only: numprim,nbasis,nlm,iptoat,expp,coefpb,
     +  nprimbas,coord
      implicit none
      double precision, intent(in) :: r(3)
      integer, intent(in) :: nder
      double precision, intent(out) :: prim(10,numprim),ao(10,nbasis)
      double precision, parameter :: expcut=50.0d0
      double precision :: dx,dy,dz,r2,alpha,e,c
      double precision :: px(0:2),py(0:2),pz(0:2)
      integer :: ip,ia,ncomp,mu,k,ic

!! number of components asked for: value, + gradient, + Hessian !!
      ncomp=1
      if(nder.ge.1) ncomp=4
      if(nder.ge.2) ncomp=10

!! every primitive once: x^l y^m z^n exp(-alpha r^2) about its atom, !!
!! with the derivatives built factor by factor (gauss_1d)            !!
      do ip=1,numprim
        ia=iptoat(ip)
        dx=r(1)-coord(1,ia)
        dy=r(2)-coord(2,ia)
        dz=r(3)-coord(3,ia)
        r2=dx*dx+dy*dy+dz*dz
        alpha=expp(ip)
        if(alpha*r2.gt.expcut) then
          prim(1:ncomp,ip)=0.0d0
          cycle
        end if
        e=dexp(-alpha*r2)
        call gauss_1d(nlm(ip,1),alpha,dx,nder,px)
        call gauss_1d(nlm(ip,2),alpha,dy,nder,py)
        call gauss_1d(nlm(ip,3),alpha,dz,nder,pz)
        prim(1,ip)=px(0)*py(0)*pz(0)*e
        if(nder.ge.1) then
          prim(2,ip)=px(1)*py(0)*pz(0)*e
          prim(3,ip)=px(0)*py(1)*pz(0)*e
          prim(4,ip)=px(0)*py(0)*pz(1)*e
        end if
        if(nder.ge.2) then
          prim(5,ip)=px(2)*py(0)*pz(0)*e
          prim(6,ip)=px(0)*py(2)*pz(0)*e
          prim(7,ip)=px(0)*py(0)*pz(2)*e
          prim(8,ip)=px(1)*py(1)*pz(0)*e
          prim(9,ip)=px(1)*py(0)*pz(1)*e
          prim(10,ip)=px(0)*py(1)*pz(1)*e
        end if
      end do

!! basis functions: contractions of their primitives (coefpb holds the !!
!! normalization and, for pure functions, the Cartesian combination)   !!
      do mu=1,nbasis
        ao(1:ncomp,mu)=0.0d0
        k=1
        do while(nprimbas(k,mu).ne.0)
          ip=nprimbas(k,mu)
          c=coefpb(ip,mu)
          do ic=1,ncomp
            ao(ic,mu)=ao(ic,mu)+c*prim(ic,ip)
          end do
          k=k+1
        end do
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: gauss_1d
!! One Cartesian factor of a primitive, f(x) = x^n exp(-alpha x^2), and
!! its derivatives, without the exponential (the caller multiplies by
!! exp(-alpha r^2) once): p(0) = x^n, p(1) = n x^(n-1) - 2 alpha x^(n+1),
!! p(2) = n(n-1) x^(n-2) - 2 alpha (2n+1) x^n + 4 alpha^2 x^(n+2).
!! arguments:
!!   n     (in)   power of x
!!   alpha (in)   Gaussian exponent
!!   x     (in)   coordinate relative to the atom (bohr)
!!   nder  (in)   highest derivative wanted (0, 1 or 2)
!!   p     (out)  (0:2) the factor and its derivatives
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine gauss_1d(n,alpha,x,nder,p)
      implicit none
      integer, intent(in) :: n,nder
      double precision, intent(in) :: alpha,x
      double precision, intent(out) :: p(0:2)
      double precision :: xn

      xn=x**n
      p(0)=xn
      if(nder.ge.1) then
        p(1)=-2.0d0*alpha*xn*x
        if(n.ge.1) p(1)=p(1)+dble(n)*x**(n-1)
      end if
      if(nder.ge.2) then
        p(2)=-2.0d0*alpha*dble(2*n+1)*xn+4.0d0*alpha*alpha*xn*x*x
        if(n.ge.2) p(2)=p(2)+dble(n*(n-1))*x**(n-2)
      end if

      end
