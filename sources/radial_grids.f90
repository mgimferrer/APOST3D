!! ----------------------------------------------------------------------
!! RADIAL QUADRATURES -- points r and weights w for the integral of f(r)
!! from 0 to infinity, sum_k w(k) f(r(k)). The r^2 of the volume element
!! is not in the weights. Points from the nucleus outwards.
!!   radial_m4       -- M4 of Treutler and Ahlrichs
!!   radial_legendre -- Gauss-Legendre, r = r0 (1+x)/(1-x)
!!   radial_de       -- double exponential, r = exp(x - exp(-x))
!! To add a quadrature: a routine here, and its name and lengths in
!! atomic_grids.f90 (radial_names, radial_points).
!! ----------------------------------------------------------------------

   MODULE radial_grids
   implicit none
   double precision, parameter, private :: pi=3.14159265358979324d0

   CONTAINS

!! ----------------------------------------------------------------------
!! subroutine: radial_m4
!! M4 quadrature (O. Treutler, R. Ahlrichs, J. Chem. Phys. 1995, 102,
!! 346): r = xi/ln2 (1+x)^0.6 ln(2/(1-x)) at the Gauss-Chebyshev points of
!! the second kind. Half of the points are closer than xi (x = 0).
!! With x = -cos(t): 1+x = 2 sin^2(t/2), 1-x = 2 cos^2(t/2).
!! arguments:
!!   n  (in)   number of points
!!   xi (in)   length of the map (bohr)
!!   r  (out)  (n) points (bohr)
!!   w  (out)  (n) weights
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE radial_m4(n,xi,r,w)
   integer, intent(in) :: n
   double precision, intent(in) :: xi
   double precision, intent(out) :: r(n),w(n)
   double precision :: t,xp,xm,xlog,fac
   integer :: k

   do k=1,n
     t=dble(k)*pi/dble(n+1)
     xp=2.0d0*sin(0.5d0*t)**2
     xm=2.0d0*cos(0.5d0*t)**2
     xlog=log(2.0d0/xm)
     fac=xi/log(2.0d0)*xp**0.6d0
     r(k)=fac*xlog
     w(k)=pi/dble(n+1)*sin(t)*fac*(0.6d0*xlog/xp+1.0d0/xm)
   end do

   END SUBROUTINE radial_m4

!! ----------------------------------------------------------------------
!! subroutine: radial_legendre
!! Gauss-Legendre quadrature with the map r = r0 (1+x)/(1-x) (A. D. Becke,
!! J. Chem. Phys. 1988, 88, 2547): half of the points are closer than r0.
!! Same map as quad, which uses one r0 for all atoms.
!! arguments:
!!   n  (in)   number of points
!!   r0 (in)   length of the map (bohr)
!!   r  (out)  (n) points (bohr)
!!   w  (out)  (n) weights
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE radial_legendre(n,r0,r,w)
   integer, intent(in) :: n
   double precision, intent(in) :: r0
   double precision, intent(out) :: r(n),w(n)
   double precision :: x(n),wx(n)
   integer :: k

!! nodes in descending order !!
   call gauss_legendre(n,x,wx)
   do k=1,n
     r(k)=r0*(1.0d0+x(n+1-k))/(1.0d0-x(n+1-k))
     w(k)=wx(n+1-k)*2.0d0*r0/(1.0d0-x(n+1-k))**2
   end do

   END SUBROUTINE radial_legendre

!! ----------------------------------------------------------------------
!! subroutine: radial_de
!! Double exponential quadrature (M. Mitani, Theor. Chem. Acc. 2011, 130,
!! 645): r = exp(x - exp(-x)) at equally spaced x, from r = rmin to rmax.
!! arguments:
!!   n    (in)   number of points, at least 2
!!   rmin (in)   first point (bohr)
!!   rmax (in)   last point (bohr)
!!   r    (out)  (n) points (bohr)
!!   w    (out)  (n) weights
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE radial_de(n,rmin,rmax,r,w)
   integer, intent(in) :: n
   double precision, intent(in) :: rmin,rmax
   double precision, intent(out) :: r(n),w(n)
   double precision :: x1,h,x
   integer :: k

   x1=de_inverse(log(rmin))
   h=(de_inverse(log(rmax))-x1)/dble(n-1)
   do k=1,n
     x=x1+dble(k-1)*h
     r(k)=exp(x-exp(-x))
     w(k)=h*r(k)*(1.0d0+exp(-x))
   end do

   END SUBROUTINE radial_de

!! ----------------------------------------------------------------------
!! function: de_inverse
!! The x with x - exp(-x) = y, by Newton's method. The function grows and
!! is concave, so from a start below the root no step goes past it.
!! arguments:
!!   y (in)  value of x - exp(-x)
!! author: MGimf
!! ----------------------------------------------------------------------
   DOUBLE PRECISION FUNCTION de_inverse(y)
   double precision, intent(in) :: y
   double precision :: x,dx
   integer :: it

   x=min(y,0.0d0)
   if(y.lt.-1.0d0) x=-log(-y)
   do it=1,100
     dx=(x-exp(-x)-y)/(1.0d0+exp(-x))
     x=x-dx
     if(abs(dx).lt.1.0d-14*max(1.0d0,abs(x))) exit
   end do
   de_inverse=x

   END FUNCTION de_inverse

   END MODULE radial_grids
