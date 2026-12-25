!! *********************************************************************** !!
!! QTAIM -- atoms as the basins of the electron density (R. F. W. Bader,   !!
!! Atoms in Molecules, Oxford 1990): every point belongs to the nucleus    !!
!! that its steepest-ascent path of the density ends at.                   !!
!! Density at a point:                                                     !!
!!   rho_factor_setup -- writes the density matrix as a sum of squares     !!
!!                       (qtaim_mod), once per run                         !!
!!   rho_lwork        -- size of the work array of rho_at_point            !!
!!   rho_at_point     -- density, gradient and Hessian at a point          !!
!! Core densities of ECP atoms (they shape the density, and the charges  !!
!! count them where they lie):                                           !!
!!   rho_core_setup   -- finds the ECP atoms and their core-density tables !!
!!                       (ecp_core_data.f), stops when one is missing      !!
!!   core_at_point    -- adds the core densities to a density, gradient    !!
!!                       and Hessian (called by rho_at_point)              !!
!!   core_radial      -- one core density and its radial derivatives      !!
!!   spline_uniform   -- natural cubic spline on uniform points            !!
!!   atom_nuclear_charges -- atomic numbers and nuclear charges of the     !!
!!                       atoms (common /coord/)                            !!
!! Critical points of the density:                                         !!
!!   cp_search        -- all critical points, from a seed hierarchy, with  !!
!!                       the Poincare-Hopf check                           !!
!!   cp_bond_ends     -- the two attractors of each bond critical point    !!
!! Gradient paths and beta-spheres:                                       !!
!!   gp_trace         -- follows the gradient path of a point to its       !!
!!                       attractor (adaptive Dormand-Prince 5(4))          !!
!!   gp_dir           -- the direction of a gradient path at a point       !!
!!   gp_capture       -- the attractor whose sphere contains a point       !!
!!   beta_setup       -- the beta-sphere of every attractor                !!
!! Atomic surfaces along rays:                                            !!
!!   surf_atom        -- crossings of every ray of one atom with its       !!
!!                       atomic surface                                    !!
!!   surf_in          -- is a point in the atom's basin (traced path)      !!
!!   surf_bisect      -- locates one crossing by bisection                 !!
!!   surf_ray_end     -- where a ray ends (density, largest radius)        !!
!!   surf_hmax        -- largest step of the surface search at a point     !!
!!   cp_check         -- stops on a non-nuclear attractor or a nucleus     !!
!!                       without a maximum, warns when Poincare-Hopf fails !!
!!   cp_newton        -- eigenvector-following Newton search for a         !!
!!                       critical point of a given signature               !!
!!   cp_add           -- classifies a critical point, merges duplicates    !!
!!   cp_reset         -- empties the list of critical points               !!
!!   sym3_eig         -- eigenvalues and eigenvectors of a 3x3 symmetric   !!
!!                       matrix                                            !!
!! Topology (output and results file):                                   !!
!!   cp_rings         -- the atoms around each ring and cage point         !!
!!   cp_descend       -- downhill path from a ring critical point          !!
!!   qtaim_topology_print -- the bond, ring and cage critical point tables !!
!!   qtaim_json       -- the qtaim block of the results file               !!
!!   qtp_bond_list    -- the bond critical points, sorted by atom pair     !!
!! Basin grid (integration over the atoms):                               !!
!!   generic_rotation -- fixed rotation that turns the rays and test       !!
!!                       points off the coordinate planes                  !!
!!   grid_rotation    -- the rotations of the grids of a combined basin    !!
!!   qtaim_grid       -- builds the rays and radial points of every atom   !!
!!                       (qtaim_mod), once per run, for grid_setup         !!
!!   qg_outer         -- surface and basin points of one grid of rays      !!
!!   qg_sums          -- L(A), electrons and core electrons over points    !!
!!   qg_combine       -- weights of the grids that make L(A) zero          !!
!!   qg_stretch       -- Gauss-Legendre points of one stretch of a ray     !!
!!   gauss_legendre   -- Gauss-Legendre nodes and weights of any order     !!
!! *********************************************************************** !!

!! ----------------------------------------------------------------------
!! subroutine: rho_factor_setup
!! Writes the density as a sum of squares, rho = sum_k d_k phi_k^2, from
!! the eigenvectors of the density matrix P in the AO basis (P = V d V^T,
!! phi_k = sum_mu V(mu,k) chi_mu). The factorization is exact for any
!! density in p (SCF, total UHF/UKS, correlated) up to the eigenvalues
!! dropped: those below 1e-8 of the largest. A .fchk prints P with 8
!! significant digits, which leaves eigenvalues of about 1e-9 where P
!! has none, so the cut keeps exactly the occupied orbitals of a single
!! determinant (and every natural orbital above the noise of a
!! correlated density), and a density evaluation costs nbasis x
!! nrho_vec instead of nbasis^2.
!! arguments: none (reads p from ao_matrices, fills qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine rho_factor_setup()
      use ao_matrices, only: p
      use basis_set, only: nbasis
      use qtaim_mod
      implicit none
      double precision, parameter :: thr=1.0d-8
      double precision, allocatable :: a(:,:),x(:,:)
      double precision :: dmax
      integer :: k,nk

      allocate(a(nbasis,nbasis),x(nbasis,nbasis))
      a(1:nbasis,1:nbasis)=p(1:nbasis,1:nbasis)
      call diagonalize(nbasis,nbasis,a,x,0)

!! the eigenvalues can be negative (an MP2 relaxed density): keep the !!
!! sign, compare magnitudes                                            !!
      dmax=0.0d0
      do k=1,nbasis
        dmax=max(dmax,abs(a(k,k)))
      end do
      nk=0
      do k=1,nbasis
        if(abs(a(k,k)).gt.thr*dmax) nk=nk+1
      end do

      if(allocated(rho_vec)) deallocate(rho_vec,rho_occ,rho_vt)
      allocate(rho_vec(nbasis,nk),rho_occ(nk),rho_vt(nk,nbasis))
      nrho_vec=0
      do k=1,nbasis
        if(abs(a(k,k)).gt.thr*dmax) then
          nrho_vec=nrho_vec+1
          rho_occ(nrho_vec)=a(k,k)
          rho_vec(1:nbasis,nrho_vec)=x(1:nbasis,k)
          rho_vt(nrho_vec,1:nbasis)=x(1:nbasis,k)
        end if
      end do

      deallocate(a,x)
      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: rho_lwork
!! Size of the work array that rho_at_point needs: room for every
!! primitive and every basis function with value, gradient and Hessian,
!! and for the four sums phi_k, grad phi_k of every density vector.
!! Each OpenMP thread allocates its own.
!! arguments: none
!! author: MGimf
!! ----------------------------------------------------------------------
      integer function rho_lwork()
      use basis_set, only: numprim,nbasis
      implicit none

      rho_lwork=10*numprim+14*nbasis
      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: rho_at_point
!! Electron density, its gradient and its Hessian at one point, from the
!! sum of squares of rho_factor_setup, plus the core densities of the ECP
!! atoms once rho_core_setup has run: rho = sum_k d_k phi_k^2,
!! grad rho = 2 sum_k d_k phi_k grad phi_k, and
!! d2rho/dxi dxj = 2 sum_k d_k (dphi_k/dxi dphi_k/dxj + phi_k d2phi_k/dxi dxj).
!! Thread-safe: the work array comes from the caller (rho_lwork).
!! arguments:
!!   r    (in)    (3) the point (bohr)
!!   nder (in)    0 density only, 1 also the gradient, 2 also the Hessian
!!   rho  (out)   the density
!!   grad (out)   (3) its gradient (zero when nder = 0)
!!   hess (out)   (3,3) its Hessian (zero when nder < 2)
!!   work (inout) (rho_lwork()) work array
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine rho_at_point(r,nder,rho,grad,hess,work)
      use basis_set, only: numprim,nbasis
      use qtaim_mod
      implicit none
      double precision, intent(in) :: r(3)
      integer, intent(in) :: nder
      double precision, intent(out) :: rho,grad(3),hess(3,3)
      double precision, intent(inout) :: work(*)
      double precision :: phi(10),v,d
      integer :: k,mu,ic,ncomp,iao,iphi,i,j
!! position of d2/dxi dxj among the 10 components of ao_at_point !!
      integer, parameter :: ih(3,3)=reshape((/5,8,9,8,6,10,9,10,7/),
     +  (/3,3/))

      ncomp=1
      if(nder.ge.1) ncomp=4
      if(nder.ge.2) ncomp=10

!! basis functions at the point: work(1:10*numprim) holds the !!
!! primitives, the basis functions start after them           !!
      iao=10*numprim+1
      call ao_at_point(r,nder,work(1),work(iao))

      rho=0.0d0
      grad=0.0d0
      hess=0.0d0

!! density and gradient (nearly every call): the sums of rho_phi_sums, !!
!! which skips the basis functions that are zero at the point           !!
      if(nder.le.1) then
        iphi=iao+10*nbasis
        call rho_phi_sums(ncomp,work(iao),work(iphi))
        do k=1,nrho_vec
          d=rho_occ(k)
          v=work(iphi+k-1)
          rho=rho+d*v*v
          if(nder.ge.1) then
            do i=1,3
              grad(i)=grad(i)+2.0d0*d*v*work(iphi+i*nrho_vec+k-1)
            end do
          end if
        end do

      else

!! with the Hessian: every component of phi_k, one vector at a time !!
        do k=1,nrho_vec

!! phi_k and its derivatives: the basis functions of component ic !!
!! sit at work(iao+10*(mu-1)+ic-1)                                !!
          phi(1:ncomp)=0.0d0
          do mu=1,nbasis
            v=rho_vec(mu,k)
            do ic=1,ncomp
              phi(ic)=phi(ic)+v*work(iao+10*(mu-1)+ic-1)
            end do
          end do

          d=rho_occ(k)
          rho=rho+d*phi(1)*phi(1)
          if(nder.ge.1) then
            do i=1,3
              grad(i)=grad(i)+2.0d0*d*phi(1)*phi(1+i)
            end do
          end if
          if(nder.ge.2) then
            do j=1,3
              do i=1,3
                hess(i,j)=hess(i,j)+2.0d0*d*(phi(1+i)*phi(1+j)
     +            +phi(1)*phi(ih(i,j)))
              end do
            end do
          end if
        end do
      end if

!! the core densities of the ECP atoms, when rho_core_setup found any !!
      if(ncore_atoms.gt.0) call core_at_point(r,nder,rho,grad,hess)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: rho_phi_sums
!! The density vectors and their gradients at a point, phi_k = sum_mu
!! rho_vec(mu,k) chi_mu and d phi_k/dx_i, for rho_at_point without the
!! Hessian. One basis function at a time, with the vectors in the inner
!! loop (rho_vt), and only the functions that are not zero at the point:
!! ao_at_point sets a function to exactly zero when all its primitives
!! are cut, which far from its atom is most of them (a third of the
!! basis is left in a 98-atom complex), so the sums are those of the
!! full loop. 1.5 to 5 times faster than the loop of the Hessian branch
!! for 200 basis functions and more.
!! arguments:
!!   ncomp (in)  1 (phi_k) or 4 (also the gradient)
!!   ao    (in)  (10,nbasis) basis functions of ao_at_point
!!   phi   (out) (nrho_vec,ncomp) the sums
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine rho_phi_sums(ncomp,ao,phi)
      use basis_set, only: nbasis
      use qtaim_mod, only: nrho_vec,rho_vt
      implicit none
      integer, intent(in) :: ncomp
      double precision, intent(in) :: ao(10,nbasis)
      double precision, intent(out) :: phi(nrho_vec,ncomp)
      double precision :: a0,ax,ay,az,v
      integer :: mu,k

      phi=0.0d0
      if(ncomp.eq.1) then
        do mu=1,nbasis
          a0=ao(1,mu)
          if(a0.eq.0.0d0) cycle
          do k=1,nrho_vec
            phi(k,1)=phi(k,1)+a0*rho_vt(k,mu)
          end do
        end do
      else
        do mu=1,nbasis
          a0=ao(1,mu)
          ax=ao(2,mu)
          ay=ao(3,mu)
          az=ao(4,mu)
          if(a0.eq.0.0d0.and.ax.eq.0.0d0.and.ay.eq.0.0d0.and.
     +      az.eq.0.0d0) cycle
          do k=1,nrho_vec
            v=rho_vt(k,mu)
            phi(k,1)=phi(k,1)+a0*v
            phi(k,2)=phi(k,2)+ax*v
            phi(k,3)=phi(k,3)+ay*v
            phi(k,4)=phi(k,4)+az*v
          end do
        end do
      end if

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: rho_core_setup
!! Finds the atoms that carry an ECP (core electrons = atomic number -
!! nuclear charge of the .fchk) and loads the spherical core density of
!! each (ecp_core_data.f), with the second derivatives of its natural
!! spline, so that rho_at_point adds it to the valence density. The core
!! densities shape the density only (basins, critical points) and never
!! enter an electron count. Stops, after listing every atom concerned,
!! when an element/core-size pair has no core density.
!! arguments: none (atoms from basis_set and common /coord/, fills
!!   qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine rho_core_setup()
      use basis_set, only: natoms
      use elements_mod, only: element_symbol
      use qtaim_mod
      implicit none
      integer, allocatable :: iz(:),ncore(:)
      double precision, allocatable :: zeff(:)
      double precision :: x0,dx,kappa,y(core_npt)
      integer :: i,k,n,sizes(6)
      logical :: found,missing
      character(len=40) :: list
      character(len=2) :: sym

      allocate(iz(natoms),zeff(natoms),ncore(natoms))
      call atom_nuclear_charges(natoms,iz,zeff)
      ncore_atoms=0
      do i=1,natoms
        ncore(i)=iz(i)-nint(zeff(i))
        if(ncore(i).gt.0) ncore_atoms=ncore_atoms+1
      end do

      if(allocated(core_atom)) deallocate(core_atom,core_x0,core_dx,
     +  core_kappa,core_y,core_y2)
      allocate(core_atom(ncore_atoms),core_x0(ncore_atoms),
     +  core_dx(ncore_atoms),core_kappa(ncore_atoms),
     +  core_y(core_npt,ncore_atoms),core_y2(core_npt,ncore_atoms))

      k=0
      missing=.false.
      do i=1,natoms
        if(ncore(i).le.0) cycle
        call ecp_core_table(iz(i),ncore(i),found,x0,dx,kappa,y)
        if(.not.found) then
          call ecp_core_sizes(iz(i),n,sizes)
          sym=adjustl(element_symbol(iz(i)))
          list='none'
          if(n.gt.0) write(list,'(6(i0,:,", "))') sizes(1:n)
          write(*,'(2x,a,a,a,i0,a,i0,a)') 'ECP on ',trim(sym),
     +      ' (atom ',i,'): ',ncore(i),' core electrons'
          write(*,'(2x,a,a,a,i0,a,a,a,a,a)') 'No core density for ',
     +      trim(sym),' with a ',ncore(i),'-electron core (',
     +      trim(sym),': ',trim(list),')'
          missing=.true.
          cycle
        end if
        k=k+1
        core_atom(k)=i
        core_x0(k)=x0
        core_dx(k)=dx
        core_kappa(k)=kappa
        core_y(:,k)=y
        call spline_uniform(core_npt,dx,core_y(1,k),core_y2(1,k))
      end do
      deallocate(iz,zeff,ncore)

      if(missing) then
        write(*,'(2x,a)') 'APOST-3D has core densities for every ECP '//
     +    'of the Basis Set Exchange.'
        write(*,'(2x,a)') 'QTAIM needs the core density of every ECP '//
     +    'atom. TFVC without core densities works with any ECP.'
        call apost_stop('No core density for an ECP atom')
      end if

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: core_at_point
!! Adds the spherical core densities of the ECP atoms, and their gradients
!! and Hessians, at one point. From the table of atom A, ln(rho) = s(x)
!! with x = ln|r - R_A| (natural cubic spline), so rho' = rho s'/r and
!! rho'' = rho (s'' + s'^2 - s')/r^2; inside the first table radius the
!! density is constant, beyond the last it decays as exp(-kappa r).
!! Gradient rho' u and Hessian rho'' u u^T + (rho'/r)(1 - u u^T), u the
!! unit vector from the nucleus. Thread-safe.
!! arguments:
!!   r    (in)    (3) the point (bohr)
!!   nder (in)    0 density only, 1 also the gradient, 2 also the Hessian
!!   rho  (inout) the density, the core densities added
!!   grad (inout) (3) its gradient
!!   hess (inout) (3,3) its Hessian
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine core_at_point(r,nder,rho,grad,hess)
      use basis_set, only: coord
      use qtaim_mod
      implicit none
      double precision, intent(in) :: r(3)
      integer, intent(in) :: nder
      double precision, intent(inout) :: rho,grad(3),hess(3,3)
      double precision :: d(3),u(3),rr,f,f1,f2,y1
      integer :: k,i,j
      logical :: inner

      do k=1,ncore_atoms
        d=r-coord(:,core_atom(k))
        rr=sqrt(d(1)*d(1)+d(2)*d(2)+d(3)*d(3))
        call core_radial(k,rr,f,f1,f2,inner)
        if(inner) then
!! inside the first table radius: isotropic Hessian !!
          rho=rho+f
          if(nder.ge.2) then
            do i=1,3
              hess(i,i)=hess(i,i)+f2
            end do
          end if
          cycle
        end if
        if(f.eq.0.0d0) cycle
        rho=rho+f
        if(nder.ge.1) then
          u=d/rr
          do i=1,3
            grad(i)=grad(i)+f1*u(i)
          end do
          if(nder.ge.2) then
            do j=1,3
              do i=1,3
                y1=f2*u(i)*u(j)-f1/rr*u(i)*u(j)
                if(i.eq.j) y1=y1+f1/rr
                hess(i,j)=hess(i,j)+y1
              end do
            end do
          end if
        end if
      end do

      end

!! ----------------------------------------------------------------------
!! subroutine: core_radial
!! The core density of the k-th ECP atom at distance rr from its nucleus
!! and its first two radial derivatives (see core_at_point). Thread-safe.
!! arguments:
!!   k     (in)  the ECP atom (1 to ncore_atoms)
!!   rr    (in)  distance from its nucleus (bohr)
!!   f     (out) the density, 0 where the tail is negligible
!!   f1    (out) its first radial derivative
!!   f2    (out) its second radial derivative (inside the first table
!!               radius: the isotropic Hessian element)
!!   inner (out) rr inside the first table radius
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine core_radial(k,rr,f,f1,f2,inner)
      use qtaim_mod
      implicit none
      integer, intent(in) :: k
      double precision, intent(in) :: rr
      double precision, intent(out) :: f,f1,f2
      logical, intent(out) :: inner
      double precision :: x,xend,rend,a,b,s,s1,s2,y2a,y2b,ya,yb
      integer :: i

      inner=.false.
      xend=core_x0(k)+core_dx(k)*dble(core_npt-1)
      rend=exp(xend)
      if(rr.ge.rend) then
!! exponential tail beyond the table, zero once negligible !!
        if(core_kappa(k)*(rr-rend).gt.50.0d0) then
          f=0.0d0
          f1=0.0d0
          f2=0.0d0
          return
        end if
        f=exp(core_y(core_npt,k)-core_kappa(k)*(rr-rend))
        f1=-core_kappa(k)*f
        f2=core_kappa(k)*core_kappa(k)*f
      else if(rr.le.exp(core_x0(k))) then
!! inside the first table radius (about the nuclear size): constant !!
!! density, the Hessian of the first table point, isotropic         !!
        inner=.true.
        f=exp(core_y(1,k))
        s1=(core_y(2,k)-core_y(1,k))/core_dx(k)
        f1=0.0d0
        f2=f*s1/exp(2.0d0*core_x0(k))
      else
!! natural cubic spline of ln(rho) in x = ln(r) !!
        x=log(rr)
        i=int((x-core_x0(k))/core_dx(k))+1
        i=min(max(i,1),core_npt-1)
        b=(x-core_x0(k))/core_dx(k)-dble(i-1)
        a=1.0d0-b
        ya=core_y(i,k)
        yb=core_y(i+1,k)
        y2a=core_y2(i,k)
        y2b=core_y2(i+1,k)
        s=a*ya+b*yb+((a**3-a)*y2a+(b**3-b)*y2b)*core_dx(k)**2/6.0d0
        s1=(yb-ya)/core_dx(k)-(3.0d0*a*a-1.0d0)*core_dx(k)*y2a/6.0d0
     +    +(3.0d0*b*b-1.0d0)*core_dx(k)*y2b/6.0d0
        s2=a*y2a+b*y2b
        f=exp(s)
        f1=f*s1/rr
        f2=f*(s2+s1*s1-s1)/(rr*rr)
      end if

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: spline_uniform
!! Second derivatives of the natural cubic spline through n points spaced
!! h apart (zero second derivative at both ends), by the tridiagonal
!! (Thomas) algorithm.
!! arguments:
!!   n  (in)   number of points
!!   h  (in)   spacing
!!   y  (in)   (n) values
!!   y2 (out)  (n) second derivatives of the spline at the points
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine spline_uniform(n,h,y,y2)
      implicit none
      integer, intent(in) :: n
      double precision, intent(in) :: h,y(n)
      double precision, intent(out) :: y2(n)
      double precision, allocatable :: c(:),dd(:)
      double precision :: m
      integer :: i

!! interior equations h/6 y2(i-1) + 2h/3 y2(i) + h/6 y2(i+1) =        !!
!! (y(i+1) - 2 y(i) + y(i-1))/h, divided by h/6: y2(i-1) + 4 y2(i) +  !!
!! y2(i+1) = 6 (y(i+1) - 2 y(i) + y(i-1))/h^2                          !!
      allocate(c(n),dd(n))
      y2(1)=0.0d0
      y2(n)=0.0d0
      c(1)=0.0d0
      dd(1)=0.0d0
      do i=2,n-1
        m=4.0d0-c(i-1)
        c(i)=1.0d0/m
        dd(i)=(6.0d0*(y(i+1)-2.0d0*y(i)+y(i-1))/(h*h)-dd(i-1))/m
      end do
      do i=n-1,2,-1
        y2(i)=dd(i)-c(i)*y2(i+1)
      end do
      deallocate(c,dd)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: atom_nuclear_charges
!! Atomic number and nuclear charge of every atom, copied from common
!! /coord/ (the nuclear charge is smaller than the atomic number for an
!! atom with an ECP). Kept in the old implicit typing: parameter.h, which
!! sizes the common block, declares no types.
!! arguments:
!!   nat0 (in)   number of atoms
!!   iz   (out)  (nat0) atomic numbers
!!   zeff (out)  (nat0) nuclear charges
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine atom_nuclear_charges(nat0,iz,zeff)
      implicit double precision(a-h,o-z)
      include 'parameter.h'
      integer, intent(in) :: nat0
      integer, intent(out) :: iz(nat0)
      double precision, intent(out) :: zeff(nat0)
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)

      iz(1:nat0)=iznuc(1:nat0)
      zeff(1:nat0)=zn(1:nat0)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_search
!! Critical points of the electron density (grad rho = 0), from seeds in
!! a hierarchy that grows about linearly with the molecule: every nucleus
!! (attractors), the midpoints of atom pairs (bond critical points), the
!! two gradient paths from each bond point to its attractors (its ends,
!! and any non-nuclear attractor), the centroids of the triangles of two
!! bonds sharing an attractor (ring critical points) and the midpoints of
!! ring
!! point pairs (cage critical points). The Poincare-Hopf relation of a
!! molecule, n - b + r - c = 1, checks completeness: when it fails, a
!! second round seeds the centroid of every atom triplet. Points with a
!! degenerate Hessian are kept but left out of the relation. The Newton
!! searches of each kind of seed run in parallel (cp_from_seeds), with
!! the same result as one after the other.
!! arguments: none (the density of rho_at_point, fills qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_search()
      use basis_set, only: natoms, coord
      use qtaim_mod
      implicit none
!! seeds: atom pairs closer than dcut (bohr) whose seed point has a
!! density above rhoseed
      double precision, parameter :: dcut=12.0d0, rhoseed=1.0d-5
      double precision, allocatable :: sx(:,:)
      integer, allocatable :: sat(:)
      integer :: ia,ib,ic,i,j,iround,nnna,ncp0,ns
      integer :: a(4),na,nb,nr,nc

      call cp_reset()
      ns=0
      allocate(sx(3,max(16,natoms)),sat(max(16,natoms)))

!! nuclear attractors: a maximum search from every nucleus !!
      do ia=1,natoms
        call push(coord(:,ia),ia)
      end do
      call cp_from_seeds(ns,sx,-3,sat,0.0d0)

!! bond critical points: from the midpoint of every close atom pair !!
      ns=0
      do ia=1,natoms-1
        do ib=ia+1,natoms
          if(norm2(coord(:,ia)-coord(:,ib)).gt.dcut) cycle
          call push(0.5d0*(coord(:,ia)+coord(:,ib)),0)
        end do
      end do
      call cp_from_seeds(ns,sx,-1,sat,rhoseed)

!! the two attractors of every bond point (finds non-nuclear ones) !!
      call cp_bond_ends()

!! a non-nuclear attractor lies where a bond midpoint seed would start:
!! its own bond points come from the midpoints towards every nucleus and
!! other non-nuclear attractor within dcut
      nnna=0
      do i=1,ncp
        if(cp_sig(i).eq.-3.and.cp_atom(i).eq.0) nnna=nnna+1
      end do
      if(nnna.gt.0) then
        ncp0=ncp
        ns=0
        do i=1,ncp0
          if(cp_sig(i).ne.-3.or.cp_atom(i).ne.0) cycle
          do j=1,ncp0
            if(j.eq.i.or.cp_sig(j).ne.-3) cycle
            if(cp_atom(j).eq.0.and.j.lt.i) cycle
            if(norm2(cp_xyz(:,i)-cp_xyz(:,j)).gt.dcut) cycle
            call push(0.5d0*(cp_xyz(:,i)+cp_xyz(:,j)),0)
          end do
        end do
        call cp_from_seeds(ns,sx,-1,sat,0.0d0)
        call cp_bond_ends()
      end if

      do iround=1,2

!! ring critical points: round 1 from the triangles of two bonds that
!! share an attractor, round 2 (Poincare-Hopf failed) from every triplet
!! of atoms within dcut of each other
        ns=0
        if(iround.eq.1) then
          do i=1,ncp-1
            if(cp_sig(i).ne.-1) cycle
            do j=i+1,ncp
              if(cp_sig(j).ne.-1) cycle
              a(1:2)=cp_ends(:,i)
              a(3:4)=cp_ends(:,j)
              if(any(a.eq.0)) cycle
!! shared attractor: the triangle is the three distinct ones !!
              if(a(1).eq.a(3)) then
                a(3)=a(4)
              else if(a(1).eq.a(4)) then
                continue
              else if(a(2).eq.a(3)) then
                a(3)=a(4)
              else if(a(2).ne.a(4)) then
                cycle
              end if
              if(a(3).eq.a(1).or.a(3).eq.a(2)) cycle
              call push((cp_xyz(:,a(1))+cp_xyz(:,a(2))+cp_xyz(:,a(3)))
     +          /3.0d0,0)
            end do
          end do
          call cp_from_seeds(ns,sx,1,sat,0.0d0)
        else
          do ia=1,natoms-2
            do ib=ia+1,natoms-1
              if(norm2(coord(:,ia)-coord(:,ib)).gt.dcut) cycle
              do ic=ib+1,natoms
                if(norm2(coord(:,ia)-coord(:,ic)).gt.dcut) cycle
                if(norm2(coord(:,ib)-coord(:,ic)).gt.dcut) cycle
                call push((coord(:,ia)+coord(:,ib)+coord(:,ic))/3.0d0,0)
              end do
            end do
          end do
          call cp_from_seeds(ns,sx,1,sat,rhoseed)
        end if

!! cage critical points: from the midpoint of every pair of ring points
!! (duplicates of earlier finds are merged by cp_add)
        ns=0
        do i=1,ncp-1
          if(cp_sig(i).ne.1) cycle
          do j=i+1,ncp
            if(cp_sig(j).ne.1) cycle
            if(norm2(cp_xyz(:,i)-cp_xyz(:,j)).gt.dcut) cycle
            call push(0.5d0*(cp_xyz(:,i)+cp_xyz(:,j)),0)
          end do
        end do
        call cp_from_seeds(ns,sx,3,sat,0.0d0)

!! Poincare-Hopf: attractors - bonds + rings - cages = 1 !!
        na=count(cp_sig(1:ncp).eq.-3)
        nb=count(cp_sig(1:ncp).eq.-1)
        nr=count(cp_sig(1:ncp).eq.1)
        nc=count(cp_sig(1:ncp).eq.3)
        cp_ph_ok=(na-nb+nr-nc.eq.1)
        if(cp_ph_ok) exit
      end do

      deallocate(sx,sat)

      contains

!! one more seed (and the atom its maximum belongs to), the list grown !!
!! when full                                                           !!
      subroutine push(x,iat)
      double precision, intent(in) :: x(3)
      integer, intent(in) :: iat
      double precision, allocatable :: tx(:,:)
      integer, allocatable :: ta(:)
      if(ns.eq.size(sat)) then
        allocate(tx(3,2*ns),ta(2*ns))
        tx(:,1:ns)=sx(:,1:ns)
        ta(1:ns)=sat(1:ns)
        call move_alloc(tx,sx)
        call move_alloc(ta,sat)
      end if
      ns=ns+1
      sx(:,ns)=x
      sat(ns)=iat
      end subroutine push

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_from_seeds
!! Newton searches (cp_newton) from a list of seeds, in parallel, then
!! every point found added to the list of critical points (cp_add) in
!! the order of the seeds, so that the list is the one of a serial loop
!! over the seeds, whatever the number of threads.
!! arguments:
!!   ns     (in) number of seeds
!!   xs     (in) (3,ns) the seeds (bohr)
!!   target (in) signature searched for (-3, -1, 1, 3)
!!   iat    (in) (ns) atom handed to cp_add with each point (0: none)
!!   rhomin (in) seeds with a density below it are skipped (0: none)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_from_seeds(ns,xs,target,iat,rhomin)
      implicit none
      integer, intent(in) :: ns,target,iat(*)
      double precision, intent(in) :: xs(3,*),rhomin
      double precision, allocatable :: work(:),xr(:,:)
      logical, allocatable :: ok(:)
      double precision :: rho,g(3),h(3,3)
      integer :: i,icp,rho_lwork
      external rho_lwork

      if(ns.eq.0) return
      allocate(xr(3,ns),ok(ns))

!! the searches are independent: each thread has its own work array, !!
!! seed i writes only xr(:,i) and ok(i), and the list of critical     !!
!! points is only read (cp_newton does not use it)                    !!
!$OMP PARALLEL PRIVATE(i,rho,g,h,work)
      allocate(work(rho_lwork()))
!$OMP DO SCHEDULE(DYNAMIC,4)
      do i=1,ns
        ok(i)=.false.
        if(rhomin.gt.0.0d0) then
          call rho_at_point(xs(:,i),0,rho,g,h,work)
          if(rho.lt.rhomin) cycle
        end if
        call cp_newton(xs(:,i),target,xr(:,i),ok(i),work)
      end do
!$OMP END DO
      deallocate(work)
!$OMP END PARALLEL

      allocate(work(rho_lwork()))
      do i=1,ns
        if(ok(i)) call cp_add(xr(:,i),iat(i),work,icp)
      end do
      deallocate(work,xr,ok)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_check
!! Checks the critical points before atoms are integrated: every nucleus
!! needs its own density maximum, and a non-nuclear attractor (a maximum
!! away from the nuclei, as in Li2) has no atom to belong to yet. Both
!! stop the run, after the details of each case. A failed Poincare-Hopf
!! relation (some critical point not found) only warns: the basins do not
!! depend on the ring and cage points.
!! arguments: none (reads qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_check()
      use basis_set, only: natoms, coord
      use elements_mod, only: element_symbol
      use qtaim_mod
      implicit none
      integer :: ia,i,k,near(2),nbad
      double precision :: d,dmin(2)
      character(len=8) :: lab
      integer, allocatable :: iz(:)
      double precision, allocatable :: zeff(:)

      allocate(iz(natoms),zeff(natoms))
      call atom_nuclear_charges(natoms,iz,zeff)
      nbad=0
      do ia=1,natoms
        if(any(cp_sig(1:ncp).eq.-3.and.cp_atom(1:ncp).eq.ia)) cycle
        write(lab,'(a,i0)') trim(adjustl(element_symbol(iz(ia)))),ia
        write(*,'(2x,a,a,a)') 'No density maximum at atom ',trim(lab),
     +    ': its density flows into a neighbor, it has no QTAIM basin'
        nbad=nbad+1
      end do
      do i=1,ncp
        if(cp_sig(i).ne.-3.or.cp_atom(i).ne.0) cycle
!! the two nearest nuclei, for the message !!
        dmin=huge(1.0d0)
        near=0
        do ia=1,natoms
          d=norm2(coord(:,ia)-cp_xyz(:,i))
          if(d.lt.dmin(1)) then
            dmin(2)=dmin(1)
            near(2)=near(1)
            dmin(1)=d
            near(1)=ia
          else if(d.lt.dmin(2)) then
            dmin(2)=d
            near(2)=ia
          end if
        end do
        write(*,'(2x,a,3f10.5,a,es10.3)') 'Non-nuclear attractor at (',
     +    cp_xyz(:,i),') bohr, density ',cp_rho(i)
        do k=1,min(2,natoms)
          write(lab,'(a,i0)') trim(adjustl(element_symbol(iz(near(k))))),
     +      near(k)
          write(*,'(4x,a,a,a,f8.4,a)') 'nearest atom: ',trim(lab),' at ',
     +      dmin(k),' bohr'
        end do
        nbad=nbad+1
      end do
      deallocate(iz,zeff)
      if(nbad.gt.0) then
        write(*,'(2x,a)') 'QTAIM needs one density maximum at every '//
     +    'nucleus and none elsewhere (non-nuclear attractors are not '//
     +    'supported yet).'
        call apost_stop('Density maxima do not match the nuclei')
      end if
      if(.not.cp_ph_ok) write(*,'(2x,a)') 'WARNING: the critical '//
     +  'points found do not satisfy the Poincare-Hopf relation '//
     +  '(n - b + r - c = 1): some were not found. The atomic basins '//
     +  'do not depend on them.'

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_bond_ends
!! The two attractors joined by each bond critical point: the ends of the
!! two gradient paths that leave the bond point along the eigenvector of
!! its positive Hessian eigenvalue (the bond direction), traced from
!! 0.02 bohr on either side (gp_trace). The sign of an eigenvector is
!! arbitrary (it depends on the LAPACK library and the processor), so it is
!! fixed here: otherwise two non-nuclear attractors of one bond point would
!! be found, and printed, in either order. A path ending on a maximum that
!! is no known attractor has found a non-nuclear attractor, which is
!! located (cp_newton) and added. The paths run in parallel over the
!! bond points, their ends are then taken in the order of the bond
!! points. The bond path length is the length of both paths, each with
!! its first 0.02 bohr and the straight stretch from where it stopped
!! (inside the capture sphere of its attractor, at most 0.05 bohr) to the
!! attractor.
!! arguments: none (reads and fills qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_bond_ends()
      use qtaim_mod
      implicit none
!! start of each path, along the bond direction (bohr) !!
      double precision, parameter :: dstart=0.02d0
!! the bond direction points to the side of this vector, which lies on no
!! symmetry element of a molecule along the axes
      double precision, parameter :: side(3)=(/0.531d0,0.647d0,0.547d0/)
      double precision, allocatable :: work(:),xe(:,:,:),sl(:,:)
      integer, allocatable :: ie(:,:),is(:,:)
      double precision :: xn(3),xs(3),rho,g(3),h(3,3),b(3),u(3,3)
      integer :: i,k,icp,nbond,nstep,rho_lwork
      logical :: ok
      external rho_lwork

      nbond=ncp
      allocate(xe(3,2,nbond),ie(2,nbond),is(2,nbond),sl(2,nbond))
      is=0

!! the paths: bond point i writes only its own xe, ie, is and sl; the !!
!! list of critical points is only read (capture spheres of gp_trace) !!
!$OMP PARALLEL PRIVATE(i,k,rho,g,h,b,u,xs,nstep,work)
      allocate(work(rho_lwork()))
!$OMP DO SCHEDULE(DYNAMIC,1)
      do i=1,nbond
        if(cp_sig(i).ne.-1) cycle
        if(all(cp_ends(:,i).ne.0)) cycle
        call rho_at_point(cp_xyz(:,i),2,rho,g,h,work)
        call sym3_eig(h,b,u)
        if(dot_product(u(:,3),side).lt.0.0d0) u(:,3)=-u(:,3)
        do k=1,2
          xs=cp_xyz(:,i)+dble(3-2*k)*dstart*u(:,3)
          call gp_trace(xs,xe(:,k,i),ie(k,i),is(k,i),nstep,sl(k,i),
     +      work)
        end do
      end do
!$OMP END DO
      deallocate(work)
!$OMP END PARALLEL

!! their ends, in order: a known attractor, or a new maximum !!
      allocate(work(rho_lwork()))
      do i=1,nbond
        if(is(1,i).eq.0) cycle
        do k=1,2
          if(is(k,i).eq.1) then
            cp_ends(k,i)=ie(k,i)
          else if(is(k,i).eq.2) then
            call cp_newton(xe(:,k,i),-3,xn,ok,work)
            if(.not.ok) cycle
            call cp_add(xn,0,work,icp)
            if(cp_sig(icp).eq.-3) cp_ends(k,i)=icp
          end if
        end do
!! the bond path length, once both ends are known !!
        if(all(cp_ends(:,i).ne.0)) then
          cp_bpl(i)=0.0d0
          do k=1,2
            cp_bpl(i)=cp_bpl(i)+dstart+sl(k,i)+
     +        norm2(cp_xyz(:,cp_ends(k,i))-xe(:,k,i))
          end do
        end if
      end do
      deallocate(work,xe,ie,is,sl)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_rings
!! The atoms around every ring and cage critical point (run after
!! beta_setup). A ring point lies in its ring surface, spanned near it by
!! the eigenvectors of its two positive Hessian eigenvalues, and the
!! uphill gradient paths of that surface end at the atoms of the ring,
!! each atom owning one arc of start angles. 72 paths start 0.05 bohr
!! away, every 5 degrees. Two different curvatures in the plane bend the
!! paths towards the steeper direction and can shrink an atom's arc far
!! below 5 degrees, so wherever two neighbours in angle are not joined
!! by a bond critical point (two neighbours around a ring always are),
!! the angle between them is bisected until the atoms in between are
!! found. The ring is printed from its lowest atom number towards the
!! lower of that atom's two neighbours, the same on every machine (the
!! sign of an eigenvector is arbitrary). A cage is bounded by rings: the
!! downhill path from a ring point along its negative curvature ends at a
!! cage point (cp_descend) or leaves the molecule, and the atoms around a
!! cage are those of its rings, by atom number. When the two curvatures
!! differ too much (weak contacts, metal-carbon rings), some arcs fall
!! below what the bisection resolves: a ring is kept only when it closes
!! (at least 3 atoms, every two neighbours bonded), a cage only when all
!! its rings are kept, else cp_nring is -1 (not determined). At most
!! cp_maxring atoms are kept. The ring points run in parallel, each writes only its own
!! column and its own two cage ends.
!! arguments: none (reads qtaim_mod, fills cp_nring and cp_ring)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_rings()
      use qtaim_mod
      implicit none
      integer, parameter :: nray=72, mmax=240, maxbis=60
      double precision, parameter :: dstart=0.05d0, thmin=1.0d-12
      double precision, allocatable :: work(:)
      integer, allocatable :: icage(:,:)
      double precision :: rho,g(3),h(3,3),b(3),u(3,3),th,pi
      double precision :: ang(mmax),lo,hi,ttwo
      integer :: ia(mmax),iseq(mmax),itmp(mmax)
      integer :: i,k,kn,j,m,n,i0,iat,ia1,ia2,it,ic,rho_lwork,qtp_ring_end
      logical :: found,qtp_bonded
      external rho_lwork,qtp_ring_end,qtp_bonded

      if(allocated(cp_nring)) deallocate(cp_nring,cp_ring)
      allocate(cp_nring(ncp),cp_ring(cp_maxring,ncp),icage(2,ncp))
      cp_nring=0
      cp_ring=0
      icage=0
      pi=4.0d0*atan(1.0d0)
      ttwo=2.0d0*pi

!! ring point i writes only cp_nring(i), cp_ring(:,i) and icage(:,i); !!
!! the list of critical points is only read                           !!
!$OMP PARALLEL PRIVATE(i,k,kn,j,m,n,i0,iat,ia1,ia2,it,rho,g,h,b,u,
!$OMP+  th,ang,lo,hi,ia,iseq,itmp,found,work)
      allocate(work(rho_lwork()))
!$OMP DO SCHEDULE(DYNAMIC,1)
      do i=1,ncp
        if(cp_sig(i).ne.1) cycle
        call rho_at_point(cp_xyz(:,i),2,rho,g,h,work)
        call sym3_eig(h,b,u)
!! the 72 starts !!
        m=0
        do k=1,nray
          th=ttwo*dble(k-1)/dble(nray)
          iat=qtp_ring_end(i,th,u,dstart,work)
          if(iat.eq.0) cycle
          m=m+1
          ang(m)=th
          ia(m)=iat
        end do
!! neighbours in angle that are not bonded: bisect between them !!
        k=1
        do while(k.le.m.and.m.lt.mmax)
          kn=mod(k,m)+1
          ia1=ia(k)
          ia2=ia(kn)
          if(ia1.eq.ia2.or.qtp_bonded(ia1,ia2)) then
            k=k+1
            cycle
          end if
          lo=ang(k)
          hi=ang(kn)
          if(kn.le.k) hi=hi+ttwo
          found=.false.
          do it=1,maxbis
            if(hi-lo.lt.thmin) exit
            th=0.5d0*(lo+hi)
            iat=qtp_ring_end(i,th,u,dstart,work)
            if(iat.eq.ia2) then
              hi=th
            else if(iat.eq.ia1.or.iat.eq.0) then
              lo=th
            else
!! a new atom between the two: insert it after k, check (k, new) next !!
              do j=m,k+1,-1
                ang(j+1)=ang(j)
                ia(j+1)=ia(j)
              end do
              ang(k+1)=th
              ia(k+1)=iat
              m=m+1
              found=.true.
              exit
            end if
          end do
          if(.not.found) k=k+1
        end do
!! the distinct atoms in angular order !!
        n=0
        do k=1,m
          if(any(iseq(1:n).eq.ia(k))) cycle
          n=n+1
          iseq(n)=ia(k)
        end do
        if(n.gt.2) then
!! from the lowest atom, towards its lower neighbour !!
          i0=minloc(iseq(1:n),1)
          do j=1,n
            itmp(j)=iseq(mod(i0-1+j-1,n)+1)
          end do
          if(itmp(n).lt.itmp(2)) then
            iseq(1)=itmp(1)
            do j=2,n
              iseq(j)=itmp(n+2-j)
            end do
          else
            iseq(1:n)=itmp(1:n)
          end if
        end if
!! kept only when it closes !!
        found=n.ge.3
        do j=1,n
          if(.not.found) exit
          found=qtp_bonded(iseq(j),iseq(mod(j,n)+1))
        end do
        if(found) then
          cp_nring(i)=min(n,cp_maxring)
          cp_ring(1:cp_nring(i),i)=iseq(1:cp_nring(i))
        else
          cp_nring(i)=-1
        end if
!! the cage points below the ring, on both sides !!
        call cp_descend(cp_xyz(:,i)+dstart*u(:,1),icage(1,i),work)
        call cp_descend(cp_xyz(:,i)-dstart*u(:,1),icage(2,i),work)
      end do
!$OMP END DO
      deallocate(work)
!$OMP END PARALLEL

!! a cage: the atoms of its rings, by atom number !!
      do ic=1,ncp
        if(cp_sig(ic).ne.3) cycle
        n=0
        found=.true.
        do i=1,ncp
          if(cp_sig(i).ne.1) cycle
          if(icage(1,i).ne.ic.and.icage(2,i).ne.ic) cycle
          if(cp_nring(i).lt.0) found=.false.
          do k=1,cp_nring(i)
            iat=cp_ring(k,i)
            if(any(iseq(1:n).eq.iat)) cycle
            if(n.eq.mmax) exit
            n=n+1
            iseq(n)=iat
          end do
        end do
        do j=2,n
          iat=iseq(j)
          k=j-1
          do while(k.ge.1)
            if(iseq(k).le.iat) exit
            iseq(k+1)=iseq(k)
            k=k-1
          end do
          iseq(k+1)=iat
        end do
        if(found.and.n.ge.3) then
          cp_nring(ic)=min(n,cp_maxring)
          cp_ring(1:cp_nring(ic),ic)=iseq(1:cp_nring(ic))
        else
          cp_nring(ic)=-1
        end if
      end do
      deallocate(icage)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: qtp_ring_end
!! The atom at the end of the uphill gradient path that starts at a
!! distance d from ring point i, at the angle th in the plane of the
!! eigenvectors u(:,2) and u(:,3) of its Hessian. 0 when the path ends at
!! no atom.
!! arguments:
!!   i    (in)    the ring critical point
!!   th   (in)    the angle (radian)
!!   u    (in)    (3,3) the Hessian eigenvectors at the ring point
!!   d    (in)    the distance of the start (bohr)
!!   work (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      integer function qtp_ring_end(i,th,u,d,work)
      use qtaim_mod
      implicit none
      integer, intent(in) :: i
      double precision, intent(in) :: th,u(3,3),d
      double precision, intent(inout) :: work(*)
      double precision :: xs(3),xe(3),slen
      integer :: iend,istat,nstep

      qtp_ring_end=0
      xs=cp_xyz(:,i)+d*(cos(th)*u(:,2)+sin(th)*u(:,3))
      call gp_trace(xs,xe,iend,istat,nstep,slen,work)
      if(istat.eq.1) qtp_ring_end=cp_atom(iend)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: qtp_bonded
!! True when a bond critical point joins atoms a and b.
!! arguments:
!!   a, b (in) the two atoms
!! author: MGimf
!! ----------------------------------------------------------------------
      logical function qtp_bonded(a,b)
      use qtaim_mod
      implicit none
      integer, intent(in) :: a,b
      integer :: i,a1,a2

      qtp_bonded=.false.
      do i=1,ncp
        if(cp_sig(i).ne.-1) cycle
        if(any(cp_ends(:,i).eq.0)) cycle
        a1=cp_atom(cp_ends(1,i))
        a2=cp_atom(cp_ends(2,i))
        if((a1.eq.a.and.a2.eq.b).or.(a1.eq.b.and.a2.eq.a)) then
          qtp_bonded=.true.
          return
        end if
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_descend
!! Follows the gradient path of the density downhill from a point, in
!! fixed Runge-Kutta 4 steps of 0.02 bohr along -grad rho/|grad rho|,
!! until it comes within 0.1 bohr of a cage critical point (a minimum of
!! the density), the density falls below 1e-8 (out of the molecule) or
!! 40 bohr have been traced.
!! arguments:
!!   x0   (in)    (3) the starting point (bohr)
!!   ic   (out)   the cage critical point reached, 0 if none
!!   work (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_descend(x0,ic,work)
      use qtaim_mod
      implicit none
      double precision, intent(in) :: x0(3)
      integer, intent(out) :: ic
      double precision, intent(inout) :: work(*)
      double precision, parameter :: hstep=0.02d0, rcap=0.1d0,
     +  rhoend=1.0d-8
      integer, parameter :: maxstep=2000
      double precision :: x(3),k1(3),k2(3),k3(3),k4(3),rho,g(3),h(3,3)
      integer :: istep,j
      logical :: stall

      ic=0
      x=x0
      do istep=1,maxstep
        do j=1,ncp
          if(cp_sig(j).ne.3) cycle
          if(norm2(x-cp_xyz(:,j)).lt.rcap) then
            ic=j
            return
          end if
        end do
        call rho_at_point(x,0,rho,g,h,work)
        if(rho.lt.rhoend) return
        call gp_dir(x,k1,stall,work)
        if(stall) return
        call gp_dir(x-0.5d0*hstep*k1,k2,stall,work)
        call gp_dir(x-0.5d0*hstep*k2,k3,stall,work)
        call gp_dir(x-hstep*k3,k4,stall,work)
        x=x-hstep*(k1+2.0d0*k2+2.0d0*k3+k4)/6.0d0
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qtaim_topology_print
!! The bond critical points (one line each: the two atoms, rho, its
!! Laplacian, the ellipticity lambda1/lambda2 - 1 of the two negative
!! Hessian eigenvalues, the bond path length and the distance between the
!! two attractors, both in Angstrom), sorted by atom pair, then the ring
!! and cage critical points (rho, its Laplacian and the atoms around
!! them, cp_rings, or "not determined"). The attractor of an H atom can lie a few hundredths
!! of an Angstrom from its nucleus in a Gaussian basis set (no cusp).
!! arguments: none (reads qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qtaim_topology_print()
      use basis_set, only: natoms
      use elements_mod, only: element_symbol
      use qtaim_mod
      implicit none
      double precision, parameter :: toang=0.52917721067d0
      integer, parameter :: maxline=78
      integer, allocatable :: ib(:),iz(:)
      double precision, allocatable :: zeff(:)
      character(len=8), allocatable :: lab(:)
      character(len=300) :: cline
      character(len=4) :: ctype
      integer :: i,j,k,n,a1,a2,nrc,nr,nc,ll
      double precision :: ell,dist

      allocate(iz(natoms),zeff(natoms),lab(natoms),ib(ncp))
      call atom_nuclear_charges(natoms,iz,zeff)
      do i=1,natoms
        write(lab(i),'(a,i0)') trim(adjustl(element_symbol(iz(i)))),i
      end do

!! bond critical points with both ends, by atom pair !!
      call qtp_bond_list(n,ib)

      call print_box('BOND CRITICAL POINTS')
      write(*,'(2x,a)') 'Density and Laplacian in au, distances in '//
     +  'Angstrom'
      write(*,'(a)') ''
      write(*,'(2x,a13,a11,a12,a10,2a12)') 'Atoms        ','rho',
     +  'lap(rho)','ellip.','path (A)','dist (A)'
      do j=1,n
        i=ib(j)
        call qtp_pair(i,a1,a2)
        ell=cp_eig(1,i)/cp_eig(2,i)-1.0d0
        dist=norm2(cp_xyz(:,cp_ends(1,i))-cp_xyz(:,cp_ends(2,i)))
        write(*,'(2x,a5,a3,a5,f11.6,f12.6,f10.4,2f12.6)') lab(a1),
     +    ' - ',lab(a2),cp_rho(i),cp_lap(i),ell,cp_bpl(i)*toang,
     +    dist*toang
      end do

!! ring and cage critical points !!
      nrc=0
      do i=1,ncp
        if(cp_sig(i).eq.1.or.cp_sig(i).eq.3) nrc=nrc+1
      end do
      if(nrc.gt.0.and.allocated(cp_nring)) then
        call print_box('RING AND CAGE CRITICAL POINTS')
        write(*,'(2x,a)') 'Density and Laplacian in au, the atoms '//
     +    'around each point'
        write(*,'(a)') ''
        write(*,'(2x,a10,a11,a12,3x,a)') 'Point     ','rho',
     +    'lap(rho)','Atoms'
        nr=0
        nc=0
        do i=1,ncp
          if(cp_sig(i).ne.1.and.cp_sig(i).ne.3) cycle
          if(cp_sig(i).eq.1) then
            nr=nr+1
            write(ctype,'(i4)') nr
            cline='Ring'//ctype
          else
            nc=nc+1
            write(ctype,'(i4)') nc
            cline='Cage'//ctype
          end if
          write(cline(10:),'(f12.6,f12.6)') cp_rho(i),cp_lap(i)
          ll=len_trim(cline)+4
          if(cp_nring(i).lt.0) cline(ll:)='not determined'
          do k=1,cp_nring(i)
            if(ll+len_trim(lab(cp_ring(k,i))).gt.maxline) then
              write(*,'(2x,a)') trim(cline)
              cline=' '
              ll=37
            end if
            cline(ll:)=trim(lab(cp_ring(k,i)))
            ll=ll+len_trim(lab(cp_ring(k,i)))+1
          end do
          write(*,'(2x,a)') trim(cline)
        end do
      end if
      deallocate(iz,zeff,lab,ib)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qtp_bond_list
!! The bond critical points whose two ends are nuclear attractors, sorted
!! by atom pair, as the output and the results file list them.
!! arguments:
!!   n  (out) number of points
!!   ib (out) (ncp) their numbers in qtaim_mod, 1..n
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qtp_bond_list(n,ib)
      use qtaim_mod
      implicit none
      integer, intent(out) :: n,ib(*)
      integer :: i,j,k,a1,a2,b1,b2

      n=0
      do i=1,ncp
        if(cp_sig(i).ne.-1) cycle
        if(any(cp_ends(:,i).eq.0)) cycle
        if(cp_atom(cp_ends(1,i)).eq.0.or.cp_atom(cp_ends(2,i)).eq.0)
     +    cycle
        n=n+1
        ib(n)=i
      end do
      do j=2,n
        i=ib(j)
        call qtp_pair(i,a1,a2)
        k=j-1
        do while(k.ge.1)
          call qtp_pair(ib(k),b1,b2)
          if(b1.lt.a1.or.(b1.eq.a1.and.b2.le.a2)) exit
          ib(k+1)=ib(k)
          k=k-1
        end do
        ib(k+1)=i
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qtaim_json
!! The qtaim block of the results file: the bond critical points (atoms,
!! position, rho, its Laplacian, ellipticity, bond path length and the
!! distance between the attractors, in bohr), rho at them as an atom x
!! atom matrix (null for a pair without one, the largest when a pair has
!! more than one), the integration quality of each basin (L(A) of the
!! first grid, the grids combined, the estimated error of the electrons
!! or null for a single grid) and the ring and cage critical points
!! (position, rho, Laplacian, the atoms around them or null when not
!! determined).
!! arguments: none (reads qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qtaim_json()
      use basis_set, only: natoms
      use json_mod
      use qtaim_mod
      implicit none
      integer, allocatable :: ib(:),ipair(:)
      double precision, allocatable :: pos(:,:),v(:),rmat(:,:)
      logical, allocatable :: lok(:,:)
      integer :: i,j,n,a1,a2,isig,nsel
      character(len=24) :: ckey

      if(.not.json_is_open()) return
      allocate(ib(ncp),pos(ncp,3),v(ncp),ipair(2))
      call json_begin_object('qtaim')
      call json_value('scheme','QTAIM')

!! bond critical points, by atom pair !!
      call qtp_bond_list(n,ib)
      call json_begin_object('bond_critical_points')
      call json_value('n',n)
      call json_begin_array('atoms')
      do j=1,n
        call qtp_pair(ib(j),ipair(1),ipair(2))
        call json_vector('',ipair,2)
      end do
      call json_end()
      do j=1,n
        pos(j,:)=cp_xyz(:,ib(j))
      end do
      call json_matrix('position_bohr',pos,n,3,ncp)
      v(1:n)=cp_rho(ib(1:n))
      call json_vector('rho',v,n)
      v(1:n)=cp_lap(ib(1:n))
      call json_vector('laplacian',v,n)
      do j=1,n
        v(j)=cp_eig(1,ib(j))/cp_eig(2,ib(j))-1.0d0
      end do
      call json_vector('ellipticity',v,n)
      v(1:n)=cp_bpl(ib(1:n))
      call json_vector('bond_path_length_bohr',v,n)
      do j=1,n
        v(j)=norm2(cp_xyz(:,cp_ends(1,ib(j)))-cp_xyz(:,cp_ends(2,ib(j))))
      end do
      call json_vector('distance_bohr',v,n)
      call json_end()

!! rho at the bond critical points, atom x atom !!
      allocate(rmat(natoms,natoms),lok(natoms,natoms))
      rmat=0.0d0
      lok=.false.
      do j=1,n
        call qtp_pair(ib(j),a1,a2)
        if(lok(a1,a2).and.rmat(a1,a2).ge.cp_rho(ib(j))) cycle
        rmat(a1,a2)=cp_rho(ib(j))
        rmat(a2,a1)=cp_rho(ib(j))
        lok(a1,a2)=.true.
        lok(a2,a1)=.true.
      end do
      call json_begin_object('atoms')
      call json_begin_object('bcp_rho')
      call json_begin_array('values')
      do i=1,natoms
        call json_vector_or_null('',rmat(i,:),lok(i,:),natoms)
      end do
      call json_end()
      call json_value('symmetric',.true.)
      call json_value('diagonal','none')
      call json_value('off_diagonal','density at the bond critical '//
     +  'point')
      call json_end()
      call json_index('bcp_rho','atom_matrix','Density at the bond '//
     +  'critical points (QTAIM)','au',6,' ',.false.,' ')

!! integration quality of the basins !!
      call json_vector('l_omega',qg_lagr1,natoms)
      call json_vector('grids',qg_ngr,natoms)
      call json_vector_or_null('electrons_error',qg_err,qg_ngr.gt.1,
     +  natoms)
      call json_end()

!! ring and cage critical points !!
      do isig=1,3,2
        if(isig.eq.1) ckey='ring_critical_points'
        if(isig.eq.3) ckey='cage_critical_points'
        nsel=0
        do i=1,ncp
          if(cp_sig(i).ne.isig) cycle
          nsel=nsel+1
          ib(nsel)=i
        end do
        call json_begin_object(trim(ckey))
        call json_value('n',nsel)
        call json_begin_array('atoms')
        do j=1,nsel
          i=ib(j)
          if(.not.allocated(cp_nring)) then
            call json_null('')
          else if(cp_nring(i).lt.0) then
            call json_null('')
          else
            call json_vector('',cp_ring(1:cp_nring(i),i),cp_nring(i))
          end if
        end do
        call json_end()
        do j=1,nsel
          pos(j,:)=cp_xyz(:,ib(j))
        end do
        call json_matrix('position_bohr',pos,nsel,3,ncp)
        v(1:nsel)=cp_rho(ib(1:nsel))
        call json_vector('rho',v,nsel)
        v(1:nsel)=cp_lap(ib(1:nsel))
        call json_vector('laplacian',v,nsel)
        call json_end()
      end do

      call json_end()
      deallocate(ib,pos,v,ipair,rmat,lok)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qtp_pair
!! The two atoms a bond critical point joins, the lower number first.
!! arguments:
!!   i      (in)  the bond critical point
!!   a1, a2 (out) its atoms
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qtp_pair(i,a1,a2)
      use qtaim_mod
      implicit none
      integer, intent(in) :: i
      integer, intent(out) :: a1,a2

      a1=min(cp_atom(cp_ends(1,i)),cp_atom(cp_ends(2,i)))
      a2=max(cp_atom(cp_ends(1,i)),cp_atom(cp_ends(2,i)))

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_newton
!! Search for a critical point of a given signature from a starting
!! point: Newton steps in the eigenvectors of the Hessian, with the
!! curvature of the (3-target)/2 lowest directions taken as negative
!! (climbed) and of the others as positive (descended), whatever its sign
!! at the current point (eigenvector following, Popelier, Chem. Phys.
!! Lett. 1994). Steps are capped at 0.3 bohr. Converged when the
!! gradient falls below 1e-10 or the step below 1e-10 bohr; the point is
!! then checked and classified by cp_add.
!! arguments:
!!   x0     (in)    (3) starting point (bohr)
!!   target (in)    signature sought: -3, -1, +1 or +3
!!   x      (out)   (3) the point reached
!!   ok     (out)   converged (and not lost in a vanishing density)
!!   work   (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_newton(x0,target,x,ok,work)
      implicit none
      double precision, intent(in) :: x0(3)
      integer, intent(in) :: target
      double precision, intent(out) :: x(3)
      logical, intent(out) :: ok
      double precision, intent(inout) :: work(*)
      double precision, parameter :: gtol=1.0d-10, stol=1.0d-10,
     +  hmax=0.3d0, bmin=1.0d-6
      integer, parameter :: maxit=200
      double precision :: rho,g(3),h(3,3),b(3),u(3,3),f,bt,s(3),st(3),sn
      integer :: it,i,nmax

      x=x0
      ok=.false.
      nmax=(3-target)/2
      do it=1,maxit
        call rho_at_point(x,2,rho,g,h,work)
        if(rho.lt.1.0d-12) return
        if(norm2(g).lt.gtol) then
          ok=.true.
          return
        end if
        call sym3_eig(h,b,u)
        do i=1,3
          f=u(1,i)*g(1)+u(2,i)*g(2)+u(3,i)*g(3)
          if(i.le.nmax) then
            bt=-max(abs(b(i)),bmin)
          else
            bt=max(abs(b(i)),bmin)
          end if
          s(i)=-f/bt
        end do
        st=matmul(u,s)
        sn=norm2(st)
        if(sn.gt.hmax) st=st*hmax/sn
        x=x+st
        if(sn.lt.stol) then
          ok=.true.
          return
        end if
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_add
!! Classifies a critical point by its Hessian eigenvalues (signature =
!! positive minus negative ones; 0 when one is below 1e-10 in size) and
!! adds it to the list, unless a point within 1e-4 bohr is already there.
!! An attractor found by the maximum search started at a nucleus is that
!! nucleus' attractor, wherever it lies (without a cusp, a Gaussian basis
!! moves the maximum of an H atom about 0.1 bohr into its bond); an
!! attractor found otherwise is non-nuclear.
!! arguments:
!!   x     (in)    (3) the critical point (bohr)
!!   iatom (in)    the nucleus whose search found it, 0 for other searches
!!   work  (inout) work array of rho_at_point
!!   icp   (out)   its index in the list (new or the existing duplicate)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_add(x,iatom,work,icp)
      use qtaim_mod
      implicit none
      double precision, intent(in) :: x(3)
      integer, intent(in) :: iatom
      double precision, intent(inout) :: work(*)
      integer, intent(out) :: icp
      double precision, parameter :: dsame=1.0d-4, bdeg=1.0d-10
      double precision, allocatable :: tx(:,:),tr(:),tl(:),te(:,:),tb(:)
      double precision, allocatable :: tp(:)
      integer, allocatable :: ts(:),ta(:),tn(:,:)
      double precision :: rho,g(3),h(3,3),b(3),u(3,3)
      integer :: i,cap

      do i=1,ncp
        if(norm2(cp_xyz(:,i)-x).lt.dsame) then
          icp=i
          if(cp_sig(i).eq.-3.and.cp_atom(i).eq.0) cp_atom(i)=iatom
          return
        end if
      end do

!! grow the list when full !!
      cap=size(cp_sig)
      if(ncp.eq.cap) then
        allocate(tx(3,2*cap),tr(2*cap),tl(2*cap),te(3,2*cap),ts(2*cap),
     +    ta(2*cap),tn(2,2*cap),tb(2*cap),tp(2*cap))
        tx(:,1:ncp)=cp_xyz(:,1:ncp)
        tr(1:ncp)=cp_rho(1:ncp)
        tl(1:ncp)=cp_lap(1:ncp)
        te(:,1:ncp)=cp_eig(:,1:ncp)
        ts(1:ncp)=cp_sig(1:ncp)
        ta(1:ncp)=cp_atom(1:ncp)
        tn(:,1:ncp)=cp_ends(:,1:ncp)
        tb(1:ncp)=cp_beta(1:ncp)
        tp(1:ncp)=cp_bpl(1:ncp)
        call move_alloc(tx,cp_xyz)
        call move_alloc(tr,cp_rho)
        call move_alloc(tl,cp_lap)
        call move_alloc(te,cp_eig)
        call move_alloc(ts,cp_sig)
        call move_alloc(ta,cp_atom)
        call move_alloc(tn,cp_ends)
        call move_alloc(tb,cp_beta)
        call move_alloc(tp,cp_bpl)
      end if

      call rho_at_point(x,2,rho,g,h,work)
      call sym3_eig(h,b,u)
      ncp=ncp+1
      icp=ncp
      cp_xyz(:,icp)=x
      cp_rho(icp)=rho
      cp_lap(icp)=h(1,1)+h(2,2)+h(3,3)
      cp_eig(:,icp)=b
      cp_ends(:,icp)=0
      cp_atom(icp)=0
      cp_beta(icp)=0.0d0
      cp_bpl(icp)=0.0d0
      if(any(abs(b).lt.bdeg)) then
        cp_sig(icp)=0
      else
        cp_sig(icp)=count(b.gt.0.0d0)-count(b.lt.0.0d0)
      end if
      if(cp_sig(icp).eq.-3) cp_atom(icp)=iatom

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_reset
!! Empties the list of critical points (qtaim_mod), with room for 64.
!! arguments: none
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_reset()
      use qtaim_mod
      implicit none
      integer, parameter :: cap=64

      if(allocated(cp_sig)) deallocate(cp_xyz,cp_rho,cp_lap,cp_eig,
     +  cp_sig,cp_atom,cp_ends,cp_beta,cp_bpl)
      if(allocated(cp_nring)) deallocate(cp_nring,cp_ring)
      allocate(cp_xyz(3,cap),cp_rho(cap),cp_lap(cap),cp_eig(3,cap),
     +  cp_sig(cap),cp_atom(cap),cp_ends(2,cap),cp_beta(cap),
     +  cp_bpl(cap))
      ncp=0
      cp_ph_ok=.false.

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: sym3_eig
!! Eigenvalues (ascending) and eigenvectors (columns) of a symmetric 3x3
!! matrix, LAPACK dsyev. Thread-safe.
!! arguments:
!!   a (in)   (3,3) the matrix
!!   b (out)  (3) eigenvalues, ascending
!!   u (out)  (3,3) eigenvectors as columns
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine sym3_eig(a,b,u)
      implicit none
      double precision, intent(in) :: a(3,3)
      double precision, intent(out) :: b(3),u(3,3)
      double precision :: wk(16)
      integer :: info

      u=a
      call dsyev('V','U',3,u,3,b,wk,16,info)
      if(info.ne.0) call apost_stop('dsyev failed in sym3_eig')

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: gp_trace
!! Follows the gradient path of the density from a point uphill to the
!! attractor it ends at (the point lies in that attractor's basin):
!! dx/ds = grad rho/|grad rho| in arc length s, integrated with the
!! embedded Runge-Kutta pair of Dormand and Prince (J. Comput. Appl.
!! Math. 1980), 5th order with a 4th-order error estimate, step adapted
!! to a local error of gp_tol bohr (steps from 1e-8 to 0.3 bohr). The path
!! ends inside the sphere of an attractor (gp_capture). A path that stalls
!! (|grad rho| below 1e-12 or a step below 1e-8 bohr) is either on a bond
!! or ring point, pushed 1e-4 bohr along its positive-curvature
!! direction, or at a maximum that is no known attractor (istat 2, the
!! point returned for its caller to locate). A path that turns back within
!! an accepted step, with three negative curvatures and a Newton step
!! below 1e-3 bohr, is at such a maximum too.
!! arguments:
!!   x0    (in)    (3) starting point (bohr)
!!   x     (out)   (3) end of the path
!!   iend  (out)   the attractor reached (critical point index), 0 if none
!!   istat (out)   1 attractor reached, 2 unknown maximum at x, 3 start
!!                 in vanishing density (rho < 1e-10), 4 failed (longer
!!                 than 50 bohr, 20000 steps or 20 pushes)
!!   nstep (out)   integration steps taken (accepted and rejected)
!!   slen  (out)   length of the path traced (bohr), pushes included
!!   work  (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine gp_trace(x0,x,iend,istat,nstep,slen,work)
      use qtaim_mod
      implicit none
      double precision, intent(in) :: x0(3)
      double precision, intent(out) :: x(3),slen
      integer, intent(out) :: iend,istat,nstep
      double precision, intent(inout) :: work(*)
      double precision, parameter :: hmin=1.0d-8, hmax=0.3d0,
     +  smax=50.0d0, dnewt=1.0d-3
      integer, parameter :: maxstep=20000, maxpush=20
!! Dormand-Prince 5(4): nodes, stages, 5th-order weights and the error
!! weights (5th minus 4th order)
      double precision, parameter :: a21=1.0d0/5.0d0,
     +  a31=3.0d0/40.0d0, a32=9.0d0/40.0d0,
     +  a41=44.0d0/45.0d0, a42=-56.0d0/15.0d0, a43=32.0d0/9.0d0,
     +  a51=19372.0d0/6561.0d0, a52=-25360.0d0/2187.0d0,
     +  a53=64448.0d0/6561.0d0, a54=-212.0d0/729.0d0,
     +  a61=9017.0d0/3168.0d0, a62=-355.0d0/33.0d0,
     +  a63=46732.0d0/5247.0d0, a64=49.0d0/176.0d0,
     +  a65=-5103.0d0/18656.0d0,
     +  b1=35.0d0/384.0d0, b3=500.0d0/1113.0d0, b4=125.0d0/192.0d0,
     +  b5=-2187.0d0/6784.0d0, b6=11.0d0/84.0d0,
     +  e1=71.0d0/57600.0d0, e3=-71.0d0/16695.0d0, e4=71.0d0/1920.0d0,
     +  e5=-17253.0d0/339200.0d0, e6=22.0d0/525.0d0, e7=-1.0d0/40.0d0
      double precision :: k1(3),k2(3),k3(3),k4(3),k5(3),k6(3),k7(3)
      double precision :: xn(3),err(3),h,s,en,rho,g(3),hs(3,3),b(3),u(3,3)
      integer :: npush,gp_capture
      logical :: stall
      external gp_capture

      x=x0
      iend=0
      nstep=0
      npush=0
      s=0.0d0
      slen=0.0d0
      h=0.05d0
      call rho_at_point(x,1,rho,g,hs,work)
      if(rho.lt.1.0d-10) then
        istat=3
        return
      end if

      do
        slen=s+1.0d-4*dble(npush)
        iend=gp_capture(x)
        if(iend.gt.0) then
          istat=1
          return
        end if
        if(nstep.ge.maxstep.or.s.gt.smax.or.npush.gt.maxpush) then
          istat=4
          return
        end if

!! the direction field at x (first stage, reused from the last step) !!
        call gp_dir(x,k1,stall,work)
        if(stall.or.h.lt.hmin) then
!! a stall: a maximum (all curvatures negative) or a saddle to leave !!
          call rho_at_point(x,2,rho,g,hs,work)
          call sym3_eig(hs,b,u)
          if(b(3).lt.0.0d0) then
            istat=2
            return
          end if
          x=x+1.0d-4*u(:,3)
          npush=npush+1
          h=0.05d0
          cycle
        end if

!! one Dormand-Prince step of length h !!
        call gp_dir(x+h*a21*k1,k2,stall,work)
        call gp_dir(x+h*(a31*k1+a32*k2),k3,stall,work)
        call gp_dir(x+h*(a41*k1+a42*k2+a43*k3),k4,stall,work)
        call gp_dir(x+h*(a51*k1+a52*k2+a53*k3+a54*k4),k5,stall,work)
        call gp_dir(x+h*(a61*k1+a62*k2+a63*k3+a64*k4+a65*k5),k6,stall,
     +    work)
        xn=x+h*(b1*k1+b3*k3+b4*k4+b5*k5+b6*k6)
        call gp_dir(xn,k7,stall,work)
        err=h*(e1*k1+e3*k3+e4*k4+e5*k5+e6*k6+e7*k7)
        en=norm2(err)
        nstep=nstep+1
        if(en.le.gp_tol) then
          x=xn
          s=s+h
!! the direction turned back within an accepted step: the path has gone !!
!! past a maximum that is no known attractor. It would swing about it,  !!
!! since a unit direction never gets small there. The maximum is a      !!
!! Newton step away                                                     !!
          if(dot_product(k1,k7).lt.0.0d0) then
            call rho_at_point(x,2,rho,g,hs,work)
            call sym3_eig(hs,b,u)
            if(b(3).lt.0.0d0) then
              if(norm2(matmul(transpose(u),g)/b).lt.dnewt) then
                istat=2
                return
              end if
            end if
          end if
        end if
!! next step: the usual factor (tol/err)^(1/5), limited to 0.2-5 !!
        if(en.gt.0.0d0) then
          h=h*min(5.0d0,max(0.2d0,0.9d0*(gp_tol/en)**0.2d0))
        else
          h=5.0d0*h
        end if
        h=min(h,hmax)
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: gp_dir
!! Direction of the gradient path at a point, the unit vector of grad rho.
!! arguments:
!!   x     (in)    (3) the point (bohr)
!!   d     (out)   (3) grad rho/|grad rho| (zero when stalled)
!!   stall (out)   |grad rho| below 1e-12
!!   work  (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine gp_dir(x,d,stall,work)
      implicit none
      double precision, intent(in) :: x(3)
      double precision, intent(out) :: d(3)
      logical, intent(out) :: stall
      double precision, intent(inout) :: work(*)
      double precision :: rho,g(3),h(3,3),gn

      call rho_at_point(x,1,rho,g,h,work)
      gn=norm2(g)
      stall=gn.lt.1.0d-12
      if(stall) then
        d=0.0d0
      else
        d=g/gn
      end if

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: gp_capture
!! The attractor whose sphere contains a point: its beta-sphere once
!! beta_setup has set it, else a sphere of gp_rcap (0.05 bohr). 0 when
!! the point lies in none.
!! arguments:
!!   x (in)  (3) the point (bohr)
!! author: MGimf
!! ----------------------------------------------------------------------
      integer function gp_capture(x)
      use qtaim_mod
      implicit none
      double precision, intent(in) :: x(3)
      double precision :: r
      integer :: i

      gp_capture=0
      do i=1,ncp
        if(cp_sig(i).ne.-3) cycle
        r=cp_beta(i)
        if(r.le.0.0d0) r=gp_rcap
        if(norm2(x-cp_xyz(:,i)).lt.r) then
          gp_capture=i
          return
        end if
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: beta_setup
!! The beta-sphere of every attractor: a sphere around it whose every
!! point belongs to its basin, so that gradient paths can stop on entering
!! it and the basin integration needs no surface search inside it. The
!! radius starts at 0.9 times the distance to the nearest bond critical
!! point (where the closest interatomic surface usually is) and shrinks
!! by 10 % until the gradient paths of all 110 Lebedev points of the
!! sphere end at the attractor (traced with the capture spheres of
!! gp_rcap). The attractors run in parallel, and no sphere is set before
!! all are found.
!! The points are turned by generic_rotation, off the mirror planes of
!! a molecule in standard orientation.
!! arguments: none (reads and fills qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine beta_setup()
      use qtaim_mod
      implicit none
      integer, parameter :: nleb=110, maxshrink=40
      double precision, parameter :: rmin=0.02d0
      double precision, allocatable :: work(:),rbeta(:)
      double precision :: px(nleb),py(nleb),pz(nleb),pw(nleb),x(3),xe(3)
      double precision :: dmin,r,rot(3,3),slen
      integer :: rho_lwork,i,j,k,n,iend,istat,nstep,ishrink
      logical :: ok
      external rho_lwork

      allocate(rbeta(ncp))
      call LD0110(px,py,pz,pw,n)
      call generic_rotation(rot)
      do k=1,nleb
        x=matmul(rot,(/px(k),py(k),pz(k)/))
        px(k)=x(1)
        py(k)=x(2)
        pz(k)=x(3)
      end do
      rbeta=0.0d0
      cp_beta(1:ncp)=0.0d0

!! the attractors in parallel: attractor i writes only rbeta(i), and the !!
!! paths see the list of critical points unchanged (cp_beta stays zero   !!
!! until every radius is known)                                          !!
!$OMP PARALLEL PRIVATE(i,j,k,dmin,r,ishrink,ok,x,xe,iend,istat,nstep,
!$OMP+  slen,work)
      allocate(work(rho_lwork()))
!$OMP DO SCHEDULE(DYNAMIC,1)
      do i=1,ncp
        if(cp_sig(i).ne.-3) cycle
!! nearest bond critical point (any, when none ends at this attractor) !!
        dmin=huge(1.0d0)
        do j=1,ncp
          if(cp_sig(j).ne.-1) cycle
          dmin=min(dmin,norm2(cp_xyz(:,j)-cp_xyz(:,i)))
        end do
        if(dmin.gt.1.0d10) dmin=2.0d0
        r=0.9d0*dmin
        do ishrink=1,maxshrink
          ok=.true.
          do k=1,nleb
            x=cp_xyz(:,i)+r*(/px(k),py(k),pz(k)/)
            call gp_trace(x,xe,iend,istat,nstep,slen,work)
            if(istat.ne.1.or.iend.ne.i) then
              ok=.false.
              exit
            end if
          end do
          if(ok) exit
          r=0.9d0*r
          if(r.lt.rmin) exit
        end do
        if(.not.ok) r=0.0d0
        rbeta(i)=r
      end do
!$OMP END DO
      deallocate(work)
!$OMP END PARALLEL
      cp_beta(1:ncp)=rbeta
      deallocate(rbeta)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: surf_atom
!! The atomic surface of one atom along rays from its nucleus: for every
!! direction, the radii where the ray leaves and re-enters the atom's
!! basin (up to surf_maxcross crossings), between the inner radius (a
!! sphere around the nucleus inside the atom's beta-sphere, all of it the
!! atom's) and the end of the ray (surf_ray_end). The basin of a point is
!! the attractor its gradient path reaches (surf_in). The first crossing
!! is bracketed around the first crossing of the nearest ray already done
!! (+-0.05 bohr, widened as needed), or found by stepping out from the
!! inner radius; with a neighbour, the stretch from the inner radius to
!! its crossing is checked first, in steps of at most 0.25/0.5 bohr
!! (surf_hmax), since the ray can leave the basin before it. After each
!! exit, a return into the basin is looked for
!! at the middle of the nearest ray's return stretches, then in steps of
!! 0.25 bohr (0.5 where the density is below 1e-6) to the end of the ray:
!! thin slivers of the basin far out are found this way (a brute-force
!! scan showed steps growing to 3 bohr miss them). The next exit is
!! bracketed stepping out from the return. Every search step grows at
!! most to those 0.25/0.5 bohr (surf_hmax): longer steps jumped over the
!! neighbouring basin on rays that leave an open basin (PdCl4 2-, FeCl4 -)
!! and come back into it further out, so whole stretches were counted. Every crossing is located to
!! surf_tol bohr (surf_bisect). The rays are visited by decreasing z, so
!! that most have a done neighbour.
!! arguments:
!!   ia     (in)    the atom
!!   nray   (in)    number of directions
!!   dirs   (in)    (3,nray) unit vectors
!!   rin    (out)   inner radius (bohr)
!!   rend   (out)   (nray) end of each ray (bohr)
!!   ncr    (out)   (nray) crossings of each ray (0 to surf_maxcross)
!!   tcr    (out)   (surf_maxcross,nray) their radii, ascending: the ray
!!                  is in the basin on [rin,tcr(1)], [tcr(2),tcr(3)], ...
!!                  and, after an even number of crossings, up to rend
!!   ntrace (out)   gradient paths traced
!!   nfail  (out)   paths that failed or ended on an unknown maximum
!!                  (taken as outside the basin)
!!   work   (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine surf_atom(ia,nray,dirs,rin,rend,ncr,tcr,ntrace,nfail,
     +  work)
      use basis_set, only: coord
      use qtaim_mod
      implicit none
      integer, intent(in) :: ia,nray
      double precision, intent(in) :: dirs(3,nray)
      double precision, intent(out) :: rin,rend(nray)
      double precision, intent(out) :: tcr(surf_maxcross,nray)
      integer, intent(out) :: ncr(nray),ntrace,nfail
      double precision, intent(inout) :: work(*)
      double precision, parameter :: h0=0.05d0
      integer, allocatable :: order(:)
      double precision :: u(3),a,b,h,tp,d,dbest,tcur
      double precision :: surf_hmax
      integer :: iatt,i,j,k,kk,ib,itmp
      logical :: la,lb,bracket,inside,early
      external surf_hmax

      ntrace=0
      nfail=0
!! the atom's attractor and the inner radius !!
      iatt=0
      do i=1,ncp
        if(cp_sig(i).eq.-3.and.cp_atom(i).eq.ia) iatt=i
      end do
      if(iatt.eq.0) call apost_stop('surf_atom: atom without attractor')
      rin=max(0.0d0,cp_beta(iatt)-norm2(cp_xyz(:,iatt)-coord(:,ia)))

!! visiting order: by decreasing z (insertion sort, done once per atom) !!
      allocate(order(nray))
      do i=1,nray
        order(i)=i
      end do
      do i=2,nray
        itmp=order(i)
        j=i-1
        do while(j.ge.1)
          if(dirs(3,order(j)).ge.dirs(3,itmp)) exit
          order(j+1)=order(j)
          j=j-1
        end do
        order(j+1)=itmp
      end do

      do kk=1,nray
        i=order(kk)
        u=dirs(:,i)
        call surf_ray_end(ia,u,rin,rend(i),work)
        ncr(i)=0
        tcr(:,i)=0.0d0

!! nearest ray already done !!
        ib=0
        dbest=-2.0d0
        do k=1,kk-1
          j=order(k)
          d=dot_product(u,dirs(:,j))
          if(d.gt.dbest) then
            dbest=d
            ib=j
          end if
        end do

!! first exit from the basin: a bracket [a in, b out] !!
        bracket=.false.
        if(ib.gt.0) then
          if(ncr(ib).gt.0) bracket=.true.
        end if
        early=.false.
        if(bracket) then
          tp=min(max(tcr(1,ib),rin),rend(i))
!! the stretch from the inner radius to the neighbour's crossing, in
!! capped steps: the ray may leave the basin (and come back) before it
          a=rin
          do
            b=a+surf_hmax(ia,u,a,work)
            if(b.ge.tp-h0) exit
            call surf_in(ia,iatt,u,b,lb,ntrace,nfail,work)
            if(.not.lb) then
              early=.true.
              exit
            end if
            a=b
          end do
        end if
!! an early exit is already bracketed by [a,b] !!
        if(bracket.and..not.early) then
          a=max(rin,tp-h0)
          b=min(rend(i),tp+h0)
          if(a.le.rin) then
            la=.true.
          else
            call surf_in(ia,iatt,u,a,la,ntrace,nfail,work)
          end if
          call surf_in(ia,iatt,u,b,lb,ntrace,nfail,work)
          bracket=.false.
          h=2.0d0*h0
          if(la.and.lb) then
!! still inside: step outwards !!
            do while(b.lt.rend(i))
              a=b
              b=min(rend(i),b+h)
              call surf_in(ia,iatt,u,b,lb,ntrace,nfail,work)
              if(.not.lb) then
                bracket=.true.
                exit
              end if
              h=min(2.0d0*h,surf_hmax(ia,u,b,work))
            end do
          else if(.not.la) then
!! already outside: step inwards (the inner radius is inside) !!
            b=a
            do
              a=max(rin,a-h)
              if(a.le.rin) then
                la=.true.
              else
                call surf_in(ia,iatt,u,a,la,ntrace,nfail,work)
              end if
              if(la) exit
              b=a
              h=min(2.0d0*h,surf_hmax(ia,u,a,work))
            end do
            bracket=.true.
          else
            bracket=.true.
          end if
        else if(.not.bracket) then
!! no neighbour to start from: step out from the inner radius !!
          a=rin
          h=0.1d0
          do while(a.lt.rend(i))
            b=min(rend(i),a+h)
            call surf_in(ia,iatt,u,b,lb,ntrace,nfail,work)
            if(.not.lb) then
              bracket=.true.
              exit
            end if
            a=b
            h=min(1.5d0*h,surf_hmax(ia,u,a,work))
          end do
        end if
        if(.not.bracket) cycle
        ncr(i)=1
        call surf_bisect(ia,iatt,u,a,b,tcr(1,i),ntrace,nfail,work)

!! further crossings: alternately look for a return and the next exit !!
        inside=.false.
        tcur=tcr(1,i)
        do while(ncr(i).lt.surf_maxcross)
          bracket=.false.
          a=tcur
          if(.not.inside) then
!! a return into the basin: first the middle of a return stretch of the
!! nearest ray beyond this point (thin far slivers continue from ray to
!! ray), then steps of 0.25 bohr, 0.5 where rho < 1e-6, to the ray's end
            if(ib.gt.0) then
              do k=2,ncr(ib),2
                if(k.lt.ncr(ib)) then
                  tp=0.5d0*(tcr(k,ib)+tcr(k+1,ib))
                else
                  tp=0.5d0*(tcr(k,ib)+rend(ib))
                end if
                if(tp.le.a.or.tp.ge.rend(i)) cycle
                call surf_in(ia,iatt,u,tp,lb,ntrace,nfail,work)
                if(lb) then
                  b=tp
                  bracket=.true.
                  exit
                end if
              end do
            end if
            if(.not.bracket) then
              do
                b=a+surf_hmax(ia,u,a,work)
                if(b.ge.rend(i)) exit
                call surf_in(ia,iatt,u,b,lb,ntrace,nfail,work)
                if(lb) then
                  bracket=.true.
                  exit
                end if
                a=b
              end do
            end if
            if(.not.bracket) exit
            ncr(i)=ncr(i)+1
            call surf_bisect(ia,iatt,u,b,a,tcr(ncr(i),i),ntrace,nfail,
     +        work)
          else
            h=h0
            do
              b=a+h
              if(b.ge.rend(i)) exit
              call surf_in(ia,iatt,u,b,lb,ntrace,nfail,work)
              if(.not.lb) then
                bracket=.true.
                exit
              end if
              a=b
              h=min(1.5d0*h,surf_hmax(ia,u,a,work))
            end do
            if(.not.bracket) exit
            ncr(i)=ncr(i)+1
            call surf_bisect(ia,iatt,u,a,b,tcr(ncr(i),i),ntrace,nfail,
     +        work)
          end if
          inside=.not.inside
          tcur=tcr(ncr(i),i)
        end do
      end do

      deallocate(order)
      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: surf_in
!! Whether the point at distance t from atom ia's nucleus along u lies in
!! the atom's basin: its gradient path (gp_trace) ends at the atom's
!! attractor. A failed path, or one ending on an unknown maximum, counts
!! as outside (and in nfail).
!! arguments:
!!   ia     (in)    the atom
!!   iatt   (in)    its attractor (critical point index)
!!   u      (in)    (3) direction (unit vector)
!!   t      (in)    distance from the nucleus (bohr)
!!   inside (out)   the point is in the basin
!!   ntrace (inout) paths traced, increased by one
!!   nfail  (inout) failed paths
!!   work   (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine surf_in(ia,iatt,u,t,inside,ntrace,nfail,work)
      use basis_set, only: coord
      implicit none
      integer, intent(in) :: ia,iatt
      double precision, intent(in) :: u(3),t
      logical, intent(out) :: inside
      integer, intent(inout) :: ntrace,nfail
      double precision, intent(inout) :: work(*)
      double precision :: x(3),xe(3),slen
      integer :: iend,istat,nstep

      x=coord(:,ia)+t*u
      call gp_trace(x,xe,iend,istat,nstep,slen,work)
      ntrace=ntrace+1
      if(istat.eq.2.or.istat.eq.4) nfail=nfail+1
      inside=(istat.eq.1.and.iend.eq.iatt)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: surf_bisect
!! Locates the crossing of the atomic surface between a radius inside the
!! basin and one outside (in either order) by bisection, to surf_tol bohr.
!! arguments:
!!   ia     (in)    the atom
!!   iatt   (in)    its attractor
!!   u      (in)    (3) direction (unit vector)
!!   tin    (in)    a radius inside the basin (bohr)
!!   tout   (in)    a radius outside the basin (bohr)
!!   tc     (out)   the crossing, midpoint of the last bracket
!!   ntrace (inout) paths traced
!!   nfail  (inout) failed paths
!!   work   (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine surf_bisect(ia,iatt,u,tin,tout,tc,ntrace,nfail,work)
      use qtaim_mod, only: surf_tol
      implicit none
      integer, intent(in) :: ia,iatt
      double precision, intent(in) :: u(3),tin,tout
      double precision, intent(out) :: tc
      integer, intent(inout) :: ntrace,nfail
      double precision, intent(inout) :: work(*)
      double precision :: a,b,tm
      logical :: inside

      a=tin
      b=tout
      do while(abs(b-a).gt.surf_tol)
        tm=0.5d0*(a+b)
        call surf_in(ia,iatt,u,tm,inside,ntrace,nfail,work)
        if(inside) then
          a=tm
        else
          b=tm
        end if
      end do
      tc=0.5d0*(a+b)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: surf_ray_end
!! Where a ray from atom ia's nucleus ends: the first radius beyond the
!! inner radius where the density falls below surf_rhoend, found in steps
!! growing from 0.1 to 0.5 bohr, and never beyond surf_rmax bohr.
!! arguments:
!!   ia   (in)    the atom
!!   u    (in)    (3) direction (unit vector)
!!   rin  (in)    inner radius (bohr)
!!   rend (out)   end of the ray (bohr)
!!   work (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine surf_ray_end(ia,u,rin,rend,work)
      use basis_set, only: coord
      use qtaim_mod, only: surf_rhoend, surf_rmax
      implicit none
      integer, intent(in) :: ia
      double precision, intent(in) :: u(3),rin
      double precision, intent(out) :: rend
      double precision, intent(inout) :: work(*)
      double precision :: t,h,rho,g(3),hs(3,3)

      t=rin
      h=0.1d0
      do
        t=t+h
        if(t.ge.surf_rmax) then
          rend=surf_rmax
          return
        end if
        call rho_at_point(coord(:,ia)+t*u,0,rho,g,hs,work)
        if(rho.lt.surf_rhoend) then
          rend=t
          return
        end if
        h=min(1.2d0*h,0.5d0)
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qtaim_grid
!! Builds the basin grid of every atom, once per run, for grid_setup: the
!! density as a sum of squares and the core densities of the ECP atoms,
!! the critical points (stops on a non-nuclear attractor), the
!! beta-spheres, and the atomic surface along rays from each nucleus in
!! the qg_nang Lebedev directions of quad (th, ph, w of integration_grid)
!! turned by generic_rotation. The turn matters: a .fchk in
!! standard orientation puts the mirror planes of the molecule on the
!! coordinate planes, where the Lebedev grids have many points, and a
!! gradient path started on a mirror plane that is also a zero-flux
!! surface (between two equal ligands) stays on it and ends at the central
!! atom. Rays on such planes gave Pd in PdCl4 2- 0.17 electrons too many.
!! Each ray gets qg_nin Gauss-Legendre points inside the inner sphere
!! (all of it the atom's) and qg_nout over the stretches of the ray in the
!! basin, shared out by their length in x of the mapping r = qg_rm
!! (1+x)/(1-x) (at least 2 each). Weight of a point: 4 pi times the
!! Lebedev weight times the Gauss-Legendre weight in x times dr/dx r^2.
!! The region beyond the end of a ray (density below surf_rhoend) is left
!! out. Integration quality of each basin, as AIMAll prints it: L(A) =
!! -1/4 of the integral of the Laplacian over the basin (zero for an
!! exact zero-flux basin), with the core densities, since the surfaces
!! are zero-flux surfaces of the density with them, the inner sphere by
!! the flux of the gradient through its surface, and the valence
!! electrons of the basin, whose sum is compared with the wavefunction's.
!! The surface radius is not a smooth function of the direction (ridges,
!! fins), so the charge of a basin scatters with the grid, and over
!! rotations of the grid its error is proportional to L(A). A basin with
!! |L(A)| above qg_ltol (from the PRESET) is therefore integrated beyond
!! the inner sphere on more grids, turned by grid_rotation, combined with
!! the smallest weights that make L(A) zero (qg_combine): about ten times
!! smaller charge errors (SF6, PdCl4 2-, Mn2(CO)10 against AIMAll). When
!! the L(A) of the grids lie on one side of zero, close together, the
!! weights are large with both signs and multiply the noise of the grids.
!! So grids are added, from qg_nmin up to qg_ngrid, until the sum of the squared
!! weights is at most qg_cwmax (0.5: the noise of the mean of two grids).
!! Chosen on 501 molecules against AIMAll: every charge within 1e-2, for
!! 14 % more grids of rays than with 3 grids for every such basin. Its
!! block of the grid holds the points of every grid with their weights,
!! so every later integration uses the combination.
!! Warnings only where the analysis may suffer: |L(A)| above qg_warn,
!! an estimated error of a combined basin's electrons above qg_warn,
!! electrons off by more than qg_warn or qg_warn_at per atom. The atoms
!! run in parallel (OpenMP, heaviest first), each basin on one thread, so
!! the numbers are the same at any thread count. Fills qg_p, qg_w,
!! qg_npts, qg_ngr, qg_lagr, qg_lagr1, qg_err and qg_pop and prints a
!! summary per atom.
!! arguments: none (atoms from basis_set, grid from integration_grid,
!!   fills qtaim_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qtaim_grid()
      use basis_set, only: natoms,coord
      use integration_grid, only: nrad, nang, th, ph, w, core_moved
      use elements_mod, only: element_symbol
      use output_mod, only: print_value
      use timing_mod, only: get_wall_time, print_timer
      use qtaim_mod
      implicit none
      type qg_block
        double precision, allocatable :: p(:,:), w(:)
      end type qg_block
      type(qg_block), allocatable :: blk(:)
      double precision, allocatable :: work(:),dirs(:,:,:),rend(:),
     +  tcr(:,:),ro(:,:),wo(:,:),ri(:),wi(:),tcg(:,:),tcin(:)
      double precision, allocatable :: gx(:,:),gw(:,:)
      integer, allocatable :: ncr(:),iz(:)
      double precision, allocatable :: zeff(:)
      double precision :: rin,rin2,rmin,rmax,rot(3,3),rmn,rmx
      double precision :: pt(3),rho,g(3),hs(3,3)
      double precision, parameter :: pi=3.14159265358979324d0
      integer :: ia,i,j,ib,ig,ng,ntrace,nfail,nmulti,ntr,nfl,nmu
      integer :: ntot,ncount(-3:3),ip,ka,itmp,nin,nout,npa,ipa
      integer, allocatable :: iord(:),at_fail(:)
      double precision, allocatable :: at_r(:,:),at_g(:,:),tcore(:,:)
      double precision :: xlin,xpin,xdum,xlg(qg_ngrid),xpg(qg_ngrid),
     +  lg(qg_ngrid),cw(qg_ngrid),xerr
      integer :: k
      double precision :: tc0,tc1,tc2,tw0,tw1,tw2
      integer :: rho_lwork
      integer :: nat,igr,ifg,nocc,nalf,nb,kop
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      character(len=8), allocatable :: lab(:)
      character(len=20) :: cbuf
      character(len=200) :: clist
      external rho_lwork

      if(nrad.ne.qg_nin+qg_nout.or.nang.ne.qg_nang)
     +  call apost_stop('qtaim_grid: grid sizes differ from qtaim_mod')
      if(qg_nout.lt.2*(surf_maxcross/2+1))
     +  call apost_stop('qtaim_grid: too few points per ray')
      nin=qg_nin*nang
      nout=qg_nout*nang
      if(allocated(qg_p)) deallocate(qg_p,qg_w,qg_npts,qg_ngr)
      allocate(qg_npts(natoms),qg_ngr(natoms))
      if(allocated(qg_lagr)) deallocate(qg_lagr,qg_pop,qg_lagr1,qg_err)
      allocate(qg_lagr(natoms),qg_pop(natoms),qg_lagr1(natoms),
     +  qg_err(natoms))
      allocate(dirs(3,nang,qg_ngrid),gx(nrad,nrad),gw(nrad,nrad))
!! Gauss-Legendre nodes and weights of every order a stretch can take !!
      do j=1,nrad
        call gauss_legendre(j,gx(1,j),gw(1,j))
      end do
      allocate(iz(natoms),zeff(natoms),lab(natoms),iord(natoms),
     +  at_r(3,natoms),at_fail(natoms),at_g(3,natoms),
     +  blk(natoms))
      call atom_nuclear_charges(natoms,iz,zeff)
      do ia=1,natoms
        write(lab(ia),'(a,i0)') trim(adjustl(element_symbol(iz(ia)))),ia
      end do

      call print_box('QTAIM ATOMIC BASINS')
      call cpu_time(tc0)
      call get_wall_time(tw0)
      call rho_factor_setup()
      call rho_core_setup()
      call cp_search()
      call cp_check()
      call beta_setup()
      call cp_rings()
      call cpu_time(tc1)
      call get_wall_time(tw1)
      ncount=0
      do i=1,ncp
        ncount(cp_sig(i))=ncount(cp_sig(i))+1
      end do
      call print_value('Nuclear attractors',ncount(-3))
      call print_value('Bond critical points',ncount(-1))
      call print_value('Ring critical points',ncount(1))
      call print_value('Cage critical points',ncount(3))
      call print_value('Rays per atom',nang)
      call print_value('Points per ray, inner sphere',qg_nin)
      call print_value('Points per ray, basin',qg_nout)

!! the Lebedev directions turned off the coordinate planes, and turned !!
!! by other rotations for the basins that need more grids              !!
      do ig=1,qg_ngrid
        call grid_rotation(ig,rot)
        do i=1,nang
          dirs(:,i,ig)=matmul(rot,(/sin(th(i))*cos(ph(i)),
     +      sin(th(i))*sin(ph(i)),cos(th(i))/))
        end do
      end do

!! atoms by decreasing atomic number: the heavy, slow basins start first !!
      do ka=1,natoms
        iord(ka)=ka
      end do
      do ka=2,natoms
        itmp=iord(ka)
        j=ka-1
        do while(j.ge.1)
          if(iz(iord(j)).ge.iz(itmp)) exit
          iord(j+1)=iord(j)
          j=j-1
        end do
        iord(j+1)=itmp
      end do

!! the basins in parallel, one atom per thread at a time: an atom's rays !!
!! depend only on its own earlier rays (surf_atom), so the numbers do not !!
!! depend on the thread count. Each thread owns its work arrays and its   !!
!! scalars; dirs, the quadratures and the module data from the setup are  !!
!! only read. Atom ia writes only its own block blk(ia), its own element  !!
!! of the per-atom arrays and its own column of tcore(k,A), the core      !!
!! electrons of the k-th ECP atom in the basin of A                       !!
      allocate(tcore(max(1,ncore_atoms),natoms))
      tcore=0.0d0
!$OMP PARALLEL PRIVATE(ka,ia,i,ig,ng,ip,ipa,npa,rin,rin2,pt,rho,g,hs,
!$OMP+  rmin,rmax,rmn,rmx,nmulti,ntrace,nfail,nmu,ntr,nfl,xlin,
!$OMP+  xpin,xdum,xlg,xpg,lg,cw,xerr,work,rend,tcr,ncr,ro,wo,ri,wi,tcg,
!$OMP+  tcin)
      allocate(work(rho_lwork()),rend(nang),tcr(surf_maxcross,nang),
     +  ncr(nang),ro(nout,qg_ngrid),wo(nout,qg_ngrid),ri(nin),wi(nin),
     +  tcg(max(1,ncore_atoms),qg_ngrid),tcin(max(1,ncore_atoms)))
!$OMP DO SCHEDULE(DYNAMIC,1)
      do ka=1,natoms
        ia=iord(ka)

!! first grid: the surface, the inner sphere and the basin points !!
        call qg_outer(ia,dirs(1,1,1),gx,gw,nrad,rin,ro(1,1),wo(1,1),
     +    rmin,rmax,nmulti,ntrace,nfail,rend,tcr,ncr,work)
        do i=1,nang
          call qg_stretch(0.0d0,rin,qg_nin,w(i),gx(1,qg_nin),
     +      gw(1,qg_nin),ri(i),wi(i),nang)
        end do

!! L(A): the inner sphere by Gauss's theorem, -1/4 of the flux of the  !!
!! gradient through its surface (its points cannot follow the Laplacian !!
!! through the core shells: Fe 0.3, Pd and I with their core densities  !!
!! above 10), the rest of the basin by its points. Valence electrons of !!
!! the basin over all its points                                        !!
        xlin=0.0d0
        do i=1,nang
          pt=coord(:,ia)+rin*dirs(:,i,1)
          call rho_at_point(pt,1,rho,g,hs,work)
          xlin=xlin-pi*w(i)*rin*rin*dot_product(g,dirs(:,i,1))
        end do
        call qg_sums(ia,nin,nang,dirs(1,1,1),ri,wi,.false.,xdum,xpin,
     +    tcin,work)
        call qg_sums(ia,nout,nang,dirs(1,1,1),ro(1,1),wo(1,1),.true.,
     +    xlg(1),xpg(1),tcg(1,1),work)
        lg(1)=xlin+xlg(1)

!! a poorly integrated basin: the part beyond the inner sphere again on !!
!! turned grids, combined so that L(A) is zero, one more grid while the  !!
!! weights are large                                                     !!
        ng=1
        cw(1)=1.0d0
        xerr=0.0d0
        if(abs(lg(1)).gt.qg_ltol) then
          do ig=2,qg_ngrid
            call qg_outer(ia,dirs(1,1,ig),gx,gw,nrad,rin2,ro(1,ig),
     +        wo(1,ig),rmn,rmx,nmu,ntr,nfl,rend,tcr,ncr,work)
            nfail=nfail+nfl
            call qg_sums(ia,nout,nang,dirs(1,1,ig),ro(1,ig),wo(1,ig),
     +        .true.,xlg(ig),xpg(ig),tcg(1,ig),work)
            lg(ig)=xlin+xlg(ig)
            ng=ig
            if(ng.lt.qg_nmin) cycle
            call qg_combine(ng,lg,xpg,cw,xerr)
            if(sum(cw(1:ng)**2).le.qg_cwmax) exit
          end do
        end if

!! the atom's block: the inner sphere, then the basin points of each grid !!
        npa=nin+ng*nout
        allocate(blk(ia)%p(3,npa),blk(ia)%w(npa))
        do ip=1,nin
          i=mod(ip-1,nang)+1
          blk(ia)%p(:,ip)=coord(:,ia)+ri(ip)*dirs(:,i,1)
          blk(ia)%w(ip)=wi(ip)
        end do
        ipa=nin
        do ig=1,ng
          do ip=1,nout
            i=mod(ip-1,nang)+1
            blk(ia)%p(:,ipa+ip)=coord(:,ia)+ro(ip,ig)*dirs(:,i,ig)
            blk(ia)%w(ipa+ip)=cw(ig)*wo(ip,ig)
          end do
          ipa=ipa+nout
        end do

        if(rmin.gt.1.0d10) rmin=0.0d0
        qg_lagr(ia)=xlin
        qg_pop(ia)=xpin
        tcore(1:ncore_atoms,ia)=tcin(1:ncore_atoms)
        do ig=1,ng
          qg_lagr(ia)=qg_lagr(ia)+cw(ig)*xlg(ig)
          qg_pop(ia)=qg_pop(ia)+cw(ig)*xpg(ig)
          tcore(1:ncore_atoms,ia)=tcore(1:ncore_atoms,ia)+
     +      cw(ig)*tcg(1:ncore_atoms,ig)
        end do
        qg_npts(ia)=npa
        qg_ngr(ia)=ng
        qg_lagr1(ia)=lg(1)
        qg_err(ia)=xerr
        at_g(1,ia)=minval(lg(1:ng))
        at_g(2,ia)=maxval(lg(1:ng))
        at_g(3,ia)=sum(cw(1:ng)**2)
        at_r(1,ia)=rin
        at_r(2,ia)=rmin
        at_r(3,ia)=rmax
        at_fail(ia)=nfail
      end do
!$OMP END DO
      deallocate(work,rend,tcr,ncr,ro,wo,ri,wi,tcg,tcin)
!$OMP END PARALLEL
      call cpu_time(tc2)
      call get_wall_time(tw2)

!! the basin grid, atom after atom, for grid_setup !!
      allocate(qg_p(3,sum(qg_npts)),qg_w(sum(qg_npts)))
      ip=0
      do ia=1,natoms
        qg_p(:,ip+1:ip+qg_npts(ia))=blk(ia)%p
        qg_w(ip+1:ip+qg_npts(ia))=blk(ia)%w
        ip=ip+qg_npts(ia)
        deallocate(blk(ia)%p,blk(ia)%w)
      end do

!! L(A) in the table: of the first grid, the integration quality as     !!
!! AIMAll prints it (a combined basin has L(A) = 0 by construction).    !!
!! Radii to 3 decimals: the surface is bisected to surf_tol, 1e-3 bohr  !!
      write(*,'(a)') ''
      write(*,'(2x,a)') ' Atom    r inner   r surf min   r surf max'//
     +  '       L(A)'
      do ia=1,natoms
        write(*,'(2x,a6,3f12.3,es11.2)') lab(ia),at_r(1:3,ia),qg_lagr1(ia)
      end do
      ntot=sum(at_fail)
      write(*,'(a)') ''
      call print_value('Grid points',sum(qg_npts))

!! the combined basins: grids used, range of their L(A), sum of the      !!
!! squared weights and the error of the electrons estimated from the     !!
!! scatter about the fitted line                                         !!
      if(any(qg_ngr.gt.1)) then
        write(*,'(a)') ''
        write(cbuf,'(es8.1)') qg_ltol
        write(*,'(2x,a,i0,a,i0,a)') 'Basins with |L(A)| above '//
     +    trim(adjustl(cbuf))//': ',qg_nmin,' to ',qg_ngrid,
     +    ' grids of turned rays'
        write(*,'(2x,a)') 'beyond the inner sphere, combined with the '//
     +    'smallest weights w that make L(A) zero'
        write(*,'(a)') ''
        write(*,'(2x,a)') ' Atom   grids   lowest L(A)  highest L(A)'//
     +    '   sum w**2   error (e)'
        do ia=1,natoms
          if(qg_ngr(ia).eq.1) cycle
          write(*,'(2x,a6,i7,2es14.2,f11.3,es12.2)') lab(ia),
     +      qg_ngr(ia),at_g(1:3,ia),qg_err(ia)
        end do
      end if

!! integration quality: warnings only where the analysis may suffer !!
      write(*,'(a)') ''
      call print_value('Electrons, sum over the basins',sum(qg_pop),6)
      call print_value('Electrons in the wavefunction',nalf+nb)
      ib=maxloc(abs(qg_lagr),1)
      write(cbuf,'(es9.2)') abs(qg_lagr(ib))
      call print_value('Largest |L(A)|',trim(adjustl(cbuf))//' ('//
     +  trim(lab(ib))//')')
      write(cbuf,'(es9.2)') sum(qg_lagr)
      call print_value('Sum of L(A)',trim(adjustl(cbuf)))

!! core electrons where they lie: the charges count them, the !!
!! populations, LI and DI are those of the orbitals            !!
      if(allocated(core_moved)) deallocate(core_moved)
      if(ncore_atoms.gt.0) then
        allocate(core_moved(natoms))
        core_moved=0.0d0
        do ia=1,natoms
          do k=1,ncore_atoms
            if(core_atom(k).eq.ia) cycle
            core_moved(ia)=core_moved(ia)+tcore(k,ia)
            core_moved(core_atom(k))=core_moved(core_atom(k))-tcore(k,ia)
          end do
        end do
        do k=1,ncore_atoms
          ia=core_atom(k)
          call print_value('ECP core electrons outside '//trim(lab(ia)),
     +      sum(tcore(k,:)),4)
        end do
        write(*,'(2x,a)') 'The charges count the ECP core electrons in '//
     +    'the basins where they lie'
      end if
      if(ntot.gt.0) then
        write(*,'(a)') ''
        write(*,'(2x,a,i0,a)') 'WARNING: ',ntot,' gradient paths '//
     +    'failed or ended on an unknown maximum (taken as outside)'
      end if
      clist=''
      do ia=1,natoms
        if(abs(qg_lagr(ia)).gt.qg_warn.and.len_trim(clist).lt.180)
     +    clist=trim(clist)//' '//trim(lab(ia))
      end do
      if(len_trim(clist).gt.0) then
        write(cbuf,'(es8.1)') qg_warn
        write(*,'(a)') ''
        write(*,'(2x,a)') 'WARNING: |L(A)| above '//
     +    trim(adjustl(cbuf))//' for'//trim(clist)
        write(*,'(2x,a)') '  The surfaces of these basins are poorly '//
     +    'integrated: more rays (# GRID ANGULAR) may help'
      end if
      clist=''
      do ia=1,natoms
        if(qg_err(ia).gt.qg_warn.and.len_trim(clist).lt.180)
     +    clist=trim(clist)//' '//trim(lab(ia))
      end do
      if(len_trim(clist).gt.0) then
        write(cbuf,'(es8.1)') qg_warn
        write(*,'(a)') ''
        write(*,'(2x,a)') 'WARNING: estimated error of the electrons '//
     +    'above '//trim(adjustl(cbuf))//' for'//trim(clist)
        write(*,'(2x,a)') '  More rays (# GRID ANGULAR) may help'
      end if
      if(abs(sum(qg_pop)-dble(nalf+nb)).gt.
     +  max(qg_warn,qg_warn_at*dble(natoms))) then
        write(cbuf,'(f12.6)') sum(qg_pop)
        write(*,'(a)') ''
        write(*,'(2x,a,i0,a)') 'WARNING: the basins hold '//
     +    trim(adjustl(cbuf))//' electrons, the wavefunction ',nalf+nb
        write(*,'(2x,a)') '  More rays (# GRID ANGULAR) may help'
      end if

      write(*,'(a)') ''
      call print_timer('QTAIM critical points',tc1-tc0,tw1-tw0)
      call print_timer('QTAIM basins',tc2-tc1,tw2-tw1)

      deallocate(dirs,gx,gw,iz,zeff,lab,iord,at_r,at_fail,at_g,tcore,
     +  blk)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qg_outer
!! One grid of rays of a basin: the surface along every ray (surf_atom)
!! and the qg_nout points of each ray beyond the inner sphere, shared out
!! over the stretches of the ray in the basin by their length in x of the
!! mapping r = qg_rm (1+x)/(1-x) (at least 2 each). Thread-safe.
!! arguments:
!!   ia     (in)  the atom
!!   dirs   (in)  (3,nang) the ray directions
!!   gx, gw (in)  (nrad,nrad) Gauss-Legendre nodes and weights of every
!!                order
!!   nrad   (in)  their leading dimension
!!   rin    (out) radius of the inner sphere
!!   ro, wo (out) (qg_nout*nang) radii and weights, radial index outside
!!                the angular one
!!   rmin, rmax (out) closest and farthest first crossing
!!   nmulti (out) rays that cross the surface more than once
!!   ntrace, nfail (out) gradient paths traced and failed
!!   rend, tcr, ncr, work (scratch) surf_atom's arrays
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qg_outer(ia,dirs,gx,gw,nrad,rin,ro,wo,rmin,rmax,nmulti,
     +  ntrace,nfail,rend,tcr,ncr,work)
      use integration_grid, only: nang, w
      use qtaim_mod
      implicit none
      integer, parameter :: maxint=surf_maxcross/2+1
      integer, intent(in) :: ia,nrad
      double precision, intent(in) :: dirs(3,nang),gx(nrad,nrad),
     +  gw(nrad,nrad)
      double precision, intent(out) :: rin,ro(*),wo(*),rmin,rmax
      integer, intent(out) :: nmulti,ntrace,nfail
      double precision :: rend(nang),tcr(surf_maxcross,nang),work(*)
      integer :: ncr(nang)
      double precision :: lo(maxint),hi(maxint),xl(maxint),xtot
      integer :: npt(maxint),nstr,i,j,ib,itot

      call surf_atom(ia,nang,dirs,rin,rend,ncr,tcr,ntrace,nfail,work)
      rmin=huge(1.0d0)
      rmax=0.0d0
      nmulti=0
      do i=1,nang
        if(ncr(i).gt.0) rmin=min(rmin,tcr(1,i))
        if(ncr(i).gt.0) rmax=max(rmax,tcr(1,i))
        if(ncr(i).gt.1) nmulti=nmulti+1

!! the stretches of the ray in the basin: [rin,t1], [t2,t3], [t4,t5]
!! and, after an even number of crossings, [t_last,rend]
        nstr=0
        lo(1)=rin
        do j=1,ncr(i)+1,2
          nstr=nstr+1
          if(nstr.gt.1) lo(nstr)=tcr(j-1,i)
          if(j.gt.ncr(i)) then
            hi(nstr)=rend(i)
          else
            hi(nstr)=tcr(j,i)
          end if
        end do

!! points per stretch by its length in x, at least 2 each !!
        xtot=0.0d0
        do j=1,nstr
          xl(j)=max(0.0d0,qg_x(hi(j))-qg_x(lo(j)))
          xtot=xtot+xl(j)
        end do
        do j=1,nstr
          if(xtot.gt.0.0d0) then
            npt(j)=max(2,nint(qg_nout*xl(j)/xtot))
          else
            npt(j)=2
          end if
        end do
        do while(sum(npt(1:nstr)).gt.qg_nout)
          ib=maxloc(npt(1:nstr),1)
          npt(ib)=npt(ib)-1
        end do
        do while(sum(npt(1:nstr)).lt.qg_nout)
          ib=1
          do j=2,nstr
            if(xl(j)*npt(ib).gt.xl(ib)*npt(j)) ib=j
          end do
          npt(ib)=npt(ib)+1
        end do

!! the points of the ray: radial index k, angular index i !!
        itot=i
        do j=1,nstr
          call qg_stretch(lo(j),hi(j),npt(j),w(i),gx(1,npt(j)),
     +      gw(1,npt(j)),ro(itot),wo(itot),nang)
          itot=itot+npt(j)*nang
        end do
      end do

      contains

!! x of the radial mapping r = qg_rm (1+x)/(1-x) !!
      double precision function qg_x(r)
      double precision, intent(in) :: r
      qg_x=(r-qg_rm)/(r+qg_rm)
      end function qg_x

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qg_sums
!! Integrals over a set of points of atom ia's basin: -1/4 of the
!! Laplacian of the density (with the core densities), the valence
!! electrons, and the core electrons of every other ECP atom.
!! Thread-safe.
!! arguments:
!!   ia     (in)  the atom
!!   n      (in)  number of points
!!   nang   (in)  rays: point ip lies on ray mod(ip-1,nang)+1
!!   dirs   (in)  (3,nang) the ray directions
!!   r, wt  (in)  (n) radii and weights
!!   lap    (in)  also the Laplacian
!!   xl     (out) -1/4 of the integral of the Laplacian (0 without lap)
!!   xp     (out) valence electrons
!!   tc     (out) (ncore_atoms) core electrons of each ECP atom but ia
!!   work   (scratch) rho_at_point's work array
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qg_sums(ia,n,nang,dirs,r,wt,lap,xl,xp,tc,work)
      use basis_set, only: coord
      use qtaim_mod
      implicit none
      integer, intent(in) :: ia,n,nang
      double precision, intent(in) :: dirs(3,nang),r(n),wt(n)
      logical, intent(in) :: lap
      double precision, intent(out) :: xl,xp,tc(*)
      double precision :: work(*)
      double precision :: pt(3),rho,g(3),hs(3,3),rc,fk,f1,f2,dk(3),rk
      integer :: ip,i,k
      logical :: inner

      xl=0.0d0
      xp=0.0d0
      do k=1,ncore_atoms
        tc(k)=0.0d0
      end do
      do ip=1,n
        if(wt(ip).eq.0.0d0) cycle
        i=mod(ip-1,nang)+1
        pt=coord(:,ia)+r(ip)*dirs(:,i)
        if(lap) then
          call rho_at_point(pt,2,rho,g,hs,work)
          xl=xl-0.25d0*wt(ip)*(hs(1,1)+hs(2,2)+hs(3,3))
        else
          call rho_at_point(pt,0,rho,g,hs,work)
        end if
!! the valence density, and the other atoms' cores in this basin !!
        if(ncore_atoms.gt.0) then
          rc=0.0d0
          do k=1,ncore_atoms
            dk=pt-coord(:,core_atom(k))
            rk=sqrt(dk(1)*dk(1)+dk(2)*dk(2)+dk(3)*dk(3))
            call core_radial(k,rk,fk,f1,f2,inner)
            rc=rc+fk
            if(core_atom(k).ne.ia) tc(k)=tc(k)+wt(ip)*fk
          end do
          rho=rho-rc
        end if
        xp=xp+wt(ip)*rho
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qg_combine
!! Weights of ng grids of one basin: the smallest (sum of squares) that
!! add up to 1 and make the combined L(A) zero, i.e. the intercept at
!! L = 0 of the straight line fitted to the electrons against L(A) of the
!! grids (the charge error of a basin is proportional to its L(A) over
!! rotations of the grid). Equal weights when the L(A) of the grids
!! hardly differ. Estimated error of the combined electrons: the scatter
!! about the line (ng - 2 degrees of freedom) times the length of the
!! weight vector.
!! arguments:
!!   ng   (in)  grids (at least 3 for an error estimate)
!!   xl   (in)  (ng) L(A) of each grid
!!   xp   (in)  (ng) electrons of each grid (the part they do not share)
!!   cw   (out) (ng) weights
!!   xerr (out) estimated error of the combined electrons
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qg_combine(ng,xl,xp,cw,xerr)
      implicit none
      integer, intent(in) :: ng
      double precision, intent(in) :: xl(ng),xp(ng)
      double precision, intent(out) :: cw(ng),xerr
      double precision :: sl,sl2,det,xm,pm,c,a,res
      integer :: i

      sl=sum(xl)
      sl2=sum(xl*xl)
      det=dble(ng)*sl2-sl*sl
      if(det.le.1.0d-6*dble(ng)*sl2) then
        cw=1.0d0/dble(ng)
        xerr=0.0d0
        return
      end if
      do i=1,ng
        cw(i)=(sl2-sl*xl(i))/det
      end do
      xerr=0.0d0
      if(ng.gt.2) then
        xm=sl/dble(ng)
        pm=sum(xp)/dble(ng)
        c=sum((xl-xm)*(xp-pm))/sum((xl-xm)**2)
        a=pm-c*xm
        res=0.0d0
        do i=1,ng
          res=res+(xp(i)-a-c*xl(i))**2
        end do
        xerr=sqrt(res/dble(ng-2)*sum(cw*cw))
      end if

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: qg_stretch
!! The radial points of one stretch [a,b] of a ray: n Gauss-Legendre
!! points in x of the mapping r = qg_rm (1+x)/(1-x), each weighted by
!! 4 pi wang (the Lebedev weight) times dr/dx r^2. Written with stride
!! nang (grid_setup's order: radial index outside the angular one). An
!! empty stretch (b <= a) gets its points at a with zero weight.
!! arguments:
!!   a, b   (in)  ends of the stretch (bohr)
!!   n      (in)  number of points
!!   wang   (in)  Lebedev weight of the ray
!!   gx, gw (in)  (n) Gauss-Legendre nodes and weights on [-1,1]
!!   r      (out) radii, r(1), r(1+nang), ...
!!   wt     (out) weights, same positions
!!   nang   (in)  stride
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine qg_stretch(a,b,n,wang,gx,gw,r,wt,nang)
      use qtaim_mod, only: qg_rm
      implicit none
      integer, intent(in) :: n,nang
      double precision, intent(in) :: a,b,wang
      double precision, intent(in) :: gx(n),gw(n)
      double precision, intent(out) :: r(*),wt(*)
      double precision, parameter :: pi=3.14159265358979324d0
      double precision :: xa,xb,x,dx
      integer :: k,ip

      if(b.le.a) then
        do k=1,n
          ip=(k-1)*nang+1
          r(ip)=a
          wt(ip)=0.0d0
        end do
        return
      end if
      xa=(a-qg_rm)/(a+qg_rm)
      xb=(b-qg_rm)/(b+qg_rm)
      do k=1,n
        ip=(k-1)*nang+1
        x=0.5d0*(xb-xa)*gx(k)+0.5d0*(xb+xa)
        dx=0.5d0*(xb-xa)*gw(k)
        r(ip)=qg_rm*(1.0d0+x)/(1.0d0-x)
        wt(ip)=4.0d0*pi*wang*dx*2.0d0*qg_rm/(1.0d0-x)**2*r(ip)**2
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: gauss_legendre
!! Nodes and weights of the n-point Gauss-Legendre rule on [-1,1]: each
!! node by Newton's method on the Legendre recurrence from the estimate
!! cos(pi (i - 1/4)/(n + 1/2)), at most 100 steps, until the step is below
!! 1e-15; the other half by symmetry. (LEGZO of quad.f divides by a
!! deflation product and asks for a relative change of 1e-15 with no
!! step limit: called many times with changing n, some nodes came out
!! as NaN.)
!! arguments:
!!   n (in)   number of points
!!   x (out)  (n) nodes, descending
!!   w (out)  (n) weights
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine gauss_legendre(n,x,w)
      implicit none
      integer, intent(in) :: n
      double precision, intent(out) :: x(n),w(n)
      double precision, parameter :: pi=3.14159265358979324d0
      double precision :: z,dz,p0,p1,p2,dp
      integer :: i,k,it

      do i=1,(n+1)/2
        z=cos(pi*(dble(i)-0.25d0)/(dble(n)+0.5d0))
        do it=1,100
          p0=1.0d0
          p1=z
          do k=2,n
            p2=((2*k-1)*z*p1-(k-1)*p0)/dble(k)
            p0=p1
            p1=p2
          end do
!! p1 = P_n(z), p0 = P_(n-1)(z) !!
          dp=dble(n)*(z*p1-p0)/(z*z-1.0d0)
          dz=p1/dp
          z=z-dz
          if(abs(dz).lt.1.0d-15) exit
        end do
        p0=1.0d0
        p1=z
        do k=2,n
          p2=((2*k-1)*z*p1-(k-1)*p0)/dble(k)
          p0=p1
          p1=p2
        end do
        dp=dble(n)*(z*p1-p0)/(z*z-1.0d0)
        x(i)=z
        x(n+1-i)=-z
        w(i)=2.0d0/((1.0d0-z*z)*dp*dp)
        w(n+1-i)=w(i)
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: surf_hmax
!! Largest step of the surface search at distance t from atom ia's
!! nucleus along u: 0.25 bohr, 0.5 where the density is below 1e-6.
!! arguments:
!!   ia   (in)    the atom
!!   u    (in)    (3) direction (unit vector)
!!   t    (in)    distance from the nucleus (bohr)
!!   work (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      double precision function surf_hmax(ia,u,t,work)
      use basis_set, only: coord
      implicit none
      integer, intent(in) :: ia
      double precision, intent(in) :: u(3),t
      double precision, intent(inout) :: work(*)
      double precision :: rho,g(3),hs(3,3)

      call rho_at_point(coord(:,ia)+t*u,0,rho,g,hs,work)
      surf_hmax=0.25d0
      if(rho.lt.1.0d-6) surf_hmax=0.5d0

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: grid_rotation
!! The rotation of the ig-th grid of rays: the first is generic_rotation,
!! the others fixed rotations far from it and from each other (Euler
!! angles drawn once at random), for the basins integrated on several
!! grids.
!! arguments:
!!   ig  (in)  the grid (1 to qg_ngrid)
!!   rot (out) (3,3) the rotation matrix
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine grid_rotation(ig,rot)
      use qtaim_mod, only: qg_ngrid
      implicit none
      integer, intent(in) :: ig
      double precision, intent(out) :: rot(3,3)
      double precision, parameter :: ang(3,qg_ngrid-1)=reshape((/
     +  5.0055056568d0,2.6524744984d0,4.7767273778d0,
     +  2.1778774186d0,2.1444658786d0,0.0778641872d0,
     +  3.2797216321d0,2.2311314398d0,6.0349666537d0,
     +  1.8197699182d0,2.1320109193d0,4.4247439204d0,
     +  4.1555923076d0,0.6766482531d0,0.1692487727d0,
     +  2.4138182395d0,2.0860899803d0,1.5857739798d0,
     +  3.1516625298d0,1.1970240807d0,5.3176344554d0/),(/3,qg_ngrid-1/))
      double precision :: a,b,c,rza(3,3),ryb(3,3),rzc(3,3)

      if(ig.le.1) then
        call generic_rotation(rot)
        return
      end if
      a=ang(1,ig-1)
      b=ang(2,ig-1)
      c=ang(3,ig-1)
      rza=reshape((/cos(a),sin(a),0.0d0,-sin(a),cos(a),0.0d0,
     +  0.0d0,0.0d0,1.0d0/),(/3,3/))
      ryb=reshape((/cos(b),0.0d0,-sin(b),0.0d0,1.0d0,0.0d0,
     +  sin(b),0.0d0,cos(b)/),(/3,3/))
      rzc=reshape((/cos(c),sin(c),0.0d0,-sin(c),cos(c),0.0d0,
     +  0.0d0,0.0d0,1.0d0/),(/3,3/))
      rot=matmul(rza,matmul(ryb,rzc))

      end

!! ----------------------------------------------------------------------
!! subroutine: generic_rotation
!! A fixed rotation, z-y-z Euler angles 0.4157, 1.1093 and 2.2879 rad,
!! with no axis or plane in common with the coordinate frame: applied to
!! the Lebedev points of the rays and beta-spheres, it keeps them off the
!! mirror planes of molecules in standard orientation (see qtaim_grid).
!! arguments:
!!   rot (out) (3,3) rotation matrix
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine generic_rotation(rot)
      implicit none
      double precision, intent(out) :: rot(3,3)
      double precision, parameter :: a=0.4157d0, b=1.1093d0, c=2.2879d0
      double precision :: rza(3,3),ryb(3,3),rzc(3,3)

      rza=reshape((/cos(a),sin(a),0.0d0,-sin(a),cos(a),0.0d0,
     +  0.0d0,0.0d0,1.0d0/),(/3,3/))
      ryb=reshape((/cos(b),0.0d0,-sin(b),0.0d0,1.0d0,0.0d0,
     +  sin(b),0.0d0,cos(b)/),(/3,3/))
      rzc=reshape((/cos(c),sin(c),0.0d0,-sin(c),cos(c),0.0d0,
     +  0.0d0,0.0d0,1.0d0/),(/3,3/))
      rot=matmul(rza,matmul(ryb,rzc))

      end
