!! *********************************************************************** !!
!! QTAIM -- atoms as the basins of the electron density (R. F. W. Bader,   !!
!! Atoms in Molecules, Oxford 1990): every point belongs to the nucleus    !!
!! that its steepest-ascent path of the density ends at.                   !!
!! Density at a point:                                                     !!
!!   rho_factor_setup -- writes the density matrix as a sum of squares     !!
!!                       (qtaim_mod), once per run                         !!
!!   rho_lwork        -- size of the work array of rho_at_point            !!
!!   rho_at_point     -- density, gradient and Hessian at a point          !!
!! Core densities of ECP atoms (they shape the density, never counted):    !!
!!   rho_core_setup   -- finds the ECP atoms and their core-density tables !!
!!                       (ecp_core_data.f), stops when one is missing      !!
!!   core_at_point    -- adds the core densities to a density, gradient    !!
!!                       and Hessian (called by rho_at_point)              !!
!!   spline_uniform   -- natural cubic spline on uniform points            !!
!!   atom_nuclear_charges -- atomic numbers and nuclear charges of the     !!
!!                       atoms (common /coord/)                            !!
!! Critical points of the density:                                         !!
!!   cp_search        -- all critical points, from a seed hierarchy, with  !!
!!                       the Poincare-Hopf check                           !!
!!   cp_bond_ends     -- the two attractors of each bond critical point    !!
!!   cp_climb         -- climbs along the gradient to a maximum            !!
!!   cp_check         -- stops on a non-nuclear attractor or a nucleus     !!
!!                       without a maximum, warns when Poincare-Hopf fails !!
!!   cp_newton        -- eigenvector-following Newton search for a         !!
!!                       critical point of a given signature               !!
!!   cp_add           -- classifies a critical point, merges duplicates    !!
!!   cp_reset         -- empties the list of critical points               !!
!!   sym3_eig         -- eigenvalues and eigenvectors of a 3x3 symmetric   !!
!!                       matrix                                            !!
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

      if(allocated(rho_vec)) deallocate(rho_vec,rho_occ)
      allocate(rho_vec(nbasis,nk),rho_occ(nk))
      nrho_vec=0
      do k=1,nbasis
        if(abs(a(k,k)).gt.thr*dmax) then
          nrho_vec=nrho_vec+1
          rho_occ(nrho_vec)=a(k,k)
          rho_vec(1:nbasis,nrho_vec)=x(1:nbasis,k)
        end if
      end do

      deallocate(a,x)
      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: rho_lwork
!! Size of the work array that rho_at_point needs: room for every
!! primitive and every basis function with value, gradient and Hessian.
!! Each OpenMP thread allocates its own.
!! arguments: none
!! author: MGimf
!! ----------------------------------------------------------------------
      integer function rho_lwork()
      use basis_set, only: numprim,nbasis
      implicit none

      rho_lwork=10*numprim+10*nbasis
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
      integer :: k,mu,ic,ncomp,iao,i,j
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
     +          +phi(1)*phi(ih(i,j)))
            end do
          end do
        end if
      end do

!! the core densities of the ECP atoms, when rho_core_setup found any !!
      if(ncore_atoms.gt.0) call core_at_point(r,nder,rho,grad,hess)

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
      double precision :: d(3),u(3),rr,x,xend,rend,a,b,s,s1,s2,f,f1,f2
      double precision :: y1,y2a,y2b,ya,yb
      integer :: k,ia,i,j

      do k=1,ncore_atoms
        ia=core_atom(k)
        d=r-coord(:,ia)
        rr=sqrt(d(1)*d(1)+d(2)*d(2)+d(3)*d(3))
        xend=core_x0(k)+core_dx(k)*dble(core_npt-1)
        rend=exp(xend)

        if(rr.ge.rend) then
!! exponential tail beyond the table, skipped once negligible !!
          if(core_kappa(k)*(rr-rend).gt.50.0d0) cycle
          f=exp(core_y(core_npt,k)-core_kappa(k)*(rr-rend))
          f1=-core_kappa(k)*f
          f2=core_kappa(k)*core_kappa(k)*f
        else if(rr.le.exp(core_x0(k))) then
!! inside the first table radius (about the nuclear size): constant !!
!! density, the Hessian of the first table point, isotropic         !!
          f=exp(core_y(1,k))
          s1=(core_y(2,k)-core_y(1,k))/core_dx(k)
          f1=0.0d0
          f2=f*s1/exp(2.0d0*core_x0(k))
          rho=rho+f
          if(nder.ge.2) then
            do i=1,3
              hess(i,i)=hess(i,i)+f2
            end do
          end if
          cycle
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
     +      +(3.0d0*b*b-1.0d0)*core_dx(k)*y2b/6.0d0
          s2=a*y2a+b*y2b
          f=exp(s)
          f1=f*s1/rr
          f2=f*(s2+s1*s1-s1)/(rr*rr)
        end if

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
!! (attractors), the midpoints of atom pairs (bond critical points), a
!! climb from each bond point to its two attractors (its ends, and any
!! non-nuclear attractor), the centroids of the triangles of two bonds
!! sharing an attractor (ring critical points) and the midpoints of ring
!! point pairs (cage critical points). The Poincare-Hopf relation of a
!! molecule, n - b + r - c = 1, checks completeness: when it fails, a
!! second round seeds the centroid of every atom triplet. Points with a
!! degenerate Hessian are kept but left out of the relation.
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
      double precision, allocatable :: work(:)
      double precision :: x(3),xs(3),rho,g(3),h(3,3)
      integer :: rho_lwork,ia,ib,ic,i,j,icp,iround,nnna,ncp0
      integer :: a(4),na,nb,nr,nc
      logical :: ok
      external rho_lwork

      allocate(work(rho_lwork()))
      call cp_reset()

!! nuclear attractors: a maximum search from every nucleus !!
      do ia=1,natoms
        call cp_newton(coord(:,ia),-3,x,ok,work)
        if(ok) call cp_add(x,ia,work,icp)
      end do

!! bond critical points: from the midpoint of every close atom pair !!
      do ia=1,natoms-1
        do ib=ia+1,natoms
          if(norm2(coord(:,ia)-coord(:,ib)).gt.dcut) cycle
          xs=0.5d0*(coord(:,ia)+coord(:,ib))
          call rho_at_point(xs,0,rho,g,h,work)
          if(rho.lt.rhoseed) cycle
          call cp_newton(xs,-1,x,ok,work)
          if(ok) call cp_add(x,0,work,icp)
        end do
      end do

!! the two attractors of every bond point (finds non-nuclear ones) !!
      call cp_bond_ends(work)

!! a non-nuclear attractor lies where a bond midpoint seed would start:
!! its own bond points come from the midpoints towards every nucleus and
!! other non-nuclear attractor within dcut
      nnna=0
      do i=1,ncp
        if(cp_sig(i).eq.-3.and.cp_atom(i).eq.0) nnna=nnna+1
      end do
      if(nnna.gt.0) then
        ncp0=ncp
        do i=1,ncp0
          if(cp_sig(i).ne.-3.or.cp_atom(i).ne.0) cycle
          do j=1,ncp0
            if(j.eq.i.or.cp_sig(j).ne.-3) cycle
            if(cp_atom(j).eq.0.and.j.lt.i) cycle
            if(norm2(cp_xyz(:,i)-cp_xyz(:,j)).gt.dcut) cycle
            xs=0.5d0*(cp_xyz(:,i)+cp_xyz(:,j))
            call cp_newton(xs,-1,x,ok,work)
            if(ok) call cp_add(x,0,work,icp)
          end do
        end do
        call cp_bond_ends(work)
      end if

      do iround=1,2

!! ring critical points: round 1 from the triangles of two bonds that
!! share an attractor, round 2 (Poincare-Hopf failed) from every triplet
!! of atoms within dcut of each other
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
              xs=(cp_xyz(:,a(1))+cp_xyz(:,a(2))+cp_xyz(:,a(3)))/3.0d0
              call cp_newton(xs,1,x,ok,work)
              if(ok) call cp_add(x,0,work,icp)
            end do
          end do
        else
          do ia=1,natoms-2
            do ib=ia+1,natoms-1
              if(norm2(coord(:,ia)-coord(:,ib)).gt.dcut) cycle
              do ic=ib+1,natoms
                if(norm2(coord(:,ia)-coord(:,ic)).gt.dcut) cycle
                if(norm2(coord(:,ib)-coord(:,ic)).gt.dcut) cycle
                xs=(coord(:,ia)+coord(:,ib)+coord(:,ic))/3.0d0
                call rho_at_point(xs,0,rho,g,h,work)
                if(rho.lt.rhoseed) cycle
                call cp_newton(xs,1,x,ok,work)
                if(ok) call cp_add(x,0,work,icp)
              end do
            end do
          end do
        end if

!! cage critical points: from the midpoint of every pair of ring points
!! (duplicates of earlier finds are merged by cp_add)
        do i=1,ncp-1
          if(cp_sig(i).ne.1) cycle
          do j=i+1,ncp
            if(cp_sig(j).ne.1) cycle
            if(norm2(cp_xyz(:,i)-cp_xyz(:,j)).gt.dcut) cycle
            xs=0.5d0*(cp_xyz(:,i)+cp_xyz(:,j))
            call cp_newton(xs,3,x,ok,work)
            if(ok) call cp_add(x,0,work,icp)
          end do
        end do

!! Poincare-Hopf: attractors - bonds + rings - cages = 1 !!
        na=count(cp_sig(1:ncp).eq.-3)
        nb=count(cp_sig(1:ncp).eq.-1)
        nr=count(cp_sig(1:ncp).eq.1)
        nc=count(cp_sig(1:ncp).eq.3)
        cp_ph_ok=(na-nb+nr-nc.eq.1)
        if(cp_ph_ok) exit
      end do

      deallocate(work)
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
!! The two attractors joined by each bond critical point: climbs to a
!! maximum (cp_climb) started on both sides of the bond point, along the
!! eigenvector of its positive Hessian eigenvalue (the bond direction).
!! A maximum reached this way that is no nucleus' attractor is a
!! non-nuclear attractor.
!! arguments:
!!   work (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_bond_ends(work)
      use qtaim_mod
      implicit none
      double precision, intent(inout) :: work(*)
!! start of each climb, along the bond direction (bohr) !!
      double precision, parameter :: dclimb=0.05d0
      double precision :: x(3),xs(3),rho,g(3),h(3,3),b(3),u(3,3)
      integer :: i,k,icp,nbond
      logical :: ok

      nbond=ncp
      do i=1,nbond
        if(cp_sig(i).ne.-1) cycle
        if(all(cp_ends(:,i).ne.0)) cycle
        call rho_at_point(cp_xyz(:,i),2,rho,g,h,work)
        call sym3_eig(h,b,u)
        do k=1,2
          xs=cp_xyz(:,i)+dble(3-2*k)*dclimb*u(:,3)
          call cp_climb(xs,x,ok,work)
          if(.not.ok) cycle
          call cp_add(x,0,work,icp)
          if(cp_sig(icp).eq.-3) cp_ends(k,i)=icp
        end do
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_climb
!! Climbs from a point to the maximum of the density above it: steps
!! along the gradient, lengthened while the density keeps rising and
!! halved when it does not, until the Hessian is negative definite
!! (inside the maximum's own region), where a Newton search (cp_newton)
!! finishes. Follows the density across the shell structure of heavy
!! atoms, where Newton steps alone wander.
!! arguments:
!!   x0   (in)    (3) starting point (bohr)
!!   x    (out)   (3) the maximum reached
!!   ok   (out)   a maximum was reached
!!   work (inout) work array of rho_at_point
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine cp_climb(x0,x,ok,work)
      implicit none
      double precision, intent(in) :: x0(3)
      double precision, intent(out) :: x(3)
      logical, intent(out) :: ok
      double precision, intent(inout) :: work(*)
      integer, parameter :: maxit=5000
      double precision :: rho,rhot,g(3),gt(3),h(3,3),ht(3,3),b(3),u(3,3)
      double precision :: xt(3),xn(3),step,gn
      integer :: it

      x=x0
      ok=.false.
      step=0.05d0
      call rho_at_point(x,2,rho,g,h,work)
      do it=1,maxit
        if(rho.lt.1.0d-12) return
        call sym3_eig(h,b,u)
        if(b(3).lt.0.0d0) then
          call cp_newton(x,-3,xn,ok,work)
          if(ok) then
            x=xn
            return
          end if
        end if
        gn=norm2(g)
        if(gn.lt.1.0d-10) then
          ok=.true.
          return
        end if
        xt=x+step*g/gn
        call rho_at_point(xt,2,rhot,gt,ht,work)
        if(rhot.gt.rho) then
          x=xt
          rho=rhot
          g=gt
          h=ht
          step=min(1.5d0*step,0.3d0)
        else
          step=0.5d0*step
          if(step.lt.1.0d-10) return
        end if
      end do

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: cp_newton
!! Search for a critical point of a given signature from a starting
!! point: Newton steps in the eigenvectors of the Hessian, with the
!! curvature of the (3-target)/2 lowest directions taken as negative
!! (climbed) and of the others as positive (descended), whatever its sign
!! at the current point (eigenvector following, Popelier, Comput. Phys.
!! Commun. 1994). Steps are capped at 0.3 bohr. Converged when the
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
      double precision, allocatable :: tx(:,:),tr(:),tl(:),te(:,:)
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
     +    ta(2*cap),tn(2,2*cap))
        tx(:,1:ncp)=cp_xyz(:,1:ncp)
        tr(1:ncp)=cp_rho(1:ncp)
        tl(1:ncp)=cp_lap(1:ncp)
        te(:,1:ncp)=cp_eig(:,1:ncp)
        ts(1:ncp)=cp_sig(1:ncp)
        ta(1:ncp)=cp_atom(1:ncp)
        tn(:,1:ncp)=cp_ends(:,1:ncp)
        call move_alloc(tx,cp_xyz)
        call move_alloc(tr,cp_rho)
        call move_alloc(tl,cp_lap)
        call move_alloc(te,cp_eig)
        call move_alloc(ts,cp_sig)
        call move_alloc(ta,cp_atom)
        call move_alloc(tn,cp_ends)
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
     +  cp_sig,cp_atom,cp_ends)
      allocate(cp_xyz(3,cap),cp_rho(cap),cp_lap(cap),cp_eig(3,cap),
     +  cp_sig(cap),cp_atom(cap),cp_ends(2,cap))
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
