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
