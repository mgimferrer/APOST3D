!! *********************************************************************** !!
!! ECP CORE DENSITIES -- the core electrons that an ECP replaces, as a     !!
!! spherical density on each atom (tables of ecp_core_data.f). They shape  !!
!! the density and never enter an electron count of the orbitals.          !!
!!   rho_core_setup   -- finds the ECP atoms and their core-density tables !!
!!                       (ecp_core_data.f), stops when one is missing and  !!
!!                       needed                                            !!
!!   core_has_4f      -- .true. when the 4f electrons of a 54-electron    !!
!!                       core of Gd, Tb or Dy are in the core              !!
!!   core_at_point    -- adds the core densities to a density, gradient    !!
!!                       and Hessian (called by rho_at_point)              !!
!!   core_radial      -- one core density and its radial derivatives       !!
!!   core_density_list -- adds the core densities at a list of points     !!
!!   tfvcall_setup    -- loads and lists the core densities for TFVCALL    !!
!!   core_electrons_moved -- core electrons in the cells of other atoms    !!
!!                       (TFVCALL)                                         !!
!!   core_moved_set   -- hands them to the charges (core_moved), prints    !!
!!   core_border_check -- stops TFVC and BECKE-RHO when a border lies      !!
!!                       inside the core of an ECP atom                    !!
!!   ghost_atoms_print -- counts and lists the atoms without a nucleus     !!
!!   spline_uniform   -- natural cubic spline on uniform points            !!
!!   atom_nuclear_charges -- atomic numbers and nuclear charges of the     !!
!!                       atoms (common /coord/)                            !!
!! *********************************************************************** !!

!! ----------------------------------------------------------------------
!! subroutine: rho_core_setup
!! Finds the atoms that carry an ECP (core electrons = atomic number -
!! nuclear charge of the .fchk) and loads the spherical core density of
!! each (ecp_core_data.f), with the second derivatives of its natural
!! spline, so that rho_at_point adds it to the valence density. The core
!! densities shape the density only (basins, critical points) and never
!! enter an electron count. With needed, stops, after listing every atom
!! concerned, when an element/core-size pair has no core density. Without
!! it those atoms are left out, with nothing printed. Ghost atoms (nuclear
!! charge 0) have no ECP: with needed they stop the run too. Gd, Tb and Dy have two
!! cores of 54 electrons, told apart by core_has_4f: with needed, the output
!! says which one an atom has.
!! arguments:
!!   needed (in) .true. if every ECP atom must have its core density
!! (atoms from basis_set and common /coord/, fills ecp_core_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine rho_core_setup(needed)
      use basis_set, only: natoms
      use elements_mod, only: element_symbol
      use output_mod, only: print_value
      use ecp_core_mod
      implicit none
      logical, intent(in) :: needed
      logical, external :: core_has_4f
      integer, allocatable :: iz(:),ncore(:)
      double precision, allocatable :: zeff(:)
      double precision :: x0,dx,kappa,y(core_npt)
      integer :: i,k,n,nghost,sizes(6)
      logical :: found,missing,f8
      character(len=40) :: list
      character(len=2) :: sym

      allocate(iz(natoms),zeff(natoms),ncore(natoms))
      call atom_nuclear_charges(natoms,iz,zeff)
      if(needed) then
        call ghost_atoms_print(' ',nghost)
        if(nghost.gt.0) call apost_stop('Ghost atoms have no '//
     +    'atomic domain')
      end if
      ncore_atoms=0
      do i=1,natoms
        ncore(i)=iz(i)-nint(zeff(i))
        if(nint(zeff(i)).eq.0) ncore(i)=0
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
        f8=core_has_4f(i,iz(i),ncore(i))
        call ecp_core_table(iz(i),ncore(i),f8,found,x0,dx,kappa,y)
        if(.not.found.and..not.needed) cycle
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
        if(needed.and.ncore(i).eq.54.and.iz(i).ge.64.and.iz(i).le.66)
     +    then
          write(list,'(a,a,i0,a)') 'ECP core of 54 electrons on ',
     +      trim(adjustl(element_symbol(iz(i)))),i
          if(f8) then
            call print_value(trim(list),'4f shell in the core')
          else
            call print_value(trim(list),'4f shell in the valence')
          end if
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
      ncore_atoms=k

      if(missing) then
        write(*,'(2x,a)') 'APOST-3D has core densities for every ECP '//
     +    'of the Basis Set Exchange.'
        write(*,'(2x,a)') 'QTAIM and TFVCALL need the core density of '//
     +    'every ECP atom. TFVC does not need them.'
        call apost_stop('No core density for an ECP atom')
      end if

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: core_has_4f
!! Gd, Tb and Dy have two kinds of ECPs of 54 electrons: with the core
!! [Kr]4d10 5s2 5p6 (CRENBL, the 4f shell in the valence) and with
!! [Kr]4d10 4f8 (lcecp and the Stuttgart MWB ones, 5s and 5p in the
!! valence). The .fchk gives only the number of electrons, but the f
!! functions of the atom differ: a 4f shell in the valence needs tight
!! ones (largest exponent 79 or more in the sets of the Basis Set
!! Exchange), the others have polarization functions only (at most 1.7).
!! .true. for a 54-electron core with the 4f shell, .false. for every
!! other atom.
!! arguments:
!!   ia    (in) the atom
!!   iz    (in) its atomic number
!!   ncore (in) electrons its ECP replaces
!! (exponents from basis_set)
!! author: MGimf
!! ----------------------------------------------------------------------
      logical function core_has_4f(ia,iz,ncore)
      use basis_set, only: numprim,nlm,iptoat,expp
      implicit none
      integer, intent(in) :: ia,iz,ncore
      double precision, parameter :: ftight=10.0d0
      integer :: ip

      core_has_4f=.false.
      if(ncore.ne.54.or.iz.lt.64.or.iz.gt.66) return
      do ip=1,numprim
        if(iptoat(ip).eq.ia.and.sum(nlm(ip,1:3)).eq.3.and.
     +     expp(ip).ge.ftight) return
      end do
      core_has_4f=.true.

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: core_at_point
!! Adds the spherical core densities of the ECP atoms, and their gradients
!! and Hessians, at one point. From the table of atom A, ln(rho) = s(x)
!! with x = ln|r - R_A| (natural cubic spline), so rho' = rho s'/r and
!! rho'' = rho (s'' + s'^2 - s')/r^2; inside the first table radius the
!! density is the parabola with the value and slope of the spline there,
!! beyond the last it decays as exp(-kappa r).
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
      use ecp_core_mod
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
!! inside the first table radius: a parabola, isotropic Hessian !!
          rho=rho+f
          if(nder.ge.1) grad=grad+f2*d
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
      use ecp_core_mod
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
!! inside the first table radius (about the nuclear size): parabola !!
!! around the nucleus with the value and slope of the first point.  !!
!! QTAIM looks for the density maximum here (cp_newton), so the     !!
!! gradient and the Hessian have to belong to the same density      !!
        inner=.true.
        s1=(core_y(2,k)-core_y(1,k))/core_dx(k)
     +    -(2.0d0*core_y2(1,k)+core_y2(2,k))*core_dx(k)/6.0d0
        f=exp(core_y(1,k))
        f2=f*s1/exp(2.0d0*core_x0(k))
        f=f+0.5d0*f2*(rr*rr-exp(2.0d0*core_x0(k)))
        f1=f2*rr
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
!! subroutine: core_density_list
!! Adds the core densities of the ECP atoms to the density at a list of
!! points (as density_list, numint.f, gives it).
!! arguments:
!!   npts (in)    number of points
!!   ldp  (in)    leading dimension of pts
!!   pts  (in)    (ldp,3) the points (bohr)
!!   rho  (inout) (npts) the density, the core densities added
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine core_density_list(npts,ldp,pts,rho)
      use basis_set, only: coord
      use ecp_core_mod
      implicit none
      integer, intent(in) :: npts,ldp
      double precision, intent(in) :: pts(ldp,3)
      double precision, intent(inout) :: rho(npts)
      double precision :: rr,f,f1,f2
      integer :: ip,k
      logical :: inner

      if(ncore_atoms.eq.0) return
!! parallel over the points: each one writes only its own rho(ip) !!
!$OMP PARALLEL DO PRIVATE(ip,k,rr,f,f1,f2,inner)
      do ip=1,npts
        do k=1,ncore_atoms
          rr=sqrt((pts(ip,1)-coord(1,core_atom(k)))**2+
     +      (pts(ip,2)-coord(2,core_atom(k)))**2+
     +      (pts(ip,3)-coord(3,core_atom(k)))**2)
          call core_radial(k,rr,f,f1,f2,inner)
          rho(ip)=rho(ip)+f
        end do
      end do
!$OMP END PARALLEL DO

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: tfvcall_setup
!! TFVCALL: loads the core densities of the ECP atoms (rho_core_setup) and
!! lists them. Without ECPs TFVCALL is TFVC, and the output says so.
!! arguments: none
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine tfvcall_setup()
      use basis_set, only: natoms
      use elements_mod, only: element_symbol
      use output_mod, only: print_value
      use ecp_core_mod
      implicit none
      integer, allocatable :: iz(:)
      double precision, allocatable :: zeff(:)
      character(len=12) :: clab
      character(len=20) :: cval
      integer :: ia,k

      call rho_core_setup(.true.)
      if(ncore_atoms.eq.0) then
        write(*,'(2x,a)') 'No atom has an ECP: TFVCALL gives the atoms '//
     +    'of TFVC'
        return
      end if
      allocate(iz(natoms),zeff(natoms))
      call atom_nuclear_charges(natoms,iz,zeff)
      do k=1,ncore_atoms
        ia=core_atom(k)
        write(clab,'(a,i0)') trim(adjustl(element_symbol(iz(ia)))),ia
        write(cval,'(i0,a)') iz(ia)-nint(zeff(ia)),' electrons'
        call print_value('ECP core density added on '//trim(clab),
     +    trim(cval))
      end do
      deallocate(iz,zeff)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: core_electrons_moved
!! TFVCALL: the core electrons of each ECP atom k in the cell of every
!! other atom A, the integral of w_A rho_core,k over the grid of A (as the
!! atomic overlap matrices, numint_sat). core_moved_set hands them to the
!! charges.
!! arguments:
!!   itotps (in)  number of grid points
!!   nat0   (in)  number of atoms
!!   wp     (in)  (itotps) integration weight of each point
!!   omp2   (in)  (itotps,nat0) atomic weight of each point for every atom
!!   pcoord (in)  (itotps,3) the points (bohr)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine core_electrons_moved(itotps,nat0,wp,omp2,pcoord)
      use basis_set, only: coord
      use integration_grid, only: ipt0
      use input_options_mod, only: ienpart,ipolar
      use ecp_core_mod
      implicit none
      integer, intent(in) :: itotps,nat0
      double precision, intent(in) :: wp(itotps),omp2(itotps,nat0)
      double precision, intent(in) :: pcoord(itotps,3)
      double precision, allocatable :: tcore(:,:)
      double precision :: rr,f,f1,f2,x
      integer :: ia,ip,k
      logical :: inner

      if(ncore_atoms.eq.0) return
      allocate(tcore(ncore_atoms,nat0))
      tcore=0.0d0
!! parallel over the atoms: each one writes only its own tcore(:,ia), !!
!! the same numbers with any number of threads                         !!
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(ia,ip,k,rr,f,f1,f2,x,inner)
      do ia=1,nat0
        do k=1,ncore_atoms
          if(core_atom(k).eq.ia) cycle
          x=0.0d0
          do ip=ipt0(ia)+1,ipt0(ia+1)
            rr=sqrt((pcoord(ip,1)-coord(1,core_atom(k)))**2+
     +        (pcoord(ip,2)-coord(2,core_atom(k)))**2+
     +        (pcoord(ip,3)-coord(3,core_atom(k)))**2)
            call core_radial(k,rr,f,f1,f2,inner)
            x=x+wp(ip)*omp2(ip,ia)*f
          end do
          tcore(k,ia)=x
        end do
      end do
!$OMP END PARALLEL DO

      write(*,'(a)') ''
      call core_moved_set(nat0,tcore,'atoms')
      if(ienpart.eq.1) write(*,'(2x,a)') 'The energies of ENPART are '//
     +  'those of the orbitals, without the core densities'
      if(ipolar.eq.1) write(*,'(2x,a)') 'The dipoles and bond '//
     +  'charges of POLAR are those of the orbitals, without the core '//
     +  'densities'
      deallocate(tcore)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: core_moved_set
!! The core electrons moved between the atoms, for the charges
!! (core_moved): the cores of the other atoms in each atom, minus the
!! part of its own core in the others. Prints the part of every core
!! outside its atom. Called by QTAIM (qtaim_grid) and TFVCALL when an
!! atom has an ECP.
!! arguments:
!!   nat0   (in)  number of atoms
!!   tcore  (in)  (ncore_atoms,nat0) electrons of the core of each ECP
!!                atom in every atom (its own not used)
!!   cwhere (in)  what the output calls the atoms: 'basins' or 'atoms'
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine core_moved_set(nat0,tcore,cwhere)
      use elements_mod, only: element_symbol
      use output_mod, only: print_value
      use integration_grid, only: core_moved
      use ecp_core_mod
      implicit none
      integer, intent(in) :: nat0
      double precision, intent(in) :: tcore(ncore_atoms,nat0)
      character(len=*), intent(in) :: cwhere
      integer, allocatable :: iz(:)
      double precision, allocatable :: zeff(:)
      double precision :: x
      character(len=12) :: clab
      integer :: ia,k

      allocate(iz(nat0),zeff(nat0))
      call atom_nuclear_charges(nat0,iz,zeff)
      if(allocated(core_moved)) deallocate(core_moved)
      allocate(core_moved(nat0))
      core_moved=0.0d0
      do ia=1,nat0
        do k=1,ncore_atoms
          if(core_atom(k).eq.ia) cycle
          core_moved(ia)=core_moved(ia)+tcore(k,ia)
          core_moved(core_atom(k))=core_moved(core_atom(k))-tcore(k,ia)
        end do
      end do
      do k=1,ncore_atoms
        ia=core_atom(k)
        x=sum(tcore(k,:))-tcore(k,ia)
        write(clab,'(a,i0)') trim(adjustl(element_symbol(iz(ia)))),ia
        call print_value('ECP core electrons outside '//trim(clab),x,4)
      end do
      write(*,'(2x,a)') 'The charges count the ECP core electrons in '//
     +  'the '//cwhere//' where they lie'
      deallocate(iz,zeff)

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: core_border_check
!! TFVC and BECKE-RHO find the border of two atoms from the density of the
!! orbitals. When the ECP of an atom leaves few electrons around its
!! nucleus, or the border falls on a density maximum of its outer shell,
!! the border lies inside the atom and the charges are meaningless. The
!! core densities of the two atoms tell: at a border between two atoms
!! they are small (at most 0.04 of the density of the orbitals in the 154
!! molecules with ECPs tested, 6e-4 when it is a maximum), at a wrong one
!! they are more than 40 times larger (minimum) or more than 0.08 of it
!! (maximum). Lists the wrong borders and stops, recommending TFVCALL.
!! Prints nothing otherwise. An ECP atom without a core density in
!! ecp_core_data.f is not checked.
!! arguments:
!!   npair  (in) number of atom pairs
!!   ipair  (in) (2,npair) the two atoms of each pair
!!   border (in) (npair) distance of the border from the first atom, as a
!!               fraction of the distance between the two
!!   maxflg (in) (npair) 1 if the border is a maximum of the density
!!   rhob   (in) (npair) density of the orbitals at the border, negative
!!               for a pair without a border from the density
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine core_border_check(npair,ipair,border,maxflg,rhob)
      use basis_set, only: coord,natoms
      use elements_mod, only: element_symbol
      use ecp_core_mod
      implicit none
      integer, intent(in) :: npair,ipair(2,npair),maxflg(npair)
      double precision, intent(in) :: border(npair),rhob(npair)
!! largest core density at a border, relative to that of the orbitals !!
      double precision, parameter :: rmin=1.0d0,rmax=1.0d-2
      integer, allocatable :: iz(:),icore(:)
      double precision, allocatable :: zeff(:)
      double precision :: dij,frac,rcore,f,f1,f2
      integer :: ip,k,m,ia,nbad
      logical :: inner
      character(len=12) :: clab(2)
      character(len=8) :: ckind

      call rho_core_setup(.false.)
      if(ncore_atoms.eq.0) return
      allocate(iz(natoms),zeff(natoms),icore(natoms))
      call atom_nuclear_charges(natoms,iz,zeff)
      icore=0
      do k=1,ncore_atoms
        icore(core_atom(k))=k
      end do

      nbad=0
      do ip=1,npair
        if(rhob(ip).lt.0.0d0) cycle
        dij=sqrt(sum((coord(:,ipair(1,ip))-coord(:,ipair(2,ip)))**2))
        rcore=0.0d0
        do m=1,2
          k=icore(ipair(m,ip))
          if(k.eq.0) cycle
          frac=border(ip)
          if(m.eq.2) frac=1.0d0-border(ip)
          call core_radial(k,frac*dij,f,f1,f2,inner)
          rcore=rcore+f
        end do
        if(maxflg(ip).eq.0.and.rcore.le.rmin*rhob(ip)) cycle
        if(maxflg(ip).eq.1.and.rcore.le.rmax*rhob(ip)) cycle
        nbad=nbad+1
        if(nbad.eq.1) then
          write(*,'(a)') ''
          write(*,'(2x,a)') 'Borders inside the core of an ECP atom:'
        end if
        do m=1,2
          ia=ipair(m,ip)
          write(clab(m),'(a,i0)')
     +      trim(adjustl(element_symbol(iz(ia)))),ia
        end do
        ckind='minimum'
        if(maxflg(ip).eq.1) ckind='maximum'
        write(*,'(2x,5a,f7.4,2a)') 'Pair ',trim(clab(1)),' - ',
     +    trim(clab(2)),': border at ',border(ip)*dij,
     +    ' bohr from the first atom, a density ',trim(ckind)
        write(*,'(4x,a,es9.2,a,es9.2)') 'Density of the orbitals ',
     +    rhob(ip),', of the ECP cores ',rcore
      end do
      deallocate(iz,zeff,icore)
!! the core densities take no part in anything else here !!
      ncore_atoms=0

      if(nbad.gt.0) then
        write(*,'(2x,a)') 'The density of the orbitals alone does not '//
     +    'separate these atoms.'
        write(*,'(2x,a)') 'Use TFVCALL in # METHOD: TFVC with the core '//
     +    'density of the ECPs added.'
        call apost_stop('TFVC border inside the core of an ECP atom. '//
     +    'Use TFVCALL')
      end if

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: ghost_atoms_print
!! Counts the ghost atoms (basis functions without a nucleus: nuclear
!! charge 0 in the .fchk) and names them. The density has no maximum
!! there, so the definitions that look for borders in it (TFVC, TFVCALL,
!! BECKE-RHO, QTAIM) cannot give them a domain. Prints nothing without
!! ghost atoms.
!! arguments:
!!   cpre   (in)  what the message starts with, 'WARNING: ' or blank
!!   nghost (out) number of ghost atoms
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine ghost_atoms_print(cpre,nghost)
      use basis_set, only: natoms
      use elements_mod, only: element_symbol
      implicit none
      character(len=*), intent(in) :: cpre
      integer, intent(out) :: nghost
      integer, allocatable :: iz(:)
      double precision, allocatable :: zeff(:)
      character(len=2) :: sym
      character(len=9) :: cp
      integer :: ia,lp

      allocate(iz(natoms),zeff(natoms))
      call atom_nuclear_charges(natoms,iz,zeff)
      cp=cpre
      lp=len_trim(cp)
      if(lp.gt.0) lp=lp+1
      nghost=0
      do ia=1,natoms
        if(nint(zeff(ia)).ne.0) cycle
        nghost=nghost+1
        sym='X'
        if(iz(ia).gt.0) sym=adjustl(element_symbol(iz(ia)))
        write(*,'(2x,a,a,a,i0,a)') cp(1:lp),'Ghost atom ',trim(sym),ia,
     +    ' (nuclear charge 0)'
      end do
      if(nghost.gt.0) then
        write(*,'(2x,a)') 'The density has no maximum at a ghost '//
     +    'atom, so it has no border with the other atoms.'
        write(*,'(2x,a)') 'Use a wavefunction without ghost atoms.'
      end if
      deallocate(iz,zeff)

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
