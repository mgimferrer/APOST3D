!! ----------------------------------------------------------------------
!! ATOMIC GRIDS -- the radial points of every atom of the atom-centered
!! grid (rad_r, rad_w of integration_grid) and the angular grid of each
!! of its shells (rad_n, rad_set, ang_th, ang_ph, ang_w).
!!   atom_radial_grids -- radial points and weights of every atom, and the
!!                        angular grid of every shell
!!   load_angular_grids -- the angular grids that the shells use
!!   radial_points     -- the points of one atom, for any quadrature
!!   shell_points      -- angular points of a shell, from its distance
!!   atom_lengths      -- shortest and longest length of the basis
!!                        functions of an atom
!!   print_atomic_grid -- builds the grid of the atoms and describes it in
!!                        the output
!!   grid_to_json      -- the grid for the results file
!!
!! The quadratures of QUADRATURE in # GRID (their formulas are in
!! radial_grids.f90). The scale of an atom comes from the basis functions
!! centred on it, with the same numbers for all the elements:
!! long = 1/sqrt(smallest exponent), short = 1/sqrt(largest exponent).
!!   LEGACY    the points of quad, the same for all atoms (default)
!!   M4        xi = m4_scale long
!!   LEGENDRE  r0 = leg_scale long^leg_power
!!   DE        from de_first short to de_last long
!!
!! Pruning (PRUNING in # GRID, not with LEGACY): near the nucleus the
!! density is almost spherical and far from it there is little of it, so
!! these shells need fewer angular points. The number depends on r/xi,
!! with xi = m4_scale long for every quadrature, and is the same for all
!! the elements (prune_edge, prune_points, prune_outer). For the shells
!! near the nucleus xi is at most prune_near times the distance to the
!! nearest atom: with a very diffuse basis function they would reach into
!! the bonds, where the density is not spherical.
!! ----------------------------------------------------------------------

   MODULE atomic_grids
   implicit none

!! names accepted by QUADRATURE !!
   integer, parameter :: nquadrature=4
   character(len=12), parameter :: radial_names(nquadrature)= &
     (/'LEGACY      ','M4          ','LEGENDRE    ','DE          '/)

!! scales, chosen on molecules of all kinds with def2 basis sets !!
   double precision, parameter :: m4_scale=0.30d0
   double precision, parameter :: leg_scale=0.60d0, leg_power=0.75d0
   double precision, parameter :: de_first=0.03d0, de_last=5.0d0

!! pruning: angular points up to 0.2, 0.5 and 1 xi, all of them up to   !!
!! 8 xi, and beyond the largest Lebedev-Laikov grid with at most 60 % of !!
!! them. Chosen on molecules of all kinds with def2 basis sets. For the  !!
!! first three xi is at most prune_near x distance to the nearest atom    !!
   double precision, parameter :: prune_edge(4)=(/0.2d0,0.5d0,1.0d0,8.0d0/)
   integer, parameter :: prune_points(3)=(/26,86,302/)
   double precision, parameter :: prune_outer=0.60d0, prune_near=0.50d0

   CONTAINS

!! ----------------------------------------------------------------------
!! subroutine: atom_radial_grids
!! Fills the radial points of every atom, nrad each, and the angular grid
!! of every shell, for the grid that grid_setup is about to build. LEGACY:
!! the points of quad for all atoms. Every shell has nang points, or fewer
!! with pruning (iprune=1).
!! arguments:
!!   nat0 (in)  number of atoms
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE atom_radial_grids(nat0)
   use integration_grid, only: nrad,nang,xr,wr,rad_r,rad_w,rad_n,radial_quad,iprune
   integer, intent(in) :: nat0
   double precision, external :: nearest_nucleus
   double precision :: short,long,xi,xi_near
   integer :: iat,k

   if(allocated(rad_r)) deallocate(rad_r,rad_w,rad_n)
   allocate(rad_r(nrad,nat0),rad_w(nrad,nat0),rad_n(nrad,nat0))
   rad_n=nang
   do iat=1,nat0
     if(radial_quad.eq.'LEGACY') then
       rad_r(:,iat)=xr(1:nrad)
       rad_w(:,iat)=wr(1:nrad)
     else
       call atom_lengths(iat,short,long)
       call radial_points(radial_quad,nrad,short,long,rad_r(1,iat),rad_w(1,iat))
       if(iprune.eq.1) then
         xi=m4_scale*long
         xi_near=min(xi,prune_near*nearest_nucleus(iat))
         do k=1,nrad
           rad_n(k,iat)=shell_points(rad_r(k,iat),xi,xi_near,nang)
         end do
       end if
     end if
   end do
   call load_angular_grids()

   END SUBROUTINE atom_radial_grids

!! ----------------------------------------------------------------------
!! subroutine: load_angular_grids
!! The Lebedev-Laikov grids that rad_n asks for, each one once (ang_th,
!! ang_ph, ang_w), and which of them every shell uses (rad_set).
!! arguments: none (data in integration_grid)
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE load_angular_grids()
   use integration_grid, only: leved,rad_n,rad_set,ang_th,ang_ph,ang_w
   integer :: i,is,nset,nmax

   nset=0
   do i=1,size(leved)
     if(any(rad_n.eq.leved(i))) nset=nset+1
   end do
   nmax=maxval(rad_n)
   if(allocated(rad_set)) deallocate(rad_set)
   if(allocated(ang_th)) deallocate(ang_th,ang_ph,ang_w)
   allocate(rad_set(size(rad_n,1),size(rad_n,2)))
   allocate(ang_th(nmax,nset),ang_ph(nmax,nset),ang_w(nmax,nset))
   is=0
   do i=1,size(leved)
     if(any(rad_n.eq.leved(i))) then
       is=is+1
       where(rad_n.eq.leved(i)) rad_set=is
       call lebedev_angles(leved(i),ang_th(1,is),ang_ph(1,is),ang_w(1,is))
     end if
   end do

   END SUBROUTINE load_angular_grids

!! ----------------------------------------------------------------------
!! subroutine: radial_points
!! Radial points and weights (without r^2) of an atom.
!! arguments:
!!   name  (in)   quadrature, one of radial_names but LEGACY
!!   n     (in)   number of points
!!   short (in)   shortest length of the basis functions (bohr)
!!   long  (in)   longest length of the basis functions (bohr)
!!   r     (out)  (n) points (bohr)
!!   w     (out)  (n) weights
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE radial_points(name,n,short,long,r,w)
   use radial_grids
   character(len=*), intent(in) :: name
   integer, intent(in) :: n
   double precision, intent(in) :: short,long
   double precision, intent(out) :: r(n),w(n)

   select case(trim(name))
   case('M4')
     call radial_m4(n,m4_scale*long,r,w)
   case('LEGENDRE')
     call radial_legendre(n,leg_scale*long**leg_power,r,w)
   case('DE')
     call radial_de(n,de_first*short,de_last*long,r,w)
   case default
     call apost_stop('radial_points: unknown quadrature '//trim(name))
   end select

   END SUBROUTINE radial_points

!! ----------------------------------------------------------------------
!! function: shell_points
!! Angular points of a shell with pruning. A shell on a limit belongs to
!! the region outside it, whatever the last digit of r (with an odd number
!! of radial points the middle one of M4 is at xi).
!! arguments:
!!   r       (in)  distance of the shell to the nucleus (bohr)
!!   xi      (in)  length that sets where the outer shells start (bohr)
!!   xi_near (in)  the same for the shells near the nucleus (bohr)
!!   nfull   (in)  angular points of the shells that are not pruned
!! author: MGimf
!! ----------------------------------------------------------------------
   INTEGER FUNCTION shell_points(r,xi,xi_near,nfull)
   use integration_grid, only: leved
   double precision, intent(in) :: r,xi,xi_near
   integer, intent(in) :: nfull
   double precision, parameter :: on_edge=1.0d0-1.0d-10
   integer :: i

   shell_points=nfull
   if(r.ge.prune_edge(4)*xi*on_edge) then
     shell_points=max(leved(1),maxval(leved,mask=leved.le.prune_outer*nfull))
     return
   end if
   do i=1,3
     if(r.lt.prune_edge(i)*xi_near*on_edge) then
       shell_points=min(nfull,prune_points(i))
       return
     end if
   end do

   END FUNCTION shell_points

!! ----------------------------------------------------------------------
!! subroutine: atom_lengths
!! Shortest and longest length (1/sqrt(exponent)) of the primitives
!! centred on an atom. An atom without basis functions gets 1 and 3 bohr.
!! arguments:
!!   iat   (in)   atom
!!   short (out)  1/sqrt(largest exponent) (bohr)
!!   long  (out)  1/sqrt(smallest exponent) (bohr)
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE atom_lengths(iat,short,long)
   use basis_set, only: expp,iptoat
   integer, intent(in) :: iat
   double precision, intent(out) :: short,long

   if(any(iptoat.eq.iat)) then
     short=1.0d0/sqrt(maxval(expp,mask=iptoat.eq.iat))
     long=1.0d0/sqrt(minval(expp,mask=iptoat.eq.iat))
   else
     short=1.0d0
     long=3.0d0
   end if

   END SUBROUTINE atom_lengths

   END MODULE atomic_grids

!! ----------------------------------------------------------------------
!! subroutine: print_atomic_grid
!! Builds the points of every atom (atom_radial_grids) and prints the
!! quadrature, where its scale comes from, the pruning and the number of
!! points. Outside the module, so that build_integration_grid
!! (modules.f90) can call it. Not for LEGACY.
!! arguments:
!!   nat0 (in)  number of atoms
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE print_atomic_grid(nat0)
   use atomic_grids, only: atom_radial_grids
   use integration_grid, only: radial_quad,iprune,rad_n
   use output_mod, only: print_value
   implicit none
   integer, intent(in) :: nat0
   character(len=40) :: cval

   call atom_radial_grids(nat0)
   select case(trim(radial_quad))
   case('M4')
     call print_value('Radial quadrature','M4 (Treutler-Ahlrichs)')
   case('LEGENDRE')
     call print_value('Radial quadrature','Gauss-Legendre')
   case('DE')
     call print_value('Radial quadrature','double exponential')
   end select
   call print_value('Radial scale','per atom, from its basis functions')
   if(iprune.eq.1) then
     write(cval,'(i0,a,i0,a)') minval(rad_n),' to ',maxval(rad_n), &
       ' angular points per shell'
     call print_value('Pruning',trim(cval))
   else
     call print_value('Pruning','no')
   end if
   call print_value('Grid points',sum(rad_n))

   END SUBROUTINE print_atomic_grid

!! ----------------------------------------------------------------------
!! subroutine: grid_to_json
!! Hands the one-electron grid of the run (integration_grid) to the
!! results file (json_mod).
!! arguments:
!!   iqtaim (in)  1 for the rays of the QTAIM basins, 0 for shells
!!   npts   (in)  grid points of all the atoms
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE grid_to_json(iqtaim,npts)
   use integration_grid, only: nrad,nang,radial_quad,iprune,grid_preset, &
     preset_names
   use json_mod, only: json_grid
   implicit none
   integer, intent(in) :: iqtaim,npts
   character(len=12) :: name

   name=grid_preset
   if(iqtaim.eq.1) then
     if(len_trim(name).eq.0) name=preset_names(1)
     call json_grid('basin rays',name,' ',nrad,nang,.false.,npts)
   else
     call json_grid('atom shells',name,radial_quad,nrad,nang, &
       iprune.eq.1,npts)
   end if

   END SUBROUTINE grid_to_json
