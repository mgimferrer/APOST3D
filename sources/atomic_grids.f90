!! ----------------------------------------------------------------------
!! ATOMIC GRIDS -- the radial points of every atom of the atom-centered
!! grid (rad_r, rad_w of integration_grid). The angular part comes from
!! quad (quad.f).
!!   atom_radial_grids -- radial points and weights of every atom
!!   radial_points     -- the points of one atom, for any quadrature
!!   atom_lengths      -- shortest and longest length of the basis
!!                        functions of an atom
!!   print_radial_quad -- the quadrature and its scale, in the output
!!
!! The quadratures of QUADRATURE in # GRID (their formulas are in
!! radial_grids.f90). The scale of an atom comes from the basis functions
!! centred on it, with the same numbers for all the elements:
!! long = 1/sqrt(smallest exponent), short = 1/sqrt(largest exponent).
!!   LEGACY    the points of quad, the same for all atoms (default)
!!   M4        xi = m4_scale long
!!   LEGENDRE  r0 = leg_scale long^leg_power
!!   DE        from de_first short to de_last long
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

   CONTAINS

!! ----------------------------------------------------------------------
!! subroutine: atom_radial_grids
!! Fills the radial points of every atom, nrad each, for the grid that
!! grid_setup is about to build. LEGACY: the points of quad for all atoms.
!! arguments:
!!   nat0 (in)  number of atoms
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE atom_radial_grids(nat0)
   use integration_grid, only: nrad,xr,wr,rad_r,rad_w,radial_quad
   integer, intent(in) :: nat0
   double precision :: short,long
   integer :: iat

   if(allocated(rad_r)) deallocate(rad_r,rad_w)
   allocate(rad_r(nrad,nat0),rad_w(nrad,nat0))
   do iat=1,nat0
     if(radial_quad.eq.'LEGACY') then
       rad_r(:,iat)=xr(1:nrad)
       rad_w(:,iat)=wr(1:nrad)
     else
       call atom_lengths(iat,short,long)
       call radial_points(radial_quad,nrad,short,long,rad_r(1,iat),rad_w(1,iat))
     end if
   end do

   END SUBROUTINE atom_radial_grids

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
!! subroutine: print_radial_quad
!! Prints the radial quadrature and where its scale comes from. Outside
!! the module, so that build_integration_grid (modules.f90) can call it.
!! arguments:
!!   name (in)  quadrature, one of radial_names but LEGACY
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE print_radial_quad(name)
   use output_mod, only: print_value
   implicit none
   character(len=12), intent(in) :: name

   select case(trim(name))
   case('M4')
     call print_value('Radial quadrature','M4 (Treutler-Ahlrichs)')
   case('LEGENDRE')
     call print_value('Radial quadrature','Gauss-Legendre')
   case('DE')
     call print_value('Radial quadrature','double exponential')
   end select
   call print_value('Radial scale','per atom, from its basis functions')

   END SUBROUTINE print_radial_quad
