!! ----------------------------------------------------------------------
!! ATOMIC GRIDS -- the radial points of every atom of the atom-centered
!! grid (rad_r, rad_w of integration_grid). The angular part comes from
!! quad (quad.f).
!!   atom_radial_grids -- radial points and weights of every atom
!! ----------------------------------------------------------------------

   MODULE atomic_grids
   implicit none

   CONTAINS

!! ----------------------------------------------------------------------
!! subroutine: atom_radial_grids
!! Fills the radial points of every atom, nrad each, for the grid that
!! grid_setup is about to build. Now: the points of quad for all atoms.
!! arguments:
!!   nat0 (in)  number of atoms
!! author: MGimf
!! ----------------------------------------------------------------------
   SUBROUTINE atom_radial_grids(nat0)
   use integration_grid, only: nrad,xr,wr,rad_r,rad_w
   integer, intent(in) :: nat0
   integer :: iat

   if(allocated(rad_r)) deallocate(rad_r,rad_w)
   allocate(rad_r(nrad,nat0),rad_w(nrad,nat0))
   do iat=1,nat0
     rad_r(:,iat)=xr(1:nrad)
     rad_w(:,iat)=wr(1:nrad)
   end do

   END SUBROUTINE atom_radial_grids

   END MODULE atomic_grids
