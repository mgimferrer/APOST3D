!! *********************************************************************** !!
!! NUMERICAL INTEGRATION CORE -- grid construction, AO/density evaluation, !!
!! atomic-orbital overlap integration                                      !!
!! Per-iteration grid/density driver:                                      !!
!!   grid_setup      -- builds the grid (pcoord, wp), the electron         !!
!!                       density (rho) and the becke/tfvc/hirshfeld       !!
!!                       atomic weights (omp/omp2)                         !!
!!   prenumint       -- grid_setup, plus the values of every basis         !!
!!                       function at every point (chp): only for ENPART,   !!
!!                       DFT-DM1 and OS-CENTROID, which use them again     !!
!! Grid-point evaluators called from grid_setup (and, for dpoints, from     !!
!! enpart.f/enpart_phf.f directly):                                        !!
!!   fpoints         -- basis-function values at a list of points         !!
!!   rpoints         -- integration weight of every grid point             !!
!!   dpoints         -- Laplacian of every basis function at every grid    !!
!!                       point                                             !!
!!   density_points  -- electron density at every grid point              !!
!!   density_list    -- electron density at any list of points            !!
!!   nearest_nucleus -- distance from an atom to its nearest neighbour,    !!
!!                       for the pruning of the grid (atomic_grids.f90)    !!
!! AO->MO transform helpers (shared by enpart.f/enpart_dft.f, replacing    !!
!! a hardcoded loop once duplicated across both):                          !!
!!   ao_to_mo_grid   -- transforms AO grid values to MO grid values        !!
!!   ao_to_mo_grid_t -- same, plus returns the MO-major transpose          !!
!! Atomic-orbital overlap integration (runs by default for every           !!
!! calculation that isn't Hilbert-space Mulliken/Lowdin/NAO):              !!
!!   numint_sat      -- per-atom AO overlap matrix (sat), each atom on its !!
!!                       own grid or on all of them (iallpo). The basis    !!
!!                       functions are computed block by block, not stored !!
!!   weighted_overlap     -- overlap of the basis functions with any      !!
!!                       weight at the points: the net overlaps of EOS,    !!
!!                       EFFAO and GEOS, the spread matrices of OSLO       !!
!!   add_weighted_overlap -- the same for one block of points, added      !!
!!                       (one BLAS product), for both routines above      !!
!! Hirshfeld/Hirshfeld-Iterative promolecular density support:             !!
!!   spline          -- cubic-spline second-derivative setup for a         !!
!!                       tabulated free-atom radial density profile,       !!
!!                       consumed by splint() (wat.f)                      !!
!!   atdens_int      -- integrates the density (and its anisotropy) over   !!
!!                       a sphere around one atom, on its own small grid   !!
!! Note: spline's zero-density branch never sets y2(iat,ich,n), unlike     !!
!! the normal branch, which splint() (wat.f) can read whenever its         !!
!! binary search lands khi=n. For the moment... left as-is.                !!
!! *********************************************************************** !!

!! ***** !!

!! ********************************************************************* !!
!! subroutine: prenumint                                                 !!
!! purpose: grid_setup, plus the value of every basis function at every  !!
!!   grid point, kept in memory (itotps x ndim numbers). For the         !!
!!   analyses that use these values many times: ENPART, DFT-DM1 and      !!
!!   OS-CENTROID. All the others call grid_setup and compute the basis   !!
!!   functions in blocks of points when they need them (fpoints).        !!
!! arguments: as grid_setup, and                                         !!
!!   ndim      (in)  -- number of basis functions                        !!
!!   chp       (out) -- value of each basis function at each grid point  !!
!!   ibaspoint (--)  -- unused                                           !!
!! author: PSalse, ERaco, MGimf                                          !!
!! ********************************************************************* !!
      subroutine prenumint(ndim,itotps,nat0,wp,omp,omp2,chp,rho,pcoord,ibaspoint,iiter)
      implicit none
      integer, intent(in) :: ndim,itotps,nat0,ibaspoint(itotps),iiter
      real*8, intent(out) :: wp(itotps),omp(itotps),omp2(itotps,nat0),
     +  chp(itotps,ndim),rho(itotps),pcoord(itotps,3)

      call grid_setup(itotps,nat0,wp,omp,omp2,rho,pcoord,iiter)
      call fpoints(itotps,itotps,pcoord,itotps,chp)

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: grid_setup                                                !!
!! purpose: builds the atom-centered numerical integration grid, the     !!
!!   electron density at every grid point, and the becke/tfvc (or        !!
!!   hirshfeld) atomic weight of every grid point for every atom. called !!
!!   once per iteration, right after build_integration_grid(). QTAIM:    !!
!!   the points and weights of the basin grid (qtaim_grid), every point  !!
!!   all its own atom's (omp = 1, omp2 = 1 for its atom, 0 for the       !!
!!   others).                                                            !!
!! arguments:                                                            !!
!!   itotps    (in)  -- total number of grid points                      !!
!!   nat0      (in)  -- number of atoms (leading dim of omp2)            !!
!!   wp        (out) -- integration weight of each grid point            !!
!!   omp       (out) -- becke/tfvc weight of each point for its own atom !!
!!   omp2      (out) -- becke/tfvc (or hirshfeld) weight of each point   !!
!!                       for every atom                                  !!
!!   rho       (out) -- electron density at each grid point              !!
!!   pcoord    (out) -- xyz coordinates of each grid point               !!
!!   iiter     (in)  -- scf iteration counter, only read by the          !!
!!                       hirshfeld-iterative (ihirsh=2) branch           !!
!! author: PSalse, ERaco, MGimf                                          !!
!! ********************************************************************* !!
      subroutine grid_setup(itotps,nat0,wp,omp,omp2,rho,pcoord,iiter)
      use atomic_grids, only: atom_radial_grids
      use basis_set, only: coord
      use integration_grid
      use qtaim_mod, only: qg_p, qg_w
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      integer, intent(in) :: itotps,nat0
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /iops/iopt(200)
      dimension wp(itotps),omp(itotps),rho(itotps)
      dimension pcoord(itotps,3),omp2(itotps,nat0)
      dimension wall(maxat)

!! iopt flags used by this routine !!
      imulli = Iopt(5)
      ihirsh = Iopt(6)
      iallpo = Iopt(7)
      ieffao = Iopt(12)
      icube  = Iopt(13)
      ibcp   = Iopt(14)
      iqtaim = Iopt(16)

!! the shells of every atom, then the atom blocks of this grid (ipt0), !!
!! used by every later integration                                      !!
      if(iqtaim.ne.1) call atom_radial_grids(nat)
      call set_atom_blocks(nat)
      if(ipt0(nat+1).ne.itotps) call apost_stop('grid_setup: grid '//
     +  'arrays of another size')

!! building pcoords: QTAIM takes the points and weights of its basin !!
!! grid (qtaim_grid), the other definitions the atom-centered grid     !!
      if(iqtaim.eq.1) then
        if(.not.allocated(qg_p)) call apost_stop('grid_setup: no QTAIM '//
     +    'basin grid')
        do ifut=1,itotps
          pcoord(ifut,1)=qg_p(1,ifut)
          pcoord(ifut,2)=qg_p(2,ifut)
          pcoord(ifut,3)=qg_p(3,ifut)
          wp(ifut)=qg_w(ifut)
        end do
      else
        ifut=1
        do icenter=1,nat
          do k=1,nrad 
            do i=1,rad_n(k,icenter)
              thx=ang_th(i,rad_set(k,icenter))
              fix=ang_ph(i,rad_set(k,icenter))
              rr=rad_r(k,icenter)
              xabs0=rr*dsin(thx)*dcos(fix)
              yabs0=rr*dsin(thx)*dsin(fix)
              zabs0=rr*dcos(thx)
              xabs=dcos(phb)*xabs0+dsin(phb)*yabs0
              yabs=-dcos(pha)*dsin(phb)*xabs0+dcos(pha)*dcos(phb)*yabs0+dsin(pha)*zabs0
              zabs=dsin(pha)*dsin(phb)*xabs0-dsin(pha)*dcos(phb)*yabs0+dcos(pha)*zabs0
              xx0=xabs+coord(1,icenter)
              yy0=yabs+coord(2,icenter)
              zz0=zabs+coord(3,icenter)
              pcoord(ifut,1)=xx0
              pcoord(ifut,2)=yy0
              pcoord(ifut,3)=zz0
              ifut=ifut+1
            enddo
          enddo
        enddo
        call rpoints(itotps,wp)
      end if
      call density_list(itotps,itotps,pcoord,rho)

!! QTAIM: every point of an atom's basin grid is all that atom's !!
      if(iqtaim.eq.1) then
        do icenter=1,nat
          do ifut=ipt0(icenter)+1,ipt0(icenter+1)
            omp(ifut)=1.0d0
            do jcenter=1,nat
              omp2(ifut,jcenter)=0.0d0
            end do
            omp2(ifut,icenter)=1.0d0
          end do
        end do
        return
      end if

!! building aim weights for all gridpoints, parallel over the points of  !!
!! each atom; each iteration writes only its own omp(ifut)/omp2(ifut,:), !!
!! and wat_all()/wathirsh() are themselves thread-safe (chi is a passed  !!
!! argument, no shared mutable state).                                   !!
      do icenter=1,nat
!$OMP PARALLEL DO PRIVATE(ifut,xx0,yy0,zz0,jcenter,wall)
        do ifut=ipt0(icenter)+1,ipt0(icenter+1)
          xx0=pcoord(ifut,1)
          yy0=pcoord(ifut,2)
          zz0=pcoord(ifut,3)
          call wat_all(xx0,yy0,zz0,wall)
          omp(ifut)=wall(icenter)
          do jcenter=1,nat
            if(ihirsh.ne.0) then
              omp2(ifut,jcenter)=wathirsh(jcenter,xx0,yy0,zz0)
            else
              omp2(ifut,jcenter)=wall(jcenter)
            end if
          end do
        enddo
!$OMP END PARALLEL DO
      enddo
      if(ihirsh.eq.2) then
        call wathirshit3(itotps,rho,wp,pcoord,omp2,nat0,iiter)
      end if

      return
      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: density_points                                            !!
!! purpose: electron density at every grid point, rho(k) = sum_mu,nu     !!
!!   p(mu,nu) f(k,mu) f(k,nu). Blocks of points, one after the other:    !!
!!   f*p is one BLAS product (threaded), then one sum over functions per !!
!!   point.                                                              !!
!! arguments:                                                            !!
!!   npts (in)  -- number of grid points                                 !!
!!   ndim (in)  -- number of basis functions                             !!
!!   f    (in)  -- (npts,ndim) value of each function at each point      !!
!!   p    (in)  -- (ndim,ndim) density matrix, only its upper triangle   !!
!!                 is read                                               !!
!!   rho  (out) -- density at each point                                 !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine density_points(npts,ndim,f,p,rho)
      implicit none
      integer, intent(in) :: npts,ndim
      real*8, intent(in) :: f(npts,ndim),p(ndim,ndim)
      real*8, intent(out) :: rho(npts)
!! points of each BLAS product, and of each piece of the sums !!
      integer, parameter :: nblock=2000,npiece=100
      real*8, allocatable :: scr(:,:)
      integer :: k0,k1,k2,k,npt,mu

      allocate(scr(nblock,ndim))
      do k0=0,npts-1,nblock
        npt=min(nblock,npts-k0)
        call dsymm('R','U',npt,ndim,1.0d0,p,ndim,f(k0+1,1),npts,0.0d0,
     +    scr,nblock)
!! each piece of points writes only its own rho !!
!$OMP PARALLEL DO PRIVATE(k1,k2,mu,k)
        do k1=1,npt,npiece
          k2=min(k1+npiece-1,npt)
          do k=k1,k2
            rho(k0+k)=0.0d0
          end do
          do mu=1,ndim
            do k=k1,k2
              rho(k0+k)=rho(k0+k)+scr(k,mu)*f(k0+k,mu)
            end do
          end do
        end do
!$OMP END PARALLEL DO
      end do
      deallocate(scr)

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: density_list                                              !!
!! purpose: electron density at any list of points, in blocks: fpoints,  !!
!!   then density_points. For one point there is functxyz (wat.f).       !!
!! arguments:                                                            !!
!!   npts (in)  -- number of points                                      !!
!!   ldp  (in)  -- leading dimension of pts                              !!
!!   pts  (in)  -- (ldp,3) xyz coordinates of the points                 !!
!!   rho  (out) -- density at each point                                 !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine density_list(npts,ldp,pts,rho)
      use basis_set, only: nbasis
      use ao_matrices, only: p
      implicit none
      integer, intent(in) :: npts,ldp
      real*8, intent(in) :: pts(ldp,3)
      real*8, intent(out) :: rho(npts)
      integer, parameter :: nblock=2000
      real*8, allocatable :: f(:)
      integer :: k0,npt

      allocate(f(min(nblock,npts)*nbasis))
      do k0=0,npts-1,nblock
        npt=min(nblock,npts-k0)
        call fpoints(npt,ldp,pts(k0+1,1),npt,f)
        call density_points(npt,nbasis,f,p,rho(k0+1))
      end do
      deallocate(f)

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: ao_to_mo_grid                                             !!
!! purpose: transforms basis-function (AO) values on the numerical grid  !!
!!   into molecular-orbital (MO) values, chpmo(k,j)=sum_i coef(i,j)*     !!
!!   chpao(k,i). Replaces the hardcoded "TO MOs" loop duplicated across  !!
!!   enpart.f/enpart_dft.f (one call per spin: pass c/nocc for RHF,      !!
!!   c/nalf then cb/nb for UHF).                                         !!
!! arguments:                                                            !!
!!   itotps (in)  -- number of grid points                               !!
!!   igr    (in)  -- number of basis functions (AOs)                     !!
!!   nmo    (in)  -- number of MOs to transform (nocc, nalf or nb)       !!
!!   coef   (in)  -- AO coefficient matrix (igr,igr) -- c or cb          !!
!!   chpao  (in)  -- AO values at each grid point (itotps,igr)           !!
!!   chpmo  (out) -- MO values at each grid point (itotps,nmo)           !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine ao_to_mo_grid(itotps,igr,nmo,coef,chpao,chpmo)

      implicit real*8(a-h,o-z)
      include 'parameter.h'

      integer, intent(in) :: itotps,igr,nmo
      dimension coef(igr,igr),chpao(itotps,igr),chpmo(itotps,nmo)

!! parallel over grid points: each k only reads its own chpao(k,:) and   !!
!! the shared, read-only coef, and writes only its own chpmo(k,:).       !!
!$OMP PARALLEL DO PRIVATE(k,j,i,xx)
      do k=1,itotps
        do j=1,nmo
          xx=ZERO
          do i=1,igr
            xx=xx+coef(i,j)*chpao(k,i)
          end do
          chpmo(k,j)=xx
        end do
      end do
!$OMP END PARALLEL DO

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: ao_to_mo_grid_t                                           !!
!! purpose: same as ao_to_mo_grid, but also returns the transpose        !!
!!   (chpmot(j,k)=chpmo(k,j)) in one pass -- some downstream loops       !!
!!   (numint_two's exchange kernels) want the MO-major layout for        !!
!!   cache-friendly access.                                              !!
!! arguments:                                                            !!
!!   itotps (in)  -- number of grid points                               !!
!!   igr    (in)  -- number of basis functions (AOs)                     !!
!!   nmo    (in)  -- number of MOs to transform                          !!
!!   coef   (in)  -- AO coefficient matrix (igr,igr) -- c or cb          !!
!!   chpao  (in)  -- AO values at each grid point (itotps,igr)           !!
!!   chpmo  (out) -- MO values at each grid point (itotps,nmo)           !!
!!   chpmot (out) -- transpose of chpmo (nmo,itotps)                     !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine ao_to_mo_grid_t(itotps,igr,nmo,coef,chpao,chpmo,chpmot)

      implicit real*8(a-h,o-z)
      include 'parameter.h'

      integer, intent(in) :: itotps,igr,nmo
      dimension coef(igr,igr),chpao(itotps,igr),chpmo(itotps,nmo),chpmot(nmo,itotps)

!! parallel over grid points: each k only reads its own chpao(k,:) and   !!
!! the shared, read-only coef, and writes only its own chpmo(k,:)/       !!
!! chpmot(:,k).                                                          !!
!$OMP PARALLEL DO PRIVATE(k,j,i,xx)
      do k=1,itotps
        do j=1,nmo
          xx=ZERO
          do i=1,igr
            xx=xx+coef(i,j)*chpao(k,i)
          end do
          chpmo(k,j)=xx
          chpmot(j,k)=xx
        end do
      end do
!$OMP END PARALLEL DO

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: fpoints                                                   !!
!! purpose: value of every basis function at a list of points. The       !!
!!   exponential of a primitive is computed once for all the Cartesian   !!
!!   components of its shell (they follow each other in the list of      !!
!!   primitives), and the powers of x, y and z once per atom.            !!
!! arguments:                                                            !!
!!   npts (in)  -- number of points                                      !!
!!   ldp  (in)  -- leading dimension of pts                              !!
!!   pts  (in)  -- (ldp,3) xyz coordinates of the points                 !!
!!   ldf  (in)  -- leading dimension of f                                !!
!!   f    (out) -- (ldf,nbasis) value of each function at each point     !!
!! author: PSalse, MGimf                                                 !!
!! ********************************************************************* !!
      subroutine fpoints(npts,ldp,pts,ldf,f)
      use basis_set, only: natoms,nbasis,numprim,nlm,expp,coefpb,
     +  nprimbas,iptoat,ihold,coord
      implicit none
      integer, intent(in) :: npts,ldp,ldf
      real*8, intent(in) :: pts(ldp,3)
      real*8, intent(out) :: f(ldf,nbasis)
!! points of each block, small enough for the cache !!
      integer, parameter :: nblock=100
      real*8, allocatable :: r2(:,:),ex(:,:),pw(:,:,:)
      integer, allocatable :: iex(:),ipex(:)
      integer :: nex,lmax,ip,ie,k0,npt,k,i,l,iat,iatp,iact,ix
      real*8 :: c

!! iex: exponential of each primitive, ipex: first primitive of each one !!
      allocate(iex(numprim),ipex(numprim))
      nex=0
      do ip=1,numprim
        if(ip.eq.1) then
          nex=1
          ipex(1)=1
        else if(iptoat(ip).ne.iptoat(ip-1).or.expp(ip).ne.expp(ip-1))
     +    then
          nex=nex+1
          ipex(nex)=ip
        end if
        iex(ip)=nex
      end do
      lmax=maxval(nlm(1:numprim,1:3))

!! parallel over blocks of points: each one writes only its own points !!
!$OMP PARALLEL PRIVATE(r2,ex,pw,k0,npt,k,i,l,iat,iatp,iact,ix,ip,ie,c)
      allocate(r2(nblock,natoms),ex(nblock,nex),pw(nblock,0:lmax,3))
!$OMP DO
      do k0=0,npts-1,nblock
        npt=min(nblock,npts-k0)
        do iat=1,natoms
          do k=1,npt
            r2(k,iat)=(pts(k0+k,1)-coord(1,iat))**2
     +        +(pts(k0+k,2)-coord(2,iat))**2
     +        +(pts(k0+k,3)-coord(3,iat))**2
          end do
        end do
        do ie=1,nex
          iat=iptoat(ipex(ie))
          c=expp(ipex(ie))
          do k=1,npt
            ex(k,ie)=dexp(-c*r2(k,iat))
          end do
        end do

        iatp=0
        do iact=1,nbasis
          iat=ihold(iact)
          if(iat.ne.iatp) then
            do ix=1,3
              do k=1,npt
                pw(k,0,ix)=1.0d0
              end do
              do l=1,lmax
                do k=1,npt
                  pw(k,l,ix)=pw(k,l-1,ix)*(pts(k0+k,ix)-coord(ix,iat))
                end do
              end do
            end do
            iatp=iat
          end if
          do k=1,npt
            f(k0+k,iact)=0.0d0
          end do
          i=1
          do while(nprimbas(i,iact).ne.0)
            ip=nprimbas(i,iact)
            c=coefpb(ip,iact)
            do k=1,npt
              f(k0+k,iact)=f(k0+k,iact)+c*pw(k,nlm(ip,1),1)
     +          *pw(k,nlm(ip,2),2)*pw(k,nlm(ip,3),3)*ex(k,iex(ip))
            end do
            i=i+1
          end do
        end do
      end do
!$OMP END DO
      deallocate(r2,ex,pw)
!$OMP END PARALLEL
      deallocate(iex,ipex)

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: rpoints                                                   !!
!! purpose: builds the integration weight of every numerical-grid point  !!
!!   (radial quadrature weight times angular weight times 4*pi*r^2,      !!
!!   folded into wr). called once per iteration from grid_setup.         !!
!! arguments:                                                            !!
!!   itotps (in)  -- number of grid points                               !!
!!   wp     (out) -- integration weight of each grid point               !!
!! author: PSalse                                                        !!
!! ********************************************************************* !!
      subroutine rpoints(itotps,wp)
      use basis_set
      use integration_grid
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      dimension wp(itotps)

      irun=1
      do icenter=1,natoms
        do kk=1,Nrad
          xxr=rad_w(kk,icenter)*rad_r(kk,icenter)*rad_r(kk,icenter)
          do i=1,rad_n(kk,icenter)
            wp(irun)=ang_w(i,rad_set(kk,icenter))*xxr*4.d0*Pi
            irun=irun+1
          end do
        end do
      end do

      return
      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: spline                                                    !!
!! purpose: cubic-spline second-derivative setup (Numerical Recipes      !!
!!   spline) for a free-atom radial density profile y(iat,ich,:) tabu-   !!
!!   lated at x(:) -- consumed later by splint() (wat.f) for Hirshfeld/  !!
!!   Hirshfeld-iterative promolecular density lookups. Skips the fit     !!
!!   entirely (zeroes y2) for the H+ special case, where the tabulated   !!
!!   density is identically zero.                                        !!
!! arguments:                                                            !!
!!   iat,ich (in) -- atom-type/charge-state index into y2/y/x            !!
!!   n       (in) -- number of tabulated radial points                   !!
!!   yp1,ypn (in) -- first-derivative boundary conditions at the first/  !!
!!                    last point (natural spline if > 0.99e30)           !!
!! author:                                                               !!
!! ********************************************************************* !!
      SUBROUTINE spline(iat,ich,n,yp1,ypn)
      IMPLICIT DOUBLE PRECISION (a-h,o-z)
      include 'parameter.h'
      DOUBLE PRECISION p,qn,sig,un,u(NMAX)
      common/ hirsh/y2(50,5,150),y(50,5,150),x(150),ieq(maxat),
     1 nrad0,nat0,pop(maxat)

!! special case of H+ atom !!
      if(y(iat,ich,1).ne.0.0d0) then

      if (yp1.gt..99e30) then
        y2(iat,ich,1)=0.d0
        u(1)=0.d0
      else
        y2(iat,ich,1)=-0.5
        u(1)=(3./(x(2)-x(1)))*((y(iat,ich,2)-y(iat,ich,1))/
     1  (x(2)-x(1))-yp1)
      endif

      do i=2,n-1
        sig=(x(i)-x(i-1))/(x(i+1)-x(i-1))
        p=sig*y2(iat,ich,i-1)+2.
        y2(iat,ich,i)=(sig-1.)/p
        u(i)=(6.*((y(iat,ich,i+1)-y(iat,ich,i))/(x(i+1)-x(i))-
     1  (y(iat,ich,i)-y(iat,ich,i-1))/(x(i)-x(i-1)))/(x(i+1)-
     1  x(i-1))-sig*u(i-1))/p
      end do

      if (ypn.gt..99e30) then
        qn=0.
        un=0.
      else
        qn=0.5
        un=(3./(x(n)-x(n-1)))*(ypn-(y(iat,ich,n)-y(iat,ich,n-1))/
     1  (x(n)-x(n-1)))
      endif

      y2(iat,ich,n)=(un-qn*u(n-1))/(qn*y2(iat,ich,n-1)+1.)

      do k=n-1,1,-1
        y2(iat,ich,k)=y2(iat,ich,k)*y2(iat,ich,k+1)+u(k)
      END DO

      else

      do k=n-1,1,-1
        y2(iat,ich,k)=0.0d0                                
      END DO
      end if

      END

!! ***** !!

!! ********************************************************************* !!
!! subroutine: numint_sat                                                !!
!! purpose: integrates the atomic-orbital overlap matrix per atom (sat)  !!
!!   over the numerical grid built by grid_setup. runs unconditionally    !!
!!   for every calculation that does not request mulliken/lowdin/nao     !!
!!   analysis (see main.f, "integrate atomic overlap by default") --     !!
!!   ENPART, EOS, OSLO, bond orders and populations all consume sat.     !!
!!   two integration schemes, selected by iallpo (from iopt): each atom  !!
!!   on its own grid (iallpo=0) or on the grids of all atoms (iallpo=1). !!
!!   QTAIM takes the first: its basin grids hold each atom's points only.!!
!!   The basis functions are computed in blocks of points, used for the  !!
!!   atoms that need them and not kept.                                  !!
!! arguments:                                                            !!
!!   ndim      (in)  -- number of basis functions (leading dim of sat)   !!
!!   itotps    (in)  -- total number of grid points                      !!
!!   nat0      (in)  -- number of atoms (leading dim of omp2/sat)        !!
!!   wp        (in)  -- integration weight of each grid point            !!
!!   omp       (in)  -- becke/tfvc weight of each point for its own atom !!
!!   omp2      (in)  -- becke/tfvc (or hirshfeld) weight of each point   !!
!!                       for every atom                                  !!
!!   pcoord    (in)  -- xyz coordinates of each grid point               !!
!!   ibaspoint (--)  -- unused                                           !!
!!   sat       (out) -- per-atom atomic-orbital overlap matrix           !!
!! author: PSalse                                                        !!
!! ********************************************************************* !!
      subroutine numint_sat(ndim,itotps,nat0,wp,omp,omp2,pcoord,ibaspoint,sat)
      use output_mod, only: print_value
      use basis_set, only :s
      use ao_matrices
      use integration_grid
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      character*12 cdev
      integer, intent(in):: ndim,itotps,nat0
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /iops/iopt(200)
      dimension wp(itotps),pcoord(itotps,3),omp(itotps)
      dimension ibaspoint(itotps),sat(ndim,ndim,nat0),omp2(itotps,nat0)
!! points of each BLAS product: enough for its speed, few enough for   !!
!! small arrays of basis functions                                     !!
      parameter(nblock=2000)
      allocatable wblk(:),fblk(:,:),scr(:,:)

      iallpo = iopt(7)

      sat=0.0d0
      allocate(wblk(nblock),fblk(nblock,ndim),scr(nblock,ndim))

!! blocks of the points of atom jcenter's grid, one after the other:   !!
!! fpoints and the BLAS product of add_weighted_overlap use the        !!
!! threads. Each block goes to atom jcenter, or to all (ALLPOINTS)     !!
      do jcenter=1,nat
        if(iallpo.eq.0) then
          ifirst=jcenter
          ilast=jcenter
        else
          ifirst=1
          ilast=nat
        end if
        do ifut=ipt0(jcenter)+1,ipt0(jcenter+1),nblock
          npt=min(nblock,ipt0(jcenter+1)-ifut+1)
          call fpoints(npt,itotps,pcoord(ifut,1),nblock,fblk)
          do icenter=ifirst,ilast
            do k=1,npt
              wblk(k)=wp(ifut+k-1)*omp2(ifut+k-1,icenter)
              if(iallpo.eq.1) wblk(k)=wblk(k)*omp(ifut+k-1)
            end do
            call add_weighted_overlap(npt,ndim,nblock,fblk,wblk,
     +        nblock,scr,sat(1,1,icenter))
          end do
        end do
      end do
!! the two halves of the product can differ in the last digit !!
      do icenter=1,nat
        do mu=1,ndim
          do nu=1,mu-1
            sat(nu,mu,icenter)=sat(mu,nu,icenter)
          end do
        end do
      end do
      deallocate(wblk,fblk,scr)

!! the atomic weights add up to 1 at every point, so the atomic overlap !!
!! matrices must add up to the analytic overlap S: the largest          !!
!! difference measures how accurately the grid integrates               !!
      dmax=0.0d0
      do i=1,igr
        do j=i,igr
          x=0.0d0
          do iatom=1,nat
            x=x+sat(i,j,iatom)
          end do
          dmax=max(dmax,abs(s(i,j)-x))
        end do
      end do
      write(cdev,'(es9.2)') dmax
      write(*,'(a)') ''
      call print_value('Sum of atomic overlaps, largest error',
     +  trim(adjustl(cdev))//' (from the analytic overlap S)')
      if(dmax.gt.1.0d-1) write(*,'(2x,a)') 'WARNING: the grid integrates '//
     +  'the atomic overlaps poorly; a larger # GRID may be needed'

      return 
      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: weighted_overlap                                          !!
!! purpose: s(mu,nu) = sum_k w(k) f_mu(r_k) f_nu(r_k) over a list of     !!
!!   points, for every pair of basis functions. The functions are        !!
!!   computed in blocks of points (fpoints), used and not kept.          !!
!! arguments:                                                            !!
!!   npts (in)  -- number of points                                      !!
!!   ldp  (in)  -- leading dimension of pts                              !!
!!   pts  (in)  -- (ldp,3) xyz coordinates of the points                 !!
!!   w    (in)  -- weight of each point, any sign                        !!
!!   ndim (in)  -- number of basis functions                             !!
!!   s    (out) -- (ndim,ndim) the sums, exactly symmetric               !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine weighted_overlap(npts,ldp,pts,w,ndim,s)
      implicit none
      integer, intent(in) :: npts,ldp,ndim
      real*8, intent(in) :: pts(ldp,3),w(npts)
      real*8, intent(out) :: s(ndim,ndim)
      integer, parameter :: nblock=2000
      real*8, allocatable :: f(:,:),scr(:,:)
      integer :: k0,npt,mu,nu

      allocate(f(nblock,ndim),scr(nblock,ndim))
      s=0.0d0
      do k0=0,npts-1,nblock
        npt=min(nblock,npts-k0)
        call fpoints(npt,ldp,pts(k0+1,1),nblock,f)
        call add_weighted_overlap(npt,ndim,nblock,f,w(k0+1),nblock,scr,s)
      end do
!! the two halves of the product can differ in the last digit !!
      do mu=1,ndim
        do nu=1,mu-1
          s(nu,mu)=s(mu,nu)
        end do
      end do
      deallocate(f,scr)

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: add_weighted_overlap                                      !!
!! purpose: adds sum_k w(k) f(k,mu) f(k,nu) over a block of grid points  !!
!!   to s, for every pair of functions, with one BLAS product (threaded).!!
!! arguments:                                                            !!
!!   npt  (in)    -- number of points in the block                       !!
!!   ndim (in)    -- number of functions                                 !!
!!   ldf  (in)    -- leading dimension of f                              !!
!!   f    (in)    -- values of the functions, from the block's first     !!
!!                   point                                               !!
!!   w    (in)    -- weight of each point of the block, any sign         !!
!!   lds  (in)    -- leading dimension of scr, at least npt              !!
!!   scr  (work)  -- (lds,ndim) work array                               !!
!!   s    (inout) -- (ndim,ndim) the sums are added here                 !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine add_weighted_overlap(npt,ndim,ldf,f,w,lds,scr,s)
      implicit none
      integer, intent(in) :: npt,ndim,ldf,lds
      real*8, intent(in) :: f(ldf,*),w(npt)
      real*8, intent(inout) :: scr(lds,ndim),s(ndim,ndim)
      integer :: k,mu

!$OMP PARALLEL DO PRIVATE(mu,k)
      do mu=1,ndim
        do k=1,npt
          scr(k,mu)=w(k)*f(k,mu)
        end do
      end do
!$OMP END PARALLEL DO
      call dgemm('T','N',ndim,ndim,npt,1.0d0,f,ldf,scr,lds,1.0d0,s,
     +  ndim)

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: dpoints                                                   !!
!! purpose: evaluates the Laplacian of every basis function at every     !!
!!   numerical-grid point (chp(irun,iact)), contracting each primitive   !!
!!   Gaussian's second derivative over its shell. Same grid/basis loop   !!
!!   structure as fpoints, used by enpart.f/enpart_phf.f's Laplacian-    !!
!!   dependent terms.                                                    !!
!! arguments:                                                            !!
!!   chp    (out) -- Laplacian of each basis function at each grid point !!
!!   pcoord (in)  -- xyz coordinates of each grid point                  !!
!! author: PSalse                                                        !!
!! ********************************************************************* !!
      subroutine dpoints(chp,pcoord)
      use basis_set
      use integration_grid
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      dimension chp(nrad*nang*natoms,nbasis),pcoord(nrad*nang*natoms,3)

      iatps=nrad*nang

!! parallel over (icenter,ifut): irun computed directly (same convention !!
!! as prenumint), each iteration writes only its own chp(irun,:).        !!
!$OMP PARALLEL DO COLLAPSE(2) PRIVATE(icenter,ifut,iact,irun,iactat,x,y,z,
!$OMP&  rr,f,k,ipr,nn,ll,mm,alpha,alpha2,dx2,dy2,dz2,dd)
      do icenter=1,natoms
        do ifut=1,iatps
          irun=(icenter-1)*iatps+ifut
          do iact=1,nbasis
            iactat=ihold(iact)
            x=pcoord(irun,1)-coord(1,iactat)
            y=pcoord(irun,2)-coord(2,iactat)
            z=pcoord(irun,3)-coord(3,iactat)
            rr=x*x+y*y+z*z
            f=0.d0
            k=1
            do while(nprimbas(k,iact).ne.0)
              ipr=nprimbas(k,iact)
              nn=nlm(ipr,1)
              ll=nlm(ipr,2)
              mm=nlm(ipr,3)
              alpha=expp(ipr)
              alpha2=alpha*alpha
              dx2=4.0d0*alpha2*(x**(nn+2))-(2.0d0*alpha*(x**nn)*(2.0*nn+1.0))
              if(nn.ge.2) dx2=dx2+nn*(nn-1)*x**(nn-2)
              dx2=dx2*(y**ll)*(z**mm)
              dy2=4.0d0*alpha2*(y**(ll+2))-(2.0d0*alpha*(y**ll)*(2.0*ll+1.0))
              if(ll.ge.2) dy2=dy2+ll*(ll-1)*y**(ll-2)
              dy2=dy2*(x**nn)*(z**mm)
              dz2=4.0d0*alpha2*(z**(mm+2))-(2.0d0*alpha*(z**mm)*(2.0*mm+1.0))
              if(mm.ge.2) dz2=dz2+mm*(mm-1)*z**(mm-2)
              dz2=dz2*(x**nn)*(y**ll)
              dd=(dx2+dy2+dz2)*dexp(-expp(ipr)*rr)
              f=f+dd*coefpb(ipr,iact)
              k=k+1
            enddo
            chp(irun,iact)=-f
          enddo
        enddo
      end do
!$OMP END PARALLEL DO
      return
      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: atdens_int                                                !!
!! purpose: debug/diagnostic utility -- reports the electron density at  !!
!!   one atom's nucleus, then integrates the density (and its angular    !!
!!   anisotropy) over a sphere of radius Rmax centered on that atom, on  !!
!!   its own small Gauss-Legendre/Lebedev grid (independent of the main  !!
!!   integration_grid module). Opt-in via # METHOD / RHO_CALC_AT /       !!
!!   RHO_CALC_RAD (iatdens=0 by default, never called).                  !!
!! arguments:                                                            !!
!!   Rmax    (in) -- integration sphere radius                           !!
!!   iatdens (in) -- index of the atom to integrate around                !!
!! author:                                                                !!
!! ********************************************************************* !!
      subroutine atdens_int(Rmax,iatdens)
      use basis_set, only: coord
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      allocatable :: pcoord(:,:),wp(:),rho(:)

!! local x/y/z/w/xr/wr, unrelated to integration_grid's module-level     !!
!! arrays of the same name -- this routine never "use"s that module.     !!
      allocatable:: x(:),y(:),z(:),w(:),xr(:),wr(:)

      xxx=functxyz(coord(1,iatdens),coord(2,iatdens),coord(3,iatdens))
      write(*,'(2x,a,1x,i0,a,e16.8)') 'Electron density on coords of atom ',iatdens,' : ',xxx

      nnrad=30
      nnang=110
      allocate(xr(30),wr(30))
      allocate(x(nnang),y(nnang),z(nnang),w(nnang))
      CALL LEGZO(nnrad,XR,WR)
      do i=1,nnrad
        wR(i)=0.50d0*Rmax*wr(i)
        XR(i)=Rmax*(Xr(i)+1.0)/2.0d0
      end do
      CALL LD0110(X,Y,Z,W,nnang)

      allocate(pcoord(nnrad*nnang,3),wp(nnrad*nnang),rho(nnrad*nnang))

!! building pcoords !!
      ifut=0
      icenter=iatdens
      do k=1,nnrad
        rr=xr(k)
        xxr=wr(k)*xr(k)*xr(k)
        do i=1,nnang
          ifut=ifut+1
          pcoord(ifut,1)=coord(1,icenter)+rr*x(i)
          pcoord(ifut,2)=coord(2,icenter)+rr*y(i)
          pcoord(ifut,3)=coord(3,icenter)+rr*z(i)
          rho(ifut)=functxyz(pcoord(ifut,1),pcoord(ifut,2),pcoord(ifut,3))
          wp(ifut)=w(i)*xxr*4.d0*Pi
        enddo
      enddo

      xx=0.0d0
      xanis=0.0d0
      ifut=0
      do k=1,nnrad
        xaver=0.0d0
        xaver2=0.0d0
        do i=1,nnang
          ifut=ifut+1
          xx=xx+rho(ifut)*wp(ifut)
          xaver=xaver+rho(ifut)
          xaver2=xaver2+rho(ifut)**2.0d0
        end do
        xaver=xaver/nnang
        xaver2=xaver2/nnang
        xanis=xanis+xr(k)*xr(k)*wr(k)*(xaver2-xaver*xaver)
      end do
      write(*,'(2x,a42,f6.3,a3,e22.12)') 'Electron density integrated on sphere of R',Rmax,' :',xx
      write(*,'(2x,a43,f6.3,a3,e22.12)') 'Integrated anisotropy of rho on sphere of R',Rmax,' :',xanis

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! function: nearest_nucleus
!! Distance from an atom to its nearest neighbour (bohr), for the pruning
!! of atomic_grids.f90. A single atom gets a distance beyond any grid.
!! arguments:
!!   iat (in)  atom
!! author: MGimf
!! ----------------------------------------------------------------------
      double precision function nearest_nucleus(iat)
      implicit double precision(a-h,o-z)
      include 'parameter.h'
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)

      nearest_nucleus=1.0d3
      do jat=1,nat
        if(jat.ne.iat) nearest_nucleus=min(nearest_nucleus,
     +    sqrt(sum((coord(:,jat)-coord(:,iat))**2)))
      end do

      end

!! ***** !!
