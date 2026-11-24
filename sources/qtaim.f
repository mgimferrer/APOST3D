!! *********************************************************************** !!
!! QTAIM -- atoms as the basins of the electron density (R. F. W. Bader,   !!
!! Atoms in Molecules, Oxford 1990): every point belongs to the nucleus    !!
!! that its steepest-ascent path of the density ends at.                   !!
!! Density at a point:                                                     !!
!!   rho_factor_setup -- writes the density matrix as a sum of squares     !!
!!                       (qtaim_mod), once per run                         !!
!!   rho_lwork        -- size of the work array of rho_at_point            !!
!!   rho_at_point     -- density, gradient and Hessian at a point          !!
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
!! sum of squares of rho_factor_setup: rho = sum_k d_k phi_k^2,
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

      end
