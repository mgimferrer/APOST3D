!! *********************************************************************** !!
!! LINEAR ALGEBRA -- natural orbitals, the shared symmetric eigensolver,    !!
!! and the Lowdin-basis transform chain (build_Smp/to_lowdin_basis/         !!
!! to_AO_basis) used throughout OSLO/DFT-DM1-NATORB/gennatural. The matrix  !!
!! products are BLAS calls (dgemm), which use the threads: none of these    !!
!! routines may be called from inside a parallel region.                    !!
!!   gennatural      -- natural orbitals from the density matrix P, run     !!
!!                       once per job when idono=1                         !!
!!   diagonalize     -- symmetric eigensolver (LAPACK dsyevd), used for     !!
!!                       every diagonalization in the program               !!
!!   build_Smp       -- S^-1/2 (and optionally S^1/2) from the overlap      !!
!!                       matrix, via diagonalize                            !!
!!   to_lowdin_basis -- similarity transform into the Lowdin basis          !!
!!   to_AO_basis     -- back-transform from Lowdin basis to AO basis        !!
!!   build_Sinv      -- plain S^-1 (analytic overlap), via diagonalize      !!
!!   reproject_efos_ao -- least-squares projection of EFO*fragment-weight   !!
!!                       onto the AO basis, for the GEOS/EOS EFO .fchk      !!
!!   move_to         -- matrix copy (B=A), used by build_Smp                !!
!!   symmetrize      -- lower triangle onto the upper one (build_Smp,       !!
!!                       build_Sinv)                                        !!
!!   solvesystem     -- linear system by Gauss-Jordan elimination (POLAR)   !!
!!   blas_threads    -- one thread for an OpenBLAS built with its own       !!
!!                       threads (pthreads), called once by main.f         !!
!! *********************************************************************** !!

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: blas_threads
!! OpenBLAS comes in three builds: with OpenMP threads, with threads of its
!! own (pthreads, the default of Debian, Ubuntu and conda) and without
!! threads. The threads of the second compete with those of the program:
!! after an OpenMP loop both teams wait on the same CPUs, and the block
!! loops of numint.f and util.f, which alternate loops and matrix products,
!! become up to a hundred times slower (small molecules). It gets one thread
!! here. So does an OpenMP build that brings an OpenMP library of its own
!! (Homebrew: LLVM's, next to gfortran's libgomp), which has the same two
!! teams. The others, and MKL, are left as they are. A user who sets
!! OPENBLAS_NUM_THREADS decides, and nothing is changed.
!! The library is asked at run time (dlopen, dlsym), because only OpenBLAS
!! has these routines. Without them nothing is done.
!! arguments: none
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine blas_threads()
      use, intrinsic :: iso_c_binding
      implicit none
      interface
        function dlopen(name,mode) bind(c,name='dlopen')
          import :: c_ptr,c_int
          type(c_ptr), value :: name
          integer(c_int), value :: mode
          type(c_ptr) :: dlopen
        end function dlopen
        function dlsym(handle,name) bind(c,name='dlsym')
          import :: c_ptr,c_funptr,c_char
          type(c_ptr), value :: handle
          character(kind=c_char), intent(in) :: name(*)
          type(c_funptr) :: dlsym
        end function dlsym
        function get_parallel() bind(c)
          import :: c_int
          integer(c_int) :: get_parallel
        end function get_parallel
        subroutine set_num_threads(n) bind(c)
          import :: c_int
          integer(c_int), value :: n
        end subroutine set_num_threads
      end interface
      integer(c_int), parameter :: rtld_lazy=1,pthreads=1
      procedure(get_parallel), pointer :: fget
      procedure(set_num_threads), pointer :: fset
      type(c_ptr) :: h
      type(c_funptr) :: pget,pset
      integer :: lenv,istat
      logical :: twoteams

      call get_environment_variable('OPENBLAS_NUM_THREADS',
     +  length=lenv,status=istat)
      if(istat.eq.0.and.lenv.gt.0) return

!! the program itself and the libraries it was linked with !!
      h=dlopen(c_null_ptr,rtld_lazy)
      if(.not.c_associated(h)) return
      pget=dlsym(h,'openblas_get_parallel'//c_null_char)
      pset=dlsym(h,'openblas_set_num_threads'//c_null_char)
      if(.not.c_associated(pget).or..not.c_associated(pset)) return
      call c_f_procpointer(pget,fget)
      call c_f_procpointer(pset,fset)
!! acc_init is only in libgomp, kmp_set_blocktime only in LLVM's and !!
!! Intel's library: both means two OpenMP libraries in the program   !!
      twoteams=c_associated(dlsym(h,'acc_init'//c_null_char)).and.
     +  c_associated(dlsym(h,'kmp_set_blocktime'//c_null_char))
      if(fget().eq.pthreads.or.twoteams) call fset(1_c_int)

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: gennatural                                                !!
!! purpose: builds natural orbitals from the density matrix P (S^1/2     !!
!! transform, diagonalize, back-transform to AO basis); prints their     !!
!! occupation numbers and a sum-of-overlap sanity check. Called from     !!
!! main.f when idono=1 (post-HF or open-shell/kop=1 runs).               !!
!! arguments: none (P/S via ao_matrices, output via occ_no/c_no)         !!
!! author:                                                                !!
!! ********************************************************************* !!
      subroutine gennatural()
      use basis_set
      use ao_matrices
      implicit real*8(a-h,o-z)
      include 'parameter.h'
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop

      allocatable :: s0(:,:),sm(:,:),splus(:,:)

      nbasis=igr

      allocate(s0(igr,igr),sm(igr,igr),splus(igr,igr))

!! make S^1/2 !!
      s0=s
      call build_Smp(igr,s0,sm,splus,0)

!! transform P with S^1/2, diagonalize, back-transform to AO basis !!
      do i=1,igr
        do j=1,igr
          occ_no(i,j)=p(i,j)
        end do
      end do
      call to_lowdin_basis(igr,splus,occ_no)
      call diagonalize(igr,igr,occ_no,c_no,0)
      call to_AO_basis(igr,igr,sm,c_no)

!! i-1 = number of natural orbitals with occupation above 1e-6 (all of !!
!! them when none is below)                                           !!
      i=igr+1
      do ii=1,igr
        if(abs(occ_no(ii,ii)).le.1.0d-6) then
          i=ii
          exit
        end if
      end do

      call print_box('NATURAL ORBITALS')
      write(*,'(2x,a)') 'Occupation numbers (>1.0e-6):'
      write(*,'(2x,8f10.5)') (occ_no(ii,ii),ii=1,i-1)

!! the natural orbitals must be orthonormal: C^T S C = 1 (reusing s0).   !!
!! The largest deviation is round-off (about 1e-14); a warning is        !!
!! printed only above 1e-5.                                              !!
!! s0 = C^T S C in two products, splus as work array                     !!
      call dgemm('T','N',igr,igr,igr,1.0d0,c_no,igr,s,igr,0.0d0,splus,igr)
      call dgemm('N','N',igr,igr,igr,1.0d0,splus,igr,c_no,igr,0.0d0,s0,igr)
      dmax=0.0d0
      do j=1,igr
        do i=1,igr
          xx=s0(i,j)
          if(i.eq.j) xx=xx-1.0d0
          dmax=max(dmax,abs(xx))
        end do
      end do
      if(dmax.gt.1.0d-5) write(*,'(2x,a,es9.2)') 'WARNING: natural '//
     +  'orbitals not orthonormal, largest deviation:',dmax

      deallocate(s0,sm,splus)
      return
      end
       
 
! *****
!! ********************************************************************* !!
!! subroutine: build_Smp                                                 !!
!! purpose: builds S^-1/2 (sm) and, if ip.ne.1, S^1/2 (sp) from the       !!
!!   overlap matrix s0, via diagonalization -- the shared Lowdin-basis    !!
!!   transform used throughout OSLO/DFT-DM1-NATORB/gennatural.           !!
!! arguments:                                                            !!
!!   n  (in)  -- matrix order                                            !!
!!   s0 (in)  -- overlap matrix to decompose                             !!
!!   sm (out) -- S^-1/2                                                  !!
!!   sp (out) -- S^1/2 (only if ip.ne.1)                                 !!
!!   ip (in)  -- 1 skips computing sp                                    !!
!! author:                                                                !!
!! ********************************************************************* !!
        Subroutine build_Smp(n,s0,sm,sp,ip)
        implicit double precision(a-h,o-z)
        include 'parameter.h'
        integer, intent(in) :: n
        dimension s0(n,n),sm(n,n),sp(n,n)
        allocatable :: x(:,:),s(:,:),y(:,:)

        allocate(x(n,n),s(n,n),y(n,n))

!! diagonalize S: x holds eigenvectors, s's diagonal holds eigenvalues   !!
        call move_to(N,s0,s)
        call diagonalize(n,n,s,x,0)

!! S^-1/2 = Y X^T, Y = X with each column divided by the square root of    !!
!! its eigenvalue (S^1/2: multiplied). Eigenvalues up to 1e-8 (linear      !!
!! dependences) are left out: their columns of Y are zero                  !!
        do k=1,n
          xs=0.0d0
          if(s(k,k).gt.1.0d-8) xs=1.0d0/sqrt(s(k,k))
          do i=1,n
            y(i,k)=x(i,k)*xs
          end do
        end do
        call dgemm('N','T',n,n,n,1.0d0,y,n,x,n,0.0d0,sm,n)
        call symmetrize(n,sm)
        if(ip.ne.1) then
          do k=1,n
            xs=0.0d0
            if(s(k,k).gt.1.0d-8) xs=sqrt(s(k,k))
            do i=1,n
              y(i,k)=x(i,k)*xs
            end do
          end do
          call dgemm('N','T',n,n,n,1.0d0,y,n,x,n,0.0d0,sp,n)
          call symmetrize(n,sp)
        end if
        deallocate(x,s,y)
        return
        end

! *****
!! ********************************************************************* !!
!! subroutine: symmetrize                                                !!
!! purpose: copies the lower triangle of a matrix onto the upper one.    !!
!!   For products that are symmetric by construction, whose two halves   !!
!!   can differ in the last digit.                                       !!
!! arguments:                                                            !!
!!   n (in)    -- matrix order                                           !!
!!   a (inout) -- (n,n) matrix, exactly symmetric on return              !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
        subroutine symmetrize(n,a)
        implicit none
        integer, intent(in) :: n
        real*8, intent(inout) :: a(n,n)
        integer :: i,j

        do j=1,n
          do i=1,j-1
            a(i,j)=a(j,i)
          end do
        end do

        end

! *****
!! ********************************************************************* !!
!! subroutine: to_lowdin_basis                                           !!
!! purpose: similarity transform f -> x^T f x in place, e.g. projecting  !!
!!   a Fock/density matrix (f) into the Lowdin basis defined by x         !!
!!   (typically S^-1/2 from build_Smp).                                  !!
!! arguments:                                                            !!
!!   n (in)    -- matrix order                                           !!
!!   x (in)    -- basis-change matrix                                    !!
!!   f (inout) -- matrix to transform                                    !!
!! author:                                                                !!
!! ********************************************************************* !!
        Subroutine to_lowdin_basis(N,X,F)
        implicit double precision(a-h,o-z)
        include 'parameter.h'
        integer,  intent(in) :: n
        dimension f(n,n), X(n,n)
        allocatable :: f0(:,:)

        allocate (f0(n,n))

        call dgemm('N','N',n,n,n,1.0d0,f,n,x,n,0.0d0,f0,n)
        call dgemm('T','N',n,n,n,1.0d0,x,n,f0,n,0.0d0,f,n)
        deallocate (f0)
        return
        end

! *****

!! ********************************************************************* !!
!! subroutine: build_Sinv                                                !!
!! purpose: inverts the analytic AO overlap (basis_set's s) via          !!
!!   eigendecomposition (S=U*L*U^T, S^-1=U*L^-1*U^T) -- same             !!
!!   diagonalize-based pattern as build_Smp's S^-1/2/S^1/2 above, just    !!
!!   the plain inverse. Feeds reproject_efos_ao's least-squares solve.    !!
!! arguments:                                                             !!
!!   igr  (in)  -- basis size                                            !!
!!   Sinv (out) -- S^-1                                                  !!
!! author: MGimf                                                          !!
!! ********************************************************************* !!
        subroutine build_Sinv(igr,Sinv)
        use basis_set, only: s
        implicit real*8(a-h,o-z)
        include 'parameter.h'
        integer, intent(in) :: igr
        dimension Sinv(igr,igr)
        allocatable :: Seig(:,:),Uvec(:,:),y(:,:)

        ALLOCATE(Seig(igr,igr),Uvec(igr,igr),y(igr,igr))
        Seig=s
        call diagonalize(igr,igr,Seig,Uvec,0)

!! S^-1 = Y U^T, Y = U with each column divided by its eigenvalue; the    !!
!! eigenvalues up to 1e-8 are left out, as in build_Smp                   !!
        do kk=1,igr
          xx=ZERO
          if(Seig(kk,kk).gt.1.0d-8) xx=ONE/Seig(kk,kk)
          do mu=1,igr
            y(mu,kk)=Uvec(mu,kk)*xx
          end do
        end do
        call dgemm('N','T',igr,igr,igr,ONE,y,igr,Uvec,igr,ZERO,Sinv,igr)
        call symmetrize(igr,Sinv)

        DEALLOCATE(Seig,Uvec,y)
        end

! *****

!! ********************************************************************* !!
!! subroutine: reproject_efos_ao                                         !!
!! purpose: least-squares projection of EFO(r)*w_F(r) (EFO times its     !!
!!   fragment's real-space weight) onto the AO basis, S*c'=b, for EFO    !!
!!   columns ilo:ihi of c0 -- the coefficients exported to the GEOS/EOS  !!
!!   EFO .fchk, so a viewer approximates the fragment-weighted cube.     !!
!! arguments:                                                            !!
!!   igr    (in)  -- basis size                                          !!
!!   itotps (in)  -- total grid points                                   !!
!!   pcoord (in)  -- (itotps,3) xyz coordinates of the grid points     !!
!!   wp     (in)  -- integration weight of each grid point               !!
!!   omp    (in)  -- own-atom weight of each grid point (multi-center    !!
!!                   quadrature factor)                                  !!
!!   scr    (in)  -- fragment weight w_F at each grid point              !!
!!   Sinv   (in)  -- inverse analytic AO overlap (build_Sinv)            !!
!!   c0     (in)  -- (igr,igr) raw EFO coefficients                      !!
!!   ilo,ihi(in)  -- column range to project                             !!
!!   cproj  (out) -- (igr,igr), columns ilo:ihi get the projected        !!
!!                   coefficients; other columns untouched               !!
!!   xfit   (out) -- ||residual||/||target|| per EFO (0 = exact), xfit(1)!!
!!                   for column ilo ... xfit(ihi-ilo+1) for column ihi   !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
        subroutine reproject_efos_ao(igr,itotps,pcoord,wp,omp,scr,Sinv,
     +    c0,ilo,ihi,cproj,xfit)
        implicit real*8(a-h,o-z)
        include 'parameter.h'
        integer, intent(in) :: igr,itotps,ilo,ihi
        dimension pcoord(itotps,3),wp(itotps),omp(itotps),scr(itotps)
        dimension Sinv(igr,igr),c0(igr,igr),cproj(igr,igr),xfit(igr)
!! points of each BLAS product !!
        parameter(nblock=2000)
        allocatable :: f(:,:),efoval(:,:),proj(:,:),bvec(:,:)
        allocatable :: xres(:),xtarget(:)

        nn=ihi-ilo+1
        if(nn.le.0) return

        ALLOCATE(f(nblock,igr),efoval(nblock,nn),proj(nblock,nn))
        ALLOCATE(bvec(igr,nn),xres(nn),xtarget(nn))

!! b_mu = integral of chi_mu*EFO*w_F, same multi-center quadrature       !!
!! (wp*omp) as the caller's S0 -- without omp every atom's grid would    !!
!! count all space once, overcounting ~nat-fold. In blocks of points:    !!
!! the basis functions, the EFOs, their part of b (threads in fpoints    !!
!! and in the BLAS products).                                            !!
        bvec=ZERO
        do k0=0,itotps-1,nblock
          npt=min(nblock,itotps-k0)
          call fpoints(npt,itotps,pcoord(k0+1,1),nblock,f)
          call dgemm('N','N',npt,nn,igr,ONE,f,nblock,c0(1,ilo),igr,ZERO,
     +      efoval,nblock)
          do jj=1,nn
            do k=1,npt
              efoval(k,jj)=efoval(k,jj)*wp(k0+k)*omp(k0+k)*scr(k0+k)
            end do
          end do
          call dgemm('T','N',igr,nn,npt,ONE,f,nblock,efoval,nblock,ONE,
     +      bvec,igr)
        end do

        do jj=1,nn
          iorb=ilo+jj-1
          do mu=1,igr
            xx=ZERO
            do nu=1,igr
              xx=xx+Sinv(mu,nu)*bvec(nu,jj)
            end do
            cproj(mu,iorb)=xx
          end do
        end do

!! fit quality per EFO, ||residual||/||target|| on the same quadrature: !!
!! a second pass over the blocks, with the projected EFOs too           !!
        xres=ZERO
        xtarget=ZERO
        do k0=0,itotps-1,nblock
          npt=min(nblock,itotps-k0)
          call fpoints(npt,itotps,pcoord(k0+1,1),nblock,f)
          call dgemm('N','N',npt,nn,igr,ONE,f,nblock,c0(1,ilo),igr,ZERO,
     +      efoval,nblock)
          call dgemm('N','N',npt,nn,igr,ONE,f,nblock,cproj(1,ilo),igr,
     +      ZERO,proj,nblock)
          do jj=1,nn
            do k=1,npt
              xtv=efoval(k,jj)*scr(k0+k)
              xres(jj)=xres(jj)+wp(k0+k)*omp(k0+k)*(proj(k,jj)-xtv)**2
              xtarget(jj)=xtarget(jj)+wp(k0+k)*omp(k0+k)*xtv**2
            end do
          end do
        end do
        do jj=1,nn
          xfit(jj)=ZERO
          if(xtarget(jj).gt.1.0d-8) xfit(jj)=dsqrt(xres(jj)/xtarget(jj))
        end do

        DEALLOCATE(f,efoval,proj,bvec,xres,xtarget)
        end


!! ********************************************************************* !!
!! subroutine: diagonalize                                               !!
!! purpose: symmetric eigensolver used everywhere in the program, with  !!
!!   LAPACK's dsyevd; eigenvalues sorted from largest to smallest.       !!
!! arguments:                                                            !!
!!   M     (in)    -- leading declared dimension of a0/x (LDA)          !!
!!   N     (in)    -- actual matrix order to diagonalize (N<=M)          !!
!!   A0    (inout) -- in: matrix to diagonalize. out: zeroed except the  !!
!!                    diagonal, which holds the N eigenvalues           !!
!!   X     (out)   -- eigenvectors as columns, same order as A0's diag   !!
!!   ival  (in)    -- not used                                          !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      Subroutine diagonalize(M,N,A0,X,ival)
      implicit double precision(a-h,o-z)
      include 'parameter.h'
      integer, intent(in) :: M,N,ival
      dimension x(M,M),a0(M,M)
      double precision, allocatable :: w(:),work(:),acopy(:,:)
      integer :: lwork,liwork,info
      integer, allocatable :: iwork(:)

      allocate(acopy(N,N),w(N))
      acopy(1:N,1:N)=a0(1:N,1:N)

!! workspace query, then the real call !!
      allocate(work(1),iwork(1))
      call dsyevd('V','U',N,acopy,N,w,work,-1,iwork,-1,info)
      lwork=int(work(1))
      liwork=iwork(1)
      deallocate(work,iwork)
      allocate(work(max(1,lwork)),iwork(max(1,liwork)))
      call dsyevd('V','U',N,acopy,N,w,work,lwork,iwork,liwork,info)
      if(info.ne.0) call apost_stop('dsyevd failed to converge in diagonalize')

!! dsyevd returns ascending order; every caller expects descending:    !!
!! reverse both eigenvalues and the matching eigenvector columns while  !!
!! copying out.                                                         !!
      a0(1:N,1:N)=0.0d0
      do i=1,N
        a0(i,i)=w(N-i+1)
        x(1:N,i)=acopy(1:N,N-i+1)
      end do

      deallocate(acopy,w,work,iwork)
      return
      end
! *****
!! ********************************************************************* !!
!! subroutine: move_to                                                   !!
!! purpose: copies matrix A into B (B=A), n x n.                         !!
!! arguments: n (in), A (in), B (out)                                    !!
!! author:                                                                !!
!! ********************************************************************* !!
        Subroutine move_to(n,A,B)
        implicit double precision(a-h,o-z)
        include 'parameter.h'
        integer, intent(in) :: n
        dimension A(n,n),B(n,n)

!! parallelization: not worth it -- O(n^2) memory-bound copy, thread     !!
!! overhead would exceed the benefit at any realistic n.                 !!
        do j=1,N
         do i=1,N
          b(i,j)=a(i,j)
         end do
        end do
        return
        end
! *****
!! ********************************************************************* !!
!! subroutine: to_AO_basis                                               !!
!! purpose: back-transforms the first na columns of C from the Lowdin    !!
!!   basis to the AO basis, C(:,1:na) = X . C(:,1:na) (typically X is    !!
!!   S^-1/2 from build_Smp).                                             !!
!! arguments:                                                            !!
!!   n  (in)    -- matrix order                                          !!
!!   na (in)    -- number of columns (orbitals) to transform             !!
!!   x  (in)    -- basis-change matrix                                   !!
!!   c  (inout) -- orbital-coefficient matrix                            !!
!! author:                                                                !!
!! ********************************************************************* !!
        Subroutine to_AO_basis(n,na,X,C)
        implicit double precision(a-h,o-z)
        include 'parameter.h'
        integer, intent(in) :: n
        dimension x(n,n),c(n,n)
        allocatable :: cx(:,:)

        allocate (cx(n,n))

        call dgemm('N','N',n,na,n,1.0d0,x,n,c,n,0.0d0,cx,n)
        do j=1,na
          do i=1,n
            c(i,j)=cx(i,j)
          end do
        end do

        deallocate (cx)
        return
       end

!! ********************************************************************* !!
!! subroutine: solvesystem                                               !!
!! purpose: solves the n linear equations stored as the augmented matrix !!
!!   A (n x n+1) by Gauss-Jordan elimination with row pivoting; used by  !!
!!   POLAR. ilog is false (and the system left unsolved) when a pivot is !!
!!   zero.                                                               !!
!! arguments:                                                            !!
!!   n     (in)    -- number of equations                                !!
!!   ndim  (in)    -- leading dimension of A and C                       !!
!!   A     (inout) -- (ndim,ndim+1) augmented matrix, destroyed          !!
!!   C     (out)   -- (ndim) solution                                    !!
!!   ilog  (out)   -- .true. when the system was solved                  !!
!! author:                                                               !!
!! ********************************************************************* !!
       subroutine solvesystem(n,ndim,A,C,ilog)
       IMPLICIT DOUBLE PRECISION(A-H,O-Z)
       integer, intent(in) :: n,ndim
       DIMENSION A(ndim,ndim+1),C(ndim)
       logical ilog
 
       ilog=.true.

      do i=1,N
c pivoting
       do l=i,N
        do m=l,N
         if (abs(A(m,i)).gt.abs(A(l,i))) then
          do kk=1,N+1
           f=A(m,kk)
           A(m,kk)=A(l,kk)
           A(l,kk)=f
          end do
         end if
        end do
       end do
c  final pivotin
c compatibilidad del sistema
       if (Abs(A(i,i)).lt.1e-15)then
        ilog=.false.
        return
       end if
       
       do k=1,N
        if (k.ne.i)then
         alfa=A(k,i)/A(i,i)
         do j=1,N+1
          A(k,j)=A(k,j)-alfa*A(i,j)
         end do
        end if
       end do
      end do
   
      do i=1,N
       P=A(i,i)
       do j=1,N+1
        A(i,j)=A(i,j)/P
       end do
      end do

      do i=1,n   
       c(i)= A(i,n+1)
      end do
      end
