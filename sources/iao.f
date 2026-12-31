!! *********************************************************************** !!
!! IAO ATOMS -- atoms from the intrinsic atomic orbitals (IAOs) of         !!
!! G. Knizia, J. Chem. Theory Comput. 2013, 9, 4834: a minimal set of      !!
!! orthonormal atomic orbitals that holds the occupied orbitals exactly.   !!
!! Each spin has its own IAOs. IAO-REVISED takes the revised construction  !!
!! of B. Senjean et al., J. Chem. Theory Comput. 2021, 17, 1337 (SI, S1).  !!
!!   iao_input_checks -- stops for what the IAO atoms cannot do            !!
!!   toiao           -- atomic overlap matrices of the IAO atoms           !!
!!   iao_small_basis -- stop for a basis set that cannot hold the IAOs     !!
!!   iao_occupied    -- occupied orbitals of each spin                     !!
!!   iao_free_atoms  -- the free-atom functions of every atom              !!
!!   iao_half_overlap -- overlaps of functions with free-atom primitives   !!
!!   iao_build       -- the IAOs of one spin                               !!
!!   iao_sat         -- atomic overlap matrices from the IAOs              !!
!!   iao_transform   -- AO to IAO matrices, for the EFOs                   !!
!!   iao_print       -- the free-atom sets used, in the output             !!
!! *********************************************************************** !!

!! ----------------------------------------------------------------------
!! subroutine: iao_input_checks
!! Stops, with the reason, when the input asks for something that the IAO
!! atoms cannot do.
!! arguments:
!!   iposthf (in)  1 for a correlated wavefunction
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_input_checks(iposthf)
      use input_options_mod, only: ndens0,idoint
      implicit none
      integer, intent(in) :: iposthf
      integer :: nocc(2)
      logical :: lopen

      call iao_occupied(nocc,lopen)
      if(iposthf.eq.1) then
        write(*,'(2x,a)') 'IAO works with the occupied orbitals of one '//
     +    'determinant (HF, KS-DFT). It is not'
        write(*,'(2x,a)') 'implemented for multireference and other '//
     +    'correlated wavefunctions (CASSCF, CISD, FCI)'
        call apost_stop(' IAO is not implemented for multireference '//
     +    'wavefunctions')
      end if
      if(ndens0.gt.1) then
        write(*,'(2x,a)') 'IAO uses the orbitals of the .fchk file, '//
     +    'which belong to the SCF density: use DENS 1'
        call apost_stop(' DENS above 1 with IAO')
      end if
      if(lopen.and.idoint.eq.1) then
        write(*,'(2x,a)') 'The .int files hold one set of atomic '//
     +    'overlaps, and IAO has one per spin in an open shell'
        call apost_stop(' Cant do DOINT with IAO in an open shell')
      end if

      end

!! ----------------------------------------------------------------------
!! subroutine: toiao
!! Atomic overlap matrices of the IAO atoms, S^X = S A_X A_X^T S with A_X
!! the IAOs of atom X, from the occupied orbitals of each spin. An open
!! shell gets a second set for beta (satb of iao_mod). Their sum over the
!! atoms is not S: it is exact for the occupied orbitals only, so the
!! number of electrons is checked.
!! arguments:
!!   irev (in)  1 for the revised construction (IAO-REVISED), else 0
!!   sat (out)  (nbasis,nbasis,natoms) atomic overlap matrices (alpha)
!! (orbitals and densities from ao_matrices, IAOs to iao_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine toiao(irev,sat)
      use basis_set, only: nbasis,natoms,s
      use ao_matrices, only: c,cb,p,pa,pb
      use iao_mod
      use output_mod, only: print_value
      use json_mod
      implicit none
      integer, intent(in) :: irev
      double precision, intent(out) :: sat(nbasis,nbasis,natoms)
!! an orbital outside the space of the free atoms makes the IAOs noise !!
      double precision, parameter :: ovstop=1.0d-2,ovwarn=0.5d0
!! smallest eigenvalue of the overlap of the IAOs before they are made    !!
!! orthonormal: close to zero, the basis set cannot hold them             !!
      double precision, parameter :: gstop=1.0d-8
!! electrons outside the IAOs, per electron and at least 1d-6: rounding of !!
!! the .fchk file grows with the molecule                                 !!
      double precision, parameter :: xlost=1.0d-7
      double precision :: ov(2),gm(2),xel,x,ovmin
      integer :: nocc(2),nspin,ispin,i,j,k
      logical :: lopen
      character(len=40) :: ctext

      call iao_occupied(nocc,lopen)
      nspin=1
      if(lopen) nspin=2

      call iao_free_atoms()

      write(ctext,'(i0)') niao
      if(lopen) ctext=trim(ctext)//' (alpha and beta separately)'
      call print_value('IAOs',trim(ctext))
      if(maxval(nocc).gt.niao) then
        write(*,'(2x,a,i0,a)') 'The wavefunction has ',maxval(nocc),
     +    ' occupied orbitals, more than IAOs: the minimal basis'
        write(*,'(2x,a)') 'cannot hold them'
        call apost_stop(' More occupied orbitals than IAOs')
      end if

      if(niao.gt.nbasis) call iao_small_basis()

      allocate(ciao(nbasis,niao,nspin))
      ov=1.0d0
      gm=1.0d0
      do ispin=1,nspin
        if(ispin.eq.1) call iao_build(irev,nocc(1),c,s12,smin,
     +    ciao(1,1,1),ov(1),gm(1))
        if(ispin.eq.2) call iao_build(irev,nocc(2),cb,s12,smin,
     +    ciao(1,1,2),ov(2),gm(2))
      end do
      ovmin=minval(ov)
      call print_value('Smallest overlap with the free atoms',ovmin,6)
      if(ovmin.lt.ovstop) then
        write(*,'(2x,a)') 'One occupied orbital has almost no overlap '//
     +    'with the free-atom functions, so'
        write(*,'(2x,a)') 'the IAOs are not defined for this '//
     +    'wavefunction'
        call apost_stop(' Occupied orbital outside the free atoms')
      else if(ovmin.lt.ovwarn) then
        write(*,'(2x,a)') 'WARNING: one occupied orbital is mostly '//
     +    'outside the free-atom functions, the charges'
        write(*,'(2x,a)') 'of the IAO atoms can be meaningless'
      end if
      if(minval(gm).lt.gstop) call iao_small_basis()

      call iao_sat(ciao(1,1,1),sat)
      if(lopen) then
        allocate(satb(nbasis,nbasis,natoms))
        call iao_sat(ciao(1,1,2),satb)
      end if

!! electrons outside the IAOs: zero for the density of these orbitals !!
      xel=0.0d0
      x=0.0d0
!$OMP PARALLEL DO PRIVATE(i,j,k) REDUCTION(+:xel,x)
      do j=1,nbasis
        do i=1,nbasis
          xel=xel+p(i,j)*s(i,j)
          do k=1,natoms
            if(lopen) then
              x=x+pa(i,j)*sat(i,j,k)+pb(i,j)*satb(i,j,k)
            else
              x=x+p(i,j)*sat(i,j,k)
            end if
          end do
        end do
      end do
!$OMP END PARALLEL DO
      x=xel-x
      if(abs(x).lt.5.0d-9) x=0.0d0
      call print_value('Electrons outside the IAOs',x,6)
      if(abs(x).gt.max(1.0d-6,xlost*xel)) then
        write(*,'(2x,a)') 'The density of the .fchk file is not that '//
     +    'of its occupied orbitals'
        call apost_stop(' The IAOs do not hold all the electrons')
      end if

      if(.not.lblock) then
        call json_value('n_iaos',niao)
        call json_value('separate_spins',lopen)
        call json_value('smallest_overlap',ovmin)
        call json_value('electrons_outside',x)
        call json_end()
        lblock=.true.
      end if

      deallocate(s12,smin)

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_small_basis
!! Stops: the basis set of the calculation cannot hold the IAOs.
!! arguments: none
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_small_basis()
      implicit none

      write(*,'(2x,a)') 'The basis set of the calculation cannot '//
     +  'describe the orbitals of the free atoms: it has'
      write(*,'(2x,a)') 'too few functions, or a shell is missing. Use '//
     +  'a larger basis set or another atomic definition'
      call apost_stop(' Basis set too small for the IAOs')

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_occupied
!! Number of occupied orbitals of each spin, and whether alpha and beta
!! need their own IAOs.
!! arguments:
!!   nocc  (out)  (2) occupied orbitals, alpha and beta
!!   lopen (out)  .true. for an open shell (unrestricted or ROHF)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_occupied(nocc,lopen)
      implicit none
      integer, intent(out) :: nocc(2)
      logical, intent(out) :: lopen
      integer :: nat,igr,ifg,ndocc,nalf,nb,kop
      common /nat/ nat,igr,ifg,ndocc,nalf,nb,kop

      nocc(1)=nalf
      nocc(2)=nb
      lopen=kop.ne.0

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_free_atoms
!! The occupied functions of the free atoms (minao_shell), one set per
!! atom, and their overlaps with the basis functions and among them. An
!! atom without an ECP takes the all-electron set, an atom with an ECP the
!! set made for that core. Stops, after listing every atom concerned, when
!! an element has no set for its core. Ghost atoms have no functions.
!! (fills niao, iaoat, s12 and smin of iao_mod)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_free_atoms()
      use basis_set, only: nbasis,natoms,coord,numprim,expp,nlm,iptoat,
     +  coefpb
      use elements_mod, only: element_symbol
      use iao_mod
      implicit none
      double precision, allocatable :: zeff(:),ep(:),cp(:,:),h(:,:)
      double precision, allocatable :: rp(:,:),rb(:,:)
      integer, allocatable :: iz(:),ncore(:),lp(:,:)
      double precision :: ex(mxe),co(mxe,mxc),x
      integer :: iat,l,ncon,nex,np,nf,ipass,i,j,k,m,nc,ip
      logical :: missing
      integer, parameter :: ncart(0:2)=(/1,3,6/)
!! powers of x, y, z of the Cartesian primitives of s, p and d !!
      integer, parameter :: lc(3,6,0:2)=reshape((/
     +  0,0,0, 0,0,0, 0,0,0, 0,0,0, 0,0,0, 0,0,0,
     +  1,0,0, 0,1,0, 0,0,1, 0,0,0, 0,0,0, 0,0,0,
     +  2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1/),(/3,6,3/))
      double precision, parameter :: h3=0.5d0*sqrt(3.0d0)
!! the five d functions from the normalized Cartesian primitives, in the !!
!! order of build_basis: z2, xz, yz, x2-y2, xy                           !!
      double precision, parameter :: d5(6,5)=reshape((/
     +  -0.5d0,-0.5d0,1.0d0,0.0d0,0.0d0,0.0d0,
     +  0.0d0,0.0d0,0.0d0,0.0d0,1.0d0,0.0d0,
     +  0.0d0,0.0d0,0.0d0,0.0d0,0.0d0,1.0d0,
     +  h3,-h3,0.0d0,0.0d0,0.0d0,0.0d0,
     +  0.0d0,0.0d0,0.0d0,1.0d0,0.0d0,0.0d0/),(/6,5/))

      allocate(iz(natoms),zeff(natoms),ncore(natoms))
      call atom_nuclear_charges(natoms,iz,zeff)
      missing=.false.
      do iat=1,natoms
        ncore(iat)=iz(iat)-nint(zeff(iat))
        if(nint(zeff(iat)).eq.0) then
          ncore(iat)=-1
          cycle
        end if
        call minao_shell(iz(iat),ncore(iat),0,nex,ncon,ex,co)
        if(ncon.eq.0) then
          missing=.true.
          if(ncore(iat).eq.0) then
            write(*,'(2x,a,i0,1x,a,a)') 'Atom ',iat,
     +        trim(adjustl(element_symbol(iz(iat)))),
     +        ': no free-atom functions without an ECP'
          else
            write(*,'(2x,a,i0,1x,a,a,i0,a)') 'Atom ',iat,
     +        trim(adjustl(element_symbol(iz(iat)))),
     +        ': no free-atom functions for an ECP of ',ncore(iat),
     +        ' electrons'
          end if
        end if
      end do
      if(missing) then
        write(*,'(2x,a)') 'The free-atom functions (MINAO) exist for H'//
     +    ' to Kr without an ECP, and with ECPs of 10'
        write(*,'(2x,a)') 'electrons (Cu to Kr), 28 (Rb to Xe), 46 '//
     +    '(Cs, Ba) and 60 (Hf to Rn)'
        call apost_stop(' No free-atom functions for an element')
      end if
      call iao_print(natoms,iz,ncore)

!! count (first pass), then fill the primitives and contractions !!
      do ipass=1,2
        np=0
        nf=0
        do iat=1,natoms
          if(ncore(iat).lt.0) cycle
          do l=0,2
            call minao_shell(iz(iat),ncore(iat),l,nex,ncon,ex,co)
            if(ncon.eq.0) cycle
            nc=ncart(l)
            if(ipass.eq.2) then
              do i=1,nex
                do k=1,nc
                  ip=np+(i-1)*nc+k
                  ep(ip)=ex(i)
                  lp(:,ip)=lc(:,k,l)
                  rp(:,ip)=coord(:,iat)
                  call primitive_norm(ex(i),lc(1,k,l),x)
                  do j=1,ncon
                    do m=1,2*l+1
                      if(l.lt.2) then
                        if(m.eq.k) cp(ip,nf+(j-1)*(2*l+1)+m)=co(i,j)*x
                      else
                        cp(ip,nf+(j-1)*5+m)=co(i,j)*x*d5(k,m)
                      end if
                    end do
                  end do
                end do
              end do
              iaoat(nf+1:nf+ncon*(2*l+1))=iat
            end if
            np=np+nex*nc
            nf=nf+ncon*(2*l+1)
          end do
        end do
        if(ipass.eq.1) then
          niao=nf
          allocate(ep(np),lp(3,np),rp(3,np),cp(np,nf),iaoat(nf))
          cp=0.0d0
        end if
      end do

!! overlaps among the free-atom functions, then normalization !!
      allocate(h(niao,np),smin(niao,niao))
      call iao_half_overlap(np,ep,lp,rp,niao,cp,np,ep,lp,rp,h)
      call dgemm('N','N',niao,niao,np,1.0d0,h,niao,cp,np,0.0d0,smin,
     +  niao)
      do j=1,niao
        cp(:,j)=cp(:,j)/sqrt(smin(j,j))
      end do
      do j=1,niao
        do i=1,niao
          if(i.ne.j) smin(i,j)=smin(i,j)/sqrt(smin(i,i)*smin(j,j))
        end do
      end do
      do j=1,niao
        smin(j,j)=1.0d0
      end do
      deallocate(h)

!! overlaps with the basis functions !!
      allocate(h(nbasis,np),s12(nbasis,niao),rb(3,numprim))
      do i=1,numprim
        rb(:,i)=coord(:,iptoat(i))
      end do
      call iao_half_overlap(numprim,expp,transpose(nlm(1:numprim,:)),rb,
     +  nbasis,coefpb,np,ep,lp,rp,h)
      call dgemm('N','N',nbasis,niao,np,1.0d0,h,nbasis,cp,np,0.0d0,s12,
     +  nbasis)

      deallocate(iz,zeff,ncore,ep,lp,rp,rb,cp,h)

      contains

!! normalization of a Cartesian primitive !!
      subroutine primitive_norm(e,la,xn)
      use basis_set, only: primitive_overlap
      double precision, intent(in) :: e
      integer, intent(in) :: la(3)
      double precision, intent(out) :: xn
      double precision, parameter :: r0(3)=0.0d0

      xn=1.0d0/sqrt(primitive_overlap(e,la,r0,e,la,r0))

      end subroutine primitive_norm

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_half_overlap
!! Overlaps of contracted functions (set 1) with the primitives of set 2.
!! arguments:
!!   np1 (in)   number of primitives of set 1
!!   e1  (in)   (np1) exponents
!!   l1  (in)   (3,np1) powers of x, y, z
!!   r1  (in)   (3,np1) centres
!!   nf1 (in)   number of functions of set 1
!!   c1  (in)   (np1,nf1) coefficients of the functions
!!   np2 (in)   number of primitives of set 2
!!   e2,l2,r2 (in)  the same for set 2
!!   h   (out)  (nf1,np2) overlaps
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_half_overlap(np1,e1,l1,r1,nf1,c1,np2,e2,l2,r2,h)
      use basis_set, only: primitive_overlap
      implicit none
      integer, intent(in) :: np1,nf1,np2,l1(3,np1),l2(3,np2)
      double precision, intent(in) :: e1(np1),r1(3,np1),c1(np1,nf1)
      double precision, intent(in) :: e2(np2),r2(3,np2)
      double precision, intent(out) :: h(nf1,np2)
      double precision, allocatable :: v(:)
      integer, allocatable :: kf(:),kl(:)
      integer :: i,k,m

!! first and last primitive of each function: the rest are zeros !!
      allocate(kf(nf1),kl(nf1))
      do m=1,nf1
        kf(m)=np1+1
        kl(m)=0
        do i=1,np1
          if(c1(i,m).ne.0.0d0) then
            kf(m)=min(kf(m),i)
            kl(m)=i
          end if
        end do
      end do

!$OMP PARALLEL PRIVATE(v,i,k,m)
      allocate(v(np1))
!$OMP DO SCHEDULE(DYNAMIC,8)
      do k=1,np2
        do i=1,np1
          v(i)=primitive_overlap(e1(i),l1(1,i),r1(1,i),e2(k),l2(1,k),
     +      r2(1,k))
        end do
        do m=1,nf1
          h(m,k)=0.0d0
          do i=kf(m),kl(m)
            h(m,k)=h(m,k)+c1(i,m)*v(i)
          end do
        end do
      end do
!$OMP END DO
      deallocate(v)
!$OMP END PARALLEL
      deallocate(kf,kl)

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_build
!! The IAOs of one spin (eq. 2 of Knizia 2013). With P12 = S^-1 S12 the
!! free-atom functions in the basis, O the projector on the occupied
!! orbitals C and O~ the one on the depolarized orbitals
!! C~ = orth(P12 s^-1 S12^T C), they are orth([O O~ + (1-O)(1-O~)] P12),
!! orth being the symmetric orthogonalization in the metric S. The
!! occupied orbitals are orthonormal (check_orbitals, input2.f).
!! Revised construction (Senjean et al. 2021, SI, eqs. S40-S44): the
!! depolarized orbitals stay in the space of the free atoms, without the
!! projection back to the basis, and the IAOs are orth(P12 + (C - P12 t3)
!! t1^T) with t1 = S12^T C, t2 = s^-1 t1 and t3 = t2 (t1^T t2)^-1.
!! arguments:
!!   irev (in)   1 for the revised construction, else 0
!!   m    (in)   number of occupied orbitals
!!   co   (in)   (nbasis,m) their coefficients
!!   s12  (in)   (nbasis,niao) overlap of basis and free-atom functions
!!   smin (in)   (niao,niao) overlap of the free-atom functions
!!   a    (out)  (nbasis,niao) IAO coefficients
!!   ov   (out)  smallest eigenvalue of the overlap of the occupied
!!               orbitals inside the space of the free atoms: 1 when it
!!               holds them all, 0 when one is outside
!!   gm   (out)  smallest eigenvalue of the overlap of the IAOs before the
!!               last orthogonalization
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_build(irev,m,co,s12,smin,a,ov,gm)
      use basis_set, only: nbasis,s,s12m
      use iao_mod, only: niao
      implicit none
      integer, intent(in) :: irev,m
      double precision, intent(in) :: co(nbasis,m),s12(nbasis,niao)
      double precision, intent(in) :: smin(niao,niao)
      double precision, intent(out) :: a(nbasis,niao),ov,gm
      double precision, allocatable :: p12(:,:),scr(:,:),sc(:,:)
      double precision, allocatable :: d(:,:),x(:,:),ct(:,:),b(:,:)
      double precision, allocatable :: g(:,:),v(:,:),ck(:,:)
      integer :: info

!! P12 = S^-1/2 S^-1/2 S12 !!
      allocate(p12(nbasis,niao),scr(nbasis,niao))
      call dgemm('N','N',nbasis,niao,nbasis,1.0d0,s12m,nbasis,s12,
     +  nbasis,0.0d0,scr,nbasis)
      call dgemm('N','N',nbasis,niao,nbasis,1.0d0,s12m,nbasis,scr,
     +  nbasis,0.0d0,p12,nbasis)
      a=p12
      ov=1.0d0

      if(m.gt.0) then
        allocate(d(m,niao),x(niao,m),ct(nbasis,m),b(m,niao),sc(nbasis,m))
        allocate(g(m,m),v(m,m),ck(m,m))

!! D = C^T S12 and X = s^-1 S12^T C (Cholesky) !!
        call dgemm('T','N',m,niao,nbasis,1.0d0,co,nbasis,s12,nbasis,
     +    0.0d0,d,m)
        x=transpose(d)
        deallocate(scr)
        allocate(scr(niao,niao))
        scr=smin
        call dposv('U',niao,m,scr,niao,x,niao,info)
        if(info.ne.0) call apost_stop(' Free-atom functions linearly '//
     +    'dependent')

!! the occupied orbitals inside the space of the free atoms !!
        call dgemm('N','N',m,m,niao,1.0d0,d,m,x,niao,0.0d0,g,m)
        call symmetrize(m,g)
        ck=g
        call diagonalize(m,m,g,v,0)
        ov=g(m,m)
      end if

!! revised: D = t1^T, X = t2, B = (t1^T t2)^-1 t1^T, then              !!
!! P12 + C D - (P12 X) B. A singular t1^T t2 has ov = 0: toiao stops   !!
      if(m.gt.0.and.irev.eq.1) then
        b=d
        call dposv('U',m,niao,ck,m,b,m,info)
        if(info.eq.0) then
          call dgemm('N','N',nbasis,m,niao,1.0d0,p12,nbasis,x,niao,
     +      0.0d0,ct,nbasis)
          call dgemm('N','N',nbasis,niao,m,1.0d0,co,nbasis,d,m,1.0d0,a,
     +      nbasis)
          call dgemm('N','N',nbasis,niao,m,-1.0d0,ct,nbasis,b,m,1.0d0,
     +      a,nbasis)
        end if
      end if

      if(m.gt.0.and.irev.eq.0) then

!! depolarized orbitals: ct = P12 X, orthonormalized !!
        call dgemm('N','N',nbasis,m,niao,1.0d0,p12,nbasis,x,niao,0.0d0,
     +    ct,nbasis)
        call iao_orthonormalize(m,ct,gm)

!! B = C~^T S12, K = C^T S C~, then P12 + C (2 K B - D) - C~ B !!
        call dgemm('T','N',m,niao,nbasis,1.0d0,ct,nbasis,s12,nbasis,
     +    0.0d0,b,m)
        call dgemm('N','N',nbasis,m,nbasis,1.0d0,s,nbasis,ct,nbasis,
     +    0.0d0,sc,nbasis)
        call dgemm('T','N',m,m,nbasis,1.0d0,co,nbasis,sc,nbasis,0.0d0,
     +    ck,m)
        call dgemm('N','N',m,niao,m,2.0d0,ck,m,b,m,-1.0d0,d,m)
        call dgemm('N','N',nbasis,niao,m,1.0d0,co,nbasis,d,m,1.0d0,a,
     +    nbasis)
        call dgemm('N','N',nbasis,niao,m,-1.0d0,ct,nbasis,b,m,1.0d0,a,
     +    nbasis)
      end if

      call iao_orthonormalize(niao,a,gm)
      deallocate(p12,scr)
      if(m.gt.0) deallocate(d,x,ct,b,sc,g,v,ck)

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_orthonormalize
!! Symmetric (Lowdin) orthonormalization of a set of orbitals.
!! arguments:
!!   n (in)     number of orbitals
!!   a (inout)  (nbasis,n) their coefficients
!!   gm (out)   smallest eigenvalue of their overlap
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_orthonormalize(n,a,gm)
      use basis_set, only: nbasis,s
      implicit none
      integer, intent(in) :: n
      double precision, intent(inout) :: a(nbasis,n)
      double precision, intent(out) :: gm
      double precision, allocatable :: sa(:,:),g(:,:),v(:,:),y(:,:)
      integer :: k

      allocate(sa(nbasis,n),g(n,n),v(n,n),y(n,n))
      call dgemm('N','N',nbasis,n,nbasis,1.0d0,s,nbasis,a,nbasis,0.0d0,
     +  sa,nbasis)
      call dgemm('T','N',n,n,nbasis,1.0d0,a,nbasis,sa,nbasis,0.0d0,g,n)
      call symmetrize(n,g)
      call diagonalize(n,n,g,v,0)

!! G^-1/2 without a cut: toiao stops when the smallest eigenvalue is     !!
!! close to zero                                                         !!
      gm=g(n,n)
      do k=1,n
        y(:,k)=v(:,k)/sqrt(max(g(k,k),1.0d-30))
      end do
      call dgemm('N','T',n,n,n,1.0d0,y,n,v,n,0.0d0,g,n)
      call dgemm('N','N',nbasis,n,n,1.0d0,a,nbasis,g,n,0.0d0,sa,nbasis)
      a=sa
      deallocate(sa,g,v,y)

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_sat
!! Atomic overlap matrices S^X = S A_X A_X^T S from the IAOs of one spin.
!! arguments:
!!   a    (in)   (nbasis,niao) IAO coefficients
!!   satx (out)  (nbasis,nbasis,natoms) atomic overlap matrices
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_sat(a,satx)
      use basis_set, only: nbasis,natoms,s
      use iao_mod, only: niao,iaoat
      implicit none
      double precision, intent(in) :: a(nbasis,niao)
      double precision, intent(out) :: satx(nbasis,nbasis,natoms)
      double precision, allocatable :: sa(:,:)
      integer :: iat,k1,n

      allocate(sa(nbasis,niao))
      call dgemm('N','N',nbasis,niao,nbasis,1.0d0,s,nbasis,a,nbasis,
     +  0.0d0,sa,nbasis)
      satx=0.0d0
      do iat=1,natoms
        n=count(iaoat.eq.iat)
        if(n.eq.0) cycle
!! the IAOs of an atom are consecutive !!
        k1=1
        do while(iaoat(k1).ne.iat)
          k1=k1+1
        end do
        call dgemm('N','T',nbasis,nbasis,n,1.0d0,sa(1,k1),nbasis,
     +    sa(1,k1),nbasis,0.0d0,satx(1,1,iat),nbasis)
      end do
      deallocate(sa)

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_transform
!! Matrices of the IAOs A of one spin in the shape that the Hilbert-space
!! EFOs use. There are fewer IAOs than basis functions: the columns after
!! the last IAO are zero.
!! arguments:
!!   ispin (in)   1 alpha, 2 beta (a closed shell has one set)
!!   splus (out)  (nbasis,nbasis) S A, density to the IAOs
!!   sm    (out)  (nbasis,nbasis) A, IAOs in the AO basis
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_transform(ispin,splus,sm)
      use basis_set, only: nbasis,s
      use iao_mod, only: niao,ciao
      implicit none
      integer, intent(in) :: ispin
      double precision, intent(out) :: splus(nbasis,nbasis)
      double precision, intent(out) :: sm(nbasis,nbasis)
      integer :: is

      is=min(ispin,size(ciao,3))
      sm=0.0d0
      sm(:,1:niao)=ciao(:,:,is)
      call dgemm('N','N',nbasis,nbasis,nbasis,1.0d0,s,nbasis,sm,
     +  nbasis,0.0d0,splus,nbasis)

      end

!! ----------------------------------------------------------------------
!! subroutine: iao_print
!! The free-atom functions of every element in the output, a warning for
!! the approximate sets, and the start of the iao block of the results
!! file (closed by toiao).
!! arguments:
!!   nat0  (in)  number of atoms
!!   iz    (in)  (nat0) atomic numbers
!!   ncore (in)  (nat0) electrons of the ECP, -1 for a ghost atom
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine iao_print(nat0,iz,ncore)
      use elements_mod, only: element_symbol
      use output_mod, only: print_value
      use iao_mod, only: lblock
      use json_mod
      implicit none
      integer, intent(in) :: nat0,iz(nat0),ncore(nat0)
      character(len=2) :: sym(nat0)
      character(len=8) :: cset(nat0)
      character(len=200) :: cae,cpp,capp
      integer :: nc(nat0),i,j,n

      n=0
      cae=' '
      cpp=' '
      capp=' '
      do i=1,nat0
        if(ncore(i).lt.0) cycle
        do j=1,n
          if(sym(j).eq.element_symbol(iz(i)).and.
     +      nc(j).eq.ncore(i)) exit
        end do
        if(j.le.n) cycle
        n=n+1
        sym(n)=element_symbol(iz(i))
        nc(n)=ncore(i)
        if(ncore(i).eq.0) then
          cset(n)='MINAO'
          cae=trim(cae)//', '//trim(adjustl(sym(n)))
        else
          cset(n)='MINAO-PP'
          cpp=trim(cpp)//', '//trim(adjustl(sym(n)))
          if(iz(i).eq.37.or.iz(i).eq.38.or.iz(i).eq.55.or.iz(i).eq.56)
     +      capp=trim(capp)//', '//trim(adjustl(sym(n)))
        end if
      end do

      if(len_trim(cae).gt.0) call print_value('Free atoms, MINAO',
     +  trim(cae(3:)))
      if(len_trim(cpp).gt.0) call print_value(
     +  'Free atoms with an ECP, MINAO-PP',trim(cpp(3:)))
      if(len_trim(capp).gt.0) write(*,'(2x,a,a,a)') 'WARNING: the '//
     +  'free-atom functions of ',trim(capp(3:)),' are approximate '//
     +  '(from dhf-TZVPP)'

      if(lblock) return
      call json_begin_object('iao')
      call json_vector('elements',sym,n)
      call json_vector('free_atom_sets',cset,n)
      call json_vector('ecp_core_electrons',nc,n)

      end
