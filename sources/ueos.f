!! ----------------------------------------------------------------------
!! GEOS (generalized effective oxidation states) and EFFAO-U: effective
!! fragment orbitals of the paired and unpaired densities, and the
!! electron assignment across both.
!!   effao3d_u     -- EFOs of the paired and unpaired densities
!!   effaohilb_u   -- the same with Hilbert-space atoms
!!   ueos_analysis -- electron assignment, oxidation states, .fchk order
!! ----------------------------------------------------------------------

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: effao3d_u
!! Real-space EFOs of the paired and unpaired densities (unpaired: u =
!! n(2-n) per natural orbital, Takatsuka; paired: total minus unpaired),
!! one fragment at a time, as ueffao3d_frag does for alpha and beta.
!! Paired EFOs with a clearly negative net occupation (below
!! xminocc_neg; the paired density is a difference of densities) are
!! kept apart: reported, written to the .fchk file, left out of the
!! assignment. With GEOS (iueos=1) ueos_analysis then assigns the
!! electrons; with EFFAO-U only the EFOs are printed.
!! arguments:
!!   itotps (in)  number of grid points
!!   ndim   (in)  number of basis functions
!!   omp    (in)  (itotps) weight of each point for its own atom
!!   pcoord (in)  (itotps,3) coordinates of the points
!!   sat    (in)  (ndim,ndim,nat) atomic overlap matrices
!!   wp     (in)  (itotps) integration weights
!!   omp2   (in)  (itotps,nat) atomic weights of each point
!!   iueos  (in)  1: GEOS (assignment and .fchk); 0: EFFAO-U
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine effao3d_u(itotps,ndim,omp,pcoord,sat,wp,omp2,iueos)

      use basis_set
      use ao_matrices
      use integration_grid
      use effao_mod, only: p0,p0net,p0gro,ip0
      use input_options_mod, only: inegefos,inegcubthr,iaimint
      use output_mod, only: print_value
      use json_mod

      implicit real*8(a-h,o-z)
      include 'parameter.h'

      integer,intent(in) :: itotps,ndim

      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /frlist/ifrlist(maxat,maxfrag),nfrlist(maxfrag),icufr,jfrlist(maxat)
      common /ovpop/op(maxat,maxat),bo(maxat,maxat),di(maxat,maxat),totq
      common /qat/qat(maxat,2),qsat(maxat,2)
      common /iops/iopt(200)
      common /loba2/occup(nmax,2),iorbat(nmax,2),lorb(2),confi0

      dimension pcoord(itotps,3),omp(itotps),omp2(itotps,nat),wp(itotps)
      dimension sat(ndim,ndim,nat)

      allocatable :: Pno(:,:),Uno(:,:)
      allocatable :: S0(:,:),Sm(:,:),Splus(:,:),c0(:,:),pp0(:,:)
      allocatable :: scr(:),s0all(:),wnet(:)
      allocatable :: iup0(:,:),up0net(:,:,:),up0gro(:,:,:),up0coef(:,:,:,:)
      allocatable :: up0fit(:,:,:)
      character*20 ckey,cspace
      character*60 cname
      character*12 cshort
      allocatable :: poolcoef(:,:,:)
      allocatable :: ineg_frg(:),xneg_net(:,:),xneg_gro(:,:),cneg(:,:,:)
      allocatable :: xneg_fit(:,:)
      allocatable :: up0raw(:,:,:,:),cnegraw(:,:,:),poolraw(:,:,:)
      logical efo_unweighted
      allocatable :: Sinv(:,:),cprojfrag(:,:),xfitfrag(:)
      allocatable :: p0sav(:,:),occsav(:,:)
      allocatable :: occn(:),fitp(:)
      character(len=30) :: ctype

      icube = iopt(13)

!! EFO occupation cutoff for the net-population sum below !!
      xminocc=1.0d-4

!! independent threshold for significant negative net occupation, paired !!
!! channel only (icase=1): Pno-Uno is a difference of two PSD matrices,   !!
!! not itself PSD, so genuine negative eigenvalues are possible after the !!
!! congruence transform below. Uno alone (icase=2) is PSD and never       !!
!! triggers this. Hand-tuned for now, expect per-system adjustment.       !!
      xminocc_neg=-0.025d0

      call efo_section_header(0,xminocc)

!! build the total (Pno) and Takatsuka unpaired (Uno) density matrices,  !!
!! in the AO basis, from the natural orbitals already in ao_matrices.    !!
      nnorb=0
      do ii=1,igr
        if(occ_no(ii,ii).ge.thresh) nnorb=nnorb+1
      end do
      call print_value('Natural orbitals',nnorb)

      ALLOCATE(Pno(igr,igr),Uno(igr,igr))
      do mu=1,igr
        do nu=1,igr
          xx=ZERO
          xx2=ZERO
          do ii=1,nnorb
            xx=xx+occ_no(ii,ii)*c_no(mu,ii)*c_no(nu,ii)
            xx2=xx2+occ_no(ii,ii)*(TWO-occ_no(ii,ii))*c_no(mu,ii)*c_no(nu,ii)
          end do
          Pno(mu,nu)=xx
          Uno(mu,nu)=xx2
        end do
      end do

      ALLOCATE(scr(itotps),wnet(itotps))
      ALLOCATE(S0(igr,igr),s0all(igr),Sm(igr,igr),Splus(igr,igr))
      ALLOCATE(c0(igr,igr),pp0(igr,igr),occn(igr),fitp(igr))
      if(iueos.eq.1) ALLOCATE(iup0(2,icufr),up0net(2,igr,icufr),up0gro(2,igr,icufr),
     +  up0coef(igr,igr,2,icufr),poolcoef(igr,igr,2),up0fit(2,igr,icufr))
      if(iueos.eq.1) ALLOCATE(ineg_frg(icufr),xneg_net(igr,icufr),xneg_gro(igr,icufr),
     +  cneg(igr,igr,icufr),xneg_fit(igr,icufr))
!! the same EFOs before the fragment weight, for the unweighted .fchk !!
      if(iueos.eq.1) ALLOCATE(up0raw(igr,igr,2,icufr),
     +  cnegraw(igr,igr,icufr),poolraw(igr,igr,2))

!! S^-1 for reproject_efos_ao, built once for all fragments/channels !!
      if(iueos.eq.1) then
        ALLOCATE(Sinv(igr,igr),cprojfrag(igr,igr),xfitfrag(igr))
        call build_Sinv(igr,Sinv)
      end if

!! EFFAO-U writes its EFOs to an "effao" block (GEOS: ueos_analysis) !!
      if(iueos.eq.0) then
        call atomic_definition_names(ckey,cname,cshort,cspace)
        call json_begin_object('effao')
        call json_value('scheme',trim(ckey))
      end if

!! icase=1: paired density (total-unpaired). icase=2: unpaired density. !!
      do icase=1,2
        if(icase.eq.1) then
          call print_box('PAIRED DENSITY')
        else if(icase.eq.2) then
          call print_box('UNPAIRED DENSITY')
        end if

!! per-fragment loop kept serial on purpose: icufr can be small on a    !!
!! large system -- the O(igr^2)/O(igr^3) work inside each iteration is  !!
!! threaded instead, same lesson already applied throughout effao.f.    !!
        do iicenter=1,icufr

!! AIMALL-INT, no grid: sharp basins (w_F^2 = w_F), so the net overlap !!
!! of the fragment is the sum of its S^A                               !!
          if(iaimint.eq.1) then
            S0=ZERO
            do icenter=1,nfrlist(iicenter)
              S0=S0+sat(:,:,ifrlist(icenter,iicenter))
            end do
          else
!! W_A (fragment iicenter's total becke/tfvc weight at each grid point) !!
          scr=ZERO
          do ifut=1,itotps
            do icenter=1,nfrlist(iicenter)
              scr(ifut)=scr(ifut)+omp2(ifut,ifrlist(icenter,iicenter))
            end do
          end do

!! net AO overlap block (S0), integrated over every grid point of the !!
!! molecule                                                          !!
          do ifut=1,itotps
            wnet(ifut)=wp(ifut)*scr(ifut)*scr(ifut)*omp(ifut)
          end do
          call weighted_overlap(itotps,itotps,pcoord,wnet,igr,S0)
          end if
          call build_Smp(igr,S0,Sm,Splus,0)

!! select the paired or unpaired AO density for this icase !!
          do ii=1,igr
            do jj=1,igr
              if(icase.eq.1) pp0(ii,jj)=Pno(ii,jj)-Uno(ii,jj)
              if(icase.eq.2) pp0(ii,jj)=Uno(ii,jj)
            end do
          end do

          call to_lowdin_basis(igr,Splus,pp0)
          call diagonalize(igr,igr,pp0,c0,0)
          call to_AO_basis(igr,igr,Sm,c0)

!! keep EFOs above xminocc; pp0's diagonal is already sorted decreasing  !!
!! imaxo starts at 0 so a channel with no EFO above threshold (e.g. the  !!
!! unpaired channel on a restricted wavefunction, where Uno is ~0 for    !!
!! integer NO occupations) correctly ends up with imaxo=0 instead of     !!
!! carrying over a stale value from the previous fragment/icase.         !!
          imaxo=0
          do ii=1,igr
            if(pp0(ii,ii).lt.xminocc) exit
            imaxo=ii
          end do

!! significant-negative-occupation EFOs, paired channel only: pp0's       !!
!! diagonal is sorted decreasing, so these sit as a contiguous block at   !!
!! the tail, past index imaxo.                                           !!
          ineg=0
          if(iueos.eq.1.and.icase.eq.1) then
            jj=igr
            do while(jj.gt.imaxo.and.pp0(jj,jj).le.xminocc_neg)
              ineg=ineg+1
              jj=jj-1
            end do
          end if

!! net occupation of the kept EFOs (xmaxo) and of all of them         !!
!! (xnetall, negative paired EFOs included); Tr(D S^F) of this channel's !!
!! density (xgroall): the differences are what the cutoff leaves out    !!
          xmaxo=ZERO
          do ii=1,imaxo
            xmaxo=xmaxo+pp0(ii,ii)
          end do
          xnetall=ZERO
          do ii=1,igr
            xnetall=xnetall+pp0(ii,ii)
          end do
          xgroall=ZERO
          do icenter=1,nfrlist(iicenter)
            jcenter=ifrlist(icenter,iicenter)
            do jj=1,igr
              do kk=1,igr
                if(icase.eq.1) xx=Pno(kk,jj)-Uno(kk,jj)
                if(icase.eq.2) xx=Uno(kk,jj)
                xgroall=xgroall+xx*sat(jj,kk,jcenter)
              end do
            end do
          end do

!! gross occupation of each EFO via sat, scaled by its net occupation.  !!
!! parallel over ii: independent per EFO, writes only s0all(ii); xx0 is !!
!! a genuine REDUCTION. c0/sat/pp0 shared, read-only.                   !!
          xx0=ZERO
!$OMP PARALLEL DO PRIVATE(ii,icenter,jcenter,jj,kk,xx,xxx) REDUCTION(+:xx0)
          do ii=1,imaxo
            xxx=ZERO
            do icenter=1,nfrlist(iicenter)
              jcenter=ifrlist(icenter,iicenter)
              xx=ZERO
              do jj=1,igr
                do kk=1,igr
                  xx=xx+c0(kk,ii)*sat(kk,jj,jcenter)*c0(jj,ii)
                end do
              end do
              xxx=xxx+xx
            end do
            xxx=xxx*pp0(ii,ii)
            s0all(ii)=xxx
            xx0=xx0+xxx
          end do
!$OMP END PARALLEL DO

!! gross occupation of the significant-negative-occupation EFOs found     !!
!! above (paired channel only) -- same sat contraction as the positive    !!
!! EFOs, kept in its own loop since these live at the opposite end of     !!
!! pp0's sorted diagonal and are never mixed into imaxo/s0all/xx0/the     !!
!! oxidation-state assignment (see ueos_analysis).                        !!
          if(ineg.gt.0) then
!! gross occupations stay on the raw c0; only the .fchk copy (cneg) is   !!
!! projected, and cnegraw keeps the raw c0 for the unweighted .fchk.     !!
!! parallel over ii: each EFO writes only its own column of the xneg_*,  !!
!! cneg and cnegraw arrays; c0/sat/pp0/cprojfrag shared, read-only.      !!
            if(iaimint.eq.0) then
              call reproject_efos_ao(igr,itotps,pcoord,wp,omp,scr,Sinv,
     +          c0,igr-ineg+1,igr,cprojfrag,xfitfrag)
            else
              cprojfrag(:,igr-ineg+1:igr)=c0(:,igr-ineg+1:igr)
              xfitfrag(1:ineg)=ZERO
            end if
!$OMP PARALLEL DO PRIVATE(ii,iorb,icenter,jcenter,jj,kk,xx,xxx)
            do ii=1,ineg
              iorb=igr-ineg+ii
              xxx=ZERO
              do icenter=1,nfrlist(iicenter)
                jcenter=ifrlist(icenter,iicenter)
                xx=ZERO
                do jj=1,igr
                  do kk=1,igr
                    xx=xx+c0(kk,iorb)*sat(kk,jj,jcenter)*c0(jj,iorb)
                  end do
                end do
                xxx=xxx+xx
              end do
              xxx=xxx*pp0(iorb,iorb)
              xneg_gro(ii,iicenter)=xxx
              xneg_net(ii,iicenter)=pp0(iorb,iorb)
              xneg_fit(ii,iicenter)=xfitfrag(ii)
              do kk=1,igr
                cneg(kk,ii,iicenter)=cprojfrag(kk,iorb)
                cnegraw(kk,ii,iicenter)=c0(kk,iorb)
              end do
            end do
!$OMP END PARALLEL DO
          end if
          if(iueos.eq.1.and.icase.eq.1) ineg_frg(iicenter)=ineg

!! store for cube generation (raw c0 -- cubegen_new applies the fragment !!
!! weight itself) and, with GEOS, for ueos_analysis (projected, for the  !!
!! .fchk); Fit (%) = 100*(1-xfit), per EFO                               !!
          if(iueos.eq.1.and.imaxo.gt.0) then
            if(iaimint.eq.0) then
              call reproject_efos_ao(igr,itotps,pcoord,wp,omp,scr,Sinv,
     +          c0,1,imaxo,cprojfrag,xfitfrag)
            else
              cprojfrag(:,1:imaxo)=c0(:,1:imaxo)
              xfitfrag(1:imaxo)=ZERO
            end if
            do mu=1,imaxo
              fitp(mu)=100.0d0*(1.0d0-xfitfrag(mu))
            end do
          end if
          do mu=1,imaxo
            occn(mu)=pp0(mu,mu)
          end do
          if(iicenter.gt.1) write(*,'(a)') ''
          call print_efo_block('Fragment',iicenter,imaxo,xmaxo,occn,
     +      .true.,xx0,s0all,iueos.eq.1.and.iaimint.eq.0,fitp,
     +      xnetall-xmaxo,xgroall-xx0)
          do kk=1,imaxo
            do mu=1,igr
              p0(mu,kk)=c0(mu,kk)
            end do
            p0net(kk,iicenter)=pp0(kk,kk)
            p0gro(kk,iicenter)=s0all(kk)
            if(iueos.eq.1) then
              up0net(icase,kk,iicenter)=pp0(kk,kk)
              up0gro(icase,kk,iicenter)=s0all(kk)
              up0fit(icase,kk,iicenter)=fitp(kk)
              do mu=1,igr
                up0coef(mu,kk,icase,iicenter)=cprojfrag(mu,kk)
                up0raw(mu,kk,icase,iicenter)=c0(mu,kk)
              end do
            end if
          end do
          ip0(iicenter)=imaxo
          if(iueos.eq.1) iup0(icase,iicenter)=imaxo

!! optional: write a cube file for this fragment's paired/unpaired EFOs !!
          if(icase.eq.1) iicase=3
          if(icase.eq.2) iicase=4
          if(icube.eq.1) call cubegen_new(iicenter,iicase)

!! # CUBE NEG_EFOS: paired EFOs with net occ. <= -inegcubthr/1000, own   !!
!! selection independent of xminocc_neg (report/.fchk set), numbered     !!
!! from the most negative. Staged into p0's leading columns from the raw !!
!! c0 (cubegen_new applies the fragment weight itself), borrowed slots   !!
!! restored after.                                                       !!
          inegc=0
          if(icube.eq.1.and.inegefos.eq.1.and.icase.eq.1) then
            xnegthr=-REAL(inegcubthr)/1000.0d0
            jj=igr
            do while(jj.gt.imaxo.and.pp0(jj,jj).le.xnegthr)
              inegc=inegc+1
              jj=jj-1
            end do
          end if
          if(inegc.gt.0) then
            ALLOCATE(p0sav(igr,inegc),occsav(inegc,2))
            do ii=1,inegc
              iorb=igr-ii+1
              do mu=1,igr
                p0sav(mu,ii)=p0(mu,ii)
                p0(mu,ii)=c0(mu,iorb)
              end do
              occsav(ii,1)=p0net(ii,iicenter)
              occsav(ii,2)=p0gro(ii,iicenter)
!! gross occupation: same sat contraction as the report's xneg_gro       !!
              xxx=ZERO
              do icenter=1,nfrlist(iicenter)
                jcenter=ifrlist(icenter,iicenter)
                do jj=1,igr
                  do kk=1,igr
                    xxx=xxx+c0(kk,iorb)*sat(kk,jj,jcenter)*c0(jj,iorb)
                  end do
                end do
              end do
              p0net(ii,iicenter)=pp0(iorb,iorb)
              p0gro(ii,iicenter)=xxx*pp0(iorb,iorb)
            end do
            ip0(iicenter)=inegc
            call cubegen_new(iicenter,5)
            do ii=1,inegc
              do mu=1,igr
                p0(mu,ii)=p0sav(mu,ii)
              end do
              p0net(ii,iicenter)=occsav(ii,1)
              p0gro(ii,iicenter)=occsav(ii,2)
            end do
            ip0(iicenter)=imaxo
            DEALLOCATE(p0sav,occsav)
          end if
        end do
        if(iueos.eq.0) call json_efo_channel(icase+2,.true.,.false.)
      end do
      if(iueos.eq.0) call json_end()

!! electron/oxidation-state assignment across both channels together,   !!
!! using gross populations                                              !!
      if(iueos.eq.1) then
        call ueos_analysis(iup0,up0gro,up0coef,poolcoef,
     +    ineg_frg,xneg_net,xneg_gro,cneg,xminocc_neg,xneg_fit,
     +    up0net,up0fit,up0raw,cnegraw,poolraw)

!! pooled paired/unpaired EFOs as fake Alpha/Beta MOs in a .fchk (paired !!
!! -> Alpha, unpaired -> Beta), printed by default. The unpaired channel !!
!! of a restricted single determinant is empty (lorb(2)=0, one channel); !!
!! a ROHF/ROKS or restricted correlated wavefunction populates it.       !!
        ctype="-GEOS-EFOs"
        if(iaimint.eq.0) call efo_fchk_write(poolcoef(:,:,1),
     +    poolcoef(:,:,2),lorb(2).gt.0,ctype)

!! the same EFOs before the multiplication by the fragment weight,     !!
!! exact in the basis: w_F times each of them is its cube file         !!
        if(efo_unweighted()) then
          ctype="-GEOS-EFOs-unweighted"
          call efo_fchk_write(poolraw(:,:,1),poolraw(:,:,2),
     +      lorb(2).gt.0,ctype)
        end if
      end if

      DEALLOCATE(S0,Splus,Sm)
      DEALLOCATE(scr,c0,pp0,s0all,occn,fitp)
      DEALLOCATE(Pno,Uno)
      if(iueos.eq.1) then
        DEALLOCATE(iup0,up0net,up0gro,up0coef,poolcoef,up0fit)
        DEALLOCATE(ineg_frg,xneg_net,xneg_gro,cneg,xneg_fit)
        DEALLOCATE(up0raw,cnegraw,poolraw)
        DEALLOCATE(Sinv,cprojfrag,xfitfrag)
      end if

      end

!! ****** !!

!! ----------------------------------------------------------------------
!! subroutine: effaohilb_u
!! EFOs of the paired and unpaired densities with Hilbert-space atoms:
!! for each fragment, the block of each density on its functions,
!! diagonalized. With P the density in an orthogonal basis (Lowdin,
!! Davidson-Lowdin, NAO, IAO), unpaired U = 2P - PP (Takatsuka) and
!! paired P - U. There net = gross. IAO atoms of an open shell: P is the
!! sum of both spins, each in its own IAOs, so U is not exact (the output
!! gives the exact number of unpaired electrons too), and the EFOs are
!! drawn with the alpha IAOs.
!! Mulliken: the block on the basis functions, orthogonalized within the
!! fragment, U = 2P - PSP. The gross occupation of EFO i, coefficients c,
!! is c^T S_FF (DS)_FF c, its Mulliken gross population: net plus half
!! of the overlap population with the other fragments. The sum over the
!! EFOs is the Mulliken population of the fragment.
!! Cutoffs, negative paired EFOs, cube files and assignment: as effao3d_u.
!! arguments:
!!   iueos  (in)  1: GEOS (assignment and .fchk); 0: EFFAO-U
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine effaohilb_u(iueos)

      use basis_set, only: s
      use ao_matrices, only: p,pa,pb
      use effao_mod, only: p0,p0net,p0gro,ip0
      use input_options_mod, only: inegefos,inegcubthr,imulli
      use output_mod, only: print_value
      use json_mod

      implicit real*8(a-h,o-z)
      include 'parameter.h'

      integer,intent(in) :: iueos

      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /frlist/ifrlist(maxat,maxfrag),nfrlist(maxfrag),icufr,jfrlist(maxat)
      common /iops/iopt(200)
      common /loba2/occup(nmax,2),iorbat(nmax,2),lorb(2),confi0

      dimension iao_frag(nmax)
      allocatable :: dens(:,:,:),dgro(:,:,:),splus(:,:),sm(:,:)
      allocatable :: ps(:,:),scr(:,:),dfrag(:,:),vec(:,:),sfrag(:,:)
      allocatable :: sfm(:,:),sfp(:,:),wgro(:,:),coef(:,:)
      allocatable :: occn(:),occg(:),fitp(:)
      integer, allocatable :: idx(:)
      allocatable :: iup0(:,:),up0net(:,:,:),up0gro(:,:,:),up0coef(:,:,:,:)
      allocatable :: up0fit(:,:,:),poolcoef(:,:,:),poolraw(:,:,:)
      allocatable :: ineg_frg(:),xneg_net(:,:),xneg_gro(:,:),cneg(:,:,:)
      allocatable :: xneg_fit(:,:)
      logical lmull
      character*20 ckey,cspace
      character*60 cname
      character*12 cshort
      character(len=30) :: ctype

      icube=iopt(13)
      lmull=imulli.eq.1

!! the cutoffs of effao3d_u !!
      xminocc=1.0d-4
      xminocc_neg=-0.025d0

      call efo_section_header(0,xminocc)
      call hilbert_fragments(iao_frag)

      ALLOCATE(dens(igr,igr,2),splus(igr,igr),sm(igr,igr))
      ALLOCATE(ps(igr,igr),scr(igr,igr))

!! PS, for the exact number of unpaired electrons 2 Tr(PS) - Tr(PSPS) !!
      call dgemm('N','N',igr,igr,igr,1.0d0,p,igr,s,igr,0.0d0,ps,igr)
      xelec=ZERO
      xunp=ZERO
      do i=1,igr
        xelec=xelec+ps(i,i)
        xunp=xunp+TWO*ps(i,i)
        do j=1,igr
          xunp=xunp-ps(i,j)*ps(j,i)
        end do
      end do

!! paired (1) and unpaired (2) densities: AO basis for Mulliken, else in !!
!! the orthogonal basis                                                 !!
      if(lmull) then
        dens(:,:,1)=p
        call dgemm('N','N',igr,igr,igr,1.0d0,ps,igr,p,igr,0.0d0,scr,igr)
      else
        call hilbert_basis(1,splus,sm)
        if(imulli.eq.6.and.kop.ne.0) then
          dens(:,:,1)=pa
          call to_lowdin_basis(igr,splus,dens(1,1,1))
          call hilbert_basis(2,splus,scr)
          dens(:,:,2)=pb
          call to_lowdin_basis(igr,splus,dens(1,1,2))
          dens(:,:,1)=dens(:,:,1)+dens(:,:,2)
        else
          dens(:,:,1)=p
          call to_lowdin_basis(igr,splus,dens(1,1,1))
        end if
        call dgemm('N','N',igr,igr,igr,1.0d0,dens,igr,dens,igr,0.0d0,
     +    scr,igr)
      end if
      do i=1,igr
        do j=1,igr
          xx=dens(j,i,1)
          dens(j,i,2)=TWO*xx-scr(j,i)
          dens(j,i,1)=scr(j,i)-xx
        end do
      end do

!! Mulliken: DS of each density, for the gross occupations !!
      if(lmull) then
        ALLOCATE(dgro(igr,igr,2))
        do icase=1,2
          call dgemm('N','N',igr,igr,igr,1.0d0,dens(1,1,icase),igr,s,igr,
     +      0.0d0,dgro(1,1,icase),igr)
        end do
      end if

      if(iueos.eq.1) then
        ALLOCATE(iup0(2,icufr),up0net(2,igr,icufr),up0gro(2,igr,icufr),
     +    up0coef(igr,igr,2,icufr),poolcoef(igr,igr,2),
     +    up0fit(2,igr,icufr),poolraw(igr,igr,2))
        ALLOCATE(ineg_frg(icufr),xneg_net(igr,icufr),
     +    xneg_gro(igr,icufr),cneg(igr,igr,icufr),xneg_fit(igr,icufr))
!! the EFOs are exact in the basis set: no fit !!
        up0fit=100.0d0
        xneg_fit=ZERO
        ineg_frg=0
      else
        call atomic_definition_names(ckey,cname,cshort,cspace)
        call json_begin_object('effao')
        call json_value('scheme',trim(ckey))
      end if

      xsumall=ZERO
      do icase=1,2
        if(icase.eq.1) call print_box('PAIRED DENSITY')
        if(icase.eq.2) call print_box('UNPAIRED DENSITY')
        xsum=ZERO

        do ifrag=1,icufr

!! functions of the fragment !!
          ALLOCATE(idx(igr))
          m=0
          do mu=1,igr
            if(iao_frag(mu).eq.ifrag) then
              m=m+1
              idx(m)=mu
            end if
          end do
          ALLOCATE(dfrag(m,m),vec(m,m),coef(igr,m))
          ALLOCATE(occn(m),occg(m),fitp(m))
          do j=1,m
            do i=1,m
              dfrag(i,j)=dens(idx(i),idx(j),icase)
            end do
          end do

!! a fragment of ghost atoms can have no function (m=0): no EFOs !!
          coef=ZERO
          if(lmull.and.m.gt.0) then
            ALLOCATE(sfrag(m,m),sfm(m,m),sfp(m,m),wgro(m,m))
            do j=1,m
              do i=1,m
                sfrag(i,j)=s(idx(i),idx(j))
                vec(i,j)=dgro(idx(i),idx(j),icase)
              end do
            end do
            call dgemm('N','N',m,m,m,1.0d0,sfrag,m,vec,m,0.0d0,wgro,m)
            call build_Smp(m,sfrag,sfm,sfp,0)
            call to_lowdin_basis(m,sfp,dfrag)
            call diagonalize(m,m,dfrag,vec,0)
            call to_AO_basis(m,m,sfm,vec)
            do k=1,m
              xx=ZERO
              do j=1,m
                do i=1,m
                  xx=xx+vec(i,k)*wgro(i,j)*vec(j,k)
                end do
              end do
              occg(k)=xx
              do i=1,m
                coef(idx(i),k)=vec(i,k)
              end do
            end do
            DEALLOCATE(sfrag,sfm,sfp,wgro)
          else if(m.gt.0) then
            call diagonalize(m,m,dfrag,vec,0)
            do k=1,m
              occg(k)=dfrag(k,k)
              do i=1,m
                do mu=1,igr
                  coef(mu,k)=coef(mu,k)+sm(mu,idx(i))*vec(i,k)
                end do
              end do
            end do
          end if
          do k=1,m
            occn(k)=dfrag(k,k)
          end do

!! kept EFOs (net occupations in decreasing order), and the clearly    !!
!! negative ones of the paired density, last in the list                !!
          imaxo=0
          do k=1,m
            if(occn(k).lt.xminocc) exit
            imaxo=k
          end do
          ineg=0
          if(icase.eq.1) then
            do k=m,imaxo+1,-1
              if(occn(k).gt.xminocc_neg) exit
              ineg=ineg+1
            end do
          end if

          xnetall=ZERO
          xgroall=ZERO
          do i=1,m
            xnetall=xnetall+occn(i)
            if(lmull) xgroall=xgroall+dgro(idx(i),idx(i),icase)
          end do
          if(.not.lmull) xgroall=xnetall
          xsum=xsum+xgroall
          xmaxo=ZERO
          xgro=ZERO
          do k=1,imaxo
            xmaxo=xmaxo+occn(k)
            xgro=xgro+occg(k)
          end do

          if(ifrag.gt.1) write(*,'(a)') ''
          call print_efo_block('Fragment',ifrag,imaxo,xmaxo,occn,lmull,
     +      xgro,occg,.false.,fitp,xnetall-xmaxo,xgroall-xgro)

          do k=1,imaxo
            p0(1:igr,k)=coef(:,k)
            p0net(k,ifrag)=occn(k)
            p0gro(k,ifrag)=occg(k)
            if(iueos.eq.1) then
              up0net(icase,k,ifrag)=occn(k)
              up0gro(icase,k,ifrag)=occg(k)
              up0coef(:,k,icase,ifrag)=coef(:,k)
            end if
          end do
          ip0(ifrag)=imaxo
          if(iueos.eq.1) then
            iup0(icase,ifrag)=imaxo
            if(icase.eq.1) ineg_frg(ifrag)=ineg
            do ii=1,ineg
              k=m-ineg+ii
              xneg_net(ii,ifrag)=occn(k)
              xneg_gro(ii,ifrag)=occg(k)
              cneg(:,ii,ifrag)=coef(:,k)
            end do
          end if

          if(icube.eq.1) call cubegen_new(ifrag,icase+2)

!! # CUBE NEG_EFOS: paired EFOs with net occ. <= -inegcubthr/1000, from !!
!! the most negative, staged in the first columns of p0 for the call    !!
          inegc=0
          if(icube.eq.1.and.inegefos.eq.1.and.icase.eq.1) then
            xnegthr=-REAL(inegcubthr)/1000.0d0
            do k=m,imaxo+1,-1
              if(occn(k).gt.xnegthr) exit
              inegc=inegc+1
            end do
          end if
          if(inegc.gt.0) then
            do ii=1,inegc
              k=m-ii+1
              p0(1:igr,ii)=coef(:,k)
              p0net(ii,ifrag)=occn(k)
              p0gro(ii,ifrag)=occg(k)
            end do
            ip0(ifrag)=inegc
            call cubegen_new(ifrag,5)
            do k=1,min(inegc,imaxo)
              p0(1:igr,k)=coef(:,k)
              p0net(k,ifrag)=occn(k)
              p0gro(k,ifrag)=occg(k)
            end do
            ip0(ifrag)=imaxo
          end if

          DEALLOCATE(idx,dfrag,vec,coef,occn,occg,fitp)
        end do
        xsumall=xsumall+xsum
        if(iueos.eq.0) call json_efo_channel(icase+2,lmull,.false.)
      end do
      if(iueos.eq.0) call json_end()

!! sums over the fragments, against the exact values of the density !!
      write(*,'(a)') ''
      call print_value('Electrons, density',xelec,5)
      call print_value('Electrons, sum of the fragments',xsumall,5)
      call print_value('Unpaired electrons, density',xunp,5)
      call print_value('Unpaired electrons, sum of fragments',xsum,5)
      if(imulli.eq.6.and.kop.ne.0.and.abs(xsum-xunp).ge.5.0d-6) then
        write(*,'(2x,a)') 'The sum of the unpaired electrons is not '//
     +    'exact: alpha and beta have different IAOs'
      end if

      if(iueos.eq.1) then
        call ueos_analysis(iup0,up0gro,up0coef,poolcoef,
     +    ineg_frg,xneg_net,xneg_gro,cneg,xminocc_neg,xneg_fit,
     +    up0net,up0fit,up0coef,cneg,poolraw)

!! paired EFOs as Alpha and unpaired ones as Beta orbitals, as effao3d_u !!
        ctype="-GEOS-EFOs"
        call efo_fchk_write(poolcoef(:,:,1),poolcoef(:,:,2),
     +    lorb(2).gt.0,ctype)
      end if

      end

!! ****** !!

!! ----------------------------------------------------------------------
!! subroutine: ueos_analysis
!! GEOS electron assignment: pools the paired and unpaired EFOs of all
!! fragments, sorted by gross occupation; starts from every electron
!! paired (except the |Na-Nb| unpaired ones) and moves one pair at a
!! time to the two most occupied unpaired EFOs while that lowers the
!! occupation distance d_occ between occupations and assigned electrons
!! (and Delta d_occ to the runner-up); prints both channels, the oxidation
!! states and R, and orders the EFOs (negative paired ones last) for
!! the .fchk file.
!! arguments:
!!   iup0     (in)   (2,icufr) EFOs kept per channel and fragment
!!   up0gro   (in)   (2,igr,icufr) their gross occupations
!!   up0coef  (in)   (igr,igr,2,icufr) their coefficients (reprojected)
!!   poolcoef (out)  (igr,igr,2) pooled coefficients, .fchk order
!!   ineg_frg (in)   (icufr) negative paired EFOs of each fragment
!!   xneg_net, xneg_gro (in)  (igr,icufr) their net, gross occupations
!!   cneg     (in)   (igr,igr,icufr) their coefficients
!!   xminocc_neg (in)  net occupation below which a paired EFO is negative
!!   xneg_fit (in)   (igr,icufr) fit fraction of each negative EFO
!!   up0net   (in)   (2,igr,icufr) net occupations of the kept EFOs
!!   up0fit   (in)   (2,igr,icufr) fit (%) of the kept EFOs
!!   up0raw   (in)   (igr,igr,2,icufr) the kept EFOs before the fragment
!!                   weight (exact in the basis)
!!   cnegraw  (in)   (igr,igr,icufr) the same for the negative ones
!!   poolraw  (out)  (igr,igr,2) both pooled as poolcoef, for the
!!                   unweighted .fchk
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine ueos_analysis(iup0,up0gro,up0coef,poolcoef,
     +  ineg_frg,xneg_net,xneg_gro,cneg,xminocc_neg,xneg_fit,
     +  up0net,up0fit,up0raw,cnegraw,poolraw)

      use output_mod, only: print_value
      use json_mod
      use input_options_mod, only: xthresh,iaimint,imulli
      implicit real*8(a-h,o-z)
      include 'parameter.h'

      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)
      common /filename/name0
      common /frlist/ifrlist(maxat,maxfrag),nfrlist(maxfrag),icufr,jfrlist(maxat)
      common /loba/ oxi(maxat),errsav(maxat),elec(maxat),effpop(maxat)
      common /loba2/occup(nmax,2),iorbat(nmax,2),lorb(2),confi0

      dimension iup0(2,icufr),up0gro(2,igr,icufr)
      dimension up0coef(igr,igr,2,icufr),poolcoef(igr,igr,2)
      dimension iorbslot(nmax,2)
      dimension ineg_frg(icufr),xneg_net(igr,icufr),xneg_gro(igr,icufr)
      dimension cneg(igr,igr,icufr),xneg_fit(igr,icufr)
      dimension up0net(2,igr,icufr),up0fit(2,igr,icufr)
      dimension up0raw(igr,igr,2,icufr),cnegraw(igr,igr,icufr)
      dimension poolraw(igr,igr,2)
      logical efo_unweighted
      character*240 name0
      character*300 cfile
      character*8 cspin,cblk
      character*20 ckey,cspace
      character*60 cname
      character*12 cshort
      integer, allocatable :: ifr(:),icol(:)
      real*8, allocatable :: xn(:),xf(:),xg(:),xe(:)
      logical, allocatable :: lcol(:),lok(:)
      logical lfit,lgross

      allocatable :: tmp_occup(:)
      integer, allocatable :: tmp_iorbat(:),tmp_iorbslot(:)
      allocatable :: elec2(:,:),elec_id(:,:)
      allocatable :: tmp_elec_id(:,:)
      allocatable :: elec_frg_count(:,:)
      dimension xlo(maxfrag),xfu(maxfrag),ilo(maxfrag),ifu(maxfrag)
      dimension jlo(maxfrag),jfu(maxfrag)
      dimension nlo(maxfrag),ncount(maxfrag)
      dimension npool(2)
      allocatable :: xnegnet_pool(:),xneggro_pool(:),neg_frg(:),neg_slot(:)
      character*60 cval

!! the fit of the .fchk orbitals exists in real space only (not with    !!
!! AIMALL-INT), the gross occupations also with Mulliken atoms           !!
      lfit=imulli.eq.0.and.iaimint.eq.0
      lgross=imulli.le.1

!! pool every fragment's EFOs into one list per channel (1=paired,      !!
!! 2=unpaired); iorbslot keeps each pooled slot's local (within-        !!
!! fragment) EFO index, needed below to fetch its coefficient vector.   !!
      do icase=1,2
        iorb=0
        do ii=1,icufr
          do kk=1,iup0(icase,ii)
            iorb=iorb+1
            occup(iorb,icase)=up0gro(icase,kk,ii)
            iorbat(iorb,icase)=ii
            iorbslot(iorb,icase)=kk
          end do
        end do
        lorb(icase)=iorb
      end do
      call atomic_definition_names(ckey,cname,cshort,cspace)
      call json_begin_object('geos')
      call json_value('scheme',trim(ckey))
      call print_box('GEOS ELECTRON ASSIGNMENT')
      call print_value('EFOs in the assignment',lorb(1)+lorb(2))

!! sort each channel's pooled EFOs by decreasing occupation, keeping    !!
!! iorbat/iorbslot aligned so each slot still knows its source fragment !!
!! and local EFO index.                                                 !!
      do icase=1,2
        ALLOCATE(tmp_occup(lorb(icase)))
        ALLOCATE(tmp_iorbat(lorb(icase)))
        ALLOCATE(tmp_iorbslot(lorb(icase)))
        do ii=1,lorb(icase)
          tmp_occup(ii)=occup(ii,icase)
          tmp_iorbat(ii)=iorbat(ii,icase)
          tmp_iorbslot(ii)=iorbslot(ii,icase)
        end do

        do ii=1,lorb(icase)-1
          do jj=ii+1,lorb(icase)
!! occupations equal within 1.0d-8 (symmetry-equivalent fragments, whose !!
!! grid integrals differ in the last digits) are a tie and are not       !!
!! swapped, so the order is the same on every machine                    !!
            if(tmp_occup(ii).lt.tmp_occup(jj)-1.0d-8) then
              tmp_swap=tmp_occup(ii)
              tmp_occup(ii)=tmp_occup(jj)
              tmp_occup(jj)=tmp_swap

              itmp_swap=tmp_iorbat(ii)
              tmp_iorbat(ii)=tmp_iorbat(jj)
              tmp_iorbat(jj)=itmp_swap

              itmp_swap=tmp_iorbslot(ii)
              tmp_iorbslot(ii)=tmp_iorbslot(jj)
              tmp_iorbslot(jj)=itmp_swap
            end if
          end do
        end do

        do ii=1,lorb(icase)
          occup(ii,icase)=tmp_occup(ii)
          iorbat(ii,icase)=tmp_iorbat(ii)
          iorbslot(ii,icase)=tmp_iorbslot(ii)
        end do
        DEALLOCATE(tmp_occup,tmp_iorbat,tmp_iorbslot)
      end do

!! pool every fragment's significant-negative-occupation paired EFOs      !!
!! (effao3d_u) into one flat list, then sort by decreasing net occupation !!
!! (least-negative first, most-negative last) -- independent of the       !!
!! positive-channel pooling above, and never fed into occup/iorbat/lorb   !!
!! or the electron-assignment logic below.                                !!
      nneg=0
      do ifrg=1,icufr
        nneg=nneg+ineg_frg(ifrg)
      end do

      if(nneg.gt.0) then
        ALLOCATE(xnegnet_pool(nneg),xneggro_pool(nneg),neg_frg(nneg),neg_slot(nneg))
        iorb=0
        do ifrg=1,icufr
          do kk=1,ineg_frg(ifrg)
            iorb=iorb+1
            xnegnet_pool(iorb)=xneg_net(kk,ifrg)
            xneggro_pool(iorb)=xneg_gro(kk,ifrg)
            neg_frg(iorb)=ifrg
            neg_slot(iorb)=kk
          end do
        end do

        do ii=1,nneg-1
          do jj=ii+1,nneg
            if(xnegnet_pool(ii).lt.xnegnet_pool(jj)-1.0d-8) then
              tmp_swap=xnegnet_pool(ii)
              xnegnet_pool(ii)=xnegnet_pool(jj)
              xnegnet_pool(jj)=tmp_swap

              tmp_swap=xneggro_pool(ii)
              xneggro_pool(ii)=xneggro_pool(jj)
              xneggro_pool(jj)=tmp_swap

              itmp_swap=neg_frg(ii)
              neg_frg(ii)=neg_frg(jj)
              neg_frg(jj)=itmp_swap

              itmp_swap=neg_slot(ii)
              neg_slot(ii)=neg_slot(jj)
              neg_slot(jj)=itmp_swap
            end if
          end do
        end do

        write(*,'(2x,a,i0,a,f7.4,a)') 'WARNING: ',nneg,' paired '//
     +    'EFO(s) with net occupation below ',xminocc_neg,
     +    ' left out of the assignment'
        write(*,'(a)') ''
!! no fit !!
        if(.not.lfit) then
          write(*,'(2x,a)') 'Frag.  Net occ.  Gross occ.'
          write(*,'(2x,a)') repeat('-',27)
          do ii=1,nneg
            write(*,'(2x,i5,f10.4,f12.4)') neg_frg(ii),
     +        xnegnet_pool(ii),xneggro_pool(ii)
          end do
          write(*,'(2x,a)') repeat('-',27)
        else
        write(*,'(2x,a)') 'Frag.  Net occ.  Gross occ.        Fit (%)'
        write(*,'(2x,a)') repeat('-',42)
        do ii=1,nneg
          write(*,'(2x,i5,f10.4,f12.4,f15.2)') neg_frg(ii),
     +      xnegnet_pool(ii),xneggro_pool(ii),
     +      100.0d0*(1.0d0-xneg_fit(neg_slot(ii),neg_frg(ii)))
        end do
        write(*,'(2x,a)') repeat('-',42)
        end if
      end if

!! pooled coefficient matrix per channel, in the sorted order above,    !!
!! zero-padded. The .fchk file holds one orbital per independent basis  !!
!! function (nindep, fewer than igr with linear dependencies), so the   !!
!! paired channel keeps the last nneg of those slots for the negative   !!
!! EFOs pooled above, after the positive ones that fit before them.     !!
      nindep=nindep_fchk(igr)
      poolcoef=ZERO
      poolraw=ZERO
      do icase=1,2
        nwin=nindep
        if(icase.eq.1) nwin=nindep-nneg
        do jj=1,MIN(lorb(icase),nwin)
          ii=iorbat(jj,icase)
          kk=iorbslot(jj,icase)
          do mu=1,igr
            poolcoef(mu,jj,icase)=up0coef(mu,kk,icase,ii)
            poolraw(mu,jj,icase)=up0raw(mu,kk,icase,ii)
          end do
        end do
      end do

      if(nneg.gt.0) then
        do jj=1,nneg
          ii=neg_frg(jj)
          kk=neg_slot(jj)
          do mu=1,igr
            poolcoef(mu,nindep-nneg+jj,1)=cneg(mu,kk,ii)
            poolraw(mu,nindep-nneg+jj,1)=cnegraw(mu,kk,ii)
          end do
        end do
      end if

!! ideal-occupation matrix, sized to the larger of the two EFO counts   !!
!! and to the electrons: every pair, and every electron when the pairs   !!
!! move to the unpaired density, two at a time                           !!
      ilorb=MAX(lorb(1),lorb(2),nalf+nb+2)
      ALLOCATE(elec_id(ilorb,2))
      ALLOCATE(elec2(ilorb,2))
      elec_id=ZERO

!! the slots after the last EFO of a channel have no occupation !!
      elec2=ZERO
      do icase=1,2
        elec2(1:lorb(icase),icase)=occup(1:lorb(icase),icase)
      end do

!! patch the paired channel's tail slots with the negative EFOs' gross    !!
!! occupation, matching where poolcoef placed their coefficients above -- !!
!! purely cosmetic, feeds the .fchk writers' fake orbital energies        !!
!! (print.f, occup(:,1)) with zero changes needed there. Done only after  !!
!! elec2 has already captured the real (unpatched) values above, so the   !!
!! electron-assignment logic below never sees these EFOs.                 !!
      if(nneg.gt.0) then
        do jj=lorb(1)+1,nindep-nneg
          occup(jj,1)=ZERO
        end do
        do jj=1,nneg
          occup(nindep-nneg+jj,1)=xneggro_pool(jj)
        end do
      end if

!! ideal assignment: nunp electrons forced unpaired (|nalf-nb|), the    !!
!! rest as electron pairs                                               !!
      nnn=nalf+nb
      nunp=abs(nalf-nb)
      if(nunp.ne.0) then
        do ii=1,nunp
          elec_id(ii,2)=ONE
          nnn=nnn-1
        end do
      end if

      npair=nnn/2
      do ii=1,npair
        elec_id(ii,1)=TWO
        nnn=nnn-2
      end do
      write(*,'(a)') ''
      write(cval,'(i0,a,i0,a)') npair,' electron pairs, ',nunp,
     +  ' unpaired electrons'
      call print_value('Ideal assignment',trim(cval))

!! d_occ: occupation distance (Euclidean, no 1/N) between the actual    !!
!! pooled occupations and this ideal assignment. An electron in a slot  !!
!! past the channel's last EFO (no EFO there, e.g. the empty unpaired   !!
!! density of a closed shell) counts as occupation zero.                !!
      xdocc=ZERO
      do icase=1,2
        do ii=1,ilorb
          xx1=-elec_id(ii,icase)
          if(ii.le.lorb(icase)) xx1=elec2(ii,icase)-elec_id(ii,icase)
          xdocc=xdocc+xx1*xx1
        end do
      end do
      xdocc=dsqrt(xdocc)
      call print_value('d_occ of the ideal assignment',xdocc,5)

!! iteratively move the least-occupied paired electron pair to the two  !!
!! most-occupied unpaired slots, keeping the move only while it lowers  !!
!! d_occ. code stops at the first move that doesn't help.               !!
      ALLOCATE(tmp_elec_id(ilorb,2))
      tmp_elec_id=elec_id
      if(npair.gt.0) then
        write(*,'(a)') ''
        write(*,'(2x,a)') 'Pairs moved to the unpaired density '//
     +    '(kept while d_occ decreases):'
        write(*,'(2x,a)') 'Try  Frag.  Paired  Frag.  Unpaired  '//
     +    'Frag.  Unpaired    d_occ  Result'
        write(*,'(2x,a)') repeat('-',71)
      end if
!! runner-up: the neighbouring assignment, one pair more or less split, !!
!! i.e. the lower of d_occ before the last accepted move and d_occ of   !!
!! the rejected try. Undefined (negative) while no move was tried.      !!
      xrunner=-ONE
      itry=0
      do while(npair.gt.0)
        tmp_elec_id(npair,1)=ZERO
        tmp_elec_id(nunp+1,2)=ONE
        tmp_elec_id(nunp+2,2)=ONE

        xdocc2=ZERO
        do icase=1,2
          do ii=1,ilorb
            xx1=-tmp_elec_id(ii,icase)
            if(ii.le.lorb(icase)) xx1=elec2(ii,icase)-tmp_elec_id(ii,icase)
            xdocc2=xdocc2+xx1*xx1
          end do
        end do
        xdocc2=dsqrt(xdocc2)

        itry=itry+1
        if((xdocc2-xdocc).lt.ZERO) then
          write(*,100) itry,iorbat(npair,1),elec2(npair,1),
     +      iorbat(nunp+1,2),elec2(nunp+1,2),iorbat(nunp+2,2),
     +      elec2(nunp+2,2),xdocc2,'accepted'
          elec_id=tmp_elec_id
          xrunner=xdocc
          xdocc=xdocc2
        else
          write(*,100) itry,iorbat(npair,1),elec2(npair,1),
     +      iorbat(nunp+1,2),elec2(nunp+1,2),iorbat(nunp+2,2),
     +      elec2(nunp+2,2),xdocc2,'rejected'
          if(xrunner.lt.ZERO.or.xdocc2.lt.xrunner) xrunner=xdocc2
          go to 69
        end if

        nunp=nunp+2
        npair=npair-1
      end do
69    continue
      if(itry.gt.0) write(*,'(2x,a)') repeat('-',71)
      call print_value('d_occ of the electron assignment',xdocc,5)
      if(xrunner.ge.ZERO) then
        call print_value('Delta d_occ (runner-up)',xrunner-xdocc,5)
      else
        call print_value('Delta d_occ (runner-up)',repeat(' ',13)//'-')
      end if
      DEALLOCATE(tmp_elec_id)
      if(npair.gt.lorb(1).or.nunp.gt.lorb(2)) then
        write(*,'(a)') ''
        write(*,'(2x,a,i0,a,i0,a)') 'GEOS: ',npair,' pairs and ',nunp,
     +    ' unpaired electrons to assign,'
        write(*,'(2x,a,i0,a,i0,a)') 'with only ',lorb(1),' paired and ',
     +    lorb(2),' unpaired EFOs above the occupation threshold'
        call apost_stop(' Fewer EFOs than electrons in GEOS')
      end if

!! electrons assigned to each fragment, split by paired/unpaired for    !!
!! the per-channel EOS analysis below                                   !!
      ALLOCATE(elec_frg_count(icufr,2))
      elec=ZERO
      elec_frg_count=ZERO
      do icase=1,2
        do ii=1,lorb(icase)
          if(elec_id(ii,icase).gt.ZERO) then
            ifrg=iorbat(ii,icase)
            elec(ifrg)=elec(ifrg)+elec_id(ii,icase)
            elec_frg_count(ifrg,icase)=elec_frg_count(ifrg,icase)+elec_id(ii,icase)
          end if
        end do
      end do

!! the paired EFO count goes up to nindep so that the .fchk writers    !!
!! (print.f, called after this returns) reach the negative EFOs placed  !!
!! at the end; every use of lorb(1) in the assignment is done by now    !!
      npool(1)=lorb(1)
      npool(2)=lorb(2)
      if(nneg.gt.0) lorb(1)=MAX(lorb(1),nindep)

      do icase=1,2
        if(icase.eq.1) then
          call print_box('GEOS, PAIRED ELECTRONS')
        else if(icase.eq.2) then
          call print_box('GEOS, UNPAIRED ELECTRONS')
        end if

!! last occupied / first unoccupied EFO gross occupation per fragment, !!
!! as in effao.f's eos_analysis: with nn its occupied EFOs (pairs in    !!
!! the paired density) rounded up, the nn-th (xlo) and (nn+1)-th (xfu)  !!
!! of its EFOs in gross order, as met in the sorted pooled list; jlo/  !!
!! jfu: their rows in it                                                !!
        do ifrg=1,icufr
          if(icase.eq.1) then
            nn=INT(elec_frg_count(ifrg,icase))/2
            if(elec_frg_count(ifrg,icase)/TWO-nn.gt.thresh) nn=nn+1
          end if
          if(icase.eq.2) then
            nn=INT(elec_frg_count(ifrg,icase))
            if(elec_frg_count(ifrg,icase)-nn.gt.thresh) nn=nn+1
          end if
          nlo(ifrg)=nn
          ncount(ifrg)=0
          ilo(ifrg)=0
          ifu(ifrg)=0
          jlo(ifrg)=0
          jfu(ifrg)=0
          xlo(ifrg)=ZERO
          xfu(ifrg)=ZERO
        end do
        do ii=1,npool(icase)
          ifrg=iorbat(ii,icase)
          ncount(ifrg)=ncount(ifrg)+1
          if(ncount(ifrg).eq.nlo(ifrg)) then
            xlo(ifrg)=elec2(ii,icase)
            ilo(ifrg)=1
            jlo(ifrg)=ii
          else if(ncount(ifrg).eq.nlo(ifrg)+1) then
            xfu(ifrg)=elec2(ii,icase)
            ifu(ifrg)=1
            jfu(ifrg)=ii
          end if
        end do

        if(icase.eq.1) xlast=TWO
        if(icase.eq.2) xlast=ONE
        ilast=0
        do ifrg=1,icufr
          if(ilo(ifrg).eq.1) then
            if(xlo(ifrg).lt.xlast) then
              xlast=xlo(ifrg)
              ilast=ifrg
            end if
          end if
        end do
!! equivalent fragments (within 1.0d-8, as in the pooled sort) tie:    !!
!! ilast is the first of them, the same on every machine               !!
        if(ilast.gt.0) then
          do ifrg=icufr,1,-1
            if(ilo(ifrg).eq.1.and.xlo(ifrg).le.xlast+1.0d-8) ilast=ifrg
          end do
        end if

        xfirst=ZERO
        do ifrg=1,icufr
          if(ifrg.ne.ilast.and.ifu(ifrg).eq.1) then
            if(xfu(ifrg).gt.xfirst) xfirst=xfu(ifrg)
          end if
        end do

!! reliability index: paired occupations run 0-2 instead of 0-1, so the !!
!! gap is halved before the same +0.5 scaling used for unpaired/EOS.    !!
        if(icase.eq.1) confi=100.0*dmin1(1.0d0,(xlast-xfirst)/TWO+0.5d0)
        if(icase.eq.2) confi=100.0*dmin1(1.0d0,xlast-xfirst+0.5d0)
        call print_eos_frontier(icufr,elec_frg_count(1,icase),xlo,ilo,
     +    xfu,ifu,confi)
        if(icase.eq.1) then
          write(*,'(2x,a)') 'Paired occupations (0 to 2) are halved in R'
          confi0=confi
        end if

!! results file: this channel's R, frontier table and pooled EFOs, in  !!
!! the order of the .fchk orbitals of the channel (paired: Alpha,      !!
!! unpaired: Beta), with the electrons each one gets                   !!
        cspin='paired'
        if(icase.eq.2) cspin='unpaired'
        call json_begin_object(trim(cspin))
        call json_value('reliability_percent',confi)
        call json_index('reliability_percent','scalar','Reliability '//
     +    'index R, '//trim(cspin)//' ('//trim(cshort)//')','%',3,
     +    trim(cspin),.false.,' ')
        allocate(lok(icufr))
        call json_begin_object('frontier')
        call json_value('rows','fragment')
        call json_value('n_rows',icufr)
        call json_begin_array('columns')
        call json_column('last_occupied','Last occupied EFO',' ',3,
     +    .false.)
        call json_column('first_unoccupied','First unoccupied EFO',' ',
     +    3,.false.)
        call json_end()
        call json_begin_object('data')
        do ifrg=1,icufr
          lok(ifrg)=ilo(ifrg).eq.1
        end do
        call json_vector_or_null('last_occupied',xlo(1:icufr),lok,icufr)
        do ifrg=1,icufr
          lok(ifrg)=ifu(ifrg).eq.1
        end do
        call json_vector_or_null('first_unoccupied',xfu(1:icufr),lok,
     +    icufr)
        call json_end()
        call json_end()
        call json_index('frontier','table','GEOS frontier EFOs, '//
     +    trim(cspin)//' ('//trim(cshort)//')',' ',-1,trim(cspin),
     +    .false.,' ')
        deallocate(lok)
        call json_frontier_efos(icufr,jlo,xlo,jfu,xfu,ilast,xlast,
     +    xfirst,xthresh)
        n=npool(icase)
        nwin=nindep
        if(icase.eq.1) nwin=nindep-nneg
        allocate(ifr(n),icol(n),xn(n),xf(n),xg(n),xe(n),lcol(n))
        do ii=1,n
          ifr(ii)=iorbat(ii,icase)
          xn(ii)=up0net(icase,iorbslot(ii,icase),ifr(ii))
          xf(ii)=up0fit(icase,iorbslot(ii,icase),ifr(ii))
          xg(ii)=elec2(ii,icase)
          xe(ii)=elec_id(ii,icase)
          icol(ii)=ii
          lcol(ii)=ii.le.nwin
        end do
!! AIMALL-INT writes no EFO file: no .fchk block, no columns !!
        cblk='alpha'
        if(icase.eq.2) cblk='beta'
        if(iaimint.eq.1) cblk=' '
        call json_efo_table(n,ifr,xn,lgross,xg,lfit,xf,.true.,
     +    xe,icol,lcol,trim(cspin),trim(cblk))
        deallocate(ifr,icol,xn,xf,xg,xe,lcol)
        call json_end()
      end do

      zztot=ZERO
      do ifrg=1,icufr
        zzn=ZERO
        do jfrg=1,nfrlist(ifrg)
          zzn=zzn+zn(ifrlist(jfrg,ifrg))
        end do
        oxi(ifrg)=zzn-elec(ifrg)
        zztot=zztot+oxi(ifrg)
      end do

      confi2=dmin1(confi,confi0)
      call print_oxidation_states(icufr,oxi,zztot,.true.,confi2)
      call print_efo_files('-GEOS-EFOs')

!! results file: the negative paired EFOs (last orbitals of the Alpha  !!
!! block of the .fchk), per-fragment results, overall R, d_occ, file   !!
      allocate(ifr(nneg),icol(nneg),xn(nneg),xg(nneg),xf(nneg))
      do jj=1,nneg
        ifr(jj)=neg_frg(jj)
        xn(jj)=xnegnet_pool(jj)
        xg(jj)=xneggro_pool(jj)
        xf(jj)=100.0d0*(1.0d0-xneg_fit(neg_slot(jj),neg_frg(jj)))
        icol(jj)=nindep-nneg+jj
      end do
      call json_begin_object('negative_efos')
      call json_value('rows','orbital')
      call json_value('n_rows',nneg)
      if(iaimint.eq.0) call json_value('fchk_orbitals','alpha')
      call json_begin_array('columns')
      call json_column('fragments','Fragments',' ',0,.false.)
      call json_column('shares','Fragment shares',' ',5,.false.)
      call json_column('net','Net occupation',' ',4,.true.)
      call json_column('gross','Gross occupation',' ',4,.true.)
      if(lfit) call json_column('fit_percent','Fit','%',2,
     +  .false.)
      if(iaimint.eq.0) call json_column('fchk_column',
     +  'Column in the .fchk file',' ',0,.false.)
      call json_end()
      call json_begin_object('data')
      call json_begin_array('fragments')
      do jj=1,nneg
        call json_vector('',ifr(jj:jj),1)
      end do
      call json_end()
      call json_begin_array('shares')
      do jj=1,nneg
        call json_vector('',(/ONE/),1)
      end do
      call json_end()
      call json_vector('net',xn,nneg)
      call json_vector('gross',xg,nneg)
      if(lfit) call json_vector('fit_percent',xf,nneg)
      if(iaimint.eq.0) call json_vector('fchk_column',icol,nneg)
      call json_end()
      call json_end()
      call json_index('negative_efos','table','GEOS negative paired '//
     +  'EFOs ('//trim(cshort)//')',' ',-1,'paired',.false.,' ')
      deallocate(ifr,icol,xn,xg,xf)
      call json_begin_object('fragments')
      call json_vector('oxidation_states',oxi(1:icufr),icufr)
      call json_index('oxidation_states','fragment_vector',
     +  'GEOS oxidation states ('//trim(cshort)//')',' ',2,'total',
     +  .true.,' ')
      call json_vector('electrons_paired',elec_frg_count(1:icufr,1),
     +  icufr)
      call json_index('electrons_paired','fragment_vector',
     +  'GEOS electrons, paired ('//trim(cshort)//')',' ',2,'paired',
     +  .false.,' ')
      call json_vector('electrons_unpaired',elec_frg_count(1:icufr,2),
     +  icufr)
      call json_index('electrons_unpaired','fragment_vector',
     +  'GEOS electrons, unpaired ('//trim(cshort)//')',' ',2,
     +  'unpaired',.false.,' ')
      call json_end()
      call json_value('reliability_percent',confi2)
      call json_index('reliability_percent','scalar','Reliability '//
     +  'index R ('//trim(cshort)//')','%',3,'total',.false.,' ')
!! rmsd keeps its schema 1.0 meaning, d_occ/sqrt(N) !!
      call json_value('rmsd',xdocc/dsqrt(DBLE(nalf+nb)))
      call json_index('rmsd','scalar','RMSD of the GEOS electron '//
     +  'assignment ('//trim(cshort)//')',' ',5,' ',.false.,' ')
      call json_value('d_occ',xdocc)
      call json_index('d_occ','scalar','Occupation distance d_occ of '//
     +  'the GEOS electron assignment ('//trim(cshort)//')',' ',5,' ',
     +  .false.,' ')
!! delta_d_occ is null, and not in the index, when no move was tried !!
      if(xrunner.ge.ZERO) then
        call json_value('delta_d_occ',xrunner-xdocc)
        call json_index('delta_d_occ','scalar','Delta d_occ of the '//
     +    'GEOS electron assignment, runner-up ('//trim(cshort)//')',
     +    ' ',5,' ',.false.,' ')
      else
        call json_null('delta_d_occ')
      end if
!! AIMALL-INT: no EFO file (no grid) !!
      if(iaimint.eq.0) then
        cfile=trim(name0)//'-GEOS-EFOs.fchk'
        cfile=cfile(index(cfile,'/',back=.true.)+1:)
        call json_value('orbital_file',trim(cfile))
        call json_value('orbital_file_id',json_run_id())
      end if
      if(efo_unweighted()) then
        cfile=trim(name0)//'-GEOS-EFOs-unweighted.fchk'
        cfile=cfile(index(cfile,'/',back=.true.)+1:)
        call json_value('orbital_file_unweighted',trim(cfile))
      end if
      call json_end()

      DEALLOCATE(elec_id,elec2,elec_frg_count)
      if(nneg.gt.0) DEALLOCATE(xnegnet_pool,xneggro_pool,neg_frg,neg_slot)

100   FORMAT(2x,i3,i7,f8.4,i7,f10.4,i7,f10.4,f9.5,2x,a)

      end

!! ***** !!