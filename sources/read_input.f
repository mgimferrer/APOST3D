!! ********************************************************************* !!
!! subroutine: read_input                                                !!
!! purpose: parses every '# METHOD'/section keyword from the .inp file   !!
!!   (unit 16, opened by the caller) into the flags in input_options_mod,!!
!!   plus a handful of already-COMMON quantities (icas, ibcp, aerf,      !!
!!   nrad22...). Also triggers the .fchk read (call input()) partway     !!
!!   through, once DENS is known -- same ordering as before extraction.  !!
!! arguments: none (unit 16/15 already open, all output via              !!
!!   input_options_mod + existing COMMON blocks)                         !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine read_input()

      use input_options_mod
      use output_mod, only: print_value
      use integration_grid, only: check_grid

      implicit real*8(a-h,o-z)
      character*40 cfldv
      include 'parameter.h'

      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /cas/icas,ncasel,ncasorb,nspinorb,norb,icisd,icass
      common /atlist/iatlist(maxat),icuat
      common /frlist/ifrlist(maxat,maxfrag),nfrlist(maxfrag),icufr,jfrlist(maxat)
      common /exchg/exch(maxat,maxat),xmix
      common /achi/achi(maxat,maxat),ibcp
      common /erf/aerf,ierf
      common /modgrid/nrad22,nang22,rr0022,phb12,phb22
      common /dm1opt/densthresh_dm1
      common /twoel/twoeltoler
      common /efield/field(4),edipole
      common /printout/iaccur
      common /iops/iopt(200)

      dimension navect(maxat),missat(maxat)
      logical fchk_is_qchem
      character*80 namedm,linedm

!! every input needs # METHOD !!
      call locate_block(16,"# METHOD",ii)
      if(ii.eq.0) then
        write(*,'(2x,a)') 'The input has no # METHOD block'
        call apost_stop(' # METHOD block not found')
      end if

!! renamed keywords and blocks (no blanks or hyphens inside a name):  !!
!! the old spellings stop instead of being ignored                    !!
      call renamed_block("# DFT-DM1","# DFTDM1")
      call renamed_block("# DFT-DM1 FUNCTIONAL","# DFTDM1_FUNCTIONAL")
      call renamed_block("# ATOM PAIRS DEFINITION",
     +  "# ATOM_PAIRS_DEFINITION")
      call renamed_block("# 2D PLOTS","# 2D_PLOTS")
      call renamed_keyword("# METHOD","DFT-DM1","DFTDM1")
      call renamed_keyword("# OSLO","FOLI TOLERANCE","FOLI_TOLERANCE")
      call renamed_keyword("# OSLO","BRANCH ITERATION","BRANCH_ITERATION")
      call renamed_keyword("# OSLO","PRINT NON-ORTHO","PRINT_NONORTHO")
      call renamed_keyword("# EDAIQA","eN pySCF","eN_pySCF")
      call renamed_keyword("# EDAIQA","Coul pySCF","Coul_pySCF")
      call renamed_keyword("# EDAIQA","NN pySCF","NN_pySCF")

!! choose density from fchk file !!
      call readint("# METHOD","DENS",ndens0,1,1)
      iopt(9) = ndens0
!! DM 1/2 replace the density by the 1-RDM file: the results file says !!
!! so from input()                                                     !!
      call readint("# METHOD","DM",icorr,0,1)
      if(icorr.lt.0.or.icorr.gt.2) then
        write(*,'(2x,a)') 'DM takes the value 1 (1-RDM) or 2 (1- and'//
     +    ' 2-RDMs), e.g. DM 2'
        call apost_stop('Wrong DM value in # METHOD')
      end if
!! FULLPRECISION (forced by POLAR) also sets the decimals of the SCF    !!
!! energy that input() prints                                          !!
      call readchar("# METHOD","FULLPRECISION",iaccur)
!! nonlinear optical properties (POLAR) !!
      call readchar("# METHOD","POLAR",ipolar )
      if(ipolar.eq.1) then
        iaccur=1
      end if

!! processing fchk file !!
      call input()

      idoint=0

!! look for options !!
      call readchar("# METHOD","ALLPOINTS",iallpo)

!! output detail: VERBOSE 0 (default) or 1; a bare VERBOSE stops !!
      call readchar("# METHOD","VERBOSE",ii)
      call readint("# METHOD","VERBOSE",iverbose,-1,1)
      if(ii.eq.0) iverbose=0
      if(iverbose.ne.0.and.iverbose.ne.1) then
        write(*,'(2x,a)') 'VERBOSE takes the value 0 (default) or 1,'//
     +    ' e.g. VERBOSE 1'
        call apost_stop(' Wrong VERBOSE value in # METHOD')
      end if

!! atoms in molecules: exactly one atomic definition !!
      call check_one_atomic_definition()
      call readchar("# METHOD","MULLIKEN",imulli)
      call readchar("# METHOD","MULLI",ii)
      if(ii.eq.1) imulli=1
      call readchar("# METHOD","LOWDIN",ilow)
      if(ilow.eq.1) imulli=2
      call readchar("# METHOD","LOWDIN-DAVIDSON",ilow)
      if(ilow.eq.1) imulli=3
      call readchar("# METHOD","NAO-BASIS",ilow)
      if(ilow.eq.1) imulli=4
      call readchar("# METHOD","LOWDIN-W",ilow)
      if(ilow.eq.1) imulli=5
      call readchar("# METHOD","IAO",ilow)
      if(ilow.eq.1) imulli=6
      call readchar("# METHOD","IAO-REVISED",iiaorev)
      if(iiaorev.eq.1) imulli=6
      call readchar("# METHOD","HIRSH",ihirsh)
      call readchar("# METHOD","HIRSH-IT",ihirsh0)
      if(ihirsh0.eq.1) ihirsh=2
      call readchar("# METHOD","BECKE-RHO",ibcp)
      call readchar("# METHOD","NEWBEC",inewbec)
      call readchar("# METHOD","TFVC",itfvc)
!! TFVCALL: TFVC with the ECP core densities in the search of the borders !!
      call readchar("# METHOD","TFVCALL",itfvcall)
      if(itfvcall.eq.1) itfvc=1
      if(itfvc.eq.1) then
        ibcp=1
        inewbec=1
        istiff=4
      end if
      call readint("# METHOD","STIFFNESS",istiff,4,1)
      call readchar("# METHOD","WMATRAD",iradmat)
      call readchar("# METHOD","RMATRAD",iradmat0)
      if(iradmat0.eq.1) iradmat=2

      call readchar("# METHOD","ERF_PROF",ierf)
      call readreal("# METHOD","ERF_PROF",aerf,6.266d0,1)
      if(ierf.eq.1)  istiff=0

!! QTAIM (basin grids, qtaim.f) !!
      call readchar("# METHOD","QTAIM",iqtaim)
!! QTAIM atoms read from the .int files of AIMAll (aimint.f) !!
      call readchar("# METHOD","AIMALL-INT",iaimint)
      if(iaimint.eq.1) iqtaim=1
!! plain Becke atoms (fixed empirical radii) only on request !!
      call readchar("# METHOD","BECKE",ibecke)

!! no atomic definition at all: the TFVC flags, with a warning (itfvcdef) !!
      itfvcdef=0
      if(imulli.eq.0.and.ihirsh.eq.0.and.ibcp.eq.0.and.inewbec.eq.0
     +   .and.itfvc.eq.0.and.iqtaim.eq.0.and.ibecke.eq.0) then
        itfvc=1
        ibcp=1
        inewbec=1
        itfvcdef=1
        write(*,'(2x,a)') 'WARNING: no atomic definition in # METHOD, '//
     +    'TFVC used; add TFVC or the scheme you want'
      end if

!! miscellaneous options !!
      call readchar("# METHOD","OPOP",iopop)
      call readchar("# METHOD","DOINT",idoint)
      call readchar("# METHOD","LAPLACIAN",ilaplacian)
      call readchar("# METHOD","ELCOUNT",ielcount)
      call readint("# METHOD","RHO_CALC_AT",iatdens,0,1)
      call readreal("# METHOD","RHO_CALC_RAD",Rmax,0.0d0,1) ! fixed: was 0 (integer), must be REAL*8
      call readchar("# METHOD","NOPOPU",inopop)

!! eff-AO-s and EOS !!
      call readchar("# METHOD","EFFAO",ieffao)
      call readchar("# METHOD","UEFFAO",idummy)
      if(idummy.eq.1) ieffao=2

!! effAOs, paired and unpaired only !!
      call readchar("# METHOD","EFFAO-U",idummy)
      if(idummy.eq.1) ieffao=3

      call readint("# METHOD","EFF_THRESH",ieffthr,1,1)
      call readchar("# METHOD","CUBE",icube)
      inegefos=0
      inegcubthr=25
      if(icube.eq.1) then
        call locate_block(16,"# CUBE",ii)
        if(ii.eq.0) call apost_stop('Required section # CUBE not found in input file')
        call readint("# CUBE","MAX_OCC",jcubthr,1000,1)
        call readint("# CUBE","MIN_OCC",kcubthr,0,1)
        call readreal("# CUBE","SPACING",cubespacing,0.25d0,1)
        call readreal("# CUBE","PADDING",cubepadding,5.0d0,1)
        call readchar("# CUBE","NEG_EFOS",inegefos)
        if(inegefos.eq.1)
     +    call readint("# CUBE","NEG_EFOS",inegcubthr,25,1)
!! occupations x1000, never negative -- negative-occupation EFOs have    !!
!! their own NEG_EFOS keyword                                            !!
        if(jcubthr.lt.0.or.kcubthr.lt.0) then
          write(*,'(2x,a)') 'MAX_OCC/MIN_OCC must be >= 0 (occupation x 1000).'
          write(*,'(2x,a)') 'For negative-occupation EFOs use NEG_EFOS instead.'
          call apost_stop('')
        end if
        if(kcubthr.gt.jcubthr) call apost_stop('MIN_OCC cannot be larger than MAX_OCC')
        if(inegcubthr.lt.0) call apost_stop('NEG_EFOS value must be >= 0 (|occupation| x 1000)')
      end if

!! EOS (standard) !!
      call readchar("# METHOD","EOS",ieos)
      if(ieos.eq.1) then 
        iopop=1
        ieffao=2
        call readreal("# METHOD","EOS_THRESH",xthresh,2.5d-3,1)
      end if

!! GEOS: EOS from the paired and unpaired densities !!
      call readchar("# METHOD","GEOS",iueos)
      if(iueos.eq.1) then
        iopop=1
        ieffao=3
!! with both EOS and GEOS in # METHOD, GEOS is done !!
        ieos=0
        call readreal("# METHOD","EOS_THRESH",xthresh,2.5d-3,1)
      end if

!! OS from centroids !!
      call readchar("# METHOD","OS-CENTROID",ieoscent)

!! OS from localized orbitals (LOBA) !!
      call readchar("# METHOD","LOBA",iloba)

!! local spin and methods for correlated WFs !!
      call readchar("# METHOD","SPIN",ispin)
      if(icorr.eq.2) ispin=1

!! energy decomposition options !!
      call readchar("# METHOD","ENPART",ienpart )
      if(ienpart.eq.1) then
        call locate_block(16,"# ENPART",ii)
        if(ii.eq.0) then
          write(*,'(2x,a)') 'ENPART needs a # ENPART block'
          call apost_stop(' # ENPART block not found')
        end if
        xmix=ZERO
        id_xcfunc=0
        id_xfunc=0
        id_cfunc=0
        call readchar("# ENPART","LIBRARY",ilib)
        call enpart_functional_keyword(ikwfunc,idkxc,idkx,idkc)
!! one way of decomposing: the reads below take the first they find  !!
!! (LIBRARY, HF, a functional keyword, CASSCF/CISD) and ignore the rest !!
        call readchar("# ENPART","HF",ii)
        nsel=ilib+ikwfunc+ii
        call readchar("# ENPART","CASSCF",ii)
        nsel=nsel+ii
        call readchar("# ENPART","CISD",ii)
        nsel=nsel+ii
        if(nsel.gt.1) then
          write(*,'(2x,a)') 'Give one of HF, a functional keyword, '//
     +      'LIBRARY, CASSCF or CISD in # ENPART'
          call apost_stop('MORE THAN ONE METHOD IN # ENPART. REVISE inp')
        end if
        if(ilib.eq.1) then
          call readint("# ENPART","EXC_FUNCTIONAL",id_xcfunc,0,1)
          call readint("# ENPART","EX_FUNCTIONAL",id_xfunc,0,1)
          call readint("# ENPART","EC_FUNCTIONAL",id_cfunc,0,1)
          id_func=id_xfunc+id_cfunc+id_xcfunc
          if (id_func.eq.0) call apost_stop('FUNCTIONAL ID NOT FOUND IN INPUT FILE')
!! xc (enpart_dft.f) and func_info_print's xmix assume one or the other. !!
          if(id_xcfunc.ne.0.and.(id_xfunc.ne.0.or.id_cfunc.ne.0)) then
            write(*,'(2x,a)') 'Give either EXC_FUNCTIONAL alone, or EX_FUNCTIONAL and/or'
            write(*,'(2x,a)') 'EC_FUNCTIONAL -- not both kinds together.'
            call apost_stop('EXC_FUNCTIONAL COMBINED WITH EX/EC_FUNCTIONAL. REVISE inp')
          end if
!! specific keywords for functionals !!
        else
          call readchar("# ENPART","HF",ihf)
          if(ihf.eq.1) then
            id_xfunc=-1
            xmix=1.0d0
            goto 233
          end if
!! predefined functionals (SVWN, BLYP, B3LYP, PBE0, ...), table in      !!
!! enpart_functional_keyword                                            !!
          if(ikwfunc.eq.1) then
            id_xcfunc=idkxc
            id_xfunc=idkx
            id_cfunc=idkc
            go to 233
          end if

!! specific keywords for correlated methods -- use CORRELATION to        !!
!! decompose both X and C, default is decompose XC                       !!
          call readchar("# ENPART","CASSCF",icas)
          call readchar("# ENPART","CISD",icisd)
          call readchar("# ENPART","CORRELATION",iecorr)
          if(icas.eq.0. and.icisd.eq.0) then
            call apost_stop("NO DFT/HF/CASSCF/CISD SELECTED FOR ENPART. REVISE inp")
          end if
233       continue
        end if 

!! extra options !!
        call readint("# ENPART","THREBOD",ithrebod,50,1) !! bond order 0.005; below 1 sets it to zero !!
        call readchar("# ENPART","EXACT",iexact)
        call readchar("# ENPART","HOMO",ihomo)
        call readchar("# ENPART","DEKIN",idek)
        call readchar("# ENPART","IONIC",iionic)
        call readreal("# ENPART","TWOELTOLER",twoeltoler,0.25d0,1)
!! exploration of the meta-GGA pair tau, see tauboden (enpart_dft.f) !!
        call readint("# ENPART","TAU_BODEN",itauboden,1,1)
        if(itauboden.lt.1.or.itauboden.gt.3)
     +    call apost_stop("TAU_BODEN MUST BE 1, 2 OR 3. REVISE inp")
        call readchar("# ENPART","ANALYTIC",ianalytical)


!! end of ENPART options !!
      end if

!! DFT-DM1 approximate one-particle RDM1 for UHF/UKS-DFT. Runs alone   !!
!! (no ENPART needed), on the two-electron grid of # GRID (read_grid)   !!
      idftdm1=0
      id_func_dm1=0
      call readchar("# METHOD","DFTDM1",idftdm1)
      if(idftdm1.eq.1) then
!! DFT-DM1 needs a functional: its RDM1 is built from the local         !!
!! exchange-energy density of libxc, which HF doesn't have              !!
        call readchar("# DFTDM1_FUNCTIONAL","LIBRARY",ilib)
        if(ilib.eq.1) then
          call readint("# DFTDM1_FUNCTIONAL","EX_FUNCTIONAL",id_func_dm1,0,1)
        end if
        if(id_func_dm1.eq.0) call apost_stop("FUNCTIONAL ID NOT FOUND FOR DFT-DM1. REVISE inp")

!! density-threshold pruning for the double loop's O(itotps^2) grid-point !!
!! pairs, checked at the pair's midpoint R (dft_dm1.f's main loop)        !!
        call readreal("# DFTDM1","DENSTHRESH",densthresh_dm1,1.0d-8,1)

!! project the RDM1 onto the AO basis and diagonalize for natural-orbital !!
!! occupations -- opt-in, since this adds an O(igr^2) accumulation on     !!
!! top of every surviving grid-point pair (dft_dm1.f's own separate,      !!
!! unoptimized block, run only if requested)                              !!
        call readchar("# DFTDM1","NATORB",inatorb_dm1)
      end if

!! analyses read by earlier versions but not available in this one: a  !!
!! clear stop instead of an input summary that lists them as done        !!
      call unavailable_keyword("# METHOD","EDAIQA")
      call unavailable_keyword("# METHOD","TOPOLOGY")
      call unavailable_keyword("# METHOD","DAFH")
      call unavailable_keyword("# METHOD","SHANNON")
      call unavailable_keyword("# METHOD","WFN")
      call unavailable_keyword("# METHOD","READINT")

!! integration grids (# GRID, optional), once the analyses are known !!
      call read_grid(ienpart,idftdm1,iqtaim,ipolar)

!! a static field in the .fchk ends the WAVEFUNCTION SUMMARY !!
      call field_misc(ifield)
      if(ifield.eq.1) then
        write(cfldv,'(3f10.6)') field(2),field(3),field(4)
        call print_value('External electric field, x y z',
     +    trim(adjustl(cfldv)),'au')
      end if

!! do for restricted number of atoms !!
      idoat=0
      call readchar("# METHOD","DOATOMS",idoat)
      if(idoat.eq.1) then
        call locate_block(16,"# ATOMS",ii)
        if(ii.eq.0) call apost_stop('Required section not found in input file')
        read(16,*) icuat
        read(16,*) (iatlist(i),i=1,icuat)
      else
        icuat=nat
        do i=1,icuat
          iatlist(i)=i
        end do
      end if

!! do for fragments !!
      idofr=0
      call readchar("# METHOD","DOFRAGS",idofr)
      if(idofr.eq.1) then
        call locate_block(16,"# FRAGMENTS",ii)
        if(ii.eq.0) call apost_stop('Required section not found in input file')
!! every read checked: a short list would otherwise run on into the  !!
!! next line or end in a Fortran read error at the block's end         !!
        read(16,*,iostat=ios) icufr
        if(ios.ne.0) then
          write(*,'(2x,a)') '# FRAGMENTS: the first line must give '//
     +      'the number of fragments'
          call apost_stop('Incomplete # FRAGMENTS block')
        end if
        if(icufr.lt.1.or.icufr.gt.nat) then
          write(*,'(2x,a,i0,a,i0,a)') '# FRAGMENTS: ',icufr,
     +      ' fragments given, the molecule has ',nat,' atoms'
          call apost_stop(' Wrong number of fragments in # FRAGMENTS')
        end if
        do i=1,icufr
          read(16,*,iostat=ios) nfrlist(i)
          if(ios.ne.0) then
            write(*,'(2x,a,i0,a,i0)') '# FRAGMENTS: no number of '//
     +        'atoms for fragment ',i,' of ',icufr
            call apost_stop('Incomplete # FRAGMENTS block')
          end if
          if(nfrlist(i).eq.-1.and.i.ne.icufr) then
            write(*,'(2x,a,i0,a)') '# FRAGMENTS: -1 (all remaining '//
     +        'atoms) given for fragment ',i,
     +        ', only allowed for the last one'
            call apost_stop(' -1 only allowed for the last fragment in # FRAGMENTS')
          end if
          if(nfrlist(i).eq.-1) then
            do l=1,nat
              navect(l)=0
            end do
            do l=1,(icufr-1)
              do k=1,nfrlist(l)
                navect(ifrlist(k,l))=1
              end do
            end do
            k=0
            do l=1,nat
              if(navect(l).eq.0) then
                k=k+1
                ifrlist(k,icufr)=l
              end if
            end do
            nfrlist(icufr)=k
            if(k.eq.0) then
              write(*,'(2x,a)') '# FRAGMENTS: no atoms left for the '//
     +          'last fragment (-1)'
              call apost_stop(' Empty fragment in # FRAGMENTS')
            end if
          else
            if(nfrlist(i).lt.1.or.nfrlist(i).gt.nat) then
              write(*,'(2x,a,i0,a,i0,a)') '# FRAGMENTS: fragment ',i,
     +          ' has ',nfrlist(i),' atoms'
              call apost_stop(' Wrong number of atoms in # FRAGMENTS')
            end if
            read(16,*,iostat=ios) (ifrlist(k,i),k=1,nfrlist(i))
            if(ios.ne.0) then
              write(*,'(2x,a,i0,a,i0,a)') '# FRAGMENTS: fragment ',i,
     +          ' needs ',nfrlist(i),' atom numbers'
              call apost_stop('Incomplete # FRAGMENTS block')
            end if
            do k=1,nfrlist(i)
              if(ifrlist(k,i).lt.1.or.ifrlist(k,i).gt.nat) then
                write(*,'(2x,a,i0,a,i0,a,i0,a)') '# FRAGMENTS: atom ',
     +            ifrlist(k,i),' (fragment ',i,') does not exist, '//
     +            'the molecule has ',nat,' atoms'
                call apost_stop(' Atom out of range in # FRAGMENTS')
              end if
            end do
          end if
        end do

!! jfrlist tells which fragment a given atom belongs to (0: none) !!
        do i=1,nat
          jfrlist(i)=0
        end do
        do i=1,icufr
          do k=1,nfrlist(i)
            if(jfrlist(ifrlist(k,i)).eq.i) then
              write(*,'(2x,a,i0,a,i0)') '# FRAGMENTS: atom ',
     +          ifrlist(k,i),' is listed twice in fragment ',i
              call apost_stop(' Atom listed twice in # FRAGMENTS')
            else if(jfrlist(ifrlist(k,i)).ne.0) then
              write(*,'(2x,a,i0,a,i0,a,i0)') '# FRAGMENTS: atom ',
     +          ifrlist(k,i),' is in fragments ',jfrlist(ifrlist(k,i)),
     +          ' and ',i
              call apost_stop(' Atom in two fragments in # FRAGMENTS')
            end if
            jfrlist(ifrlist(k,i))=i
          end do
        end do
!! for compatibility !!
      else
        icufr=nat
        do i=1,icufr
          nfrlist(i)=1
          ifrlist(1,i)=i                
          jfrlist(i)=i                
        end do
      end if

!! reading DM1 and DM2 !!
      if(icorr.ne.0) then
        call locate_block(16,"# DM",ii)
        if(ii.eq.0) call apost_stop(" # DM section not found in input file ")

!! the file names come first (one line each, read as they are, so a     !!
!! name may hold any character); the format keywords only after them    !!
        read(16,'(a80)') namedm
        dmfile1=adjustl(namedm)
        dmfile2=' '
        if(icorr.eq.2) then
          read(16,'(a80)') namedm
          dmfile2=adjustl(namedm)
        end if
        ipyscf=0
        iorca=0
        ii=0
        do while(ii.eq.0)
          read(16,'(a80)',end=520) linedm
          call keyword_value(linedm,"pySCF",ipos)
          if(ipos.gt.0) ipyscf=1
          call keyword_value(linedm,"ORCA",ipos)
          if(ipos.gt.0) iorca=1
          if(index(linedm,"#").ne.0) ii=1
        end do
 520    continue
        call unavailable_keyword("# DM","DMRG")

        if(iorca.eq.1.or.ipyscf.eq.1) then
          open(11,file=dmfile1,status='OLD',iostat=ios)
        else
          open(11,file=dmfile1,FORM='UNFORMATTED',status='OLD',iostat=ios)
        end if
        if(ios.ne.0) then
          write(*,'(2x,a,a,a)') '# DM: file ',trim(dmfile1),' not found'
          call apost_stop(' # DM file not found')
        end if
        if(icorr.eq.2) then
          if(iorca.eq.1.or.ipyscf.eq.1) then
            open(12,file=dmfile2,status='OLD',iostat=ios)
          else
            open(12,file=dmfile2,FORM='UNFORMATTED',status='OLD',
     +        iostat=ios)
          end if
          if(ios.ne.0) then
            write(*,'(2x,a,a,a)') '# DM: file ',trim(dmfile2),' not found'
            call apost_stop(' # DM file not found')
          end if
        end if
      end if

!! OSLO options !!

      ioslo=0
      nbranch=0
      call readchar("# METHOD","OSLO",ioslo)
      if(ioslo.eq.1) then
        call locate_block(16,"# OSLO",ii)
        if(ii.eq.0) then
          write(*,'(2x,a)') 'OSLO needs a # OSLO block (it may be empty)'
          call apost_stop(' # OSLO block not found')
        end if

!! atoms of the fragment populations, when not those of # METHOD (0).   !!
!! Same codes as imulli                                                !!

        call check_one_oslo_scheme()
        ilow2=0
        call readchar("# OSLO","MULLI",ii)
        if(ii.eq.1) ilow2=1
        call readchar("# OSLO","MULLIKEN",ii)
        if(ii.eq.1) ilow2=1
        call readchar("# OSLO","LOWDIN",ii)
        if(ii.eq.1) ilow2=2
        call readchar("# OSLO","LOWDIN-DAVIDSON",ii)
        if(ii.eq.1) ilow2=3
        call readchar("# OSLO","NAO-BASIS",ii)
        if(ii.eq.1) ilow2=4
        call readchar("# OSLO","IAO",ii)
        if(ii.eq.1) ilow2=6
        call readchar("# OSLO","IAO-REVISED",iiaorev2)
        if(iiaorev2.eq.1) ilow2=6

!! extra options !!

        call readint("# OSLO","FOLI_TOLERANCE",ifolitol,3,1) !! FOLI value tolerance, for selection !!
!! at most 10: FOLI values within 1.0d-10 are equal anyway (oslo.f) !!
        if(ifolitol.lt.1.or.ifolitol.gt.10) then
          write(*,'(2x,a)') 'FOLI_TOLERANCE n sets the tolerance '//
     +      '10^-n, with n from 1 to 10, e.g. FOLI_TOLERANCE 3'
          call apost_stop('Wrong FOLI_TOLERANCE value in # OSLO')
        end if

!! branching: the iterations at which the next FOLI value is selected   !!
!! instead of the lowest one; a lone 0 means none                      !!
        call readintlist("# OSLO","BRANCH_ITERATION",maxbranch,
     +    nbranch(1),ibranchit(1,1))
        call readintlist("# OSLO","BRANCH_ALPHA",maxbranch,nbranch(2),
     +    ibranchit(1,2))
        call readintlist("# OSLO","BRANCH_BETA",maxbranch,nbranch(3),
     +    ibranchit(1,3))
        do k=1,3
          if(nbranch(k).eq.1.and.ibranchit(1,k).eq.0) nbranch(k)=0
          do i=1,nbranch(k)
            if(ibranchit(i,k).lt.1) then
              write(*,'(2x,a)') 'Branching iterations are numbered '//
     +          'from 1, as in the output'
              call apost_stop(' Wrong branching iteration in # OSLO')
            end if
          end do
        end do
        ioslofchk=1
        call readchar("# OSLO","PRINT_NONORTHO",ii) !! prints non-ortho OSLOs to an extra .fchk file !!
        if(ii.eq.1) ioslofchk=2
!! candidates with equal spreads rotated (not in the OSLO paper)        !!
        call readchar("# OSLO","ROTATE_EQUAL_SPREADS",ioslorot)

      end if

!! .fchk files from Q-Chem are recognized by their layout, for the      !!
!! summary only. The keyword QCHEM of older inputs does nothing.        !!
      iqchem=0
      if(fchk_is_qchem()) iqchem=1

!! end of OSLO options !!

!! fragments: required by the oxidation-state methods (EOS, GEOS, OSLO), !!
!! which together with ENPART also need every atom in a fragment; other  !!
!! analyses may leave atoms out on purpose, so only warn there           !!
      if((ieos.eq.1.or.iueos.eq.1.or.ioslo.eq.1).and.idofr.eq.0) then
        write(*,'(2x,a)') 'EOS, GEOS and OSLO need fragments: add '//
     +    'DOFRAGS to # METHOD and a # FRAGMENTS block'
        write(*,'(2x,a)') '(an atom can be a fragment on its own)'
        call apost_stop(' EOS, GEOS and OSLO need fragments (DOFRAGS)')
      end if
      if(idofr.eq.1) then
        nmiss=0
        do i=1,nat
          if(jfrlist(i).eq.0) then
            nmiss=nmiss+1
            missat(nmiss)=i
          end if
        end do
        if(nmiss.gt.0) then
          if(ieos.eq.1.or.iueos.eq.1.or.ioslo.eq.1.or.ienpart.eq.1) then
            write(*,'(2x,a,*(1x,i0))') '# FRAGMENTS: atoms in no '//
     +        'fragment:',(missat(i),i=1,nmiss)
            write(*,'(2x,a)') 'EOS, GEOS, OSLO and ENPART need every '//
     +        'atom in a fragment (-1 on the last one adds the rest)'
            call apost_stop(' Atoms missing in # FRAGMENTS')
          else
            write(*,'(2x,a,*(1x,i0))') 'WARNING: # FRAGMENTS leaves '//
     +        'out atoms',(missat(i),i=1,nmiss)
          end if
        end if
      end if

!! X-ray scattering factors !!
      call readchar("# METHOD","SCATT-FACT",iscattfact)

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: read_grid                                                 !!
!! purpose: reads the optional # GRID block: RADIAL/ANGULAR for the      !!
!!   one-electron grid of every real-space analysis (into nrad_in/       !!
!!   nang_in, 0 = the default of build_integration_grid; with QTAIM,     !!
!!   RADIAL = points per ray, even, at least 12), PRESET (grid_preset:   !!
!!   DEFAULT, LARGE or VERYLARGE, not for the analyses with a grid of    !!
!!   their own nor the atoms without one), BORDER LEGACY (iborder: the   !!
!!   borders of TFVC as up to 5.0, see khi), RADIAL_2E/                  !!
!!   ANGULAR_2E for the two-electron grid of ENPART and DFT-DM1          !!
!!   (/modgrid/). The two-electron rotation angles come from a table of  !!
!!   calibrated angular grids, or from the expert ROTATION_2E. Old       !!
!!   spellings (MOD-GRIDTWOEL, FINEGRID, phb1/phb2, rr00, THRESH2 and   !!
!!   THRESH_2E) stop.                                                    !!
!! arguments:                                                            !!
!!   ienpart, idftdm1 (in) -- analyses using the two-electron grid      !!
!!     (default 150 x 590)                                               !!
!!   iqtaim (in) -- QTAIM atoms (basin grid: PRESET, RADIAL per ray)     !!
!!   ipolar (in) -- POLAR, which keeps its own grid (no QUADRATURE)      !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine read_grid(ienpart,idftdm1,iqtaim,ipolar)
      use atomic_grids, only: radial_names
      use integration_grid, only: check_grid, nrad_in, nang_in,
     +  grid_preset, radial_quad, iprune, preset_column, preset_quad,
     +  preset_names, ipreset_in
      use input_options_mod, only: igrid2e, irot2e, imulli, iaimint,
     +  iborder
      implicit real*8(a-h,o-z)
      include 'parameter.h'
      integer, intent(in) :: ienpart, idftdm1, iqtaim, ipolar
      common /achi/achi(maxat,maxat),ibcp
      character linea*80, cword*12
      character ckey*20, cname*60, cshort*12, cspace*8
      common /modgrid/nrad22,nang22,rr0022,phb12,phb22

!! old spellings: the grid lived in the command line and in a # GRID     !!
!! block switched on by MOD-GRIDTWOEL, whose RADIAL/ANGULAR were the     !!
!! two-electron grid                                                     !!
      call removed_keyword("# ENPART","MOD-GRIDTWOEL",
     +  '# GRID is always read; RADIAL_2E/ANGULAR_2E set this grid')
      call removed_keyword("# DFTDM1","MOD-GRIDTWOEL",
     +  '# GRID is always read; RADIAL_2E/ANGULAR_2E set this grid')
      call removed_keyword("# EDAIQA","MOD-GRIDTWOEL",
     +  '# GRID is always read; RADIAL_2E/ANGULAR_2E set this grid')
      call removed_keyword("# METHOD","FINEGRID",
     +  'set ANGULAR 974 in # GRID')
      call removed_keyword("# GRID","phb1",
     +  'the angles are chosen with ANGULAR_2E (or ROTATION_2E a b)')
      call removed_keyword("# GRID","phb2",
     +  'the angles are chosen with ANGULAR_2E (or ROTATION_2E a b)')
      call renamed_keyword("# GRID","rr00","R0_2E")
      call removed_keyword("# GRID","THRESH2",
     +  'it had no effect')
      call removed_keyword("# GRID","THRESH_2E",
     +  'it had no effect')

!! the block is optional: look for it silently (the readers below print !!
!! "section not found" when it is missing)                               !!
      call find_block(16,"# GRID",igridblk)

!! one-electron grid !!
      nrad_in=0
      nang_in=0
      if(igridblk.eq.1) then
        call readint("# GRID","RADIAL",nrad_in,0,1)
        call readint("# GRID","ANGULAR",nang_in,0,1)
      end if
      if(nrad_in.ne.0.or.nang_in.ne.0) then
        nr=nrad_in
        na=nang_in
!! only the values given are checked here, any valid one for the other !!
        if(nr.eq.0) nr=40
        if(na.eq.0) na=146
        call check_grid(nr,na,"# GRID")
      end if
!! QTAIM: RADIAL is the number of points per ray, half inside the      !!
!! beta-sphere and half in the rest of the basin (at least 6 each)     !!
      if(iqtaim.eq.1.and.nrad_in.ne.0) then
        if(mod(nrad_in,2).ne.0.or.nrad_in.lt.12) then
          write(*,'(2x,a,i0,a)') '# GRID: RADIAL ',nrad_in,
     +      ' must be even and at least 12 with QTAIM'
          write(*,'(2x,a)') '(points per ray: half inside the '//
     +      'beta-sphere, half in the rest of the basin)'
          call apost_stop(' Invalid radial grid')
        end if
      end if

!! named grid (PRESET): one of preset_names, whose sizes depend on the !!
!! atomic definition (tables in integration_grid, modules.f90). Not for !!
!! the atoms without a grid nor the analyses with one of their own      !!
      call grid_name("PRESET",igridblk,grid_preset)
      if(len_trim(grid_preset).gt.0) then
        if(preset_column(grid_preset).eq.0) then
          write(*,'(2x,a)') '# GRID: PRESET '//trim(grid_preset)//
     +      ' is not a grid preset: use DEFAULT, LARGE or VERYLARGE'
          call apost_stop(' Invalid grid preset')
        end if
        if(imulli.ge.1.or.iaimint.eq.1) then
          call atomic_definition_names(ckey,cname,cshort,cspace)
          write(*,'(2x,a)') '# GRID: PRESET has no use with '//
     +      trim(ckey)//', which needs no integration grid: remove it'
          call apost_stop(' Invalid grid preset')
        end if
        if(ienpart.eq.1.or.ipolar.eq.1.or.idftdm1.eq.1) then
          write(*,'(2x,a)') '# GRID: PRESET is not available with '//
     +      'ENPART, POLAR or DFTDM1, which use a grid of their own'
          write(*,'(2x,a)') '(150 x 590 by default): remove it, set '//
     +      'RADIAL and ANGULAR, or run the other analyses in '//
     +      'another input'
          call apost_stop(' Invalid grid preset')
        end if
      end if

!! radial quadrature (QUADRATURE, expert), that of the presets by       !!
!! default. The analyses with a grid of their own keep it: ENPART,      !!
!! POLAR, DFT-DM1 and QTAIM                                             !!
      call grid_name("QUADRATURE",igridblk,cword)

!! the default of the atoms on shells is the first preset: RADIAL,      !!
!! ANGULAR, QUADRATURE and PRUNING change parts of it. QUADRATURE       !!
!! LEGACY alone is the default grid up to 5.0 (40 x 146)                !!
      ipreset_in=0
      if(len_trim(grid_preset).gt.0) ipreset_in=1
      if(ipreset_in.eq.0.and.cword.ne.'LEGACY'.and.imulli.eq.0.and.
     +  iaimint.eq.0.and.ienpart.ne.1.and.ipolar.ne.1.and.
     +  idftdm1.ne.1.and.iqtaim.ne.1) grid_preset=preset_names(1)
      radial_quad='LEGACY'
      if(len_trim(grid_preset).gt.0.and.iqtaim.eq.0)
     +  radial_quad=preset_quad
      if(len_trim(cword).gt.0) then
        if(all(radial_names.ne.cword)) then
          write(*,'(2x,a,20(1x,a))') '# GRID: QUADRATURE '//
     +      trim(cword)//' is not a radial quadrature, use one of',
     +      (trim(radial_names(i)),i=1,size(radial_names))
          call apost_stop(' Invalid radial quadrature')
        end if
        radial_quad=cword
        if(radial_quad.ne.'LEGACY'.and.(ienpart.eq.1.or.ipolar.eq.1
     +    .or.idftdm1.eq.1.or.iqtaim.eq.1)) then
          write(*,'(2x,a)') '# GRID: QUADRATURE is not available '//
     +      'with ENPART, POLAR, DFTDM1 or QTAIM, which use their own'
          write(*,'(2x,a)') 'radial points: remove it, or run the '//
     +      'other analyses in another input'
          call apost_stop(' Invalid radial quadrature')
        end if
        if(nrad_in.eq.1.and.radial_quad.eq.'DE') call apost_stop(
     +    ' QUADRATURE DE needs at least 2 radial points')
      end if

!! pruning of the angular grids (PRUNING, expert): on with the radial  !!
!! quadratures of QUADRATURE, never with LEGACY                          !!
      call grid_name("PRUNING",igridblk,cword)
      if(cword.ne.' '.and.cword.ne.'ON'.and.cword.ne.'OFF') then
        write(*,'(2x,a)') '# GRID: PRUNING takes ON or OFF, not '//
     +    trim(cword)
        call apost_stop(' Invalid PRUNING')
      end if
      if(cword.eq.'ON'.and.radial_quad.eq.'LEGACY') then
        write(*,'(2x,a)') '# GRID: PRUNING needs one of the radial '//
     +    'quadratures of QUADRATURE, e.g. QUADRATURE M4'
        call apost_stop(' Invalid PRUNING')
      end if
      iprune=0
      if(radial_quad.ne.'LEGACY'.and.cword.ne.'OFF') iprune=1

!! BORDER LEGACY: the borders of TFVC on the points of the scan of the !!
!! density, as up to 5.0 (khi). BECKE-RHO has them there always         !!
      iborder=0
      call grid_name("BORDER",igridblk,cword)
      if(len_trim(cword).gt.0) then
        if(cword.ne.'LEGACY') then
          write(*,'(2x,a)') '# GRID: BORDER takes only LEGACY, not '//
     +      trim(cword)
          call apost_stop(' Invalid BORDER')
        end if
        if(ibcp.eq.0) then
          call atomic_definition_names(ckey,cname,cshort,cspace)
          write(*,'(2x,a)') '# GRID: BORDER has no use with '//
     +      trim(ckey)//', whose atoms have no borders from the '//
     +      'density: remove it'
          call apost_stop(' Invalid BORDER')
        end if
        iborder=1
      end if

!! two-electron grid !!
      ndefr=150
      ndefa=590
      nrad22=0
      nang22=0
      rr0022=0.5d0
      if(igridblk.eq.1) then
        call readint("# GRID","RADIAL_2E",nrad22,0,1)
        call readint("# GRID","ANGULAR_2E",nang22,0,1)
        call readreal("# GRID","R0_2E",rr0022,0.5d0,1)
      end if
      igrid2e=0
      if(nrad22.ne.0.or.nang22.ne.0) igrid2e=1
      if(nrad22.eq.0) nrad22=ndefr
      if(nang22.eq.0) nang22=ndefa
      if(igrid2e.eq.1) call check_grid(nrad22,nang22,"# GRID (_2E)")

!! rotation angles of the zero-error strategy: calibrated per angular   !!
!! grid; ROTATION_2E <phb1> <phb2> (expert) overrides them               !!
      irot2e=-1
      ii=0
      if(igridblk.eq.1) call find_block(16,"# GRID",ii)
      if(ii.eq.1) then
        do while(ii.eq.1)
          read(16,"(a80)",end=10) linea
          if(index(linea,"#").ne.0) exit
          call keyword_value(linea,"ROTATION_2E",ipos)
          if(ipos.gt.0) then
            read(linea(ipos:),*,iostat=ios) phb12,phb22
            if(ios.ne.0) call bad_value("# GRID","ROTATION_2E",linea)
            irot2e=1
          end if
        end do
      end if
10    continue
      if(irot2e.eq.-1) then
        irot2e=0
        if(nang22.eq.146) then
          phb12=0.162d0
          phb22=0.182d0
        else if(nang22.eq.590) then
          phb12=0.169d0
          phb22=0.170d0
        else
!! no calibrated pair: the 590 one; ENPART warns !!
          irot2e=2
          phb12=0.169d0
          phb22=0.170d0
          if(ienpart.eq.1) then
            write(*,'(2x,a,i0,a)') 'WARNING: no calibrated rotation '//
     +        'angles for ANGULAR_2E ',nang22,
     +        '; using 0.169/0.170 (calibrated for 590)'
            write(*,'(2x,a)') 'Use ANGULAR_2E 146 or 590, or give '//
     +        'ROTATION_2E <angle1> <angle2> in # GRID'
          end if
        end if
      end if

      end

!! ***** !!

!! ----------------------------------------------------------------------
!! subroutine: grid_name
!! Reads a keyword of # GRID whose value is a name (PRESET, QUADRATURE,
!! PRUNING, BORDER).
!! arguments:
!!   key    (in)   keyword
!!   iblock (in)   1 when the input has a # GRID block
!!   name   (out)  its value, blank when the keyword is not there
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine grid_name(key,iblock,name)
      implicit none
      character(len=*), intent(in) :: key
      integer, intent(in) :: iblock
      character(len=12), intent(out) :: name
      character(len=80) :: linea
      integer :: ii,ipos,ios

      name=' '
      ii=0
      if(iblock.eq.1) call find_block(16,"# GRID",ii)
      do while(ii.eq.1)
        read(16,"(a80)",iostat=ios) linea
        if(ios.ne.0) exit
        if(index(linea,"#").ne.0) exit
        call keyword_value(linea,key,ipos)
        if(ipos.gt.0) then
          read(linea(ipos:),*,iostat=ios) name
          if(ios.ne.0) call bad_value("# GRID",key,linea)
        end if
      end do

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: removed_keyword                                           !!
!! purpose: stops the run when an .inp block uses a keyword that no      !!
!!   longer exists, saying what replaces it.                             !!
!! arguments:                                                            !!
!!   section, old, hint (in) -- block header, keyword, replacement       !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine removed_keyword(section,old,hint)
      character section*(*), old*(*), hint*(*)
      character linea*80
      integer ii,ipos

      call find_block(16,section,ii)
      if(ii.eq.0) return
      ii=0
      do while(ii.eq.0)
        read(16,"(a80)",end=10) linea
        call keyword_value(linea,old,ipos)
        if(ipos.gt.0) then
          write(*,'(2x,a,a,a,a,a)') trim(section),': ',old,
     +      ' is no longer used: ',hint
          call apost_stop(' Removed keyword in the input')
        end if
        if(index(linea,"#").ne.0) ii=1
      end do
10    return
      end

!! ----------------------------------------------------------------------
!! subroutine: check_one_atomic_definition
!! Stops when # METHOD names more than one atomic definition: every
!! analysis of a run uses the same one. MULLI is MULLIKEN.
!! arguments: none (the input file on unit 16)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine check_one_atomic_definition()
      implicit none
      integer, parameter :: nkeys=16
      character(len=16) :: keys(nkeys)
      character(len=200) :: given
      integer :: k,n,ival,ival2
      data keys /'MULLIKEN','LOWDIN','LOWDIN-DAVIDSON','NAO-BASIS',
     +  'LOWDIN-W','HIRSH','HIRSH-IT','BECKE-RHO','NEWBEC','TFVC',
     +  'BECKE','QTAIM','AIMALL-INT','TFVCALL','IAO',
     +  'IAO-REVISED'/

      n=0
      given=' '
      do k=1,nkeys
        call readchar("# METHOD",trim(keys(k)),ival)
        if(k.eq.1) then
          call readchar("# METHOD","MULLI",ival2)
          if(ival2.eq.1) ival=1
        end if
        if(ival.eq.1) then
          n=n+1
          given=trim(given)//' '//trim(keys(k))
        end if
      end do
      if(n.gt.1) then
        write(*,'(2x,a,a)') 'More than one atomic definition in '//
     +    '# METHOD:',trim(given)
        write(*,'(2x,a)') 'Give exactly one (TFVC is recommended)'
        call apost_stop(' More than one atomic definition')
      end if
      end

!! ----------------------------------------------------------------------
!! subroutine: check_one_oslo_scheme
!! Stops when # OSLO names more than one scheme for the fragment
!! populations.
!! arguments: none (the input file on unit 16)
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine check_one_oslo_scheme()
      implicit none
      integer, parameter :: nkeys=7
      character(len=16) :: keys(nkeys)
      character(len=200) :: given
      integer :: k,n,ival
      data keys /'MULLIKEN','MULLI','LOWDIN','LOWDIN-DAVIDSON',
     +  'NAO-BASIS','IAO','IAO-REVISED'/

      n=0
      given=' '
      do k=1,nkeys
        call readchar("# OSLO",trim(keys(k)),ival)
        if(ival.eq.1) then
          n=n+1
          given=trim(given)//' '//trim(keys(k))
        end if
      end do
      if(n.gt.1) then
        write(*,'(2x,a,a)') 'More than one scheme for the fragment '//
     +    'populations in # OSLO:',trim(given)
        write(*,'(2x,a)') 'Give at most one'
        call apost_stop(' More than one scheme in # OSLO')
      end if
      end

!! ----------------------------------------------------------------------
!! subroutine: unavailable_keyword
!! Stops when the input asks for an analysis that earlier versions read
!! but this version does not perform.
!! arguments:
!!   section (in)  block header to search
!!   key     (in)  keyword
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine unavailable_keyword(section,key)
      implicit none
      character(len=*), intent(in) :: section, key
      character linea*80
      integer ii,ipos

      call find_block(16,section,ii)
      if(ii.eq.0) return
      ii=0
      do while(ii.eq.0)
        read(16,"(a80)",end=10) linea
        call keyword_value(linea,key,ipos)
        if(ipos.gt.0) then
          write(*,'(2x,a,a,a,a)') trim(section),': ',key,
     +      ' is not available in this version'
          call apost_stop(' Keyword not available in this version')
        end if
        if(index(linea,"#").ne.0) ii=1
      end do
10    return
      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: enpart_functional_keyword                                 !!
!! purpose: looks up a predefined functional keyword in the # ENPART     !!
!!   section and returns its libxc ids. Matches the whole first word of  !!
!!   each line, case-insensitive (readchar's substring match would mix   !!
!!   up SVWN/SVWN5, PBE/PBE0, ...). Each mapping was checked against     !!
!!   Gaussian 16 wavefunctions with ENPART's two-electron error.         !!
!! arguments:                                                            !!
!!   kfound (out) -- 1 if a functional keyword was found, 0 otherwise    !!
!!   idxc, idx, idc (out) -- libxc ids: combined xc, exchange,           !!
!!     correlation (0 where not used)                                    !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine enpart_functional_keyword(kfound,idxc,idx,idc)
      use input_options_mod, only: cfuncname
      implicit none
      integer, intent(out) :: kfound,idxc,idx,idc
      integer, parameter :: nkw=14
      character*10 kwname(nkw)
      integer kwxc(nkw),kwx(nkw),kwc(nkw)
      character*80 linea
      character*10 tok
      integer ii,k,kk,ic,iend,nfound

!! idx=-2 marks a keyword that is refused with a message (see below).    !!
!! B3P86 is 315, not 403: 403 is ~100 kcal/mol off Gaussian's B3P86.     !!
      data kwname /'SVWN','SVWN5','BLYP','BP86','PBE','PBEPBE','B3LYP',
     +  'B3PW91','B3P86','PBE0','PBE1PBE','BHANDHLYP','M062X','LDA'/
      data kwxc /0,0,0,0,0,0,402,401,315,406,406,436,0,0/
      data kwx  /1,1,106,106,101,101,0,0,0,0,0,0,450,-2/
      data kwc  /8,7,131,132,130,130,0,0,0,0,0,0,236,0/

      kfound=0
      idxc=0
      idx=0
      idc=0
      nfound=0
      call locate_block(16,"# ENPART",ii)
      if(ii.eq.0) return
      do
        read(16,'(a80)',end=10) linea
        if(index(linea,"#").ne.0) exit
        linea=adjustl(linea)
        iend=scan(linea,' =')
        if(iend.le.1) cycle
        tok=linea(1:min(iend-1,10))
        do kk=1,len_trim(tok)
          ic=ichar(tok(kk:kk))
          if(ic.ge.ichar('a').and.ic.le.ichar('z')) tok(kk:kk)=char(ic-32)
        end do
        do k=1,nkw
          if(tok.eq.kwname(k)) then
            nfound=nfound+1
            if(kwx(k).eq.-2) then
              write(*,'(2x,a)') 'The LDA keyword is no longer accepted (it meant Slater'
              write(*,'(2x,a)') 'exchange only). Use SVWN or SVWN5, or LIBRARY with'
              write(*,'(2x,a)') 'EX_FUNCTIONAL 1 for exchange only.'
              call apost_stop('LDA KEYWORD REMOVED. REVISE inp')
            end if
            kfound=1
            cfuncname=kwname(k)
            idxc=kwxc(k)
            idx=kwx(k)
            idc=kwc(k)
          end if
        end do
      end do
10    continue
      if(nfound.gt.1) call apost_stop('MORE THAN ONE FUNCTIONAL KEYWORD IN # ENPART. REVISE inp')

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: renamed_keyword                                           !!
!! purpose: stops the run when an .inp block uses a keyword's old        !!
!!   spelling, naming the new one.                                       !!
!! arguments:                                                            !!
!!   section, old, new (in) -- block header, old and new keyword         !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine renamed_keyword(section,old,new)
      character section*(*), old*(*), new*(*)
      character linea*80
      integer ii,ipos

      call find_block(16,section,ii)
      if(ii.eq.0) return
      ii=0
      do while(ii.eq.0)
        read(16,"(a80)",end=10) linea
        call keyword_value(linea,old,ipos)
        if(ipos.gt.0) then
          write(*,'(2x,a,a,a,a,a,a)') trim(section),': ',old,
     +      ' is now written ',new
          call apost_stop(' Renamed keyword in the input')
        end if
        if(index(linea,"#").ne.0) ii=1
      end do
10    return
      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: renamed_block                                             !!
!! purpose: stops the run when the .inp uses a block's old name, naming  !!
!!   the new one.                                                        !!
!! arguments:                                                            !!
!!   old, new (in) -- old and new block header                           !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine renamed_block(old,new)
      character old*(*), new*(*)
      integer ii

      call find_block(16,old,ii)
      if(ii.eq.1) then
        write(*,'(2x,a,a,a)') old,' is now written ',new
        call apost_stop(' Renamed block in the input')
      end if
      end
