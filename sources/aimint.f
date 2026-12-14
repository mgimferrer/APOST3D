!! ----------------------------------------------------------------------
!! AIMALL-INT: QTAIM atoms read from the .int files of AIMAll, for the
!! analyses of APOST-3D on AIMAll's own basins (e.g. to compare another
!! atomic definition with QTAIM without integration differences).
!! ----------------------------------------------------------------------

!! ----------------------------------------------------------------------
!! subroutine: aimint_sat
!! Reads <name>_atomicfiles/<element><n>.int, one file per atom, as
!! AIMAll writes them next to its .wfx file. Each file holds the atomic
!! overlap matrix in the basis of the occupied MOs, M^A (restricted:
!! the occupied MOs, unrestricted: alpha then beta, with the alpha-beta
!! block). With D the occupied MOs of the .fchk file (C_occ, or
!! [C_alpha_occ, C_beta_occ]) and G = D^T S D, the AO matrix is
!!   sat(A) = S D G+ M^A G+ D^T S,
!! so D^T sat(A) D = M^A: every analysis that goes through the density
!! matrices (populations, LI, DI, local spin, EFOs, EOS) is that of the
!! AIMAll basins. The ECP core electrons of each basin (EDF data) give
!! core_moved, so the charges are AIMAll's. The .wfx file read by AIMAll
!! and the .fchk file must come from the same calculation.
!! arguments:
!!   ndim (in)  number of basis functions
!!   nat0 (in)  number of atoms
!!   sat  (out) (ndim,ndim,nat0) atomic overlap matrices
!!   name (in)  input name, without extension
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine aimint_sat(ndim,nat0,sat,name)
      use basis_set, only: s
      use ao_matrices, only: c,cb
      use integration_grid, only: core_moved
      use qtaim_mod, only: qg_warn
      use elements_mod, only: element_symbol
      use output_mod
!! legacy typing: parameter.h is untyped (maxat for /coord/) !!
      implicit real*8(a-h,o-z)
      include 'parameter.h'
      integer, intent(in) :: ndim,nat0
      double precision, intent(out) :: sat(ndim,ndim,nat0)
      character(len=*), intent(in) :: name

      integer :: nat,igr,ifg,nocc,nalf,nb,kop,iznuc
      double precision :: coord,zn
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)

      integer :: nmo,ia,ib,i,j,k,info,lwork
      double precision :: xlag(nat0),xval(nat0),tcore(nat0,nat0)
      double precision :: x,dmax,xg
      double precision, allocatable :: d(:,:),g(:,:),ev(:),work(:)
      double precision, allocatable :: t(:,:),am(:,:),amsum(:,:)
      double precision, allocatable :: scr(:,:)
      character(len=256) :: cdir,cfile
      character(len=200) :: cbuf,clist
      character(len=8) :: lab(nat0)
      logical :: lex,lunr,lcore

!! labels and file names as AIMAll writes them: H1, Cu2 / h1.int !!
      do ia=1,nat0
        write(lab(ia),'(a,i0)') trim(adjustl(element_symbol(iznuc(ia)))),
     +    ia
      end do
      cdir=trim(name)//'_atomicfiles/'
      call print_value('AIMAll .int files',trim(cdir))

!! a non-nuclear attractor has its own basin: as in QTAIM, stop !!
      write(cfile,'(a,a,i0,a)') trim(cdir),'nna',nat0+1,'.int'
      inquire(file=trim(cfile),exist=lex)
      if(lex) then
        write(*,'(2x,a)') 'AIMAll found a non-nuclear attractor ('//
     +    trim(cfile(len_trim(cdir)+1:))//'): its basin holds '//
     +    'electrons of no atom'
        call apost_stop('AIMALL-INT: non-nuclear attractor')
      end if

!! the occupied MOs of the .fchk file, in the order of the .wfx file !!
      lunr=kop.ne.0
      if(lunr) then
        nmo=nalf+nb
      else
        nmo=nocc
      end if
      allocate(d(igr,nmo),g(nmo,nmo),ev(nmo),t(igr,nmo))
      allocate(am(nmo,nmo),amsum(nmo,nmo),scr(igr,nmo))
      do i=1,nalf
        d(:,i)=c(:,i)
      end do
      if(lunr) then
        do i=1,nb
          d(:,nalf+i)=cb(:,i)
        end do
      end if

!! G = D^T S D and its pseudo-inverse. Alpha and beta orbitals equal   !!
!! to within the 10 decimals of the files give eigenvalues below 1e-8:  !!
!! kept, they would carry the rounding of the files into the matrices   !!
!! (Cu(II) dimer, FeCl4-: populations and spins equal to AIMAll's to    !!
!! 1e-8 and 3e-7, with 1e-10 5e-5 and 2e-8, with 1e-12 1e-3)            !!
      call dgemm('N','N',igr,nmo,igr,1.0d0,s,igr,d,igr,0.0d0,scr,igr)
      call dgemm('T','N',nmo,nmo,igr,1.0d0,d,igr,scr,igr,0.0d0,g,nmo)
      lwork=-1
      allocate(work(1))
      call dsyev('V','U',nmo,g,nmo,ev,work,lwork,info)
      lwork=int(work(1))
      deallocate(work)
      allocate(work(lwork))
      call dsyev('V','U',nmo,g,nmo,ev,work,lwork,info)
      deallocate(work)
      if(info.ne.0) call apost_stop('AIMALL-INT: dsyev failed')
      do k=1,nmo
        if(ev(k).gt.1.0d-8) then
          g(:,k)=g(:,k)/ev(k)
        else
          g(:,k)=0.0d0
        end if
      end do
!! t = S D G+ (G+ = Y L^-1 Y^T, Y L^-1 in g after the loop above) !!
      call dgemm('N','T',nmo,nmo,nmo,1.0d0,g,nmo,
     +  g*spread(ev,1,nmo),nmo,0.0d0,am,nmo)
      call dgemm('N','N',igr,nmo,nmo,1.0d0,scr,igr,am,nmo,0.0d0,t,igr)

!! read every atom, build its S^A !!
      amsum=0.0d0
      tcore=0.0d0
      lcore=.false.
      do ia=1,nat0
        cfile=trim(cdir)//lowercase(trim(lab(ia)))//'.int'
        call aimint_read(trim(cfile),lab,nat0,ia,nmo,lunr,am,xval(ia),
     +    xlag(ia),tcore(1,ia),lcore)
        amsum=amsum+am
        call dgemm('N','N',igr,nmo,nmo,1.0d0,t,igr,am,nmo,0.0d0,scr,igr)
        call dgemm('N','T',igr,igr,nmo,1.0d0,scr,igr,t,igr,0.0d0,
     +    sat(1,1,ia),ndim)
      end do

!! the summed matrices must be the overlaps of the MOs, D^T S D: this !!
!! also checks that the .int files belong to this .fchk file           !!
      call dgemm('N','N',igr,nmo,igr,1.0d0,s,igr,d,igr,0.0d0,scr,igr)
      call dgemm('T','N',nmo,nmo,igr,1.0d0,d,igr,scr,igr,0.0d0,g,nmo)
      dmax=maxval(abs(amsum-g))

      write(*,'(a)') ''
      if(lunr) then
        call print_value('Wavefunction in the files',
     +    'unrestricted, single determinant')
      else
        call print_value('Wavefunction in the files',
     +    'restricted closed-shell, single determinant')
      end if
      call print_value('Electrons, sum over the basins',sum(xval),6)
      call print_value('Electrons in the wavefunction',nalf+nb)
      ib=maxloc(abs(xlag),1)
      write(cbuf,'(es9.2)') abs(xlag(ib))
      call print_value('Largest |L(A)|',trim(adjustl(cbuf))//' ('//
     +  trim(lab(ib))//')')
      write(cbuf,'(es9.2)') sum(xlag)
      call print_value('Sum of L(A)',trim(adjustl(cbuf)))
      write(cbuf,'(es9.2)') dmax
      call print_value('Sum of the AOMs, largest deviation',
     +  trim(adjustl(cbuf)))
      if(dmax.gt.1.0d-1) then
        write(*,'(2x,a)') 'The atomic overlap matrices do not add up '//
     +    'to the overlaps of the MOs of the .fchk file:'
        write(*,'(2x,a)') 'the .int files belong to another '//
     +    'wavefunction, or the MOs are in another order'
        call apost_stop('AIMALL-INT: .int files and .fchk file differ')
      end if

!! core electrons where they lie, as in QTAIM (qtaim_grid): tcore(B,A) !!
!! = ECP core of atom B in the basin of atom A                          !!
      if(allocated(core_moved)) deallocate(core_moved)
      if(lcore) then
        allocate(core_moved(nat0))
        core_moved=0.0d0
        do ia=1,nat0
          do ib=1,nat0
            if(ib.eq.ia) cycle
            core_moved(ia)=core_moved(ia)+tcore(ib,ia)
            core_moved(ib)=core_moved(ib)-tcore(ib,ia)
          end do
        end do
        do ib=1,nat0
          xg=sum(tcore(ib,:))
          if(xg.lt.0.5d0) cycle
          call print_value('ECP core electrons outside '//trim(lab(ib)),
     +      xg-tcore(ib,ib),4)
        end do
        write(*,'(2x,a)') 'The charges count the ECP core electrons in '//
     +    'the basins where they lie'
      end if

!! integration quality: warnings only where the analysis may suffer !!
      clist=''
      do ia=1,nat0
        if(abs(xlag(ia)).gt.qg_warn.and.len_trim(clist).lt.180)
     +    clist=trim(clist)//' '//trim(lab(ia))
      end do
      if(len_trim(clist).gt.0) then
        write(cbuf,'(es8.1)') qg_warn
        write(*,'(a)') ''
        write(*,'(2x,a)') 'WARNING: |L(A)| above '//
     +    trim(adjustl(cbuf))//' for'//trim(clist)
        write(*,'(2x,a)') '  The AIMAll integration of these basins '//
     +    'is poor'
      end if

      deallocate(d,g,ev,t,am,amsum,scr)

      contains

      function lowercase(str) result(low)
      character(len=*), intent(in) :: str
      character(len=len(str)) :: low
      integer :: ic,ich
      low=str
      do ic=1,len(str)
        ich=iachar(str(ic:ic))
        if(ich.ge.65.and.ich.le.90) low(ic:ic)=achar(ich+32)
      end do
      end function lowercase

      end

!! ----------------------------------------------------------------------
!! subroutine: aimint_read
!! Reads one AIMAll .int file: checks the atom, the wavefunction type
!! and the MOs, and returns the atomic overlap matrix in the order of
!! the .wfx MOs, the valence electrons in the basin, L(A) and the ECP
!! core electrons of each atom in the basin.
!! arguments:
!!   cfile (in)    file name
!!   lab   (in)    (nat0) atom labels, AIMAll style (H1, Cu2)
!!   nat0  (in)    number of atoms
!!   ia    (in)    atom of the file
!!   nmo   (in)    number of occupied MOs (alpha + beta if unrestricted)
!!   lunr  (in)    unrestricted wavefunction in the .fchk file
!!   am    (out)   (nmo,nmo) atomic overlap matrix
!!   xval  (out)   electrons of the MOs in the basin
!!   xlag  (out)   L(A)
!!   tcore (out)   (nat0) ECP core electrons of each atom in the basin
!!   lcore (inout) set when the file has ECP core electrons
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine aimint_read(cfile,lab,nat0,ia,nmo,lunr,am,xval,xlag,
     +  tcore,lcore)
      implicit none
      character(len=*), intent(in) :: cfile
      integer, intent(in) :: nat0,ia,nmo
      character(len=8), intent(in) :: lab(nat0)
      logical, intent(in) :: lunr
      double precision, intent(out) :: am(nmo,nmo),xval,xlag
      double precision, intent(out) :: tcore(nat0)
      logical, intent(inout) :: lcore

      integer :: iu,ios,i,j,k,ib,iw(nmo),nrow,ii,jw
      double precision :: occ,xocc,x,raw(nmo,nmo)
      character(len=256) :: line
      character(len=16) :: clab
      logical :: lex,lmo,laom,lres

      inquire(file=cfile,exist=lex)
      if(.not.lex) then
        write(*,'(2x,a)') 'AIMALL-INT: no file '//trim(cfile)
        call apost_stop('AIMALL-INT: .int file missing')
      end if
      open(newunit=iu,file=cfile,status='old',action='read')

      xocc=2.0d0
      if(lunr) xocc=1.0d0
      lmo=.false.
      laom=.false.
      lres=.false.
      xlag=0.0d0
      tcore=0.0d0
      iw=0
      do
        read(iu,'(a)',iostat=ios) line
        if(ios.ne.0) exit

!! the atom of the file !!
        if(index(line,'Integration is over atom').gt.0) then
          clab=adjustl(line(index(line,'atom')+4:))
          if(trim(upper(clab)).ne.trim(upper(lab(ia)))) then
            write(*,'(2x,a)') trim(cfile)//' integrates atom '//
     +        trim(clab)//', not '//trim(lab(ia))
            call apost_stop('AIMALL-INT: wrong atom in an .int file')
          end if

!! L(A), first L line of the basin results !!
        else if(index(line,'Results of the basin integration').gt.0)
     +    then
          lres=.true.
        else if(lres.and.index(adjustl(line),'L =').eq.1) then
          read(line(index(line,'=')+1:),*) xlag
          lres=.false.

!! ECP core electrons of each atom in this basin !!
        else if(index(line,'ECP-Modeled Atomic Core Electrons in Atom')
     +    .gt.0) then
          read(iu,'(a)') line
          do
            read(iu,'(a)',iostat=ios) line
            if(ios.ne.0) exit
            read(line,*,iostat=ios) clab,x
            if(ios.ne.0) exit
            ib=0
            do j=1,nat0
              if(trim(upper(clab)).eq.trim(upper(lab(j)))) ib=j
            end do
            if(ib.eq.0) call apost_stop('AIMALL-INT: unknown atom in '//
     +        'the ECP core block')
            tcore(ib)=x
          end do
          lcore=.true.

!! the MOs: AIMAll order, .wfx order and occupation !!
        else if(index(line,'MO# i    WMO#(i)').gt.0) then
          read(iu,'(a)') line
          nrow=0
          do
            read(iu,'(a)',iostat=ios) line
            if(ios.ne.0) exit
            read(line,*,iostat=ios) i,j,occ
            if(ios.ne.0) exit
            nrow=nrow+1
            if(nrow.gt.nmo.or.j.lt.1.or.j.gt.nmo) then
              write(*,'(2x,a)') trim(cfile)//': more occupied MOs '//
     +          'than in the .fchk file'
              call apost_stop('AIMALL-INT: MOs of the .int file differ')
            end if
            if(abs(occ-xocc).gt.1.0d-6) then
              write(*,'(2x,a)') trim(cfile)//': MO occupations other '//
     +          'than those of a single determinant'
              call apost_stop('AIMALL-INT: single determinants only')
            end if
            iw(i)=j
          end do
          if(nrow.ne.nmo) then
            write(*,'(2x,a,i0,a,i0)') trim(cfile)//': occupied MOs ',
     +        nrow,', in the .fchk file ',nmo
            call apost_stop('AIMALL-INT: MOs of the .int file differ')
          end if
          lmo=.true.

!! the atomic overlap matrix, lower triangle in AIMAll order !!
        else if(index(line,'The Atomic Overlap Matrix').gt.0) then
          if(.not.lmo) call apost_stop('AIMALL-INT: no MO table before'
     +      //' the atomic overlap matrix')
          read(iu,'(a)') line
          read(iu,'(a)') line
          if(lunr) then
            if(index(line,'Unrestricted, single-determinant').eq.0)
     +        then
              write(*,'(2x,a)') trim(cfile)//': '//trim(adjustl(line))
              call apost_stop('AIMALL-INT: the .fchk file is '//
     +          'unrestricted, the .int file is not')
            end if
          else
            if(index(line,'Restricted, closed-shell, single-determi')
     +        .eq.0) then
              write(*,'(2x,a)') trim(cfile)//': '//trim(adjustl(line))
              call apost_stop('AIMALL-INT: restricted closed-shell or '
     +          //'unrestricted single determinants only')
            end if
          end if
          read(iu,*) ((raw(i,j),j=1,i),i=1,nmo)
          do i=1,nmo
            do j=1,i
              raw(j,i)=raw(i,j)
            end do
          end do
          laom=.true.
          exit
        end if
      end do
      close(iu)
      if(.not.laom) then
        write(*,'(2x,a)') trim(cfile)//': no atomic overlap matrix'
        call apost_stop('AIMALL-INT: .int file incomplete')
      end if

!! to the .wfx order of the MOs; the valence electrons of the basin !!
      do i=1,nmo
        ii=iw(i)
        do j=1,nmo
          jw=iw(j)
          am(ii,jw)=raw(i,j)
        end do
      end do
      xval=0.0d0
      do i=1,nmo
        xval=xval+xocc*am(i,i)
      end do

      contains

      function upper(str) result(up)
      character(len=*), intent(in) :: str
      character(len=len(str)) :: up
      integer :: ic,ich
      up=str
      do ic=1,len(str)
        ich=iachar(str(ic:ic))
        if(ich.ge.97.and.ich.le.122) up(ic:ic)=achar(ich-32)
      end do
      end function upper

      end
