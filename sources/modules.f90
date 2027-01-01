!! ********************************************************************** !!
!! F90 MODULES -- basis set, AO/density matrices, integration grid,       !!
!! per-atom EFO/NAO/QTAIM scratch arrays, timers, .inp keyword flags      !!
!!   basis_set         -- basis-set data (primitives, contraction         !!
!!                         coeffs, AO overlap S)                          !!
!!                         CONTAINS build_basis, do_overlap,              !!
!!                         primitive_overlap                              !!
!!   ao_matrices       -- MO coefficient/density matrices (c/p/cb/ps/pa/  !!
!!                         pb/c_no/occ_no)                                !!
!!                         CONTAINS build_ao_matrices                     !!
!!   iao_mod           -- intrinsic atomic orbitals (IAO atoms)            !!
!!   integration_grid  -- atom-centered grid (Nrad/Nang/pha/phb/rr00,     !!
!!                         Lebedev th/ph/w, radial wr/xr)                 !!
!!                         CONTAINS build_integration_grid                !!
!!   effao_mod         -- effective-AO population matrices (p0/p0net/     !!
!!                         p0gro/ip0)                                     !!
!!                         CONTAINS allocate_effao                        !!
!!   nao_mod           -- natural-AO matrices (unao/ssnao)                 !!
!!                         CONTAINS allocate_nao                          !!
!!   version_mod       -- version number and date (banner, results file)  !!
!!   elements_mod      -- element symbols for atom labels                 !!
!!   output_mod        -- print_value: 'label (unit) : value' lines       !!
!!   json_mod          -- the results file <job>.apost.json               !!
!!   timing_mod        -- CPU+wall-clock timers                           !!
!!                         CONTAINS get_wall_time, print_timer            !!
!!   input_options_mod -- ~70 .inp keyword flags parsed by read_input()   !!
!!                         data only, no CONTAINS                         !!
!! ********************************************************************** !!

!! ----------------------------------------------------------------------
!! module: output_mod
!! Helpers for the output style guide (docs/source/developer/
!! output-style.md). print_value prints one "label (unit) : value" line,
!! with the label padded to label_width so that the colons of neighbouring
!! lines line up; the unit is optional.
!!   call print_value('Kinetic energy', x, 7, 'au')  -- real, 7 decimals
!!   call print_value('Number of atoms', n)           -- integer
!!   call print_value('Functional', 'B3LYP')          -- text
!! author: MGimf
!! ----------------------------------------------------------------------
   MODULE output_mod
   implicit none
   integer, parameter :: label_width=40
   private
   public :: print_value, label_width

   interface print_value
     module procedure print_value_real, print_value_int, print_value_text
   end interface

   CONTAINS

!! ---- !!
   function padded_label(label,units) result(lab)
   character(len=*), intent(in) :: label
   character(len=*), intent(in), optional :: units
   character(len=:), allocatable :: lab
   lab=trim(label)
   if(present(units)) then
     if(len_trim(units).gt.0) lab=lab//' ('//trim(units)//')'
   end if
   if(len(lab).lt.label_width) lab=lab//repeat(' ',label_width-len(lab))
   end function padded_label

!! ---- !!
   subroutine print_value_real(label,x,ndec,units)
   character(len=*), intent(in) :: label
   real*8, intent(in) :: x
   integer, intent(in) :: ndec
   character(len=*), intent(in), optional :: units
   character(len=32) :: fmt
   write(fmt,'(a,i0,a,i0,a)') '(2x,a,'':'',f',max(15,ndec+9),'.',ndec,')'
   write(*,fmt) padded_label(label,units),x
   end subroutine print_value_real

!! ---- !!
   subroutine print_value_int(label,n,units)
   character(len=*), intent(in) :: label
   integer, intent(in) :: n
   character(len=*), intent(in), optional :: units
   write(*,'(2x,a,'': '',i0)') padded_label(label,units),n
   end subroutine print_value_int

!! ---- !!
   subroutine print_value_text(label,text,units)
   character(len=*), intent(in) :: label,text
   character(len=*), intent(in), optional :: units
   write(*,'(2x,a,'': '',a)') padded_label(label,units),trim(text)
   end subroutine print_value_text

   END MODULE output_mod

!! ***** !!

   MODULE basis_set
   integer :: numprim,nbasis,mmax,natoms
   INTEGER, ALLOCATABLE :: nlm(:,:),iptoat(:),nprimbas(:,:)
   INTEGER, ALLOCATABLE :: ihold(:),llim(:),iulim(:)
   INTEGER, ALLOCATABLE :: iptob_cartesian(:)
   REAL*8, ALLOCATABLE :: expp(:),coefpb(:,:),coord(:,:)
   REAL*8, ALLOCATABLE :: s(:,:),s12p(:,:),s12m(:,:)
   REAL*8 fact(0:30),fact2(0:20)
   DATA fact/1.0D0,1.0D0,2.0D0,6.0D0,24.0D0,120.0D0,720.0D0,5040.0d0,40320.0d0,362880.0d0,&
   3628800.0d0,39916800.0d0, 479001600.0d0, 6227020800.0d0, 87178291200.0d0, 1307674368000.0d0,&
   20922789888000.0d0,355687428096.0d3, 6402373705728.0d3, 121645100408832.0d3, 24329020081766.4d5,&
   510909421717094.d5, 112400072777760.d7, 258520167388849.d8, 620448401733239.d9, 155112100433309.d11,&
   403291461126605.d12, 108888694504183.d14, 304888344611713.d15, 884176199373970.d16, 265252859812191.d18 /
   DATA fact2/1.0d0,1.0d0, 2.0d0, 3.0d0, 8.0d0, 15.0d0, 48.0d0, 105.0d0, 384.0d0, 945.0d0, &
   3840.0d0, 10395.0d0, 46080.0d0, 135135.0d0, 645120.0d0, 2027025.0d0,10321920.0d0, &
   34459425.0d0, 185794560.0d0, 654729075.0d0, 3715891200.0d0/
! numprim -> number of cartesian primitives
! nbasis  -> number of basis functions
! mmax -> max number of primitives per basis function
! natoms -> number of atoms
! nlm(numprim,3) xyz exponents of primitives
! expp(numprim,) gaussian exponent of primitives
! coefpb(numprim,nbasis) primitive contraction coeff of basis functions
! nprimbas(numprim,mmax) list of primitives contributing to each basis function 
! iptoat(numprim) atom to which each primitive belongs
! iptob_cartesian(numprim) -> basis function to which each primitive belongs
! s(nbasis,nbasis) AO overlap matrix
! coord(3,natoms) atomic coordinates 
! ihold(nbasis) atom to which each basis function belongs
! llim,iulim(natoms) first and lad basis function of each atom

   CONTAINS

!! ********************************************************************* !!
!! subroutine: build_basis                                               !!
!! purpose: reads the basis set (shells, primitives, contraction coeffs) !!
!! from the .fchk (unit 15, already open) and builds the primitive/basis !!
!! function maps, pure-to-cartesian coefficients, and normalization used !!
!! by the rest of the code; prints the atom/basis/primitive counts.      !!
!! arguments: none (output via basis_set module's own arrays)            !!
!! author: PSalse                                                        !!
!! ********************************************************************* !!
   SUBROUTINE build_basis()
   IMPLICIT DOUBLE PRECISION(A-H,O-Z)
   PARAMETER(PI=4.0d0*DATAN(1.0d0),TOL=1.0d-8)
   integer, allocatable :: mnsh(:),iatsh(:),mssh(:)
   real*8, allocatable :: expsh(:),c1(:),c2(:),xnorm(:),coefp(:)
   integer :: ncshell,npshell
   integer :: dummy,ilog
   DIMENSION mult(-5:5)
   DATA mult/11,9,7,5,4,1,3,6,10,15,21/

!! reading basis set info !!
   call fchk_find("Number of contracted shells",ncshell)
   call fchk_find("Number of primitive shells",npshell)
   call fchk_find("Number of basis functions",nbasis)
   call fchk_find("Number of atoms",natoms)
   allocate(coord(3,natoms))
   call fchk_reals("Current cartesian coordinates",3*natoms,coord)

   allocate(mnsh(ncshell),iatsh(ncshell),mssh(ncshell))
   allocate(expsh(npshell),c1(npshell),c2(npshell))

   call fchk_ints("Number of primitives per shell",ncshell,mnsh)
   call fchk_ints("Shell to atom map",ncshell,iatsh)
   call fchk_reals("Primitive exponents",npshell,expsh)
   call fchk_reals("Contraction coefficients",npshell,c1)
   call fchk_ints("Shell types",ncshell,mssh)
   if(any(mssh.eq.-1)) call fchk_reals("P(S=P) Contraction coefficients",npshell,c2)

!! processing basis set !!
   numprim=0
   nbasis=0
   do i=1,ncshell
     if(mssh(i).lt.-1) then
       numprim=numprim+mult(abs(mssh(i)))*mnsh(i)
     else
       numprim=numprim+mult(mssh(i))*mnsh(i)
     end if
     nbasis=nbasis+mult(mssh(i))
   end do

   allocate(ihold(nbasis),llim(natoms),iulim(natoms))
!! basis to atom map !!
   ii=0
   do i=1,ncshell
     do k=1,mult(mssh(i))
       ii=ii+1
       ihold(ii)=iatsh(i)
     end do
   end do
!! first and last function of each atom, an empty range for an atom     !!
!! without functions (a point charge or a dummy atom)                   !!
   llim=1
   iulim=0
   do i=1,nbasis
     iat=ihold(i)
     if(iat.lt.1.or.iat.gt.natoms) call apost_stop('Shell to atom map of the .fchk file: atom out of range')
     if(iulim(iat).eq.0) then
       llim(iat)=i
     else if(iulim(iat).ne.i-1) then
       write(*,'(2x,a,i0,a)') 'The basis functions of atom ',iat,' are not together in the .fchk file'
       call apost_stop(' Basis functions not grouped by atoms')
     end if
     iulim(iat)=i
   end do

   allocate (nlm(numprim,3),expp(numprim),iptoat(numprim),coefpb(numprim,nbasis),iptob_cartesian(numprim))
   allocate (coefp(numprim),xnorm(numprim))

!! angular momentum of primitives and primitive-to-atom map !!
   nlm=0
   icount=1
   do i=1,ncshell
     if(mssh(i).eq.0) then
       do j=1,mnsh(i)
         iptoat(icount)=iatsh(i)
         icount=icount+1
       end do
     else if (mssh(i).eq.1) then
       do j=1,mnsh(i)
         nlm(icount,1)=1
         nlm(icount+1,2)=1
         nlm(icount+2,3)=1
         do ii=0,2
           iptoat(icount+ii)=iatsh(i)
         end do
         icount=icount+3
       end do
     else if (mssh(i).eq.-1) then
       do j=1,mnsh(i)
         nlm(icount+1,1)=1
         nlm(icount+2,2)=1
         nlm(icount+3,3)=1
         do ii=0,3
           iptoat(icount+ii)=iatsh(i)
         end do
         icount=icount+4
       end do
     else if (abs(mssh(i)).eq.2) then
       do j=1,mnsh(i)
         nlm(icount,1)=2   !dxx
         nlm(icount+1,2)=2 !dyy
         nlm(icount+2,3)=2 !dzz
         nlm(icount+3,1)=1 !dxy
         nlm(icount+3,2)=1
         nlm(icount+4,1)=1 !dxz
         nlm(icount+4,3)=1
         nlm(icount+5,2)=1 !dyz
         nlm(icount+5,3)=1
         do ii=0,5
           iptoat(icount+ii)=iatsh(i)
         end do
         icount=icount+6
       end do
     else if (abs(mssh(i)).eq.3) then
       do j=1,mnsh(i)
         nlm(icount,1)=3    !fxxx
         nlm(icount+1,2)=3  !fyyy
         nlm(icount+2,3)=3  !fzzz
         nlm(icount+3,1)=1  !fxyy
         nlm(icount+3,2)=2
         nlm(icount+4,1)=2  !fxxy
         nlm(icount+4,2)=1
         nlm(icount+5,1)=2  !fxxz
         nlm(icount+5,3)=1
         nlm(icount+6,1)=1  !fxzz
         nlm(icount+6,3)=2
         nlm(icount+7,2)=1  !fyzz
         nlm(icount+7,3)=2
         nlm(icount+8,2)=2  !fyyz
         nlm(icount+8,3)=1
         nlm(icount+9,1)=1  !fxyz
         nlm(icount+9,2)=1
         nlm(icount+9,3)=1
         do ii=0,9
           iptoat(icount+ii)=iatsh(i)
         end do
         icount=icount+10
       end do
     else if (abs(mssh(i)).eq.4) then
       do j=1,mnsh(i)
         nlm(icount,3)=4    !   ZZZZ
         nlm(icount+1,2)=1  !   YZZZ
         nlm(icount+1,3)=3
         nlm(icount+2,2)=2  !   YYZZ
         nlm(icount+2,3)=2
         nlm(icount+3,2)=3  !   YYYZ
         nlm(icount+3,3)=1
         nlm(icount+4,2)=4  !   YYYY
         nlm(icount+5,1)=1  !   XZZZ
         nlm(icount+5,3)=3
         nlm(icount+6,1)=1  !   XYZZ
         nlm(icount+6,2)=1
         nlm(icount+6,3)=2
         nlm(icount+7,1)=1  !   XYYZ
         nlm(icount+7,2)=2
         nlm(icount+7,3)=1
         nlm(icount+8,1)=1  !   XYYY
         nlm(icount+8,2)=3
         nlm(icount+9,1)=2  !   XXZZ
         nlm(icount+9,3)=2
         nlm(icount+10,1)=2 !   XXYZ
         nlm(icount+10,2)=1
         nlm(icount+10,3)=1
         nlm(icount+11,1)=2 !   XXYY
         nlm(icount+11,2)=2
         nlm(icount+12,1)=3 !   XXXZ
         nlm(icount+12,3)=1
         nlm(icount+13,1)=3 !   XXXY
         nlm(icount+13,2)=1
         nlm(icount+14,1)=4 !   XXXX
         do ii=0,14
           iptoat(icount+ii)=iatsh(i)
         end do
         icount=icount+15
       end do
     else
       call apost_stop('angular momentum not implemented')
     end if
   end do

!! list primitive exponents and coefficients !!
   icount=1
   jcount=1
   do i=1,ncshell
     do j=1,mnsh(i)
       kk=mult(abs(mssh(i)))
       if(mssh(i).eq.-1) kk=4
       do k=1,kk
         expp(icount)=expsh(jcount)
         if(mssh(i).eq.-1.and.k.ne.1) then
           coefp(icount)=c2(jcount)
         else
           coefp(icount)=c1(jcount)
         end if
         icount=icount+1
       end do
       jcount=jcount+1
     end do
   end do

!! primitive normalization !!
   do i=1,numprim
     nn=nlm(i,1)
     ll=nlm(i,2)
     mm=nlm(i,3)
     fnn=fact(nn)/fact(2*nn)
     fll=fact(ll)/fact(2*ll)
     fmm=fact(mm)/fact(2*mm)
     xnorm(i)=(2.0d0*expp(i)/PI)**0.75d0*DSQRT((8.0d0*expp(i))**(nn+ll+mm)*fnn*fll*fmm)
   end do

!! generating primitive-to-orbital map, and pure-to-cartesian mapping   !!
!! up to G-type orbitals                                                !!
   numprim=0
   nbasis=0
   coefpb=0.0d0
   do i=1,ncshell
     do j=1,mnsh(i)
       if(mssh(i).ge.-1) then
         do k=1,mult(mssh(i))
           numprim=numprim+1
           coefpb(numprim,nbasis+k)=coefp(numprim)*xnorm(numprim)
           iptob_cartesian(numprim)=nbasis+k ! primitive-to-function map (Cartesian)
         end do
       else if (mssh(i).eq.-2) then ! mapping for pure 5d
         coefpb(numprim+1,nbasis+1)=coefp(numprim+1)*xnorm(numprim+1)*(-0.5d0)
         coefpb(numprim+1,nbasis+4)=coefp(numprim+1)*xnorm(numprim+1)*(sqrt(3.0d0)/2.0d0)
         coefpb(numprim+2,nbasis+1)=coefp(numprim+2)*xnorm(numprim+2)*(-0.5d0)
         coefpb(numprim+2,nbasis+4)=coefp(numprim+2)*xnorm(numprim+2)*(-sqrt(3.0d0)/2.0d0)
         coefpb(numprim+3,nbasis+1)=coefp(numprim+3)*xnorm(numprim+3)
         coefpb(numprim+4,nbasis+5)=coefp(numprim+4)*xnorm(numprim+4)
         coefpb(numprim+5,nbasis+2)=coefp(numprim+5)*xnorm(numprim+5)
         coefpb(numprim+6,nbasis+3)=coefp(numprim+6)*xnorm(numprim+6)
         numprim=numprim+mult(abs(mssh(i)))
       else if (mssh(i).eq.-3) then ! mapping for pure 7f
         coefpb(numprim+1,nbasis+2)=coefp(numprim+1)*xnorm(numprim+1)*(-sqrt(6.0d0)/4.0d0)
         coefpb(numprim+1,nbasis+6)=coefp(numprim+1)*xnorm(numprim+1)*(sqrt(10.0d0)/4.0d0)
         coefpb(numprim+2,nbasis+3)=coefp(numprim+2)*xnorm(numprim+2)*(-sqrt(6.0d0)/4.0d0)
         coefpb(numprim+2,nbasis+7)=coefp(numprim+2)*xnorm(numprim+2)*(-sqrt(10.0d0)/4.0d0)
         coefpb(numprim+3,nbasis+1)=coefp(numprim+3)*xnorm(numprim+3)
         coefpb(numprim+4,nbasis+2)=coefp(numprim+4)*xnorm(numprim+4)*(-sqrt(30.0d0)/20.0d0)
         coefpb(numprim+4,nbasis+6)=coefp(numprim+4)*xnorm(numprim+4)*(-3.0d0*sqrt(2.0d0)/4.0d0)
         coefpb(numprim+5,nbasis+3)=coefp(numprim+5)*xnorm(numprim+5)*(-sqrt(30.0d0)/20.0d0)
         coefpb(numprim+5,nbasis+7)=coefp(numprim+5)*xnorm(numprim+5)*(3.0d0*sqrt(2.0d0)/4.0d0)
         coefpb(numprim+6,nbasis+1)=coefp(numprim+6)*xnorm(numprim+6)*(-3.0d0*sqrt(5.0d0)/10.0d0)
         coefpb(numprim+6,nbasis+4)=coefp(numprim+6)*xnorm(numprim+6)*(sqrt(3.0d0)/2.0d0)
         coefpb(numprim+7,nbasis+2)=coefp(numprim+7)*xnorm(numprim+7)*(sqrt(30.0d0)/5.0d0)
         coefpb(numprim+8,nbasis+3)=coefp(numprim+8)*xnorm(numprim+8)*(sqrt(30.0d0)/5.0d0)
         coefpb(numprim+9,nbasis+1)=coefp(numprim+9)*xnorm(numprim+9)*(-3.0d0*sqrt(5.0d0)/10.0d0)
         coefpb(numprim+9,nbasis+4)=coefp(numprim+9)*xnorm(numprim+9)*(-sqrt(3.0d0)/2.0d0)
         coefpb(numprim+10,nbasis+5)=coefp(numprim+10)*xnorm(numprim+10)
         numprim=numprim+mult(abs(mssh(i)))
       else if (mssh(i).eq.-4) then ! mapping for pure 9f
         coefpb(numprim+1 ,nbasis+1)=coefp(numprim+1 )*xnorm(numprim+1 )
         coefpb(numprim+2 ,nbasis+3)=coefp(numprim+2 )*xnorm(numprim+2 )*(sqrt(70.0d0)/7.0d0)
         coefpb(numprim+3 ,nbasis+1)=coefp(numprim+3 )*xnorm(numprim+3 )*(-3.0d0*sqrt(105.0d0)/35.0d0)
         coefpb(numprim+3 ,nbasis+4)=coefp(numprim+3 )*xnorm(numprim+3 )*(-3.0d0*sqrt(21.0d0)/14.0d0)
         coefpb(numprim+4 ,nbasis+3)=coefp(numprim+4 )*xnorm(numprim+4 )*(-3.0d0*sqrt(70.0d0)/28.0d0)
         coefpb(numprim+4 ,nbasis+7)=coefp(numprim+4 )*xnorm(numprim+4 )*(-sqrt(10.0d0)/4.0d0)
         coefpb(numprim+5 ,nbasis+1)=coefp(numprim+5 )*xnorm(numprim+5 )*(3.0d0/8.0d0)
         coefpb(numprim+5 ,nbasis+4)=coefp(numprim+5 )*xnorm(numprim+5 )*(sqrt(5.0d0)/4.0d0)
         coefpb(numprim+5 ,nbasis+8)=coefp(numprim+5 )*xnorm(numprim+5 )*(sqrt(35.0d0)/8.0d0)
         coefpb(numprim+6 ,nbasis+2)=coefp(numprim+6 )*xnorm(numprim+6 )*(sqrt(70.0d0)/7.0d0)
         coefpb(numprim+7 ,nbasis+5)=coefp(numprim+7 )*xnorm(numprim+7 )*(3.0d0*sqrt(7.0d0)/7.0d0)
         coefpb(numprim+8 ,nbasis+2)=coefp(numprim+8 )*xnorm(numprim+8 )*(-3.0d0*sqrt(14.0d0)/28.0d0)
         coefpb(numprim+8 ,nbasis+6)=coefp(numprim+8 )*xnorm(numprim+8 )*(-3.0d0*sqrt(2.0d0)/4.0d0)
         coefpb(numprim+9 ,nbasis+5)=coefp(numprim+9 )*xnorm(numprim+9 )*(-sqrt(35.0d0)/14.0d0)
         coefpb(numprim+9 ,nbasis+9)=coefp(numprim+9 )*xnorm(numprim+9 )*(-sqrt(5.0d0)/2.0d0)
         coefpb(numprim+10,nbasis+1)=coefp(numprim+10)*xnorm(numprim+10)*(-3.0d0*sqrt(105.0d0)/35.0d0)
         coefpb(numprim+10,nbasis+4)=coefp(numprim+10)*xnorm(numprim+10)*(3.0d0*sqrt(21.0d0)/14.0d0)
         coefpb(numprim+11,nbasis+3)=coefp(numprim+11)*xnorm(numprim+11)*(-3.0d0*sqrt(14.0d0)/28.0d0)
         coefpb(numprim+11,nbasis+7)=coefp(numprim+11)*xnorm(numprim+11)*(3.0d0*sqrt(2.0d0)/4.0d0)
         coefpb(numprim+12,nbasis+1)=coefp(numprim+12)*xnorm(numprim+12)*(3.0d0*sqrt(105.0d0)/140.0d0)
         coefpb(numprim+12,nbasis+8)=coefp(numprim+12)*xnorm(numprim+12)*(-3.0d0*sqrt(3.0d0)/4.0d0)
         coefpb(numprim+13,nbasis+2)=coefp(numprim+13)*xnorm(numprim+13)*(-3.0d0*sqrt(70.0d0)/28.0d0)
         coefpb(numprim+13,nbasis+6)=coefp(numprim+13)*xnorm(numprim+13)*(sqrt(10.0d0)/4.0d0)
         coefpb(numprim+14,nbasis+5)=coefp(numprim+14)*xnorm(numprim+14)*(-sqrt(35.0d0)/14.0d0)
         coefpb(numprim+14,nbasis+9)=coefp(numprim+14)*xnorm(numprim+14)*(sqrt(5.0d0)/2.0d0)
         coefpb(numprim+15,nbasis+1)=coefp(numprim+15)*xnorm(numprim+15)*(3.0d0/8.0d0)
         coefpb(numprim+15,nbasis+4)=coefp(numprim+15)*xnorm(numprim+15)*(-sqrt(5.0d0)/4.0d0)
         coefpb(numprim+15,nbasis+8)=coefp(numprim+15)*xnorm(numprim+15)*(sqrt(35.0d0)/8.0d0)
         numprim=numprim+mult(abs(mssh(i)))
       end if
     end do
     nbasis=nbasis+mult(mssh(i))
   end do

!! max num prim per basis function !!
   mmax=0
   do i=1,ncshell
     ii=mnsh(i)
     if(mssh(i).le.-2) ii=3*ii
     if(mssh(i).le.-4) ii=2*ii
     if(ii.gt.mmax) mmax=ii
   end do
   mmax=mmax+1
   allocate(nprimbas(mmax,nbasis))

   nprimbas=0
   do i=1,nbasis
     npb=0
     do k=1,numprim
       if(abs(coefpb(k,i)).gt.TOL) then
         npb=npb+1
         nprimbas(npb,i)=k
       end if
     end do
   end do

!! calculating overlap matrix !!
   call do_overlap()

!! calculating S^1/2 and S^-1/2 !!
   allocate(s12p(nbasis,nbasis),s12m(nbasis,nbasis))
   call build_Smp(nbasis,s,s12m,s12p,0)

!! deallocating auxiliary arrays !!
   deallocate(coefp,xnorm)
   deallocate(mnsh,iatsh,mssh)
   deallocate(expsh,c1,c2)

   END SUBROUTINE build_basis

!! ***** !!

!! ********************************************************************* !!
!! subroutine: do_overlap                                                !!
!! purpose: primitive-Gaussian overlap matrix sp(numprim,numprim), via   !!
!! the closed-form Gaussian-product/binomial-expansion formula per       !!
!! Cartesian direction (screening primitive pairs that are exactly zero  !!
!! by symmetry along any direction), then contracted through coefpb      !!
!! into the basis-function AO overlap matrix S(nbasis,nbasis). Called    !!
!! once from build_basis().                                              !!
!! arguments: none (numprim/nbasis/coord/nlm/expp/coefpb via module,     !!
!! output S via module)                                                  !!
!! author: PSalse.                                                       !!
!! ********************************************************************* !!
   subroutine do_overlap()
   IMPLICIT DOUBLE PRECISION(A-H,O-Z)
   real*8, allocatable ::sp(:,:)

!! Not worth OMP... !!
   allocate(sp(numprim,numprim))
   allocate(s(nbasis,nbasis))
   do ia=1,numprim
     do ib=1,ia
       sp(ia,ib)=primitive_overlap(expp(ia),nlm(ia,:),coord(:,iptoat(ia)),expp(ib),nlm(ib,:),coord(:,iptoat(ib)))
       if(ia.ne.ib) sp(ib,ia)=sp(ia,ib)
     end do
   end do

!! contract primitive overlaps into the basis-function overlap matrix !!
   do i=1,nbasis
     do j=1,i
       S(i,j)=0.0d0
       k=1
       do while(nprimbas(k,i).ne.0)
         l=1
         do while(nprimbas(l,j).ne.0)
           S(i,j)=S(i,j)+coefpb(nprimbas(k,i),i)*coefpb(nprimbas(l,j),j)*sp(nprimbas(k,i),nprimbas(l,j))
           l=l+1
         end do
         k=k+1
       end do
       if(i.ne.j) s(j,i)=s(i,j)
     end do
   end do
   deallocate(sp)
   end subroutine do_overlap

!! ----------------------------------------------------------------------
!! function: primitive_overlap
!! Overlap integral of two Cartesian Gaussian primitives,
!! x^l y^m z^n exp(-alpha r^2) with r from each centre, without their
!! normalization. Exactly zero when the symmetry along one direction makes
!! it zero.
!! arguments:
!!   ea,eb (in)  exponents
!!   la,lb (in)  (3) powers of x, y and z
!!   ra,rb (in)  (3) centres (bohr)
!! author: PSalse, MGimf
!! ----------------------------------------------------------------------
   pure function primitive_overlap(ea,la,ra,eb,lb,rb) result(do_ov)
   implicit none
   real*8, intent(in) :: ea,eb,ra(3),rb(3)
   integer, intent(in) :: la(3),lb(3)
   real*8, parameter :: PI=4.0d0*DATAN(1.0d0),TOL=1.0d-8
   real*8 :: do_ov,AminusB(3),gamma_p,eta_p,sum_i,sum_r,facij,xfac
   integer :: ixyz,ii,i1,i2,j1,j2,j,ir

!! screening: skip pairs exactly zero by symmetry along one direction !!
   do_ov=0.0d0
   do ixyz=1,3
     AminusB(ixyz)=ra(ixyz)-rb(ixyz)
     ii=mod(la(ixyz)+lb(ixyz),2)
     if(abs(AminusB(ixyz)).lt.TOL.and.ii.ne.0) return
   end do
   gamma_p=ea+eb
   eta_p=(ea*eb)/gamma_p
   do_ov=PI**(3.0d0/2.0d0)/gamma_p**(3.0d0/2.0d0)
   do ixyz=1,3 !! accumulate the overlap integral along all 3 directions !!
     do_ov=do_ov*fact(la(ixyz))*fact(lb(ixyz))/(2.0d0**(la(ixyz)+lb(ixyz)))
     if(abs(AminusB(ixyz)).gt.TOL) do_ov=do_ov*exp(-eta_p*AminusB(ixyz)**2.0d0)
     sum_i=0.0d0
     do i1=0,la(ixyz)/2
       j1=la(ixyz)-2*i1
       do i2=0,lb(ixyz)/2
         j2=lb(ixyz)-2*i2
         j=j1+j2
         facij=fact(i1)*fact(j1)*fact(i2)*fact(j2)*ea**(la(ixyz)-i1)*eb**(lb(ixyz)-i2)
         sum_r=0.0d0
         if(abs(AminusB(ixyz)).gt.TOL) then !! avoid 0^0 !!
           do ir=0,j/2
             xfac=eta_p**(j-ir)*(2.0d0*AminusB(ixyz))**(j-2*ir)/(fact(ir)*fact(j-2*ir))
             if(MOD(ir,2).ne.0) xfac=-xfac
             sum_r=sum_r+xfac
           end do
         else if(mod(j,2).eq.0) then
           sum_r=eta_p**(j/2)/fact(j/2)
           if(mod(j/2,2).ne.0) sum_r=-sum_r
         end if
         if(MOD(j1,2).ne.0) sum_r=-sum_r
         sum_i=sum_i+sum_r*fact(j)/facij
       end do
     end do
     do_ov=do_ov*sum_i
   end do
   end function primitive_overlap

!! ----------------------------------------------------------------------
!! subroutine: position_integrals
!! Analytic integrals of x, y, z and r^2, from an origin, between every
!! pair of basis functions. With b on centre B and x = (x-B) + B, x*b is
!! b with one power more of x, plus B*b, and the same twice for x^2: they
!! are sums of overlaps of primitives with powers l, l+1 and l+2.
!! arguments:
!!   orig (in)  (3) origin (bohr)
!!   dip  (out) (nbasis,nbasis,3) integrals of x, y and z
!!   r2   (out) (nbasis,nbasis) integrals of x^2+y^2+z^2
!! author: MGimf
!! ----------------------------------------------------------------------
   subroutine position_integrals(orig,dip,r2)
   implicit none
   real*8, intent(in) :: orig(3)
   real*8, intent(out) :: dip(nbasis,nbasis,3),r2(nbasis,nbasis)
!! pairs of primitives whose product is below exp(-xfar) are left out !!
   real*8, parameter :: xfar=60.0d0
   real*8, allocatable :: col(:,:)
   real*8 :: ra(3),rb(3),b(3),ea,eb,cf,s0,s1,s2
   integer :: ipmax(nbasis),la(3),lb(3),l1(3),mu,nu,ia,ib,k,l,ix

!! last primitive of the functions 1 to nu !!
   k=0
   do nu=1,nbasis
     do l=1,mmax
       k=max(k,nprimbas(l,nu))
     end do
     ipmax(nu)=k
   end do

!! col: integrals of every primitive with the function nu !!
!$OMP PARALLEL PRIVATE(col,ra,rb,b,ea,eb,cf,s0,s1,s2,la,lb,l1,mu,ia,ib,k,l,ix)
   allocate(col(numprim,4))
!$OMP DO SCHEDULE(DYNAMIC)
   do nu=1,nbasis
     col=0.0d0
     l=1
     do while(nprimbas(l,nu).ne.0)
       ib=nprimbas(l,nu)
       cf=coefpb(ib,nu)
       eb=expp(ib)
       lb=nlm(ib,:)
       rb=coord(:,iptoat(ib))
       b=rb-orig
       do ia=1,ipmax(nu)
         ea=expp(ia)
         ra=coord(:,iptoat(ia))
         if(ea*eb/(ea+eb)*sum((ra-rb)**2).gt.xfar) cycle
         la=nlm(ia,:)
         s0=primitive_overlap(ea,la,ra,eb,lb,rb)
         do ix=1,3
           l1=lb
           l1(ix)=lb(ix)+1
           s1=primitive_overlap(ea,la,ra,eb,l1,rb)
           l1(ix)=lb(ix)+2
           s2=primitive_overlap(ea,la,ra,eb,l1,rb)
           col(ia,ix)=col(ia,ix)+cf*(s1+b(ix)*s0)
           col(ia,4)=col(ia,4)+cf*(s2+2.0d0*b(ix)*s1+b(ix)*b(ix)*s0)
         end do
       end do
       l=l+1
     end do
     do mu=1,nu
       dip(mu,nu,:)=0.0d0
       r2(mu,nu)=0.0d0
       k=1
       do while(nprimbas(k,mu).ne.0)
         ia=nprimbas(k,mu)
         dip(mu,nu,:)=dip(mu,nu,:)+coefpb(ia,mu)*col(ia,1:3)
         r2(mu,nu)=r2(mu,nu)+coefpb(ia,mu)*col(ia,4)
         k=k+1
       end do
     end do
   end do
!$OMP END DO
   deallocate(col)
!$OMP END PARALLEL
   do nu=1,nbasis
     do mu=1,nu-1
       dip(nu,mu,:)=dip(mu,nu,:)
       r2(nu,mu)=r2(mu,nu)
     end do
   end do
   end subroutine position_integrals

   END MODULE basis_set 

!! ***** !!

   MODULE ao_matrices
   DOUBLE PRECISION, ALLOCATABLE :: c(:,:), p(:,:)
   DOUBLE PRECISION, ALLOCATABLE :: cb(:,:)
   DOUBLE PRECISION, ALLOCATABLE :: ps(:,:), pa(:,:), pb(:,:)
   DOUBLE PRECISION, ALLOCATABLE :: c_no(:,:), occ_no(:,:)
! c(igr,igr) -> alpha MO coefficients
! p(igr,igr) -> density matrix
! cb(igr,igr) -> beta MO coefficients
! pa(igr,igr) -> alpha density matrix
! pb(igr,igr) -> beta density matrix
! ps(igr,igr) -> spin density matrix (pa-pb)
! c_no(igr,igr) -> natural orbital coefficients
! occ_no(igr,igr) -> natural orbital occupation values
! igr is the number of basis functions

   CONTAINS

!! ********************************************************************* !!
!! subroutine: build_ao_matrices                                         !!
!! purpose: allocates the ao_matrices module's MO-coefficient/density-   !!
!! matrix arrays (c/p/cb/ps/pa/pb/c_no/occ_no) to the actual basis size. !!
!! called from input2.f's input(), right after igr becomes known --      !!
!! same pattern effao_mod/nao_mod's own allocate_* subroutines          !!
!! follow, just predating that naming convention.                        !!
!! arguments: igr (in) -- number of basis functions                      !!
!! author: MMO                                                           !!
!! ********************************************************************* !!
   SUBROUTINE build_ao_matrices(igr)

   ALLOCATE(c(igr,igr),p(igr,igr))
   ALLOCATE(cb(igr,igr))
   ALLOCATE(ps(igr,igr),pa(igr,igr),pb(igr,igr))
   ALLOCATE(c_no(igr,igr),occ_no(igr,igr))

   END SUBROUTINE build_ao_matrices

   END MODULE ao_matrices

!! ***** !!

!! ----------------------------------------------------------------------
!! module: iao_mod
!! The intrinsic atomic orbitals of the IAO atoms, filled by toiao (iao.f).
!! Alpha and beta have their own IAOs, so an open shell needs a second set
!! of atomic overlap matrices, satb: it is allocated only then, and the
!! analyses take it for the beta density.
!!   mxe,mxc   largest number of exponents and functions of a free-atom
!!             shell (iao_data.f)
!!   niao      number of IAOs of each spin
!!   iaoat     (niao) atom of each IAO
!!   ciao      (nbasis,niao,2) IAO coefficients, alpha and beta (the alpha
!!             ones alone in a closed shell)
!!   satb      (nbasis,nbasis,natoms) atomic overlap matrices of beta
!!   s12,smin  overlaps of the free-atom functions with the basis functions
!!             (nbasis,niao) and among them (niao,niao), only inside toiao
!!   lblock    .true. once the iao block of the results file is written: IAO
!!             in # METHOD and IAO-REVISED in # OSLO have the same one
!! author: MGimf
!! ----------------------------------------------------------------------
   MODULE iao_mod
   implicit none
   integer, parameter :: mxe=20,mxc=4
   integer :: niao=0
   integer, allocatable :: iaoat(:)
   double precision, allocatable :: ciao(:,:,:),satb(:,:,:)
   double precision, allocatable :: s12(:,:),smin(:,:)
   logical :: lblock=.false.
   END MODULE iao_mod

!! ***** !!

!! ----------------------------------------------------------------------
!! module: ecp_core_mod
!! The core densities of the atoms with an ECP, loaded once by
!! rho_core_setup (ecp_core.f). ncore_atoms = 0 until then, and without
!! ECPs.
!! author: MGimf
!! ----------------------------------------------------------------------
   MODULE ecp_core_mod
   IMPLICIT NONE
!! Core densities of the ECP atoms (rho_core_setup), added to the valence
!! density by core_at_point: ln(rho_core) at core_npt points uniform in
!! ln(r) and its natural-spline second derivatives (ecp_core_data.f)
!! ncore_atoms -> number of ECP atoms
!! core_atom   -> (ncore_atoms) their atom numbers
!! core_x0, core_dx, core_kappa -> (ncore_atoms) first ln(r), step,
!!                tail decay rate
!! core_y, core_y2 -> (core_npt,ncore_atoms) ln(rho_core), second derivatives
   INTEGER, PARAMETER :: core_npt=300
   INTEGER :: ncore_atoms=0
   INTEGER, ALLOCATABLE :: core_atom(:)
   DOUBLE PRECISION, ALLOCATABLE :: core_x0(:), core_dx(:), core_kappa(:)
   DOUBLE PRECISION, ALLOCATABLE :: core_y(:,:), core_y2(:,:)
   END MODULE ecp_core_mod

!! ----------------------------------------------------------------------
!! module: qtaim_mod
!! The electron density written as a sum of squares,
!! rho(r) = sum_k rho_occ(k) phi_k(r)^2 with phi_k = sum_mu rho_vec(mu,k)
!! chi_mu, from the eigenvectors of the density matrix P (any density in
!! p: SCF, total UHF/UKS, correlated). Built once by rho_factor_setup
!! (qtaim.f), read by every density evaluation of QTAIM (rho_at_point).
!! author: MGimf
!! ----------------------------------------------------------------------
   MODULE qtaim_mod
   IMPLICIT NONE
!! nrho_vec  -> number of eigenvectors of P kept
!! rho_vec   -> (nbasis,nrho_vec) their AO coefficients
!! rho_occ   -> (nrho_vec) their eigenvalues
!! rho_vt    -> (nrho_vec,nbasis) rho_vec transposed, for the density and
!!              gradient evaluations (one basis function at a time)
   INTEGER :: nrho_vec=0
   DOUBLE PRECISION, ALLOCATABLE :: rho_vec(:,:), rho_occ(:), rho_vt(:,:)
!! Critical points of the density (cp_search)
!! ncp       -> number found
!! cp_xyz    -> (3,ncp) positions (bohr)
!! cp_sig    -> (ncp) signature: -3 attractor, -1 bond, +1 ring, +3 cage,
!!              0 degenerate (a Hessian eigenvalue below 1e-8)
!! cp_atom   -> (ncp) the nucleus of a nuclear attractor, 0 otherwise
!! cp_rho, cp_lap -> (ncp) density and Laplacian
!! cp_eig    -> (3,ncp) Hessian eigenvalues, ascending
!! cp_ends   -> (2,ncp) the two attractors (critical points) a bond
!!              critical point joins, 0 for the other types
!! cp_ph_ok  -> Poincare-Hopf relation satisfied
!! cp_beta   -> (ncp) radius of the beta-sphere of an attractor (beta_setup),
!!              a sphere whose every point traces back to it; 0 until set
!!              and for the other types
!! cp_bpl    -> (ncp) length of the bond path of a bond critical point
!!              (bohr), the two gradient paths to its attractors; 0 for the
!!              other types
!! cp_nring  -> (ncp) number of atoms around a ring or cage critical point
!!              (cp_rings), 0 for the other types, -1 when not determined
!! cp_ring   -> (cp_maxring,ncp) those atoms: in order around a ring, by
!!              atom number around a cage
   INTEGER, PARAMETER :: cp_maxring=32
   INTEGER :: ncp=0
   LOGICAL :: cp_ph_ok=.false.
   DOUBLE PRECISION, ALLOCATABLE :: cp_xyz(:,:), cp_rho(:), cp_lap(:)
   DOUBLE PRECISION, ALLOCATABLE :: cp_eig(:,:), cp_beta(:), cp_bpl(:)
   INTEGER, ALLOCATABLE :: cp_nring(:), cp_ring(:,:)
!! Gradient paths (gp_trace): local error allowed per integration step
!! (bohr) and the capture radius of an attractor without a beta-sphere
   DOUBLE PRECISION :: gp_tol=1.0d-6
   DOUBLE PRECISION, PARAMETER :: gp_rcap=0.05d0
!! Atomic surfaces along rays (surf_atom): precision of a crossing (bohr),
!! the density where a ray ends and its largest length (bohr), the most
!! crossings of a ray with the atomic surface
   DOUBLE PRECISION :: surf_tol=1.0d-3
   DOUBLE PRECISION, PARAMETER :: surf_rhoend=1.0d-8, surf_rmax=15.0d0
   INTEGER, PARAMETER :: surf_maxcross=5
   INTEGER, ALLOCATABLE :: cp_sig(:), cp_atom(:), cp_ends(:,:)
!! Basin grid (qtaim_grid): every atom's rays along qg_nang Lebedev
!! directions, each with qg_nin Gauss-Legendre points inside the inner
!! sphere and qg_nout shared out over the stretches of the ray inside the
!! basin, in the variable x of the mapping r = qg_rm (1+x)/(1-x). A basin
!! whose |L(A)| is above qg_ltol (set by the preset) gets more grids of
!! turned rays for its part beyond the inner sphere, combined with the
!! smallest weights (sum 1) that make L(A) zero: qg_nmin grids, and one
!! more at a time, up to qg_ngrid, while the sum of the squared weights is
!! above qg_cwmax
!! qg_p, qg_w -> (3,points) and (points) every point (bohr) and its weight,
!!               atom after atom, for grid_setup
!! qg_npts    -> (natoms) points of each atom
!! qg_ngr     -> (natoms) grids combined for each atom (1, or qg_nmin to
!!               qg_ngrid)
   INTEGER :: qg_nang=590, qg_nin=40, qg_nout=40
   INTEGER, PARAMETER :: qg_nmin=3, qg_ngrid=8
   DOUBLE PRECISION, PARAMETER :: qg_cwmax=0.5d0
   DOUBLE PRECISION :: qg_rm=0.5d0, qg_ltol=1.0d-3
   DOUBLE PRECISION, ALLOCATABLE :: qg_p(:,:), qg_w(:)
   INTEGER, ALLOCATABLE :: qg_npts(:), qg_ngr(:)
!! Integration quality of every basin (qtaim_grid), as AIMAll prints it
!! qg_lagr    -> (natoms) L(A) = -1/4 of the integral of the Laplacian of
!!               the density (with the core densities) over the basin, zero
!!               for an exact zero-flux basin
!! qg_lagr1   -> (natoms) L(A) of the first grid, the measure of quality (a
!!               combined basin has qg_lagr = 0 by construction)
!! qg_err     -> (natoms) estimated error of the electrons of a combined
!!               basin (qg_combine), 0 for the others
!! qg_pop     -> (natoms) valence electrons in the basin
!! qg_warn    -> |L(A)| above which a warning is printed, and the least
!!               |sum of qg_pop - electrons| that prints one
!! qg_warn_at -> that sum may also reach qg_warn_at per atom
   DOUBLE PRECISION, ALLOCATABLE :: qg_lagr(:), qg_pop(:)
   DOUBLE PRECISION, ALLOCATABLE :: qg_lagr1(:), qg_err(:)
   DOUBLE PRECISION, PARAMETER :: qg_warn=1.0d-2, qg_warn_at=1.0d-3
   END MODULE qtaim_mod

!! ***** !!

   MODULE integration_grid
   INTEGER :: Nrad,Nang
   DOUBLE PRECISION :: pha, phb, rr00
!! the 32 Lebedev-Laikov grids (Lebedev-Laikov.F); maxang = the largest !!
   INTEGER, PARAMETER :: maxang=5810
   DIMENSION :: leved(32)
   DATA leved/6,14,26,38,50,74,86,110,146,170,194,230,266,302,350,434,590,770,974,&
   1202,1454,1730,2030,2354,2702,3074,3470,3890,4334,4802,5294,5810/
   DOUBLE PRECISION,dimension(maxang):: th,ph,w
   DOUBLE PRECISION,dimension(500):: wr,xr  
!! radial points and weights of each atom, (nrad,natoms), of the grid    !!
!! that grid_setup built last (atom_radial_grids, atomic_grids.f90)      !!
   DOUBLE PRECISION, ALLOCATABLE :: rad_r(:,:), rad_w(:,:)
!! angular points of each shell of each atom, rad_n(nrad,natoms), and    !!
!! the angular grid they are: the points i=1,rad_n(k,A) of shell k are    !!
!! at the angles ang_th(i,is), ang_ph(i,is) with weights ang_w(i,is),     !!
!! is=rad_set(k,A)                                                       !!
   INTEGER, ALLOCATABLE :: rad_n(:,:), rad_set(:,:)
   DOUBLE PRECISION, ALLOCATABLE :: ang_th(:,:), ang_ph(:,:), ang_w(:,:)
!! one-electron grid given in # GRID (RADIAL/ANGULAR), 0 = default, and  !!
!! its named preset (blank = none: QUADRATURE LEGACY without PRESET, and   !!
!! the analyses with a grid of their own). ipreset_in = 1 when PRESET was !!
!! given, otherwise it is the default. Set by read_input.f's read_grid,   !!
!! used by build_integration_grid                                         !!
   INTEGER :: nrad_in=0, nang_in=0, ipreset_in=0
   CHARACTER(len=12) :: grid_preset=' '
!! the presets: the same names for every atomic definition, with the      !!
!! sizes that suit its kind of grid. One column per name.                 !!
!! Shells around each atom (TFVC, BECKE, BECKE-RHO, HIRSH, HIRSH-IT):     !!
!! radial and angular points, with the quadrature preset_quad and pruning !!
   INTEGER, PARAMETER :: npreset=3
   CHARACTER(len=12), PARAMETER :: preset_names(npreset)= &
     (/'DEFAULT     ','LARGE       ','VERYLARGE   '/)
   INTEGER, PARAMETER :: preset_nrad(npreset)=(/ 75, 100,  150/)
   INTEGER, PARAMETER :: preset_nang(npreset)=(/590, 974, 1454/)
   CHARACTER(len=12), PARAMETER :: preset_quad='M4'
!! Rays inside each basin (QTAIM): rays per atom, points per ray inside   !!
!! the inner sphere and beyond it, and the |L(A)| above which the grids   !!
!! of a basin are combined (below it the charge error follows L(A),       !!
!! whatever the rays). QTAIM without PRESET takes the first column        !!
   INTEGER, PARAMETER :: qpreset_nang(npreset)=(/590, 2030, 5810/)
   INTEGER, PARAMETER :: qpreset_nin(npreset) =(/ 40,   40,   80/)
   INTEGER, PARAMETER :: qpreset_nout(npreset)=(/ 40,   40,   80/)
   DOUBLE PRECISION, PARAMETER :: qpreset_ltol(npreset)= &
     (/1.0d-3, 2.0d-4, 2.0d-4/)
!! radial quadrature of the one-electron grid (QUADRATURE in # GRID), one !!
!! of radial_names in atomic_grids.f90; LEGACY: the points of quad, the   !!
!! grid of ENPART, POLAR and DFT-DM1                                      !!
   CHARACTER(len=12) :: radial_quad='LEGACY'
!! 1 = fewer angular points near the nucleus and far from it (PRUNING in !!
!! # GRID, shell_points in atomic_grids.f90); never with LEGACY          !!
   INTEGER :: iprune=0
!! the points of atom A are ipt0(A)+1 to ipt0(A+1) of the grid that      !!
!! grid_setup built last (set_atom_blocks): nrad*nang each, except QTAIM, !!
!! whose basins may hold different numbers of points (qtaim_mod qg_npts) !!
   INTEGER, ALLOCATABLE :: ipt0(:)
!! ECP core electrons moved into each atom's domain when an atomic      !!
!! definition counts the core densities where they lie (QTAIM, TFVCALL): !!
!! the other atoms' cores inside it minus its own core outside it. The   !!
!! charge printers subtract it, the populations, LI and DI stay those    !!
!! of the orbitals. Allocated only by such a definition (core_moved_set) !!
   DOUBLE PRECISION, ALLOCATABLE :: core_moved(:)
! Nrad -> number of radial points in the atomic grid
! Nang -> number of angular points in the atomic grid
! pha -> rotated grid for zero-error (first roration)
! phb -> rotated grid for zero-error (second rotation)
! rr00 -> nuclear distance at which half of the radial points have been distributed
! th(nang) -> theta: angular coordinate for a given angular plane of points
! ph(nang) -> phi: angular coordinate for a given angular plane of points
! w(nang) -> Lebedev weight of each angular point
! wr(nrad) -> radial weights built by quad, the same for all atoms
! xr(nrad) -> radial points built by quad, the same for all atoms

   CONTAINS

!! ********************************************************************* !!
!! subroutine: set_atom_blocks                                           !!
!! purpose: the first point of every atom's block in the grid that       !!
!! grid_setup builds (ipt0): the points of all its shells (rad_n), or     !!
!! those of each QTAIM basin (qg_npts) once qtaim_grid has built them.    !!
!! arguments:                                                            !!
!!   nat0 (in) -- number of atoms                                        !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   SUBROUTINE set_atom_blocks(nat0)
   use qtaim_mod, only: qg_npts
   integer, intent(in) :: nat0
   integer :: i
   if(allocated(ipt0)) deallocate(ipt0)
   allocate(ipt0(nat0+1))
   ipt0(1)=0
   do i=1,nat0
     if(allocated(qg_npts)) then
       ipt0(i+1)=ipt0(i)+qg_npts(i)
     else
       ipt0(i+1)=ipt0(i)+sum(rad_n(:,i))
     end if
   end do
   END SUBROUTINE set_atom_blocks

!! ********************************************************************* !!
!! function: grid_points                                                 !!
!! purpose: the number of points of the grid grid_setup will build: the !!
!! sum of the QTAIM basins' points once qtaim_grid has built them, that  !!
!! of the shells of all atoms (rad_n) with a new radial quadrature, else !!
!! nrad*nang per atom.                                                   !!
!! arguments:                                                            !!
!!   nat0 (in) -- number of atoms                                        !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   INTEGER FUNCTION grid_points(nat0)
   use qtaim_mod, only: qg_npts
   integer, intent(in) :: nat0
   if(allocated(qg_npts)) then
     grid_points=sum(qg_npts(1:nat0))
   else if(radial_quad.ne.'LEGACY') then
     grid_points=sum(rad_n(:,1:nat0))
   else
     grid_points=nat0*nrad*nang
   end if
   END FUNCTION grid_points

!! ********************************************************************* !!
!! function: preset_column                                               !!
!! purpose: the column of a preset in the tables above, 0 when the name  !!
!! is blank or not a preset.                                             !!
!! arguments:                                                            !!
!!   name (in) -- value of PRESET                                        !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   INTEGER FUNCTION preset_column(name)
   character(len=*), intent(in) :: name
   integer :: i
   preset_column=0
   do i=1,npreset
     if(name.eq.preset_names(i)) preset_column=i
   end do
   END FUNCTION preset_column

!! ********************************************************************* !!
!! subroutine: build_integration_grid                                    !!
!! purpose: picks the atom-centered one-electron grid (radial/angular    !!
!! points, rr00): the ENPART/POLAR high-accuracy defaults, the preset    !!
!! (preset_nrad, preset_nang, DEFAULT unless PRESET names another) or    !!
!! the grid of QUADRATURE LEGACY, each overridden by                     !!
!! # GRID's RADIAL/ANGULAR (nrad_in, nang_in); prints the choice, then   !!
!! builds the grid via quad(). QTAIM takes the sizes of its basin grid   !!
!! (qtaim_mod) from its own presets (qpreset_*, DEFAULT without PRESET), !!
!! overridden by ANGULAR (rays) and RADIAL (points per ray, half of them !!
!! inside the beta-sphere); only the angular part (the rays) comes from  !!
!! quad(). read_grid has stopped the runs that take no preset.           !!
!! arguments:                                                            !!
!!   ienpart, ipolar (in) -- select the high-accuracy defaults when any  !!
!!     is set                                                            !!
!!   iqtaim (in) -- QTAIM basin grid                                     !!
!! author: MMO, MGimf                                                    !!
!! ********************************************************************* !!
   SUBROUTINE build_integration_grid(ienpart, ipolar, iqtaim)
   use output_mod, only: print_value
   use qtaim_mod, only: qg_nang, qg_nin, qg_nout, qg_ltol
   character(len=12) :: cr0
   integer :: ip
   logical :: lchanged
   common /nat/ nat,igr,ifg,nocc,nalf,nb,kop

!! ENPART/POLAR defaults for high-accuracy one-el integrations !!
   if(ienpart.eq.1.or.ipolar.eq.1) then
     nrad=150
     nang=590
     rr00=0.500d0

!! the default grid up to 5.0, today QUADRATURE LEGACY without PRESET !!
   else
     nrad=40
     nang=146
     rr00=0.5d0
   end if

!! PRESET of # GRID, or the default one: its column, 0 without one !!
   ip=preset_column(grid_preset)
   if(ip.gt.0) then
     nrad=preset_nrad(ip)
     nang=preset_nang(ip)
   end if

!! # GRID's RADIAL/ANGULAR (already checked by read_grid) !!
   if(nrad_in.gt.0) nrad=nrad_in
   if(nang_in.gt.0) nang=nang_in

!! QTAIM: the basin grid's sizes, from the preset, then ANGULAR = rays !!
!! per atom and RADIAL = points per ray (even, checked by read_grid)    !!
   if(iqtaim.eq.1) then
     ip=max(ip,1)
     qg_nang=qpreset_nang(ip)
     qg_nin=qpreset_nin(ip)
     qg_nout=qpreset_nout(ip)
     qg_ltol=qpreset_ltol(ip)
     if(nang_in.gt.0) qg_nang=nang_in
     if(nrad_in.gt.0) then
       qg_nin=nrad_in/2
       qg_nout=nrad_in/2
     end if
     nrad=qg_nin+qg_nout
     nang=qg_nang
   end if

!! Rotation angles... they are zero for one-el part, just to be consistent !!
!! written as literals: a module subroutine can't include parameter.h  !!
!! (see do_overlap), so ZERO is not defined here                         !!
   pha=0.0d0
   phb=0.0d0

   call print_box('SETTING ATOMIC GRIDS FOR INTEGRATION')
   if(ip.gt.0) then
     if(iqtaim.eq.1) then
       lchanged=nang.ne.qpreset_nang(ip).or.nrad.ne.qpreset_nin(ip)+qpreset_nout(ip)
     else
       lchanged=nrad.ne.preset_nrad(ip).or.nang.ne.preset_nang(ip).or. &
         radial_quad.ne.preset_quad.or.iprune.eq.0
     end if
     if(lchanged) then
       call print_value('Grid preset',trim(preset_names(ip))//', with changes')
     else
       call print_value('Grid preset',trim(preset_names(ip)))
     end if
   end if
   call print_value('Radial points',nrad)
   call print_value('Angular points',nang)
   if(radial_quad.eq.'LEGACY') then
     write(cr0,'(f7.3)') rr00
     call print_value('r0',trim(adjustl(cr0)),'bohr')
   else
     call print_atomic_grid(nat)
   end if
   if(iqtaim.ne.1.and.radial_quad.eq.'LEGACY') &
     call print_value('Grid points',nrad*nang*nat)

   call quad(nrad,nang)

   END SUBROUTINE build_integration_grid

!! ---- !!

!! ********************************************************************* !!
!! subroutine: check_grid                                                !!
!! purpose: stops the run unless the grid is one quad() can build: 1-500 !!
!!   radial points (wr/xr hold 500) and a Lebedev-Laikov angular size    !!
!!   (leved(1:19); quad() builds nothing for any other value).           !!
!! arguments:                                                            !!
!!   nrad0, nang0 (in) -- radial and angular points asked for            !!
!!   where        (in) -- where they were given, for the message         !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   SUBROUTINE check_grid(nrad0,nang0,where)
   integer, intent(in) :: nrad0,nang0
   character(len=*), intent(in) :: where

   if(nrad0.lt.1.or.nrad0.gt.500) then
     write(*,'(2x,a,a,i0,a)') where,': RADIAL ',nrad0, &
       ' must be between 1 and 500'
     call apost_stop(' Invalid radial grid')
   end if
   if(all(leved.ne.nang0)) then
     write(*,'(2x,a,a,i0,a)') where,': ANGULAR ',nang0, &
       ' is not a Lebedev-Laikov grid; use one of'
     write(*,'(2x,16(1x,i0))') leved
     call apost_stop(' Invalid angular grid')
   end if

   END SUBROUTINE check_grid

   END MODULE integration_grid

!! ***** !!

!! ********************************************************************* !!
!! module: effao_mod                                                     !!
!! purpose: replaces the legacy 'common /effao/' block (nmax x nmax,     !!
!!   fixed at compile time regardless of the real system size). Holds    !!
!!   the effective-atomic-orbital population matrices used by effao.f,   !!
!!   print.f and ueos.f. Allocated to the actual (igr,nat) once those    !!
!!   are known from the .fchk, so there is no silent size cap anymore.   !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   MODULE effao_mod
   real*8, allocatable :: p0(:,:)    !! p0(igr,igr)    -- effective AO population matrix
   real*8, allocatable :: p0net(:,:) !! p0net(igr,nat) -- net population, per basis fn/atom
   real*8, allocatable :: p0gro(:,:) !! p0gro(igr,nat) -- gross population, per basis fn/atom
   real*8, allocatable :: p0fit(:,:) !! p0fit(igr,nat) -- fit (%) of each reprojected EFO (real space)
   integer, allocatable :: ip0(:)    !! ip0(nat)       -- per-atom effective AO bookkeeping
   real*8, allocatable :: p0coef(:,:,:)      !! p0coef(igr,igr,nat) -- per-fragment EFO coefficients (EOS real-space path),
                                             !! persists across ueffao3d_frag's per-fragment loop, unlike scratch p0
   real*8, allocatable :: p0poolcoef(:,:,:)  !! p0poolcoef(igr,igr,2) -- pooled+sorted+igr-truncated EFO coefficients per
                                             !! spin channel, built by eos_analysis, feeds the shared .fchk EFO writer
                                             !! (print.f's efo_fchk_write)
   real*8, allocatable :: p0rawcoef(:,:,:)   !! p0rawcoef(igr,igr,nat) -- the same EFOs before the fragment weight (real
                                             !! space): the cube file holds them times w_F
   real*8, allocatable :: p0poolraw(:,:,:)   !! p0poolraw(igr,igr,2) -- p0rawcoef pooled as p0poolcoef, for the
                                             !! unweighted EFO .fchk

   CONTAINS

   !! ********************************************************************* !!
   !! subroutine: allocate_effao                                            !!
   !! purpose: allocate the effao_mod arrays to the real system size.       !!
   !!   call once, right after igr/nat become known -- see input2.f, next   !!
   !!   to the existing call to build_ao_matrices(igr), which follows the   !!
   !!   same pattern for the ao_matrices module above.                      !!
   !! arguments:                                                            !!
   !!   igr (in) -- number of basis functions                               !!
   !!   nat (in) -- number of atoms                                         !!
   !! author: MGimf                                                         !!
   !! ********************************************************************* !!
   SUBROUTINE allocate_effao(igr,nat)
   integer, intent(in) :: igr,nat

   allocate(p0(igr,igr),p0net(igr,nat),p0gro(igr,nat),ip0(nat))
   allocate(p0fit(igr,nat))
   allocate(p0coef(igr,igr,nat),p0poolcoef(igr,igr,2))
   allocate(p0rawcoef(igr,igr,nat),p0poolraw(igr,igr,2))

   END SUBROUTINE allocate_effao

   END MODULE effao_mod

!! ***** !!

!! ********************************************************************* !!
!! module: nao_mod                                                       !!
!! purpose: replaces the legacy 'common /nao/' block (same nmax x nmax   !!
!!   cap as effao_mod above). Holds the natural-atomic-orbital matrices  !!
!!   used by effao.f and mulliken.f.                                     !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   MODULE nao_mod
   real*8, allocatable :: unao(:,:)  !! unao(igr,igr)  -- natural AO transformation matrix
   real*8, allocatable :: ssnao(:,:) !! ssnao(igr,igr) -- overlap matrix in the NAO basis

   CONTAINS

!! ********************************************************************* !!
!! subroutine: allocate_nao                                              !!
!! purpose: allocate the nao_mod arrays to the real system size. call    !!
!!   once, right after igr becomes known -- see allocate_effao above.    !!
!! arguments:                                                            !!
!!   igr (in) -- number of basis functions                               !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   SUBROUTINE allocate_nao(igr)
   integer, intent(in) :: igr

   allocate(unao(igr,igr),ssnao(igr,igr))

   END SUBROUTINE allocate_nao

   END MODULE nao_mod

!! ***** !!

!! ----------------------------------------------------------------------
!! module: version_mod
!! The release identity, in one place: printed in the banner (kiir) and
!! written in the results file (json_mod). Set version_date (and its ISO
!! form) to the release date when a version is released.
!! author: MGimf
!! ----------------------------------------------------------------------
   MODULE version_mod
   implicit none
   character(len=*), parameter :: version_number='5'
   character(len=*), parameter :: version_full='5.0.2'
   character(len=*), parameter :: version_date='15 December 2026'
   character(len=*), parameter :: version_date_iso='2026-12-15'
   END MODULE version_mod

!! ***** !!

!! ----------------------------------------------------------------------
!! module: elements_mod
!! Element symbols for the atom labels of the output, right-justified in
!! two characters (' H', 'He'): element_symbol(z), and element_label(z)
!! with a blank on each side ('  H ', ' He '), the four-character form of
!! the matrix and table rows. Atomic numbers outside 1-118 give '??'.
!! author: MGimf
!! ----------------------------------------------------------------------
   MODULE elements_mod
   implicit none
   character(len=2), parameter :: symbols(118) = (/ &
      ' H','He','Li','Be',' B',' C',' N',' O',' F','Ne', &
      'Na','Mg','Al','Si',' P',' S','Cl','Ar',' K','Ca', &
      'Sc','Ti',' V','Cr','Mn','Fe','Co','Ni','Cu','Zn', &
      'Ga','Ge','As','Se','Br','Kr','Rb','Sr',' Y','Zr', &
      'Nb','Mo','Tc','Ru','Rh','Pd','Ag','Cd','In','Sn', &
      'Sb','Te',' I','Xe','Cs','Ba','La','Ce','Pr','Nd', &
      'Pm','Sm','Eu','Gd','Tb','Dy','Ho','Er','Tm','Yb', &
      'Lu','Hf','Ta',' W','Re','Os','Ir','Pt','Au','Hg', &
      'Tl','Pb','Bi','Po','At','Rn','Fr','Ra','Ac','Th', &
      'Pa',' U','Np','Pu','Am','Cm','Bk','Cf','Es','Fm', &
      'Md','No','Lr','Rf','Db','Sg','Bh','Hs','Mt','Ds', &
      'Rg','Cn','Nh','Fl','Mc','Lv','Ts','Og' /)

   CONTAINS

!! ---- !!
   function element_symbol(iz) result(sym)
   integer, intent(in) :: iz
   character(len=2) :: sym
   sym='??'
   if(iz.ge.1.and.iz.le.118) sym=symbols(iz)
   end function element_symbol

!! ---- !!
   function element_label(iz) result(lab)
   integer, intent(in) :: iz
   character(len=4) :: lab
   lab=' '//element_symbol(iz)//' '
   end function element_label

   END MODULE elements_mod

!! ***** !!


!! ***** !!

!! ----------------------------------------------------------------------
!! module: json_mod
!! Writes the machine-readable results file <job>.apost.json while the
!! run proceeds (schema: docs/source/developer/json-output.md). The file
!! is written as <job>.apost.json.tmp and renamed when it is closed, at
!! the normal end of the run or by apost_stop, so the final name only
!! ever holds a complete file. Reals are written with 17 significant
!! digits (they read back as the same double), NaN or infinity as null.
!!   json_open(job,inp,fchk)       start the file (header written)
!!   json_begin_object(key)        open an object ('' inside an array)
!!   json_begin_array(key)         open an array
!!   json_end                      close the innermost object or array
!!   json_value(key,value)         real*8, integer, logical or text
!!   json_null(key)                a null value
!!   json_vector(key,v,n)          real*8, integer or text array
!!   json_matrix(key,a,n,m,lda)    real*8 n x m matrix, as a list of rows
!!   json_vector_or_null(key,v,lok,n)  real*8 or integer array, null
!!                                 where lok is false
!!   json_column(key,title,unit,decimals,lsigned)  one column description
!!                                 of a table (inside its columns array)
!!   json_index(key,kind,title,unit,decimals,spin,lsigned,role)
!!                                 adds the value just written under key
!!                                 (in the current object) to the index
!!   json_grid(kind,preset,quad,nr,na,lpruned,npts)  the one-electron grid,
!!                                 written by json_close as the top-level
!!                                 integration_grid block (blank preset or
!!                                 quad: null)
!!   json_close(status,message)    "normal" or "stopped"; writes the index
!!                                 and the run block, closes everything
!! author: MGimf
!! ----------------------------------------------------------------------
   MODULE json_mod
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: json_open, json_close, json_begin_object, json_begin_array, &
             json_end, json_value, json_null, json_vector, json_matrix, &
             json_index, json_is_open, json_vector_or_null, json_column, &
             json_run_id, json_atomic_weights, json_grid

   integer, parameter :: maxdepth=32
   integer :: iu=-1, depth=0
   logical :: is_open=.false.
   logical :: first(0:maxdepth)=.true.
   character(len=1) :: closer(0:maxdepth)=' '
!! key of each open container: the JSON Pointer of the current position !!
   character(len=64) :: keys(0:maxdepth)=' '
   character(len=:), allocatable :: final_name, temp_name
   character(len=:), allocatable :: job_name, inp_name, fchk_name
   character(len=25) :: run_date
!! run id: the start time and 4 hex digits of the system clock, written !!
!! to run.id and to the title line of the orbital .fchk files            !!
   character(len=30) :: run_id=' '

!! index entries, written by json_close (fields as in the index)       !!
   type index_entry
     character(len=128) :: id,analysis,path,title
     character(len=16) :: kind,unit,spin,role
     integer :: decimals
     logical :: signed
   end type index_entry
   type(index_entry), allocatable :: entries(:)
   integer :: nentries=0

!! cell functions of the Becke-type atomic weights (json_atomic_weights), !!
!! written by json_close; nweights=0: no such atomic definition          !!
   character(len=8) :: weights_profile=' '
   integer :: weights_stiffness=0, nweights=0
   real*8, allocatable :: weights_chi(:,:)

!! one-electron grid (json_grid), written by json_close; grid_npts=0: no !!
!! grid was built                                                        !!
   character(len=12) :: grid_kind=' ', grid_pre=' ', grid_quad=' '
   integer :: grid_nr=0, grid_na=0, grid_npts=0
   logical :: grid_pruned=.false.

   interface json_value
     module procedure value_real, value_int, value_logical, value_text
   end interface
   interface json_vector
     module procedure vector_real, vector_int, vector_text
   end interface
   interface json_vector_or_null
     module procedure vector_real_or_null, vector_int_or_null
   end interface

   CONTAINS

!! ---- !!
!! the run id (blank before json_open)                                  !!
   function json_run_id() result(id)
   character(len=:), allocatable :: id
   id=trim(run_id)
   end function json_run_id

!! ---- !!
   function to_lower(s) result(r)
   character(len=*), intent(in) :: s
   character(len=len(s)) :: r
   integer :: i
   r=s
   do i=1,len(s)
     if(s(i:i).ge.'A'.and.s(i:i).le.'Z') r(i:i)=achar(iachar(s(i:i))+32)
   end do
   end function to_lower

!! ---- !!
   logical function json_is_open()
   json_is_open=is_open
   end function json_is_open

!! ---- !!
!! start the file: remove any results file of an earlier run, then write !!
!! the header into the temporary file                                     !!
   subroutine json_open(job,inp,fchk)
   use version_mod, only: version_full, version_date_iso
   character(len=*), intent(in) :: job,inp,fchk
   integer :: ios,iold
   integer(kind=8) :: iclock
   character(len=4) :: hex4
   character(len=8) :: d
   character(len=10) :: t
   character(len=5) :: z
!! the file goes next to the .fchk (the job name may include a folder); !!
!! the names recorded in it are bare file names                         !!
   final_name=trim(job)//'.apost.json'
   temp_name=final_name//'.tmp'
   job_name=bare(job)
   inp_name=bare(inp)
   fchk_name=bare(fchk)
   call date_and_time(d,t,z)
   run_date=d(1:4)//'-'//d(5:6)//'-'//d(7:8)//'T'//t(1:2)//':'//t(3:4)// &
            ':'//t(5:6)//z(1:3)//':'//z(4:5)
   call system_clock(iclock)
   write(hex4,'(z4.4)') mod(iclock,65536)
   run_id=trim(run_date)//'/'//to_lower(hex4)
   open(newunit=iold,file=final_name,status='old',iostat=ios)
   if(ios.eq.0) close(iold,status='delete')
   open(newunit=iu,file=temp_name,status='replace',action='write', &
        iostat=ios)
   if(ios.ne.0) return
   is_open=.true.
   depth=0
   write(iu,'(a)',advance='no') '{'
   depth=1
   first(1)=.true.
   closer(1)='}'
   call json_value('schema','apost3d-results')
   call json_value('schema_version','1.3')
   call json_begin_object('program')
   call json_value('name','APOST-3D')
   call json_value('version',version_full)
   call json_value('version_date',version_date_iso)
   call json_end()
   end subroutine json_open

!! ---- !!
!! keep the cell functions of the Becke-type atomic weights (known only  !!
!! after the analyses block is open): json_close writes them as the      !!
!! top-level atomic_weights block                                        !!
   subroutine json_atomic_weights(profile,k,chi,n)
   character(len=*), intent(in) :: profile
   integer, intent(in) :: k,n
   real*8, intent(in) :: chi(n,n)
   weights_profile=profile
   weights_stiffness=k
   nweights=n
   if(allocated(weights_chi)) deallocate(weights_chi)
   allocate(weights_chi(n,n))
   weights_chi=chi
   end subroutine json_atomic_weights

!! ---- !!
!! keeps the description of the one-electron grid for json_close: the    !!
!! top-level integration_grid block                                      !!
   subroutine json_grid(kind,preset,quad,nr,na,lpruned,npts)
   character(len=*), intent(in) :: kind,preset,quad
   integer, intent(in) :: nr,na,npts
   logical, intent(in) :: lpruned
   grid_kind=kind
   grid_pre=preset
   grid_quad=quad
   grid_nr=nr
   grid_na=na
   grid_pruned=lpruned
   grid_npts=npts
   end subroutine json_grid

!! ---- !!
!! close every open container, write the atomic weights, the index and  !!
!! the run block, rename the file                                       !!
   subroutine json_close(status,message)
   use omp_lib, only: omp_get_max_threads
   character(len=*), intent(in) :: status,message
   if(.not.is_open) return
   do while(depth.gt.1)
     call json_end()
   end do
   if(grid_npts.gt.0) then
     call json_begin_object('integration_grid')
     call json_value('kind',trim(grid_kind))
     if(len_trim(grid_pre).gt.0) then
       call json_value('preset',trim(grid_pre))
     else
       call json_null('preset')
     end if
     call json_value('radial_points',grid_nr)
     call json_value('angular_points',grid_na)
     if(len_trim(grid_quad).gt.0) then
       call json_value('radial_quadrature',trim(grid_quad))
     else
       call json_null('radial_quadrature')
     end if
     call json_value('pruned',grid_pruned)
     call json_value('n_points',grid_npts)
     call json_end()
   end if
   if(nweights.gt.0) then
     call json_begin_object('atomic_weights')
     call json_value('profile',trim(weights_profile))
     call json_value('stiffness',weights_stiffness)
     call json_matrix('radius_ratios',weights_chi,nweights,nweights, &
                      nweights)
     call json_end()
   end if
   call write_index()
   call json_begin_object('run')
   call json_value('job_name',job_name)
   call json_value('input_file',inp_name)
   call json_value('wavefunction_file',fchk_name)
   call json_value('date',trim(run_date))
   call json_value('id',trim(run_id))
   call json_value('threads',omp_get_max_threads())
   call json_value('status',trim(status))
   if(len_trim(message).gt.0) then
     call json_value('stop_message',trim(adjustl(message)))
   else
     call json_null('stop_message')
   end if
   call json_end()
   write(iu,'(a)') ''
   write(iu,'(a)') '}'
   close(iu)
   is_open=.false.
   call rename(temp_name,final_name)
   end subroutine json_close

!! ---- !!
!! comma, line break and indentation before a new item; the key if the  !!
!! current container is an object                                     !!
   subroutine item(key)
   character(len=*), intent(in) :: key
   if(.not.first(depth)) write(iu,'(a)',advance='no') ','
   first(depth)=.false.
   write(iu,'(a)',advance='no') new_line('a')//repeat('  ',depth)
   if(closer(depth).eq.'}') write(iu,'(a)',advance='no') quoted(key)//': '
   end subroutine item

!! ---- !!
   subroutine json_begin_object(key)
   character(len=*), intent(in) :: key
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') '{'
   depth=depth+1
   first(depth)=.true.
   closer(depth)='}'
   keys(depth)=key
   end subroutine json_begin_object

!! ---- !!
   subroutine json_begin_array(key)
   character(len=*), intent(in) :: key
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') '['
   depth=depth+1
   first(depth)=.true.
   closer(depth)=']'
   keys(depth)=key
   end subroutine json_begin_array

!! ---- !!
   subroutine json_end()
   if(.not.is_open.or.depth.le.1) return
   if(.not.first(depth)) write(iu,'(a)',advance='no') &
     new_line('a')//repeat('  ',depth-1)
   write(iu,'(a)',advance='no') closer(depth)
   depth=depth-1
   end subroutine json_end

!! ---- !!
   subroutine value_real(key,x)
   character(len=*), intent(in) :: key
   real*8, intent(in) :: x
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') real_text(x)
   end subroutine value_real

!! ---- !!
   subroutine value_int(key,n)
   character(len=*), intent(in) :: key
   integer, intent(in) :: n
   character(len=24) :: buf
   if(.not.is_open) return
   call item(key)
   write(buf,'(i0)') n
   write(iu,'(a)',advance='no') trim(buf)
   end subroutine value_int

!! ---- !!
   subroutine value_logical(key,l)
   character(len=*), intent(in) :: key
   logical, intent(in) :: l
   if(.not.is_open) return
   call item(key)
   if(l) then
     write(iu,'(a)',advance='no') 'true'
   else
     write(iu,'(a)',advance='no') 'false'
   end if
   end subroutine value_logical

!! ---- !!
   subroutine value_text(key,text)
   character(len=*), intent(in) :: key,text
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') quoted(text)
   end subroutine value_text

!! ---- !!
   subroutine json_null(key)
   character(len=*), intent(in) :: key
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') 'null'
   end subroutine json_null

!! ---- !!
   subroutine vector_real(key,v,n)
   character(len=*), intent(in) :: key
   integer, intent(in) :: n
   real*8, intent(in) :: v(n)
   integer :: i
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') '['
   do i=1,n
     if(i.gt.1) write(iu,'(a)',advance='no') ', '
     write(iu,'(a)',advance='no') real_text(v(i))
   end do
   write(iu,'(a)',advance='no') ']'
   end subroutine vector_real

!! ---- !!
   subroutine vector_int(key,v,n)
   character(len=*), intent(in) :: key
   integer, intent(in) :: n
   integer, intent(in) :: v(n)
   integer :: i
   character(len=24) :: buf
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') '['
   do i=1,n
     if(i.gt.1) write(iu,'(a)',advance='no') ', '
     write(buf,'(i0)') v(i)
     write(iu,'(a)',advance='no') trim(buf)
   end do
   write(iu,'(a)',advance='no') ']'
   end subroutine vector_int

!! ---- !!
   subroutine vector_text(key,v,n)
   character(len=*), intent(in) :: key
   integer, intent(in) :: n
   character(len=*), intent(in) :: v(n)
   integer :: i
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') '['
   do i=1,n
     if(i.gt.1) write(iu,'(a)',advance='no') ', '
     write(iu,'(a)',advance='no') quoted(trim(adjustl(v(i))))
   end do
   write(iu,'(a)',advance='no') ']'
   end subroutine vector_text

!! ---- !!
   subroutine vector_real_or_null(key,v,lok,n)
   character(len=*), intent(in) :: key
   integer, intent(in) :: n
   real*8, intent(in) :: v(n)
   logical, intent(in) :: lok(n)
   integer :: i
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') '['
   do i=1,n
     if(i.gt.1) write(iu,'(a)',advance='no') ', '
     if(lok(i)) then
       write(iu,'(a)',advance='no') real_text(v(i))
     else
       write(iu,'(a)',advance='no') 'null'
     end if
   end do
   write(iu,'(a)',advance='no') ']'
   end subroutine vector_real_or_null

!! ---- !!
   subroutine vector_int_or_null(key,v,lok,n)
   character(len=*), intent(in) :: key
   integer, intent(in) :: n
   integer, intent(in) :: v(n)
   logical, intent(in) :: lok(n)
   integer :: i
   character(len=24) :: buf
   if(.not.is_open) return
   call item(key)
   write(iu,'(a)',advance='no') '['
   do i=1,n
     if(i.gt.1) write(iu,'(a)',advance='no') ', '
     if(lok(i)) then
       write(buf,'(i0)') v(i)
       write(iu,'(a)',advance='no') trim(buf)
     else
       write(iu,'(a)',advance='no') 'null'
     end if
   end do
   write(iu,'(a)',advance='no') ']'
   end subroutine vector_int_or_null

!! ---- !!
!! a table column: {"key", "title", "unit" (null for ' '), "decimals",  !!
!! "signed"}                                                            !!
   subroutine json_column(key,title,unit,decimals,lsigned)
   character(len=*), intent(in) :: key,title,unit
   integer, intent(in) :: decimals
   logical, intent(in) :: lsigned
   if(.not.is_open) return
   call json_begin_object('')
   call json_value('key',key)
   call json_value('title',title)
   call text_or_null('unit',unit)
   call json_value('decimals',decimals)
   call json_value('signed',lsigned)
   call json_end()
   end subroutine json_column

!! ---- !!
!! rows 1..n, columns 1..m of a(lda,*)                                   !!
   subroutine json_matrix(key,a,n,m,lda)
   character(len=*), intent(in) :: key
   integer, intent(in) :: n,m,lda
   real*8, intent(in) :: a(lda,*)
   integer :: i
   if(.not.is_open) return
   call json_begin_array(key)
   do i=1,n
     call vector_real('',a(i,1:m),m)
   end do
   call json_end()
   end subroutine json_matrix

!! ---- !!
!! index entry for the value written under key in the current object:  !!
!! path = JSON Pointer to it, id = the path below /analyses joined with !!
!! dots, analysis = the analysis block it is in. kind: scalar,          !!
!! atom_vector, atom_matrix, fragment_vector or fragment_matrix. unit   !!
!! and spin: ' ' is written as null; decimals < 0 too (a table, whose  !!
!! columns carry their own). lsigned: the values can be                 !!
!! negative by nature (a diverging colour scale suits them). role: ' '  !!
!! for a result, 'comparison' for a value printed only to compare with  !!
!! (the key is left out for ' ').                                       !!
   subroutine json_index(key,kind,title,unit,decimals,spin,lsigned,role)
   character(len=*), intent(in) :: key,kind,title,unit,spin,role
   integer, intent(in) :: decimals
   logical, intent(in) :: lsigned
   type(index_entry), allocatable :: tmp(:)
   character(len=128) :: path,id
   integer :: i
   if(.not.is_open) return
   path=' '
   id=' '
   do i=2,depth
     path=trim(path)//'/'//trim(keys(i))
     if(i.ge.3) id=trim(id)//trim(keys(i))//'.'
   end do
   path=trim(path)//'/'//key
   id=trim(id)//key
   if(.not.allocated(entries)) allocate(entries(32))
   if(nentries.eq.size(entries)) then
     allocate(tmp(2*nentries))
     tmp(1:nentries)=entries(1:nentries)
     call move_alloc(tmp,entries)
   end if
   nentries=nentries+1
   entries(nentries)%id=id
   entries(nentries)%analysis=' '
   if(depth.ge.3) entries(nentries)%analysis=keys(3)
   entries(nentries)%path=path
   entries(nentries)%kind=kind
   entries(nentries)%title=title
   entries(nentries)%unit=unit
   entries(nentries)%decimals=decimals
   entries(nentries)%spin=spin
   entries(nentries)%signed=lsigned
   entries(nentries)%role=role
   end subroutine json_index

!! ---- !!
!! the index: one object per entry, in the order they were added       !!
   subroutine write_index()
   integer :: i
   call json_begin_array('index')
   do i=1,nentries
     call json_begin_object('')
     call json_value('id',trim(entries(i)%id))
     call json_value('analysis',trim(entries(i)%analysis))
     call text_or_null('spin',entries(i)%spin)
     if(len_trim(entries(i)%role).gt.0) &
       call json_value('role',trim(entries(i)%role))
     call json_value('path',trim(entries(i)%path))
     call json_value('kind',trim(entries(i)%kind))
     call json_value('title',trim(entries(i)%title))
     call text_or_null('unit',entries(i)%unit)
     if(entries(i)%decimals.ge.0) then
       call json_value('decimals',entries(i)%decimals)
     else
       call json_null('decimals')
     end if
     call json_value('signed',entries(i)%signed)
     call json_end()
   end do
   call json_end()
   end subroutine write_index

!! ---- !!
   subroutine text_or_null(key,text)
   character(len=*), intent(in) :: key,text
   if(len_trim(text).eq.0) then
     call json_null(key)
   else
     call json_value(key,trim(text))
   end if
   end subroutine text_or_null

!! ---- !!
!! a path without its folders                                           !!
   function bare(path) result(b)
   character(len=*), intent(in) :: path
   character(len=:), allocatable :: b
   b=trim(path)
   b=b(index(b,'/',back=.true.)+1:)
   end function bare

!! ---- !!
   function real_text(x) result(t)
   real*8, intent(in) :: x
   character(len=:), allocatable :: t
   character(len=32) :: buf
   if(.not.ieee_is_finite(x)) then
     t='null'
   else
     write(buf,'(es24.16e3)') x
     t=trim(adjustl(buf))
   end if
   end function real_text

!! ---- !!
!! a JSON string: quotes, backslashes and control characters escaped    !!
   function quoted(s) result(q)
   character(len=*), intent(in) :: s
   character(len=:), allocatable :: q
   integer :: i,ic
   character(len=6) :: hex
   q='"'
   do i=1,len(s)
     ic=iachar(s(i:i))
     if(s(i:i).eq.'"') then
       q=q//'\"'
     else if(s(i:i).eq.'\') then
       q=q//'\\'
     else if(ic.eq.10) then
       q=q//'\n'
     else if(ic.eq.9) then
       q=q//'\t'
     else if(ic.lt.32) then
       write(hex,'(a,z4.4)') '\u',ic
       q=q//hex
     else
       q=q//s(i:i)
     end if
   end do
   q=q//'"'
   end function quoted

   END MODULE json_mod

!! ***** !!

!! ********************************************************************* !!
!! module: timing_mod                                                    !!
!! purpose: grep-friendly CPU + wall-clock timers                        !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   MODULE timing_mod
   CONTAINS

!! ********************************************************************* !!
!! subroutine: get_wall_time                                             !!
!! purpose: wall-clock reading via system_clock (seconds). integer*8     !!
!!   counters avoid the default kind's sub-hour wraparound.              !!
!! arguments:                                                            !!
!!   twall (out) -- current wall-clock reading, seconds                  !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   SUBROUTINE get_wall_time(twall)
   IMPLICIT REAL*8(A-H,O-Z)
   integer*8 :: icount,icount_rate
   real*8, intent(out) :: twall

   call system_clock(count=icount,count_rate=icount_rate)
   twall=real(icount,8)/real(icount_rate,8)

   END SUBROUTINE get_wall_time

!! ***** !!

!! ********************************************************************* !!
!! subroutine: print_timer                                               !!
!! purpose: fixed-format "TIMING CPU/WALL :: label value" print, so      !!
!!   `grep "TIMING"` finds every timer regardless of caller.             !!
!! arguments:                                                            !!
!!   label (in) -- section name (<=40 chars, keeps the value column      !!
!!                 fixed across call sites)                              !!
!!   tcpu  (in) -- cpu_time() delta, seconds (thread-summed)             !!
!!   twall (in) -- get_wall_time() delta, seconds (true wall-clock)      !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   SUBROUTINE print_timer(label,tcpu,twall)
   IMPLICIT REAL*8(A-H,O-Z)
   character(len=*), intent(in) :: label
   real*8, intent(in) :: tcpu,twall
   character(len=40) :: label40

!! assignment left-justifies+pads (unlike A40 on write, which right-justifies) !!
   label40=label

   write(*,'(2x,a,a40,f14.2,a2)') 'TIMING CPU  :: ',label40,tcpu,' s'
   write(*,'(2x,a,a40,f14.2,a2)') 'TIMING WALL :: ',label40,twall,' s'

   END SUBROUTINE print_timer

   END MODULE timing_mod

!! ***** !!

!! ********************************************************************* !!
!! module: input_options_mod                                             !!
!! purpose: holds the .inp keyword flags parsed by read_input() (see     !!
!! read_input.f) that main.f's own control flow (validation, iopt(200)   !!
!! population, dispatch) reads directly. Flags already carried by       !!
!! an existing COMMON block (icas, ibcp, aerf, iaccur, nrad22, etc.)     !!
!! are NOT duplicated here -- see main.f's own COMMON declarations.      !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
   MODULE input_options_mod
   IMPLICIT REAL*8(A-H,O-Z)

!! wavefunction source / density choice !!
   integer :: iallpo,ndens0
   character(len=80) :: dmfile1,dmfile2   !! # DM file names, for INPUT SUMMARY

!! atoms in molecules (Hilbert-space + real-space AIM selection) !!
!! imulli -> 0 real space, 1 Mulliken, 2 Lowdin, 3 Lowdin-Davidson, 4 NAO,
!!           5 weighted Lowdin, 6 IAO
   integer :: imulli,ihirsh,inewbec,istiff,iradmat,itfvc
!! IAO-REVISED (imulli=6 too): 1 for the revised construction of the IAOs
!! (iao.f)
   integer :: iiaorev=0
   integer :: ibecke,itfvcdef
!! TFVCALL: TFVC (itfvc=1 too) whose borders come from the density with
!! the ECP core densities added (ecp_core.f)
   integer :: itfvcall
!! BORDER LEGACY (# GRID): 1 keeps the borders of TFVC and TFVCALL on the
!! points of the scan of khi (wat.f), as up to 5.0
   integer :: iborder

!! QTAIM !!
!! iaimint -> AIMALL-INT: QTAIM atoms from the .int files of AIMAll (sets
!!            iqtaim too, the grid is skipped)
   integer :: iqtaim,iaimint

!! miscellaneous / integration control !!
   integer :: iopop,idoint,ielcount, &
              iatdens,inopop
!! VERBOSE (# METHOD): 0 (default) prints the final results only, 1 also  !!
!! the intermediate matrices (for now only ENPART uses it)                 !!
   integer :: iverbose
   real*8  :: Rmax

!! eff-AOs and EOS !!
   integer :: ieffao,ieffthr,icube,jcubthr,kcubthr,ieos,iueos,ieoscent, &
              iloba
   real*8  :: xthresh
   real*8  :: cubespacing,cubepadding !! # CUBE grid spacing / box margin beyond the atoms (bohr) !!
!! # CUBE NEG_EFOS: cubes of GEOS paired EFOs with net occupation         !!
!! <= -inegcubthr/1000 (flag + optional threshold, default 25)            !!
   integer :: inegefos,inegcubthr

!! local spin and correlated-WF input !!
   integer :: ispin,icorr

!! ENPART -- igrid2e: 1 if # GRID gives RADIAL_2E or ANGULAR_2E; irot2e:  !!
!! where the two-electron rotation angles come from (0 calibrated table,  !!
!! 1 ROTATION_2E, 2 not calibrated for ANGULAR_2E). Set by read_grid.      !!
!! cfuncname: the predefined functional keyword of # ENPART (SVWN,      !!
!! B3LYP, ...), blank when the libxc ids were given with LIBRARY       !!
   character(len=12) :: cfuncname=' '
   integer :: ienpart,ihf,id_xcfunc,id_xfunc,id_cfunc,iecorr, &
              ithrebod,ianalytical, &
              igrid2e,irot2e
!! TAU_BODEN (# ENPART, exploration, meta-GGA only): the pair tau of the  !!
!! BODEN term -- 1 kernel, 2 von Weizsacker, 3 2*wA*wB*tau (tauboden)     !!
   integer :: itauboden

!! DFT-DM1 (approximate one-particle RDM1) !!
   integer :: idftdm1,id_func_dm1,inatorb_dm1

!! NLOP / static field !!
   integer :: ipolar,ifield

!! atom/fragment restriction !!
   integer :: idoat,idofr

!! correlated-WF DM1/DM2 input !!
   integer :: iorca,ipyscf
!! the .fchk file has its SCF energy, and its density is not the one of   !!
!! its orbitals, which is used (input)                                    !!
   logical :: lescf=.false.,lotherdens=.false.

!! OSLO; branching iterations per channel: 1 = every channel, 2 = alpha, !!
!! 3 = beta (BRANCH_ITERATION, BRANCH_ALPHA, BRANCH_BETA)                 !!
   integer :: ioslo,ifolitol,ioslofchk,ioslorot
   integer, parameter :: maxbranch=20
   integer :: nbranch(3),ibranchit(maxbranch,3)

!! the .inp file as written, with its comments (open_input) !!
   character(len=:), allocatable :: input_text

!! external .fchk sources !!
   integer :: iqchem

!! X-ray scattering !!
   integer :: iscattfact

   END MODULE input_options_mod

!! ***** !!