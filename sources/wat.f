!! ********************************************************************** !!
!! ATOMIC WEIGHT FUNCTIONS -- Becke, Hirshfeld(-I), TFVC                  !!
!! Becke/TFVC weight kernels                                              !!
!!   wat_all         -- normalized weights of all the atoms at a point    !!
!!   wat             -- the same, for one atom                            !!
!!   sbecke          -- Becke/erf cell function                           !!
!! TFVC atomic-radius setup (run once per job, before the grid is used):  !!
!!   khi             -- picks each atom pair's TFVC radius-dividing point !!
!!   khi_extremum    -- the extremum of the density that divides a pair   !!
!!   prepar          -- Koga empirical atomic radii + distance matrix     !!
!!   json_cell_weights -- profile, stiffness and radius ratios for the    !!
!!                      results file                                      !!
!! Hirshfeld / Hirshfeld-Iterative weight evaluators:                     !!
!!   wathirsh        -- standard (non-iterative) Hirshfeld weight         !!
!!   splint          -- cubic-spline lookup on a tabulated radial density !!
!!   wathirsh2       -- Hirshfeld-Iterative weight at converged pop(:)    !!
!!   wathirshit3     -- LIVE self-consistency driver (converges pop(:),   !!
!!                      then rebuilds weights) -- called from numint.f    !!
!!   makeatdens      -- reads/splines the external densoutput file that   !!
!!                      wathirsh/wathirshit3 interpolate against          !!
!! single-point density/MO evaluators (used by khi's density scan and by  !!
!! print.f's cube generators):                                            !!
!!   functxyz        -- total electron density at a point                 !!
!!   dfunctxyz       -- directional derivative of the density at a point  !!
!!   d2functxyz      -- second-derivative density contraction at a point  !!
!!   orbxyz          -- value of one MO at a point                        !!
!! ********************************************************************** !!

!! ***** !!

!! ********************************************************************* !!
!! subroutine: wat_all                                                   !!
!! purpose: normalized Becke/TFVC atomic weights of all the atoms at     !!
!! point (x,y,z). The unnormalized weight of an atom is the product over !!
!! all the other atoms j of the cell function sbecke() at the scaled     !!
!! coordinate along the axis of the pair, with the TFVC radius ratio     !!
!! achi(i,j) (ibcp=1) or the plain ratio of the atomic radii. Thread-    !!
!! safe (only reads the geometry COMMON): called from OMP loops.         !!
!! arguments: x,y,z (in, point), w(nat) (out, weight of each atom)       !!
!! author: Mayer, PSalse, MGimf                                          !!
!! ********************************************************************* !!
      subroutine wat_all(x,y,z,w)
      implicit real*8 (a-h,o-z)
      include 'parameter.h'
      common /atomrad/atr(maxat),dist(maxat,maxat)
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /achi/achi(maxat,maxat),ibcp
      dimension w(nat),r(maxat)

      do i=1,nat
        r(i)=dsqrt((x-coord(1,i))**2+(y-coord(2,i))**2
     +    +(z-coord(3,i))**2)
      end do

      sum=0.d0
      do i=1,nat
        p=1.d0
        do j=1,nat
          if(j.ne.i) then
            if(ibcp.eq.1) then
              chi=achi(i,j)
            else
              chi=atr(i)/atr(j)
            end if
!! chi is passed explicitly (not via COMMON) so that sbecke stays safe !!
!! to call from a parallel (OMP) region                                !!
            p=p*sbecke((r(i)-r(j))/dist(i,j),chi)
          end if
        end do
        w(i)=p
        sum=sum+p
      end do
      do i=1,nat
        w(i)=w(i)/sum
      end do

      end

!! ***** !!

!! ********************************************************************* !!
!! function: wat                                                         !!
!! purpose: normalized Becke/TFVC atomic weight of atom ii at point      !!
!! (x,y,z). For several atoms at the same point call wat_all, which      !!
!! costs the same as one call of this function.                          !!
!! arguments: ii (atom index), x,y,z (point coordinates)                 !!
!! author: Mayer, PSalse                                                 !!
!! ********************************************************************* !!
      function wat(ii,x,y,z)
      implicit real*8 (a-h,o-z)
      include 'parameter.h'
      dimension w(maxat)

      call wat_all(x,y,z,w)
      wat=w(ii)

      end

!! ***** !!

!! ********************************************************************* !!
!! function: sbecke                                                      !!
!! purpose: Becke cell/boundary function at scaled inter-atomic          !!
!! coordinate amu with radius-ratio parameter chi: the standard iterated !!
!! polynomial profile (stiffness k=iopt(25), or the shifted/asymmetric   !!
!! form when inewbec=iopt(31)/=0), or an erf-based profile when ierf=1.  !!
!! arguments: amu (scaled coordinate), chi (radius-ratio parameter)      !!
!! author: Mayer, PSalse                                                 !!
!! ********************************************************************* !!
      function sbecke(amu,chi)
      implicit real*8 (a-h,o-z)
      common /iops/iopt(200)
      common /erf/aerf,ierf

!! Becke's profile !!
      p(x)=x*(1.5d0-.5d0*x**2)
!! for erf profile if inewbec=2 and k=1 !!

      k=iopt(25)
      inewbec=iopt(31)

      if(inewbec.eq.0) then
        a=.25d0*(1.d0-chi*chi)/chi
        if(a.gt.0.5d0)a=0.5d0
        if(a.lt.-.5d0)a=-.5d0
        anu=amu+a*(1.d0-amu*amu)
      else
        anu=(1.0d0+amu-chi*(1.0d0-amu))/(1.0d0+amu+chi*(1.0d0-amu))
      end if

      if(ierf.eq.0) then
        do i=1,k
          anu=p(anu)
        enddo
      else
        xx=sqrt(1.0-anu*anu)
        if(abs(xx).gt.1.0d-8) then
          anu=derf(aerf*anu/xx)
        end if
      end if

      sbecke=0.5d0*(1.d0-anu)
      return
      end

!! ***** !!

!! ********************************************************************** !!
!! subroutine: khi                                                        !!
!! purpose: sets each atom-pair's TFVC radius ratio achi(i,j) by scanning !!
!! the density along the interatomic axis and locating the extremum       !!
!! (minimum, or a maximum when no minimum is consistent) that divides the !!
!! two atoms; short-circuits to a plain atomic-radius ratio when the pair !!
!! is far apart or (inewbec=1) the midpoint is occupied by a third atom,  !!
!! and can read/write the whole achi matrix from/to radmat.inp            !!
!! (iradmat=iopt(48)=2/1) instead of recomputing it. Prints one summary   !!
!! line per atom pair. The densities of many pairs are computed together  !!
!! (density_list): first 51 points along each axis, then 41 around the    !!
!! extremum chosen in them (khi_extremum). With TFVC the border is then   !!
!! the vertex of the parabola through the three densities around it, and  !!
!! with BORDER LEGACY (iborder=1) and BECKE-RHO the point of the scan,    !!
!! 1/1000 of the distance from the next one. TFVCALL adds the core        !!
!! densities of the ECP atoms (core_density_list), so every atom has its  !!
!! maximum and khi_extremum takes the rule for all-electron atoms.        !!
!! Without it, core_border_check stops the run when a border lies inside  !!
!! the core of an ECP atom.                                               !!
!! arguments: none (nat/coord/achi/atr/dist via COMMON)                   !!
!! author: Mayer, PSalse, MGimf                                           !!
!! ********************************************************************** !!
      subroutine khi
      use basis_set, only : coord
      use ao_matrices
      use input_options_mod, only: itfvcall,iborder
      implicit real*8(a-h,o-z)
      include 'parameter.h'
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /iops/iopt(200)
      common /coord/ coord2(3,maxat),zn(maxat),iznuc(maxat)
      common /qat/qat(maxat,2),qsat(maxat,2)
      common /atomrad/atr(maxat),dist(maxat,maxat)
      common /achi/achi(maxat,maxat),ibcp
!! ndiv: intervals of the first scan, nsubdiv: of the second !!
      parameter(ndiv=50,nsubdiv=40)
      allocatable rho(:,:),pts(:,:),ipair(:,:),kc(:),maxflg(:)
      allocatable border(:),rhob(:)
      character*200, allocatable :: cnote(:)

      inewbec=iopt(31)
      iradmat=iopt(48)

      if(iradmat.eq.2) then 
        open(unit=45,file='radmat.inp')
        read(45,*) nat0
        if(nat0.ne.nat) call apost_stop('inconsistency reading radmat.inp')
        read(45,*)((achi(i,j),j=i+1,nat),i=1,nat) 
        do i=1,nat
          achi(i,i)=0.0d0
          do j=i+1,nat
            achi(j,i)=1.0d0/achi(i,j)
          end do
        end do
        write(*,'(2x,a)') 'Atomic radii read from radmat.inp'
        go to 101
      end if

      write(*,'(2x,a)') 'Using density along atom pairs to set atomic radii'
      if(iborder.eq.1) write(*,'(2x,a)')
     +  'BORDER LEGACY: borders on the points of the scan, as up to 5.0'
      call ghost_atoms_print('WARNING:',nghost)
      write(*,'(a)') ''

!! the pairs whose axis is scanned; the others get their ratio here !!
      npair=0
      allocate(ipair(2,nat*(nat-1)/2))
      do iatom=1,nat-1
        do 100 jatom=iatom+1,nat

          if(inewbec.eq.1) then
            rijx2=(coord(1,jatom)+coord(1,iatom))/2.0d0
            rijy2=(coord(2,jatom)+coord(2,iatom))/2.0d0
            rijz2=(coord(3,jatom)+coord(3,iatom))/2.0d0
            disth=dist(iatom,jatom)/2.0d0
            do ii=1,nat
              if(ii.ne.iatom.and.ii.ne.jatom) then
                xdist=sqrt((rijx2-coord(1,ii))**2+(rijy2-coord(2,ii))**2+(rijz2-coord(3,ii))**2)
                if(xdist.lt.disth) then 
                  achi(iatom,jatom)=1.0d0                
                  achi(jatom,iatom)=1.0d0                 
                  goto 100
                end if
              end if
            end do

          else

            if(dist(iatom,jatom).gt.2.0d0*(atr(iatom)+atr(jatom)))then
              achi(iatom,jatom)=atr(iatom)/atr(jatom)
              achi(jatom,iatom)=atr(jatom)/atr(iatom)
              goto 100
            end if

          end if

          npair=npair+1
          ipair(1,npair)=iatom
          ipair(2,npair)=jatom
  100   continue
      end do

      step=1.d0/(dfloat(ndiv))
      substep=2.d0/dfloat(ndiv*nsubdiv)
      npts=(ndiv+1)*npair
      allocate(rho(ndiv+1,npair),pts(npts,3))
      allocate(kc(npair),maxflg(npair),cnote(npair))

!! first scan: the whole axis of each pair !!
      do ip=1,npair
        do k=1,ndiv+1
          do ixyz=1,3
            pts((ip-1)*(ndiv+1)+k,ixyz)=coord(ixyz,ipair(1,ip))
     +        +step*dfloat(k-1)*(coord(ixyz,ipair(2,ip))
     +        -coord(ixyz,ipair(1,ip)))
          end do
        end do
      end do
      call density_list(npts,npts,pts,rho)
      if(itfvcall.eq.1) call core_density_list(npts,npts,pts,rho)
!! the middle of the scan, for khi_extremum: BECKE-RHO keeps the point    !!
!! before it, because the pairs with a third atom between them depend on it !!
      imid=ndiv/2
      if(inewbec.eq.1) imid=ndiv/2+1
      do ip=1,npair
        iatom=ipair(1,ip)
        jatom=ipair(2,ip)
        ipseudo=0
        if(int(zn(iatom)).ne.iznuc(iatom).or.
     +    int(zn(jatom)).ne.iznuc(jatom)) ipseudo=1
        if(itfvcall.eq.1) ipseudo=0
        call khi_extremum(ndiv,imid,rho(1,ip),ipseudo,kc(ip),
     +    maxflg(ip),cnote(ip))
      end do
      deallocate(rho,pts)

!! second scan: the two intervals around the extremum of each pair !!
      npts=(nsubdiv+1)*npair
      allocate(rho(nsubdiv+1,npair),pts(npts,3))
      do ip=1,npair
        do k=1,nsubdiv+1
          do ixyz=1,3
            pts((ip-1)*(nsubdiv+1)+k,ixyz)=coord(ixyz,ipair(1,ip))
     +        +(step*dfloat(kc(ip)-2)+substep*dfloat(k-1))
     +        *(coord(ixyz,ipair(2,ip))-coord(ixyz,ipair(1,ip)))
          end do
        end do
      end do
      call density_list(npts,npts,pts,rho)
      if(itfvcall.eq.1) call core_density_list(npts,npts,pts,rho)

!! border and density there, for core_border_check !!
      allocate(border(npair),rhob(npair))
      rhob=-1.0d0

      do 200 ip=1,npair
        iatom=ipair(1,ip)
        jatom=ipair(2,ip)
        do k=2,nsubdiv
          kc1=k
          if(maxflg(ip).eq.0.and.rho(k,ip).lt.rho(k-1,ip).and.
     +      rho(k,ip).lt.rho(k+1,ip)) goto 17
          if(maxflg(ip).eq.1.and.rho(k,ip).gt.rho(k-1,ip).and.
     +      rho(k,ip).gt.rho(k+1,ip)) goto 17
        end do
        if(dist(iatom,jatom).gt.10.0d0) then
          write(*,'(2x,a,i3,a,i3,a)') 'Atom pair ',iatom,' - ',jatom,
     +      ' : no density extremum found, atoms too far apart, using 1:1 ratio'
          achi(iatom,jatom)=1.0d0
          achi(jatom,iatom)=1.0d0
          go to 200
        else
          if(int(zn(iatom)).eq.0.or.int(zn(jatom)).eq.0)
     +      call apost_stop('Ghost atoms have no atomic domain')
          if(itfvcall.eq.0.and.(int(zn(iatom)).ne.iznuc(iatom).or.
     +      int(zn(jatom)).ne.iznuc(jatom))) then
            write(*,'(2x,a,i0,a,i0,a)') 'Atom pair ',iatom,' - ',jatom,
     +        ', with an ECP: the density of the orbitals has no border'
            write(*,'(2x,a)') 'Use TFVCALL in # METHOD: TFVC with '//
     +        'the core density of the ECPs added.'
            call apost_stop('No extremum of density found. Use TFVCALL')
          end if
          call apost_stop('No extremum of density found')
        end if

  17    continue
        ri=(step*dfloat(kc(ip)-2)+substep*dfloat(kc1-1))
        border(ip)=ri
        rhob(ip)=rho(kc1,ip)
!! the extremum between the points: both neighbours are above a minimum  !!
!! (below a maximum), so the divisor is never zero and the border moves  !!
!! by half a step at most                                                !!
        if(inewbec.eq.1.and.iborder.eq.0) ri=ri+substep*0.5d0*
     +    (rho(kc1-1,ip)-rho(kc1+1,ip))/
     +    (rho(kc1-1,ip)-2.0d0*rho(kc1,ip)+rho(kc1+1,ip))
        rj=1.d0-ri
        achi(iatom,jatom)=ri/rj
        achi(jatom,iatom)=rj/ri

        if(len_trim(cnote(ip)).gt.0) write(*,'(2x,a,i3,a,i3,a,a)')
     +    'Atom pair ',iatom,' - ',jatom,' : ',trim(adjustl(cnote(ip)))
        write(*,'(2x,a,i3,a,i3,a,i0,a,f8.5)') 'Atom pair ',iatom,' - ',
     +    jatom,' : subdivision ',kc1,', ratio ',achi(iatom,jatom)
        if(ri.ge.0.90d0.or.ri.le.0.10) write(*,'(2x,a)')
     +    'WARNING: large polarization for this atom pair, please check'
  200 continue
      if(itfvcall.eq.0) call core_border_check(npair,ipair,border,
     +  maxflg,rhob)
      deallocate(rho,pts,ipair,kc,maxflg,cnote,border,rhob)

      if(iradmat.eq.1) then
        open(unit=45,file='radmat.inp')
        write(45,*) nat
        write(45,*)((achi(i,j),j=i+1,nat),i=1,nat)
      end if
  101 continue
      return
      end

!! ***** !!

!! ********************************************************************** !!
!! subroutine: khi_extremum                                               !!
!! purpose: the extremum of the density along the axis of an atom pair    !!
!! that divides the two atoms: the minimum if there is one and no         !!
!! maximum, else the central one of several, else the closest to the      !!
!! midpoint.                                                              !!
!! arguments:                                                             !!
!!   ndiv    (in)  -- number of intervals of the scan                     !!
!!   imid    (in)  -- point taken as the midpoint of the axis (the true   !!
!!                    one is ndiv/2+1)                                    !!
!!   rho     (in)  -- density at its ndiv+1 points                        !!
!!   ipseudo (in)  -- 1 if one of the two atoms has a pseudopotential     !!
!!   kc      (out) -- point of the extremum                               !!
!!   maxflg  (out) -- 1 if it is a maximum, 0 a minimum                   !!
!!   cnote   (out) -- remark for the output, blank in the simplest case   !!
!! author: Mayer, PSalse                                                  !!
!! ********************************************************************** !!
      subroutine khi_extremum(ndiv,imid,rho,ipseudo,kc,maxflg,cnote)
      implicit real*8(a-h,o-z)
      dimension rho(ndiv+1),kmin(ndiv),kmax(ndiv)
      character*200 cnote

      cnote=' '
      ncmin=0
      ncmax=0
      maxflg=0
      do k=2,ndiv
        if(rho(k).lt.rho(k-1).and.rho(k).lt.rho(k+1))then 
          ncmin=ncmin+1
          kmin(ncmin)=k
        endif    
        if(rho(k).gt.rho(k-1).and.rho(k).gt.rho(k+1))then 
          ncmax=ncmax+1
          kmax(ncmax)=k
        endif    
      enddo

!! note if there are maxima or no minima along the interatomic axis !!
      if(ncmax.ne.0.or.ncmin.eq.0)then
        write(cnote,'(i0,a,i0,a)') ncmax,' max / ',ncmin,' min extrema'
      endif

!! simplest case: 0 max and 1 min !!
      if(ncmax.eq.0.and.ncmin.eq.1)then
        kc=kmin(1)
        return
      endif

      if(ipseudo.eq.1) then
        if(len_trim(cnote).gt.0) then
          cnote=trim(cnote)//'; pseudopotential present'
        else
          cnote='pseudopotential present'
        end if
      end if

!! case: there is one more minima than maxima or vice versa !!
      if(ipseudo.eq.0.and.ncmax.ne.0.and.abs(ncmin-ncmax).eq.1) then
        kmc=mod(ncmax,2)
        if(kmc.ne.0) then
          kc=kmax((ncmax+1)/2)
          maxflg=1
          cnote=trim(cnote)//'; using central maximum as dividing point'
        else
          kc=kmin((ncmin+1)/2)
          maxflg=0
          cnote=trim(cnote)//'; using central minimum as dividing point'
        end if
        return
      end if

!! Final crash... Never achieved it with a "proper" wavefunction !!
      if(len_trim(cnote).gt.0) then
        cnote=trim(cnote)//'; inconsistent extrema'
      else
        cnote='inconsistent extrema'
      end if

      ijx=ndiv
      iix=imid
      do i=1,ncmin
        if(abs(kmin(i)-imid).lt.ijx) then
          iix=kmin(i)
          ijx=abs(kmin(i)-imid)
          maxflg=0
        end if
      end do
      do i=1,ncmax
        if(abs(kmax(i)-imid).lt.ijx) then
          iix=kmax(i)
          ijx=abs(kmax(i)-imid)
          maxflg=1
        end if
      end do
      kc=iix
      if(maxflg.eq.1) then
        cnote=trim(cnote)//', selecting maximum closest to midpoint'
      else
        cnote=trim(cnote)//', selecting minimum closest to midpoint'
      end if

      end

!! ***** !!

!! ********************************************************************* !!
!! function: wathirsh                                                    !!
!! purpose: standard (non-iterative) Hirshfeld weight of atom icenter at !!
!! point (xabs,yabs,zabs) -- ratio of that atom's tabulated free-atom    !!
!! density (splint() on the radial profile read from densoutput, see     !!
!! makeatdens) to the promolecular sum over all atoms; the sum is        !!
!! skipped (weight set to 0) when the numerator itself is negligible.    !!
!! arguments: icenter (atom index), xabs,yabs,zabs (point coordinates)   !!
!! author:                                                               !!
!! ********************************************************************* !!
      Function wathirsh(icenter,xabs,yabs,zabs)
      use basis_set, only: coord,natoms
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /hirsh/y2(50,5,150),radial(50,5,150),xr2(150),ieq(maxat),nrad2,nat0,pop(maxat)

      toler=1.0d-12

      istate=1 !! istate=1 selects the neutral-atom radial profile (regular Hirshfeld) !!
      ipos=ieq(icenter)

      dist=dsqrt((xabs-coord(1,icenter))**2+(yabs-coord(2,icenter))**2+(zabs-coord(3,icenter))**2)

      x1=splint(ipos,istate, nrad2 , dist)

      x0=0.0d0
      if(x1.gt.toler) then
        do i=1,natoms
          ipos=ieq(i)
          dist=dsqrt((xabs-coord(1,i))**2+(yabs-coord(2,i))**2+(zabs-coord(3,i))**2)
          x0=x0+splint(ipos,istate, nrad2 , dist)
        end do
        wathirsh=x1/x0
      else
        wathirsh=0.0d0
      end if
      end

!! ***** !!

!! ********************************************************************** !!
!! function: splint                                                       !!
!! purpose: cubic spline interpolation (Numerical Recipes splint) of a    !!
!! tabulated free-atom radial density profile ya(ipos,istate,:) at        !!
!! y2a(ipos,istate,:) (second derivatives, from spline() in makeatdens)   !!
!! at distance x; binary search locates the bracketing table interval.    !!
!! Clamps a spurious negative result to 0 (interpolation artifact, warned !!
!! above -1.0e-3).                                                        !!
!! arguments: ipos (atom-type index), istate (charge-state index),        !!
!! n (table size), x (evaluation distance)                                !!
!! author:                                                                !!
!! ********************************************************************** !!
      FUNCTION splint(ipos,istate,n,x)
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /hirsh/y2a(50,5,150),ya(50,5,150),xa(150),ieq(maxat),nrad2,nat0,pop(maxat)
      INTEGER n
      DOUBLE PRECISION x,y
      INTEGER k,khi,klo
      DOUBLE PRECISION a,b,h
      logical lwarned
      save lwarned
      data lwarned /.false./
      klo=1
      khi=n

1     if (khi-klo.gt.1) then
      k=(khi+klo)/2
      if(xa(k).gt.x)then
        khi=k
      else
        klo=k
      endif
      goto 1
      endif

      h=xa(khi)-xa(klo)
      if (h.eq.0.) call apost_stop('bad xa input in splint')
      a=(xa(khi)-x)/h
      b=(x-xa(klo))/h
      y=a*ya(ipos,istate,klo)+b*ya(ipos,istate,khi)+((a**3-a)*
     1  y2a(ipos,istate,klo)+(b**3-b)*y2a(ipos,istate,khi))*(h**2)/6.

!! warned once per run: splint runs inside the OMP grid loops !!
      if(y.lt.-1.0d-3) then
!$OMP CRITICAL (splint_warning)
        if(.not.lwarned) write(*,'(2x,a,es10.2,a,f9.5,a,f9.5,a)')
     +    'WARNING: spline of a free-atom density gives',y,
     +    ' between r =',xa(klo),' and',xa(khi),
     +    ' bohr (set to 0); check densoutput'
        lwarned=.true.
!$OMP END CRITICAL (splint_warning)
      end if
      if(y.lt.0.0d0) y=0.0d0
      splint=y

      END

!! ***** !!

!! ********************************************************************* !!
!! function: functxyz                                                    !!
!! purpose: total electron density at point (xabs,yabs,zabs), built by   !!
!! evaluating every AO there and contracting with the density matrix P   !!
!! (rho = sum_mu,nu P(mu,nu) chi_mu chi_nu). Used by khi() to scan the   !!
!! density along an interatomic axis.                                    !!
!! arguments: xabs,yabs,zabs (point coordinates)                         !!
!! author:                                                               !!
!! ********************************************************************* !!
      function functxyz(xabs,yabs,zabs)
      use basis_set
      use ao_matrices
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /iops/iopt(200)
      allocatable ch(:)

!! This type of loop, also present in dfunctxyz/d2functxyz/orbxyz) has been !!
!! deliberately not OMP-parallelized -- like wat_all()/sbecke(). The reason !!
!! is that it must stay callable from an already-parallel caller            !!
!! (e.g. a per-grid-point OMP loop in print.f's cube generators) without    !!
!! nesting a second OMP region...                                           !!
      allocate (ch(igr))

      do iact=1,igr
        iactat=ihold(iact)
        f=0.d0
        x=xabs-coord(1,iactat)   
        y=yabs-coord(2,iactat)   
        z=zabs-coord(3,iactat)   
        rr=x*x+y*y+z*z
        k=1
        do while(nprimbas(k,iact).ne.0)
          ipr=nprimbas(k,iact)
          nn=nlm(ipr,1)
          ll=nlm(ipr,2)
          mm=nlm(ipr,3)
          f=f+(x**nn)*(y**ll)*(z**mm)*dexp(-expp(ipr)*rr)*coefpb(ipr,iact)
          k=k+1
        enddo
        ch(iact)=f
      end do
      x=0.0d0
      do mu=1,igr
        do nu=1,igr
          x=x+p(mu,nu)*ch(mu)*ch(nu)
        end do
      end do
      deallocate (ch)
      functxyz=x
      end

!! ***** !!

!! ********************************************************************* !!
!! function: dfunctxyz                                                   !!
!! purpose: directional derivative (d/dixyz) of the electron density at  !!
!! point (xabs,yabs,zabs) -- same AO-contraction structure as functxyz,  !!
!! but also accumulates each AO's derivative along the requested         !!
!! Cartesian direction and contracts P against chi*dchi (off-diagonal    !!
!! terms doubled, matching the mu<nu / mu=mu split used throughout).     !!
!! arguments: ixyz (1/2/3 = d/dx, d/dy, d/dz), xabs,yabs,zabs (point)    !!
!! author:                                                               !!
!! ********************************************************************* !!
      function dfunctxyz(ixyz,xabs,yabs,zabs)
      use basis_set
      use ao_matrices
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /iops/iopt(200)
      allocatable ch(:),chd(:)

      allocate (ch(igr),chd(igr))
      
      do iact=1,igr
        iactat=ihold(iact)
        x=xabs-coord(1,iactat)   
        y=yabs-coord(2,iactat)   
        z=zabs-coord(3,iactat)   
        rr=x*x+y*y+z*z
        f=0.d0
        fd=0.d0
        k=1
        do while(nprimbas(k,iact).ne.0)
          ipr=nprimbas(k,iact)
          nn=nlm(ipr,1)
          ll=nlm(ipr,2)
          mm=nlm(ipr,3)
          alpha=expp(ipr)
          if(ixyz.eq.1) then
            dx=-2.0d0*alpha*x**(nn+1)
            if(nn.gt.0) dx=dx+nn*x**(nn-1)
            dx=dx*(y**ll)*(z**mm)
          else if(ixyz.eq.2) then
            dx=-2.0d0*alpha*y**(ll+1)
            if(ll.gt.0) dx=dx+ll*y**(ll-1)
            dx=dx*(x**nn)*(z**mm)
          else
            dx=-2.0d0*alpha*z**(mm+1)
            if(mm.gt.0) dx=dx+mm*z**(mm-1)
            dx=dx*(x**nn)*(y**ll)
          end if
          f=f+(x**nn)*(y**ll)*(z**mm)*dexp(-expp(ipr)*rr)*coefpb(ipr,iact)
          fd=fd+dx*dexp(-expp(ipr)*rr)*coefpb(ipr,iact)
          k=k+1
        enddo
        ch(iact)=f
        chd(iact)=fd
      end do
      xx=0.0d0
      do mu=1,igr
        do nu=mu+1,igr
          xx=xx+2.0d0*p(mu,nu)*(ch(mu)*chd(nu)+ch(nu)*chd(mu))
        end do
        xx=xx+2.0d0*p(mu,mu)*ch(mu)*chd(mu)
      end do
      deallocate (ch,chd)
      dfunctxyz=xx
      end

!! ***** !!

!! ********************************************************************* !!
!! function: wathirsh2                                                   !!
!! purpose: Hirshfeld-Iterative weight of atom jcenter at point          !!
!! (xabs,yabs,zabs) using the current converged fractional-charge-state  !!
!! populations pop(:) (COMMON /hirsh/) -- interpolates each atom's       !!
!! radial density between its floor/ceiling integer charge states via    !!
!! splint(), same promolecular-ratio structure as wathirsh but with a    !!
!! population-dependent profile per atom instead of a fixed neutral one. !!
!! arguments: jcenter (atom index), xabs,yabs,zabs (point coordinates)   !!
!! author:                                                               !!
!! ********************************************************************* !!
      function wathirsh2(jcenter,xabs,yabs,zabs)
      use integration_grid
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /hirsh/y2(50,5,150),radial(50,5,150),xr2(150),ieq(maxat),nradat,nat0,pop(maxat)
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)

      dimension ipollas(0:6)

      ipollas(0)=5
      ipollas(1)=5
      ipollas(2)=3
      ipollas(3)=1
      ipollas(4)=2
      ipollas(5)=4
      ipollas(6)=4

      toler=1.0d-12

      x0=ZERO
      do i=1,nat
        ilint=INT(pop(i))-int(zn(i))+3
        iuint=INT(pop(i))+1-int(zn(i))+3
        ipos=ieq(i)
        dist=dsqrt((xabs-coord(1,i))**2+(yabs-coord(2,i))**2
     *    +(zabs-coord(3,i))**2)
        x0=x0+(pop(i)-INT(pop(i)))*
     *    splint(ipos,ipollas(iuint), nradat , dist)+
     *    ((INT(pop(i))+1)-pop(i))*splint(ipos,ipollas(ilint)
     *    , nradat,dist) 
      end do

      if(x0.gt.toler) then

        ilint=INT(pop(jcenter))-int(zn(jcenter))+3
        iuint=INT(pop(jcenter))+1-int(zn(jcenter))+3
        ipos=ieq(jcenter)
        dist=dsqrt((xabs-coord(1,jcenter))**2+
     *    (yabs-coord(2,jcenter))**2
     *    +(zabs-coord(3,jcenter))**2)
        
        x1=(pop(jcenter)-INT(pop(jcenter)))*splint(ipos,ipollas(iuint)
     *    , nradat , dist)+
     *    ((INT(pop(jcenter))+1)-pop(jcenter))*splint(ipos,ipollas(ilint)
     *    , nradat,dist) 

        wathirsh2=x1/x0

      else
        wathirsh2=ZERO
      end if
      end

!! ***** !!

!! ********************************************************************** !!
!! subroutine: wathirshit3                                                !!
!! purpose: Hirshfeld-Iterative population cycle -- when iiter=1 (and not !!
!! reading a cached hirshit.pop), iterates atomic populations pop(:) to   !!
!! self-consistency (each pop(i) driven by the current per-atom weights   !!
!! whi via wathirsh2()) until every atom's population change drops below  !!
!! tolerance, then recomputes whi at the converged populations; can       !!
!! persist/restore pop(:) via hirshit.pop (iopt(48)=1/2) to skip          !!
!! reconverging on a repeat run. iiter=0 just (re)builds whi from the     !!
!! already-current pop(:) with no iteration.                              !!
!! arguments: itotps (number of points),rho,wp,pcoord,whi,nat,iiter        !!
!! author:                                                                !!
!! ********************************************************************** !!
      SUBROUTINE wathirshit3(itotps,rho,wp,pcoord,whi,nat,iiter)
      use integration_grid
      use output_mod
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /iops/iopt(200)
      common /hirsh/y2(50,5,150),radial(50,5,150),xr2(150),ieq(maxat),nradat,nat0,pop(maxat)
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)

      double precision, dimension(maxat) :: znpop
      double precision, dimension(nat) :: change
      double precision, dimension(nat) :: charge
      double precision, dimension(nat) :: error
      logical, dimension(nat) :: lclamp
      dimension ipollas(0:6)
      double precision, dimension(itotps) :: rho,wp
      double precision, dimension(itotps,nat) :: whi
      double precision, dimension(itotps,3) :: pcoord

      ipollas(0)=5
      ipollas(1)=5
      ipollas(2)=3
      ipollas(3)=1
      ipollas(4)=2
      ipollas(5)=4
      ipollas(6)=4
      
      iradmat= iopt(48)
      
      if(iiter.eq.0.or.iradmat.eq.2) go to 1

!! initialize the population-tracking array with the neutral-atom charges !!
      DO ii=1, nat
        znpop(ii)=zn(ii)
        lclamp(ii)=.false.
      END DO
!! converged when no population changes by more than toler between two  !!
!! iterations; each iteration cuts the change by about a quarter, so the  !!
!! populations are then within a few toler of the fixed point            !!
      toler=1.0d-6
      maxit=100
      nconv=0

!! self-consistency loop: recompute atomic populations from the current   !!
!! weights, then recompute the weights from the new populations          !!
      isumcheck=0
      write(*,'(a)') ''
      write(*,'(2x,a)') 'Iterative Hirshfeld populations'
      write(*,'(2x,a)') 'Iter.  Largest change  Total population'
      write(*,'(2x,a)') repeat('-',39)
      DO WHILE (isumcheck<nat.and.nconv.lt.maxit)
        nconv=nconv+1
        isumcheck=0
        xmaxerr=0.0d0
        do ii=1,nat
          xx=0.0d0
          do ifut=ipt0(ii)+1,ipt0(ii+1)
            xx=xx+wp(ifut)*rho(ifut)*whi(ifut,ii)
          END DO
          pop(ii)=xx    

!! densoutput holds the charge states -2 to +2 only: beyond them the     !!
!! atom's free-atom density is held at the last state (its population no !!
!! longer changes, so it counts as converged); one warning per atom      !!
          if(abs(zn(ii)-pop(ii)).ge.2.0d0) then
            if(.not.lclamp(ii)) write(*,'(2x,a,i0,a,a,a)')
     +        'WARNING: atom ',ii,' beyond charge ',
     +        merge('+2','-2',zn(ii)-pop(ii).gt.0.0d0),
     +        ', its free-atom density is held at that state'
            lclamp(ii)=.true.
            pop(ii)=zn(ii)-sign(2.0d0,zn(ii)-pop(ii))
          end if
        
        END DO

!! check convergence: an atom counts as converged once its population    !!
!! change from the previous iteration drops below tolerance              !!
        do ii=1,nat
          change(ii)=znpop(ii)-pop(ii)
          charge(ii) = zn(ii)-pop(ii)
          error(ii)=abs(znpop(ii)-pop(ii))
          znpop(ii)=pop(ii)
          IF (error(ii)<toler) isumcheck=isumcheck+1
          if(error(ii).gt.xmaxerr) xmaxerr=error(ii)
        END DO
        xxp=0.0d0
        do ii=1,nat
          xxp=xxp+znpop(ii)
        end do
        write(*,'(2x,i5,es16.2,f18.6)') nconv,xmaxerr,xxp

        DO icenter=1, nat
          do ifut=ipt0(icenter)+1,ipt0(icenter+1)
            whi(ifut,icenter)=wathirsh2(icenter,pcoord(ifut,1),
     +        pcoord(ifut,2),pcoord(ifut,3))
          END DO
        END DO

      END DO
!! end of self-consistency loop !!

      write(*,'(2x,a)') repeat('-',39)
      if(isumcheck.lt.nat) then
        write(*,'(2x,a,i0,a,es8.1,a)') 'WARNING: not converged in ',
     +    nconv,' iterations (largest change above',toler,'); the '//
     +    'populations of the last iteration are used'
      else
        call print_value('Iterations to convergence',nconv)
      end if

      if(iradmat.eq.1) then
        open(unit=45,file='hirshit.pop')
        write(45,*) nat
        write(45,*) (pop(i),i=1,nat)
      end if

1      continue
      if(iradmat.eq.2.and.iiter.eq.1) then
        open(unit=45,file='hirshit.pop')
        read(45,*) nat0
        if(nat0.ne.nat) call apost_stop('inconsistency reading hirshit.pop')
        read(45,*) (pop(i),i=1,nat)
        write(*,'(2x,a)') 'Iterative Hirshfeld populations read from '//
     +    'hirshit.pop'
        close(45)
      end if


!! recompute the weights for every atom at the converged populations.    !!
!! independent per grid point/atom pair: a candidate for OMP, as is the  !!
!! weight update inside the cycle (both serial for now)                  !!
      DO ifut=1,itotps
        do jcenter=1,nat
          whi(ifut,jcenter)=wathirsh2(jcenter,pcoord(ifut,1),
     +      pcoord(ifut,2),pcoord(ifut,3))
        END DO
      END DO

      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: json_cell_weights                                         !!
!! purpose: hands the cell functions of the Becke-type atomic weights    !!
!! (BECKE, BECKE-RHO, TFVC) to the results file: the profile of sbecke   !!
!! (Becke's size adjustment, or the TFVC one when inewbec=iopt(31)/=0),  !!
!! the stiffness k=iopt(25) and the radius ratio chi(A,B) of every atom  !!
!! pair exactly as wat_all takes it (achi with ibcp=1, else the atomic-  !!
!! radius ratio; 1 on the diagonal, unused), so that a reader can        !!
!! rebuild w_A(r). Called once, after khi.                               !!
!! arguments: none (atr/achi/iopt via COMMON)                            !!
!! author: MGimf                                                         !!
!! ********************************************************************* !!
      subroutine json_cell_weights
      use json_mod, only: json_atomic_weights
      implicit real*8 (a-h,o-z)
      include 'parameter.h'
      common /atomrad/atr(maxat),dist(maxat,maxat)
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /iops/iopt(200)
      common /achi/achi(maxat,maxat),ibcp
      allocatable :: chi(:,:)

      ALLOCATE(chi(nat,nat))
      do i=1,nat
        do j=1,nat
          if(i.eq.j) then
            chi(i,j)=ONE
          else if(ibcp.eq.1) then
            chi(i,j)=achi(i,j)
          else
            chi(i,j)=atr(i)/atr(j)
          end if
        end do
      end do
      if(iopt(31).eq.0) then
        call json_atomic_weights('becke',iopt(25),chi,nat)
      else
        call json_atomic_weights('tfvc',iopt(25),chi,nat)
      end if
      DEALLOCATE(chi)
      end

!! ***** !!

!! ********************************************************************* !!
!! subroutine: prepar                                                    !!
!! purpose: builds the per-atom Becke/TFVC radius table atr(:) (Koga     !!
!! empirical radii, overridable per-run by an optional radius.inp file)  !!
!! and the full interatomic distance matrix dist(:,:).                   !!
!! arguments: none (nat/coord/iznuc via COMMON, output via atr/dist)     !!
!! author:                                                               !!
!! ********************************************************************* !!
      subroutine prepar
      implicit real*8 (a-h,o-z)
      include 'parameter.h'
      dimension atrad(92)
      common /atomrad/atr(maxat),dist(maxat,maxat)
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)

!! radii from Koga; original value for F is 0.633. rare-gas data from  !!
!! Wikipedia                                                           !!
      data atrad/0.327, 0.320, 1.219, 0.911, 0.793, 0.766, 0.699, 0.658,
     +  0.900, 0.690, 1.545, 1.333, 1.199, 1.123, 1.110, 1.071, 1.039,
     +  0.970, 1.978, 1.745, 1.337, 1.274, 1.236, 1.128, 1.180, 1.091,
     +  1.089, 1.077, 1.146, 1.187, 1.199, 1.179, 1.209, 1.201, 1.201,
     +  1.100, 2.217, 1.928, 1.482, 1.377, 1.353, 1.240, 1.287, 1.212,
     +  1.229, 1.240, 1.362, 1.429, 1.385, 1.380, 1.421, 1.400, 1.397,
     +  1.300, 2.442, 2.149, 1.653, 1.600, 1.600, 1.600, 1.600, 1.600,
     +  1.600, 1.600, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500,
     +  1.364, 1.346, 1.256, 1.258, 1.222, 1.227, 1.227, 1.273, 1.465,
     +  1.531, 1.434, 1.496, 1.500, 1.500, 1.450, 1.500, 1.500, 1.500,
     +  1.500, 1.500,1.500/ 
      RR(x,y,z)=dsqrt(x**2+y**2+z**2)

!! optional override: the empirical radii of radius.inp, when present !!
      open(unit=20,file="radius.inp",STATUS="OLD",err=100)
      read(20,*,end=100) nn
      write(*,'(a)') ''
      write(*,'(2x,a)') 'Empirical radii read from radius.inp'
      do i=1,nn
        read(20,*) inn,xnn
        write(*,'(2x,a,1x,i3,2x,a,1x,f6.3)') 'Atomic number:',inn,'radius:',xnn
        atrad(inn)=xnn
      end do
      write(*,'(a)') ''
 100  continue

      do inn=1,92
        atrad(inn)=atrad(inn)/0.52917721067d0
      end do

      do i=1,nat
        ia=iznuc(i)
        atr(i)=atrad(ia)
      enddo

      do i=1,nat-1
        dist(i,i)=0.d0
        do j=i+1,nat
          dist(i,j)=RR(coord(1,i)-coord(1,j),coord(2,i)-coord(2,j),coord(3,i)-coord(3,j))
          dist(j,i)=dist(i,j)
        enddo
      enddo
      return
      end

!! ***** !!

!! ********************************************************************** !!
!! subroutine: makeatdens                                                 !!
!! purpose: reads the tabulated free-atom radial density profiles (for    !!
!! every charge state of every atom type present) from an external        !!
!! densoutput file, matches each entry to the atoms present in this run   !!
!! via ieq(:), and splines each profile (spline(), for later splint()     !!
!! evaluation by wathirsh/wathirsh2). Feeds the Hirshfeld-family AIM      !!
!! schemes (HIRSH/HIRSH-IT).                                              !!
!! arguments: none (nat/coord/iznuc via COMMON, output via ieq/radial/y2) !!
!! author:                                                                !!
!! ********************************************************************** !!
      subroutine makeatdens
      use elements_mod
      use output_mod
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /hirsh/y2(50,5,150),radial(50,5,150),xr2(150),ieq(maxat),nrad0,nat0,pop(maxat)
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /coord/ coord(3,maxat),zn(maxat),iznuc(maxat)
      character*2 atname
      character*4 atname2
      character*80 line
      character*200 cused
      logical lexist,lused

!! the file must exist (an OPEN without status='old' would create it   !!
!! empty), and its sizes must fit the /hirsh/ arrays                   !!
      inquire(file="densoutput",exist=lexist)
      if(.not.lexist) then
        write(*,'(2x,a)') 'HIRSH and HIRSH-IT need the free-atom '//
     +    'densities in a file named densoutput in the working folder'
        write(*,'(2x,a)') 'Make it with utils/gen_hirsh'
        call apost_stop(' densoutput not found')
      end if
      OPEN (UNIT=51, FILE="densoutput", STATUS='OLD')
      read(51,'(a80)',end=90,err=90) line
      call print_value('Free-atom densities read from','densoutput')
      call print_value('densoutput title',trim(adjustl(line)))
      cused=''
      read(51,*,end=90,err=90) nat0,nrad0
      if(nrad0.gt.size(xr2).or.nat0.gt.size(radial,1)) then
        write(*,'(2x,a,i0,a,i0,a)') 'densoutput: at most ',
     +    size(radial,1),' elements and ',size(xr2),' radial points'
        call apost_stop(' densoutput too large')
      end if
      READ (51,*,end=90,err=90) (xr2(ii),ii=1,nrad0)

      DO iat=1, nat0, 1
        read(51,'(a2)',end=90,err=90) atname
        atname=adjustl(atname)
        read(51,*,end=90,err=90) nch
        if(nch.gt.size(radial,2)) then
          write(*,'(2x,a,a,a,i0,a)') 'densoutput: ',atname,' has more '//
     +      'than ',size(radial,2),' charge states'
          call apost_stop(' densoutput too large')
        end if
        do j=1,92
          write(atname2,'(a4)') element_label(j)
          if(index(atname2,atname).ne.0) then
            ipos=j
            lused=.false.
            do i=1,nat
              if(iznuc(i).eq.ipos) then
                ieq(i)=iat
                lused=.true.
              end if
            end do
            if(lused) cused=trim(cused)//' '//trim(adjustl(element_symbol(j)))
            go to 10
          end if
        end do
10      continue

        DO ich=1, nch, 1
          READ (51,*,end=90,err=90)  icharge,imult
          READ (51,*,end=90,err=90) (radial(iat, ich, io),io=1,nrad0)
!! H+ and H2+ have no electrons: their zero density is expected !!
          if(all(radial(iat,ich,1:nrad0).eq.0.0d0).and.
     +      .not.(atname.eq.'H'.and.icharge.gt.0))
     +      write(*,'(2x,a,a,1x,sp,i0,ss,a)') 'WARNING: densoutput: '//
     +      'zero density for ',trim(atname),icharge,'; rebuild it '//
     +      'with utils/gen_hirsh'
          CALL spline(iat,ich,nrad0,-10.0d0,0.0d0)
        END DO
      END DO

      CLOSE(51)
      call print_value('Elements used',trim(adjustl(cused)))
      go to 100

90    write(*,'(2x,a)') 'densoutput is incomplete or not in the '//
     +  'expected format (see utils/gen_hirsh)'
      call apost_stop(' densoutput cannot be read')
100   continue

      do i=1,nat
        if(ieq(i).eq.0) then
          write(*,'(2x,a,a4,a)') 'ERROR: atom ', element_label(iznuc(i)),
     1      ' is missing in densoutput'
          call apost_stop('')
        endif
      end do

      end

!! ***** !!

!! ********************************************************************* !!
!! function: orbxyz                                                      !!
!! purpose: value of MO nu (from coefficient matrix A) at point          !!
!! (xabs,yabs,zabs) -- evaluates every AO there and contracts with A's   !!
!! nu-th column. Used by the cube-file generators (print.f) to plot an   !!
!! individual orbital rather than a density.                             !!
!! arguments: A (MO coefficient matrix), nu (orbital index), xabs,yabs,  !!
!! zabs (point coordinates)                                              !!
!! author:                                                               !!
!! ********************************************************************* !!
      function orbxyz(A,nu,xabs,yabs,zabs)
      use basis_set
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /iops/iopt(200)
      dimension a(igr,igr)
      allocatable ch(:)

      allocate(ch(igr))

      do iact=1,igr
        iactat=ihold(iact)
        f=ZERO
        x=xabs-coord(1,iactat)
        y=yabs-coord(2,iactat)
        z=zabs-coord(3,iactat)
        rr=dsqrt(x**2+y**2+z**2)
        k=1
        do while(nprimbas(k,iact).ne.0)
          ipr=nprimbas(k,iact)
          nn=nlm(ipr,1)
          ll=nlm(ipr,2)
          mm=nlm(ipr,3)
          f=f+(x**nn)*(y**ll)*(z**mm)*dexp(-expp(ipr)*(rr**2))*coefpb(ipr,iact)
          k=k+1
        enddo
        ch(iact)=f
      end do

      x=ZERO
      do mu=1,igr
        x=x+a(mu,nu)*ch(mu)
      end do
      orbxyz=x
      deallocate (ch)
      end

!! ***** !!

!! ********************************************************************* !!
!! function: d2functxyz                                                  !!
!! purpose: second-derivative contraction of the density at point        !!
!! (xabs,yabs,zabs) along the (ixyz,jxyz) Cartesian pair (dx2/dy2/dz2/   !!
!! dxdy/dxdz/dydz, icode=ixyz*jxyz selects which) -- same AO-contraction !!
!! structure as functxyz/dfunctxyz, extended to first and second AO      !!
!! derivatives.                                                          !!
!! arguments: ixyz,jxyz (1/2/3 = x/y/z, selects the derivative pair),    !!
!! xabs,yabs,zabs (point coordinates)                                    !!
!! author:                                                               !!
!! ********************************************************************* !!
      function d2functxyz(ixyz,jxyz,xabs,yabs,zabs)
      use basis_set
      use ao_matrices
      IMPLICIT REAL*8(A-H,O-Z)
      include 'parameter.h'
      common /nat/ nat,igr,ifg,nocc,nalf,nb,kop
      common /iops/iopt(200)
      allocatable ch(:),chd(:,:)

      allocate (ch(igr),chd(igr,3))

      icode=ixyz*jxyz
      
      do iact=1,igr
        iactat=ihold(iact)
        f=0.d0
        fdx=0.d0
        fdy=0.d0
        fdz=0.d0
        fd2=0.d0
        x=xabs-coord(1,iactat)   
        y=yabs-coord(2,iactat)   
        z=zabs-coord(3,iactat)   
        rr=x*x+y*y+z*z
        k=1
        do while(nprimbas(k,iact).ne.0)
          ipr=nprimbas(k,iact)
          nn=nlm(ipr,1)
          ll=nlm(ipr,2)
          mm=nlm(ipr,3)
          f=f+(x**nn)*(y**ll)*(z**mm)*dexp(-expp(ipr)*rr)*coefpb(ipr,iact)
          ffd=dexp(-expp(ipr)*rr)*coefpb(ipr,iact)

          if (icode.le.3) then   
            xxx=-2.0d0*expp(ipr)*x**(nn+1)
            if(nn.ge.1) xxx=xxx+nn*x**(nn-1)
            fdx=fdx+xxx*(y**ll)*(z**mm)*ffd
            if (icode.eq.1) then   ! dx2
              xxx=-2.0d0*expp(ipr)*(nn+1)*x**nn+4.0d0*expp(ipr)**2.0d0*x**(nn+2)
              if(nn.gt.0) xxx=xxx-2.0d0*expp(ipr)*nn*x**nn
              if(nn.gt.1) xxx=xxx+nn*(nn-1)*x**(nn-2)
              fd2=fd2+xxx*(y**ll)*(z**mm)*ffd
            else if(icode.eq.2) then !dx dy
              yyy=-2.0d0*expp(ipr)*y**(ll+1)
              if(ll.ge.1) yyy=yyy+ll*y**(ll-1)
              fd2=fd2+xxx*yyy*(z**mm)*ffd
            else if(icode.eq.3) then  !dx dz
              yyy=-2.0d0*expp(ipr)*z**(mm+1)
              if(mm.ge.1) yyy=yyy+mm*z**(mm-1)
              fd2=fd2+xxx*yyy*(y**ll)*ffd
            end if
          end if

          if(mod(icode,2).eq.0) then
            xxx=-2.0d0*expp(ipr)*y**(ll+1)
            if(ll.ge.1) xxx=xxx+ll*y**(ll-1)
            fdy=fdy+xxx*(x**nn)*(z**mm)*ffd
            if (icode.eq.4) then   !dy2
              xxx=-2.0d0*expp(ipr)*(ll+1)*y**ll+4.0d0*expp(ipr)**2.0d0*y**(ll+2)
              if(ll.gt.0) xxx=xxx-2.0d0*expp(ipr)*ll*y**ll
              if(ll.gt.1) xxx=xxx+ll*(ll-1)*y**(ll-2)
              fd2=fd2+xxx*(x**nn)*(z**mm)*ffd
            else if(icode.eq.6) then !dy dz
              yyy=-2.0d0*expp(ipr)*z**(mm+1)
              if(mm.ge.1) yyy=yyy+mm*z**(mm-1)
              fd2=fd2+xxx*yyy*(x**nn)*ffd
            end if
          end if

          if(mod(icode,3).eq.0) then
            xxx=-2.0d0*expp(ipr)*z**(mm+1)
            if(mm.ge.1) xxx=xxx+mm*z**(mm-1)
            fdz=fdz+xxx*(y**ll)*(x**nn)*ffd
            if (icode.eq.9) then  !dz2 
              xxx=-2.0d0*expp(ipr)*(mm+1)*z**mm+4.0d0*expp(ipr)**2.0d0*z**(mm+2)
              if(mm.gt.0) xxx=xxx-2.0d0*expp(ipr)*mm*z**mm
              if(mm.gt.1) xxx=xxx+mm*(mm-1)*z**(mm-2)
              fd2=fd2+xxx*(x**nn)*(y**ll)*ffd
            end if
          end if
          k=k+1
        enddo

        ch(iact)=f
        chd(iact,1)=fd2
        select case(icode)
        case(1)
          chd(iact,2)=fdx
          chd(iact,3)=fdx
        case(2)
          chd(iact,2)=fdx
          chd(iact,3)=fdy
        case(3)
          chd(iact,2)=fdx
          chd(iact,3)=fdz
        case(4)
          chd(iact,2)=fdy
          chd(iact,3)=fdy
        case(6)
          chd(iact,2)=fdy
          chd(iact,3)=fdz
        case(9)
          chd(iact,2)=fdz
          chd(iact,3)=fdz
        end select
      end do
      x=0.0d0
      do mu=1,igr
        do nu=mu+1,igr
          x=x+2.0d0*p(mu,nu)*(chd(mu,1)*ch(nu)+chd(mu,2)*chd(nu,3)+chd(nu,1)*ch(mu)+chd(nu,2)*chd(mu,3))
        end do
        x=x+2.0d0*p(mu,mu)*(chd(mu,1)*ch(mu)+chd(mu,2)*chd(mu,3))
      end do
      deallocate (ch,chd)
      d2functxyz=x
      end

!! ***** !!