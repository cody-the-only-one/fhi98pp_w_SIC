c $Header:$
      program fhipp
c-----------------------------------------------------------------------
c fhi98PP release version as of 13-10-1998 
c
c If you encounter bugs or have some comments I would appreciate to 
c to learn about them, so that they can be incorporated in updates. 
c Please cite below references when publishing results obtained with
c pseudopotentials based on this program. Familiarity with these 
c references should be regarded as a prerequisite for a profitable use 
c of this program.
c
c Martin Fuchs
c Fritz-Haber-Institut der Max-Planck-Gesellschaft
c Abteilung Theorie
c Faradayweg 4-6
c D-14195 Berlin - Dahlem
c Germany
c E-Mail: fuchs@fhi-berlin.mpg.de
c
c see also on the WWW http://www.rz-berlin.mpg.de./th/fhi98md/
c-----------------------------------------------------------------------
c
c Self-consistent electronic structure for atoms 
c based on density-functional theory assuming spherical screening
c - nonrelativistic/ scalar-relativistic 
c - local density/ generalized gradient approximation (spin-unpolarized)
c - all-electron/ valence-only (frozen core) calculation 
c - generalized norm-conserving pseudopotentials of Hamann or 
c   Troullier-Martins type
c - linearized/ nonlinear core-valence exchange-correlation
c 
c The pseudopotential generation in this program is based on 
c
c [1] D.R. Hamann, Phys. Rev. B 40, 2980 (1989)
c     "Generalized norm-conserving pseudopotentials"
c
c [2] N. Troullier, J.L. Martins, Phys. Rev. B 43, 1993 (1991)
c     "Efficient pseudopotentials for plane-wave calculations"
c
c Before employing pseudopotentials check their transferability. 
c In particular when using them in fully separable form make sure 
c to avoid ghost-states, see e.g. 
c
c [3] X. Gonze, R. Stumpf, M. Scheffler, Phys. Rev. B 44, 8503 (1991)
c     "Analysis of separable potentials"
c
c Comprehensive background and documentation can be found in
c
c [4] M. Fuchs, M. Scheffler, Comput. Phys. Commun., to appear 1998/99
c     "Ab initio pseudopotentials for electronic structure 
c      calculations of poly-atomic systems using density-functional 
c      theory"
c-----------------------------------------------------------------------
c
c input files     
c fort.20     control parameters
c fort.22     atomic & pseudopotential parameters
c fort.18     frozen core density (optional)
c fort.36     effective potential (optional)
c
c output files
c fort.19     full core density
c fort.23     monitoring data (-> parameter.h)
c fort.24     monitoring pseudocore 
c fort.25     pseudovalence density
c fort.27     modelcore density
c fort.28     monitoring unscreening
c fort.37     effective potential
c fort.38     all-electron wavefunctions
c fort.39     pseudo and all-electron valence wavefunctions
c fort.4[0-4] ionic pseudopotentials
c fort.4[5-9] screened pseudopotentials
c-----------------------------------------------------------------------
      implicit none

      include 'parameter.h'
      include 'default.h'

      logical tcore,tdopsp,tnrl,tsic,tmcscf,tsicref,tsicps,tsicae
      logical tinopt(ms)
      character*2 symz,symxc*40,srev*10,spptype*25
      character*1 sppopt(ms),spp,sn,sl,sm
      integer i,iu,iexc,it,l1,lmax,lt,irl,igr,nopt,ierr_xc,xc_get_igr
      integer nin,mmax,nc,nv,itype,ltmx,i_pp_type_def,j,nstart
      integer n(ms),l(ms),ninu(ms),igrmap(20),i_pp_type(ms),np(ms)
      integer inode(ms),ipeak(ms),ltopt(ms)
      real*8  al,amesh,csc,csc1,fmom,dmelm,ex,ec,emax,et,rcmax,rct,sf
      real*8  z,eexc,eeel,de,tc,t1,t2,evxc,ecou,dexc,rnlc,zv,zc,ekin
      real*8  gltfmv,etot,eeig,epot_core,ekin_core,dspv,defrtm
      real*8  esic,esic_core,etot_sic,epot_sic
      real*8  f(ms),e(ms),rpk(ms),ves(mx),vxc(mx),uu(mx,ms),ups(mx,ms)
      real*8  fp(ms),ep(ms),rc(ms),rc_d(ms,2),rc_dmax(2),vsc(2),vsc1(2)
      real*8  e_sic(ms),vorb(mx,ms),vsic(mx,ms),rxx(mx)
      real*8  r(mx),vi(mx),vae(mx),rctopt(ms),ectopt(ms)
      real*8  dc(mx),dcp(mx),dcpp(mx),rho(mx),rhop(mx),rhopp(mx)
      integer ivshift_auto,sicps_avg
      real*8  vshift_in,rcut_sic(5)
      character*256 line20,line20_2
      common/sicopt/vshift_in,rcut_sic,ivshift_auto,tsicref,
     1            tsicps,sicps_avg
c
c &&&&&&&&&&&&& REVISION &&&&&&&&&&&&&
      parameter(srev='rev 1998')
      data igrmap/0,0,0,1,1,1,0,0,1,1,0,0,0,0,0,0,0,0,0,0/
      external fmom,dmelm,dspv,xc_get_igr
c
c********************************************************************
c required input 
c
c  tdopsp generate pseudo potentials if true (default true)
c  tnrl   nonrelativistic atom if true (default false)
c
c  z      atomic number
c
c  nc     number of core states
c  nv     number of valence states
c
c  iexc   exchange(X)-correlation(C) type, LDA's use Dirac exchange
c          1  LDA   Wigner
c          2  LDA   Hedin/Lundqvist
c          3  LDA   Ceperley/Alder Perdew/Zunger (1980)           
c          4  GGA   Perdew/Wang (1991)
c          5  GGA   Becke (1988) X, Perdew (1986) C
c          6  GGA   Perdew/Burke/Ernzerhof (1996)
c          7  LDA   like 8 + relativistic correction 
c          8  LDA   Ceperley/Alder Perdew/Wang (1991)
c          9  GGA   Becke (1988) X, Lee/Yang/Parr (1988) C
c         10  GGA   Perdew/Wang (1991) X, Lee/Yang/Parr (1988) C
c         11  LDA   exchange only
c         default is 8
c
c  rnlc   cutoff radius for pseudocore
c         = 0           linearized core-valence XC, no pseudo core
c         > 0           nonlinear core-valence XC, pseudo core inside 
c                       cutoff radius, full core outside
c
c  n(i)   principal quantum number
c  l(i)   angular momentum
c  f(i)   occupation number 
c
c  ltmx        maximum angular momentum to generate pseudopotentials for
c
c  spptype     choice of pseudopotential scheme 
c              h  Hamann type 
c              t  Troullier-Martins type
c
c sample input fort.20
c > .t. .f.         : tdopsp tnrl
c   optional 3rd/4th/5th/6th tokens on line 1: tsic (additive SIC), tmcscf,
c   tsicref (SIC as all-electron reference state; line 2: vshift [rc_l..],
c   rc_l = SIC-term cutoff radius per channel in Bohr, 0 = automatic
c   bisection down to the PP core radius), or
c   tsicps (SIC reference atom AND SIC pseudoatom; the ionic PP is kept
c   bare: inverted against the SIC channel potential with the self-repulsion
c   added back after unscreening. V_shift fixed 0; optional line 2 keyword
c   'avg' = spherical-average inversion potential. Matching is verified with
c   a self-consistent SIC pseudoatom. tsic/tsicref/tsicps are mutually
c   exclusive)
c
c sample input fort.22 for silicon (LDA, linearized CV XC)
c > 14.0 3 2 8 0.0  : z nc nv iexc rnlc
c > 1   0  2.0      : n l f
c > 2   0  2.0
c > 2   1  6.0
c > 3   0  2.0
c > 3   1  2.0
c > 2 h             : ltmx spptype
c > 1 1.5 0.0 h     : lt rct et spptype (alternative parameters)
c
c********************************************************************
c defaults
      iu=iofhipp
      tdopsp=.true.
      tnrl  =.false.
      tsic  =.false.
      tmcscf=.false.
      tsicref=.false.
      tsicps=.false.
      sicps_avg=0
      tcore =.true.
      ivshift_auto=1
      vshift_in=0.d0
      do i=1,5
        rcut_sic(i)=0.d0
      enddo
      lmax=0
      irl=1
      igr=0

c input 
      read(20,'(a)',end=10,err=10) line20
      read(line20,*,end=57,err=57)
     1  tdopsp,tnrl,tsic,tmcscf,tsicref,tsicps
      goto 9
   57 tsicps=.false.
      read(line20,*,end=6,err=6) tdopsp,tnrl,tsic,tmcscf,tsicref
      goto 9
    6 tsicref=.false.
      read(line20,*,end=7,err=7) tdopsp,tnrl,tsic,tmcscf
      goto 9
    7 tmcscf=.false.
      read(line20,*,end=8,err=8) tdopsp,tnrl,tsic
      goto 9
    8 tsic=.false.
      read(line20,*,end=10,err=10) tdopsp,tnrl
    9 continue
      if(tsic .and. tsicref) 
     1  stop 'fhipp - stop: tsic and tsicref are exclusive'
      if(tsicps .and. (tsic .or. tsicref))
     1  stop 'fhipp - stop: tsicps is exclusive with tsic and tsicref'
      if(tsic .or. tsicref) then
        read(20,'(a)',end=95,err=95) line20_2
        if(index(line20_2,'auto') .gt. 0 .or.
     1     index(line20_2,'AUTO') .gt. 0) then
          ivshift_auto=1
        else
          read(line20_2,*,end=95,err=95) vshift_in
          ivshift_auto=0
        endif
        read(line20_2,*,end=95,err=95)
     1    line20,(rcut_sic(i),i=1,4)
   95 continue
      endif
      if(tsicref .and. ivshift_auto .ne. 0) then
c       auto shift is defined w.r.t. an LDA reference, not available in
c       sicref mode: keep the vacuum energy zero (V_shift = 0)
        ivshift_auto=0
        vshift_in=0.d0
        write(ie,*) '& fhipp - warning: tsicref ignores auto',
     &  ' shift, using V_shift = 0'
      endif
c     tsicps: SIC reference atom + SIC pseudoatom, bare (SIC-free) PP.
c     V_shift is fixed 0 (vacuum energy zero). Line 2 is optional and may
c     contain the keyword 'avg' to invert against the occupation-weighted
c     spherical average of the per-orbital self-repulsion potential instead
c     of the per-orbital (Janak) potential itself.
      if(tsicps) then
        ivshift_auto=0
        vshift_in=0.d0
        read(20,'(a)',end=96,err=96) line20_2
        if(index(line20_2,'avg').gt.0.or.index(line20_2,'AVG').gt.0)
     1    sicps_avg=1
   96 continue
      endif
      tsicae=tsicref.or.tsicps

   10 sf=0.d0
      call read_xc_header(22,z,nc,nv,iexc,rnlc,ierr_xc)
      if(ierr_xc .ne. 0) goto 65
      z=abs(z)
      nc=abs(nc)
      nv=abs(nv)
      do i=1,nc+nv
        read(22,*,end=65,err=65) n(i),l(i),f(i)
        n(i)=abs(n(i))
        l(i)=abs(l(i))
        f(i)=abs(f(i))
        if(n(i) .le. l(i)) stop 'fhipp - data: l .le. n'
        if(l(i) .gt. 4)    stop 'fhipp - data: l out of range (0 ... 4)'
        sf=sf+f(i)
      enddo
      if(sf .gt. z) write(iu,*) '& fhipp - warning: negative ion'
      rnlc=abs(rnlc)
c
c all-electron atom:    irl = 1 scalar-relativistic
c                       irl = 2 non-relativistic
c gradient corrections: igr = 0 gradients not evaluated
c                       igr = 1 gradients evaluated
c
      if(tnrl) irl=2
      igr=xc_get_igr(iexc)
      if(tcore) igr=1

c grid generation and initial potential 
      call logmesh(mmax,z,amesh,al,r)

c alternate starting potential
      call atomini(nc+nv,mmax,z,n,f,r,vi,e)
      nin=0
      read(36,*,end=48,err=48) rxx(1),nin,i,i
      do i=1,nin
        read(36,*,end=48,err=48) rxx(i),vae(i)
      enddo
   48 close(36)
      if(i .eq. nin+1 .and. nin .eq. mmax) then
        write(ie,*) '& fhipp - initial potential read from file fort.36'
        call dcpv(mx,1,mmax,vae,vi)
      endif

c for frozen core calculation read core density
      nin=0
      read(18,*,end=58,err=58) nin,ekin_core
      do i=1,nin
        read(18,*,end=58,err=58) rxx(i),dc(i),dcp(i),dcpp(i)
      enddo
   58 if(nin .gt. 0) then  
        if(i .ne. nin+1) 
     1    write(ie,*) 
     1      '& fhipp - warning: inconsistent input unit fort.18'
        if( abs(r(2)-rxx(2)) .gt. 1.d-12 )
     1    write(ie,*) 
     1      '& fhipp - warning: grid from unit fort.18 incompatible'
        if(mmax .gt. nin) then
          do i=nin+1,mmax
            dc(i)=0.d0
            dcp(i)=0.d0
            dcpp(i)=0.d0
          enddo
        endif
        tcore=.false.
      endif

c all-electron calculation
c   standard mode:      tsic=.false., SIC applied additively in ncpp (BKP)
c   tsicref mode:       AE atom solved self-consistently with Perdew-Zunger
c                       SIC -> SIC orbitals/eigenvalues are the PP reference
c   tsicps  mode:       same AE-SIC reference atom; PP inverted against the
c                       SIC channel potentials but kept bare (self-repulsion
c                       added back after unscreening). Matching is checked
c                       with a self-consistent SIC pseudoatom in ncpp.
      it=itmx
      call sratom(
     1    it,irl,igr,iexc,tcore,z,nc,nv,n,l,f,e,ninu,de
     1,   mmax,r,rpk,vi,rho,rhop,rhopp,dc,dcp,dcpp,uu
     1,   tsicae,e_sic,vorb)

      if(it.gt.itmx) 
     1   write(ie,*) '& fhipp - warning: potential not converged'

c some tests of the electron density
c test: 1 = Integral(rho)/charge
      tc = fmom(0,mmax,al,1.d0,r,rho)
      if(igr .eq. 1) then      
c test: 1 = -Integral(r*rho')/(3*charge)
        t1 = -fmom(1,mmax,al,sf,r,rhop)/3.d0
c test: 1 = Integral(r**2 * rho'')/(12*charge)
        t2 = fmom(2,mmax,al,sf,r,rhopp)/12.d0
      endif

c total energy components of all-electron atom
c Coulomb energy, xc-potential energy, etc
      call vestat(mmax,sf,eeel,r,rho,ves,.true.)
      call vexcor(iexc,mmax,r,rho,rhop,rhopp,vxc,evxc,ex,ec,.true.) 
      ecou=-z*fmom(-1,mmax,al,1.d0,r,rho)
c core 
      epot_core=dmelm(mmax,al,r,vi,dc)
      esic_core=0.d0
      if(tcore) then
        ekin_core=0.d0
        do i=1,nc
          ekin_core=ekin_core+f(i)*e(i)
          if(tsicae) then 
            ekin_core=ekin_core
     1        +f(i)*gltfmv(mmax,al,r,uu(1,i),vorb(1,i),uu(1,i))
            esic_core=esic_core+f(i)*e_sic(i)
          endif
        enddo
        ekin_core=ekin_core-epot_core
      endif
c valence
      ekin=0.d0
      esic=0.d0
      do i=nc+1,nc+nv
        ekin=ekin+f(i)*e(i)
        if(tsicae) then 
          ekin=ekin+f(i)*gltfmv(mmax,al,r,uu(1,i),vorb(1,i),uu(1,i))
          esic=esic+f(i)*e_sic(i)
        endif
      enddo
      ekin=ekin_core+ekin-dmelm(mmax,al,r,vi,rho)+epot_core
      esic=esic_core+esic
      eeig=dspv(ms,1,nc+nv,f,e)
      if(.not. tcore) eeig=dspv(ms,nc+1,nc+nv,f,e)
      etot=(ekin+0.5*eeel+ecou+ex+ec+esic)

c output for all-electron calculation
      call labelmap(int(z),symz,iexc,symxc)
      write(iu,619) srev 
      write(iu,'(a30,2x,a2)')   'chemical symbol', symz
      write(iu,'(a30,2x,f5.2)') 'nuclear charge', z      
      write(iu,'(a30,2x,f5.2)') 'total charge', z-sf
      write(iu,'(a30,2x,i2)')   'number of core states', nc
      write(iu,'(a30,2x,i2)')   'number of valence states', nv
      if(iexc .lt. 0) then
        write(iu,'(a30,2x,i10,2x,a40)')
     1    'exchange-correlation model', iexc,symxc
      else
        write(iu,'(a30,2x,i2,2x,a30)') 
     1    'exchange-correlation model', iexc,symxc 
      endif

      if(tsicae) write(iu,'(a30)')'SIC ref state (AE-SIC atom)'
      if(tsicps) then
        if(sicps_avg.eq.0) then
          write(iu,'(a30,a)') 'SIC ps inversion potential:',
     1      ' per-orbital v_AE-(v_H+v_xc)[n_i]'
        else
          write(iu,'(a30,a)') 'SIC ps inversion potential:',
     1      ' v_AE - occupation-weighted <v_H+v_xc>'
        endif
      endif
      if(tsic) write(iu,'(a30)')'self-interaction correction (additive)'
      if(tnrl) then
         write(iu,'(a30)')    'non-relativistic mode'
      else
         write(iu,'(a30)')    'scalar-relativistic mode'
      endif
      if(.not. tcore) write(iu,'(a30)')    'frozen-core mode'
      write(iu,'(a30,2x,i4,f12.6,2x,e12.6)') 
     1   'parameters radial mesh',mmax,amesh,r(1)
      write(iu,'(/,a32)') '=== all-electron atom ==='
      write(iu,620)
      nstart=nc+1
      if(tcore) nstart=1
      do i=nstart,nc+nv
        write(iu,630) i,n(i),l(i),f(i),e(i)*ry2
      enddo

      if(tsicae) then
        write(iu,'(/a)')
     &  '    === SIC all-electron reference atom (PZ-SIC) ==='
        write(iu,'(/a,a)')
     &  '  state   l     eps_SIC(eV)',
     &  '    E_SIC_orb(Ha)'
        do i=nstart,nc+nv
          if(f(i) .gt. 0.d0) then
            call labels(n(i),l(i),1,sn,sl,sm)
            write(iu,'(3x,a2,4x,i2,3x,f13.4,3x,f12.5)')
     &      sn//sl,l(i),e(i)*ry2,e_sic(i)
          endif
        enddo
        write(iu,'(a30,2x,f16.5)') 'SIC energy correction',esic
      endif
      
      write(iu,631) 
c
      write(iu,608)'total energy',etot
      write(iu,608)'kinetic energy',ekin
      write(iu,608)'orbital energy',eeig
      write(iu,608)'coulomb energy',ecou
      write(iu,608)'hartree energy',0.5*eeel
      write(iu,608)'exchange-correlation energy',(ex+ec)
      if(tsic) then
c       etot_sic and epot_sic reported in ncpp_sic
      endif
      write(iu,608)'xc potential energy',evxc
      write(iu,'(a30,2x,i16,2x,a12,1pe9.1)')
     1  'number of iterations', it, 'convergence', de
      write(iu,608) 'integrated density',tc
      if(igr .eq. 1) then
        write(iu,608) '... 1st derivative test 1 = ',t1
        write(iu,608) '... 2nd derivative test 1 = ',t2
      endif
  619 format(/'fhi pseudopotential tool fhipp - version ',a10,/)
  620 format(/'<        n     l      occupation  eigenvalue(eV)'/)
  629 format('< ',i2,4x,2(i2,4x),f10.4,f18.4,2x,f18.4)
  630 format('< ',i2,4x,2(i2,4x),f10.4,f18.4)
  631 format(/34x,'(Hartree a.u.)')
  608 format(a30,2x,f16.5)

c all-electron wave functions
      if(tcore) then
        call out38(mx,1,nc+nv,ninu,n,l,r,uu)
      else
        call out38(mx,nc+1,nc+nv,ninu,n,l,r,uu)
      endif

      write(iu,*) 
      write(iu,*) 'fhipp - all-electron atom done' 
      if(tmcscf) call run_mcscf_verify(iu,z,nc,nv,n,l,f)
      if(.not. tdopsp) stop 

c ==== all-electron atom done ===

c all-electron effective potential
      if(iexc .lt. 0) then
        write(37,'(f10.5,1x,i4,1x,i10,1x,i4)') z,mmax,iexc,irl
      else
        write(37,'(f10.5,1x,i4,1x,i4,1x,i4)') z,mmax,iexc,irl
      endif
      do i=1,mmax
        write(37,'(e12.6,1x,e20.14)') r(i),vi(i)
      enddo
      close(37)

c output full core charge density
      if(tcore)then
        write(19,'(i6,1x,e20.14)') ninu(nc),ekin_core
        do i=1,ninu(nc)
          write(19,'(e20.14,3(1x,e20.14))') r(i),dc(i),dcp(i),dcpp(i)
        enddo
      endif
      close(19)

c prepare default pseudopotential input
      read(22,*,end=65,err=65) ltmx,spptype
      if(spptype(1:1) .eq. 'h' .or. spptype(1:1) .eq. 'H') then
        write(iu,'(/4x,a20,2x,a6)') '=== HAMANN mode === ',spptype
        i_pp_type(1)=1
      else if(spptype(1:1) .eq. 't' .or. spptype(1:1) .eq. 'T') then
        write(iu,'(/4x,a30,2x,a6)') 
     1    '=== TROULLIER-MARTINS mode ===',spptype
        i_pp_type(1)=2
      else
        write(ie,*) '& fhipp - stop: bad pseudopotential type',spptype
        stop
      endif
      i_pp_type_def=i_pp_type(1)

      do i=1,ms
        np(i)=0
        ep(i)=0.0d0
        fp(i)=0.0d0
        rc(i)=0.0d0
        inode(i)=1
        ipeak(i)=1
        i_pp_type(i)=i_pp_type_def
      enddo
      
c defaults for Hamann case (i_pp_type = 1), cf Ref [1]
      csc=1.9d0
      csc1=4.0d0
      vsc(1)=0.60d0
      vsc1(1)=0.40d0
c defaults for Troullier-Martins case (i_pp_type = 2)
      vsc(2)=1.55*sqrt(7.d0/z)
      vsc1(2)=1.60*sqrt(z/7.d0)

c Hamann's choice if valence state is unoccupied and unbound
      rcmax=0.0d0
      do i=1,nc
        l1=l(i)+1
        np(l1)=max(np(l1),n(i))
        if(n(i) .eq. l(i)+1) then
          rc_d(l1,1)=csc1*rpk(i)
        else
          rc_d(l1,1)=csc*rpk(i)
        endif
        rcmax=max(rcmax,rc(l1))
        fp(l1)=0.d0
      enddo

c for occupied valence states
      rc_dmax(1)=0.0d0
      rc_dmax(2)=0.0d0
      emax=-100.0d0
      zv=0.0d0
      if(nv .eq. 0) then
        emax = 0.0d0
      else
        do i=nc+nv,nc+1,-1

          zv=zv+f(i)
          emax=max(emax,e(i))
          l1=l(i)+1
          np(l1)=n(i)
          fp(l1)=f(i)
          ep(l1)=e(i)

c compute default radius
          do itype=1,2
            rc_d(l1,itype)=vsc(itype)*rpk(i)
            if(n(i) .eq. l1) rc_d(l1,itype)=vsc1(itype)*rpk(i)
            if(i_pp_type(l1) .eq. 2) 
     1        rc_d(l1,i_pp_type(l1))=defrtm(np(l1),l1-1,int(z))
            rc_dmax(itype)=max(rc_dmax(itype),rc_d(l1,itype))
          enddo
c find outermost node
          if(n(i) .gt. l1) then
            do j=mmax-1,1,-1
              if(uu(j,i)*uu(j+1,i) .lt. 0.0) goto 700
              if(rpk(i) .le. r(j)) ipeak(l1)=j
            enddo
  700       inode(l1)=j
          else
            do j=mmax-1,1,-1
              if(rpk(i) .ge. r(j)) goto 710
            enddo
  710       ipeak(l1)=j
            inode(l1)=1
          endif
        enddo
      endif

c unoccupied valence states & default assignment 
      lmax=max(ltmx,lmax)
      if(lmax .lt. 0 .or. lmax .gt. 4) 
     1  stop 'fhipp - lmax out of range (0 ... 4)'
      do l1=1,lmax+1
        i_pp_type(l1)=i_pp_type(1)
        if(fp(l1) .eq. 0.0 .and. ep(l1) .ge. 0.0) then
          ep(l1)=emax
          np(l1)=max(np(l1)+1,l1)
          rc_d(l1,1)=max(rc_dmax(1),rc_d(l1,1))
          rc_d(l1,2)=max(rc_dmax(2),rc_d(l1,2))
        endif
        if(i_pp_type(l1) .eq. 2) 
     1    rc_d(l1,i_pp_type(l1))=defrtm(np(l1),l1-1,int(z))

        rc(l1)=rc_d(l1,i_pp_type(l1))
c in case the cutoff radius is not tabulated (troullier-martins) it is computed,
c these radii may need adjustment for transferability/representability reasons
        if(rc(l1) .lt. r(1)) then
          write(ie,*)
     1      '& fhipp - warning: no tabulated default core radius l',l1-1
          rc(l1)=rc_d(l1,i_pp_type(1))/vsc(1)
          if(np(l1) .eq. l1) 
     1      rc(l1)=sqrt(rc_d(l1,1)/vsc1(1)*(l1*(l1-1)+0.5d0))
        endif
      enddo

c print info on valence wavefunctions 
      write(iu,633) 
      do l1=1,lmax+1
        write(iu,'(a,i2,1x,i2,10x,3(5x,f6.3))')
     1    'x', l1-1, np(l1), r(inode(l1)), r(ipeak(l1)), rc(l1)
      enddo
  633 format(/'  l  n     radius:     node      peak       default core'
     1      )

c defaults done

c******************************************************************
c alternative input overriding default values
c
c lt        l value for following parameter changes
c rct       if non-zero, new core radius for angular momentum lt
c et        if non-zero, new energy for lt (effective for unoccupied
c           states only) in eV
c spptype   pseudopotential type 
c*******************************************************************
      spptype='-'
      et=0.0
      rct=0.0
      do i=1,lmax+1
        tinopt(i)=.false.
      enddo
   50 read(22,*,end=60,err=55) lt,rct,et,spptype
        if(lt .gt. lmax) write(ie,*)
     &    '& fhipp - warning: optional input not applied: lmax < lt',lt
        if(lt .gt. lmax) goto 50
        l1=lt+1
        if(lt .lt. 0 .or. lt .gt. 4) 
     &    stop 'fhipp - optional data: l out of range (0 ... 4)'
        if(spptype(1:1) .eq. 'h' .or. spptype(1:1) .eq. 'H') then
          i_pp_type(l1)=1
        else 
     &  if(spptype(1:1) .eq. 't' .or. spptype(1:1) .eq. 'T') then
          i_pp_type(l1)=2
        else
          i_pp_type(l1)=i_pp_type_def
        endif
        if(rct .gt. r(1)) then
          rc(l1)=abs(rct)
          rctopt(l1)=rc(l1)
        else
          rc(l1)=rc_d(l1,i_pp_type(l1))
          rctopt(l1)=0.0d0
        endif
        if(abs(et) .lt. 0.5d-2) then
          ep(l1)=emax
          ectopt(l1)=0.0d0
        else
          ep(l1)=et/ry2
          ectopt(l1)=ep(l1)
        endif 
        ltopt(l1)=lt
        sppopt(l1)=spp(i_pp_type(l1))
        tinopt(l1)=.true.
d       write(ie,*) 'fhipp - option',
d    &    l1-1,np(l1),fp(l1),rc(l1),ep(l1),i_pp_type(l1)
      goto 50
   55 write(ie,*) '& fhipp - warning: failed reading optional data'
   60 continue

c verification of cutoff radii
      do l1=1,lmax+1
        if( rc(l1) .lt. r(1) .or. rc(l1) .lt. r(inode(l1)) ) then
          write(ie,*) '& fhipp - stop: cutoff radius too small l',l1-1
          stop
        endif
      enddo

c number of core & valence electrons
      zc=sf-zv

c valence density
      do i=1,mmax
        rho(i)=rho(i)-dc(i)
        rhop(i)=rhop(i)-dcp(i)
        rhopp(i)=rhopp(i)-dcpp(i)
      enddo

c pseudopotentials
      call ncpp(iu,irl,iexc,z,zc,zv,lmax,i_pp_type,np,ep,fp,rc,vi
     1,  mmax,r
     1,  rnlc,dc,dcp,dcpp,rho,rhop,rhopp
     1,  tsic,vorb,ups
     1,  nv,nc,n(nc+1),l(nc+1),e(nc+1),f(nc+1))

      write(iu,*) 
      write(iu,*) 'fhipp - done for input @'
      write(iu,*) 

c output input data
      if(iexc .lt. 0) then
        write(iu,'(a1,1x,f5.2,2i3,1x,i10,1x,e8.2,1x,a19)')
     &    '@',z,nc,nv,iexc,rnlc,': z nc nv iexc rnlc'
      else
        write(iu,'(a1,1x,f5.2,3i3,e8.2,1x,a19)') '@',z,nc,nv,iexc,rnlc,
     &    ': z nc nv iexc rnlc'
      endif
	write(iu,'(a1,5x,i1,2x,i1,2x,f5.2,8x,a7)') '@',n(1),l(1),f(1),
     &  ': n l f'
      do i=2,nc+nv
        write(iu,'(a1,5x,i1,2x,i1,2x,f5.2)') '@',n(i),l(i),f(i)
      enddo
      write(iu,'(a1,1x,i1,2x,a1,19x,a15)') '@',ltmx,spp(i_pp_type_def),
     &  ': lmax s_pp_def'
      i=0
      do l1=1,lmax+1
        if( tinopt(l1) ) then
          if(i .eq. 0) then 
            i=1
            write(iu,'(a1,1x,i1,2x,f5.2,2x,e8.2,2x,a1,2x,a21)')
     &        '@',ltopt(l1),rctopt(l1),ectopt(l1),sppopt(l1),
     &        ': lt rct et s_pp_type'
          else
            write(iu,'(a1,1x,i1,2x,f5.2,2x,e8.2,2x,a1)') 
     &        '@',ltopt(l1),rctopt(l1),ectopt(l1),sppopt(l1)
          endif
        endif
      enddo
      close(iu)
      stop
  65  stop 'fhipp - verify input data file fort.22'
      end
c
