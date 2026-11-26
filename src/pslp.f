c $Header:$
      program pslp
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
c Pseudopotential analyzing routine for semilocal pseudopotentials
c - self-consistent electronic structure for pseudo atom
c - local density/ generalized gradient approximation (spin-unpolarized)
c - linearized/ nonlinear core-valence exchange-correlation
c - valuation of separable Kleinman-Bylander (KB) representation 
c   * calculation of logarithmic derivatives
c   * search for ghost states (cf Ref [1])
c   * bound state spectrum w/ basis of orthogonal polynomials
c    (a crude method for any excited state, yet sufficient here)
c
c Background and documentation can be found in
c
c [1] X. Gonze, R. Stumpf, M. Scheffler, Phys. Rev. B 44, 8503 (1991)
c     "Analysis of separable potentials"
c
c [2] M. Fuchs, M. Scheffler, Comput. Phys. Commun., to appear 1998/99
c     "Ab initio pseudopotentials for electronic structure
c      calculations of poly-atomic systems using density-functional
c      theory"
c-----------------------------------------------------------------------
c
c input files
c
c fort.21    control parameters 
c fort.22    atomic parameters 
c fort.31    semilocal ionic pseudopotential (fhi94md format)
c fort.37    all-electron (reference) potential 
c
c output
c
c log. derivatives
c fort.6[l = 0,1,2...]	all-electron case
c fort.5[l = 0,1,2...]	semilocal case
c fort.7[l = 0,1,2...]	separable case (sbrt. klbyan)
c
c fort(iu)    monitoring data, ghost state analysis (-> parameter.h)
c fort.27     modelcore density
c fort.38     pseudo wavefunctions
c fort.4[0-4] ionic pseudopotentials
c fort.4[5-9] screened pseudopotentials
c
c-----------------------------------------------------------------------
c
      implicit real*8 (a-h,o-z)
      logical tkb,tins,terr,tnlc,tlgd,tnrl,tiwf,tsic
      character*2 symz,symxc*40,srev*10
      character*1 sn,sl,sm
      character*256 line21

      include 'parameter.h'
      include 'default.h'

      parameter(rmx=80.d0)

c &&&&&&&&&&&&& REVISION &&&&&&&&&&&&&
      parameter(srev='rev 1998')

      integer   iu,mmaxtmp,ierr_xc,xc_get_igr
      integer   np(ms),lp(ms),n(ms),l(ms),ntl(ms),ninu(ms)
      real*8    f(ms),fp(ms),e(ms),rdv(100),vps(mx,ms)
      real*8    r(mx),vi(mx),ves(mx),vxc(mx),ups(mx,ms)
      real*8    vae(mx),ep(ms),igrmap(20),dummy(ms),uout(mx,ms)
      real*8    uu(mx,ms),vbare(mx,ms),vorb(mx,ms),vsl(mx)
      real*8    dc(mx),dcp(mx),dcpp(mx),rho(mx),rhop(mx),rhopp(mx)
      real*8    rxx(mx),vsic(mx,ms),esic(ms),esic_sum,esic_pot

      real*8  dexc
      common/xced/dexc(mx)

      external  dmelm,gltfmv,fmom,rcovalent,xc_get_igr

      data igrmap/0,0,0,1,1,1,0,0,1,1,0,0,0,0,0,0,0,0,0,0/
c
c-----------------------------------------------------------------------
c  input description fort.21 and fort.22
c
c  l_loc  angular momentum for local potential
c  lbeg   dto. lowest  for evaluating logarithmic derivatives
c  lend   dto. highest for evaluating logarithmic derivatives
c  lmax   dto. maximum represented by pseudopotentials
c  rld    diagnostic radius for evaluating logarithmic derivatives
c 
c  tlgd   .true.  compute logarithmic derivatives
c  tkb    .true.  perform ghost state analysis
c  tiwf   .true.  use input wavefunctions to make nonlocal potentials
c  tnrl   .true.  assume pseudopotentials are nonrelativistic
c         default is .false. (scalar-relativistic pseudopotentials)
c
c  iexc    1  LDA   Wigner
c          2  LDA   Hedin/Lundqvist
c          3  LDA   Ceperley/Alder Perdew/Zunger (1980)           
c          4  GGA   Perdew/Wang (1991)
c          5  GGA   Becke (1988) X, Perdew (1986) C
c          6  GGA   Perdew/Burke/Ernzerhof (1996)
c          7  LDA   Zhao/Parr
c          8  LDA   Ceperley/Alder Perdew/Wang (1991)
c          9  GGA   Becke (1988) X, Lee/Yang/Parr (1988) C
c         10  GGA   Perdew/Wang (1991) X, Lee/Yang/Parr (1988) C
c         11  LDA   exchange only
c         default is 8
c
c  zfull  atomic number
c  nc     number of core states 
c  nv     number of valence states
c  rnlc   pseudocore radius
c
c  n(i)   principal quantum number
c  l(i)   angular momentum
c  f(i)   occupation number 
c
c sample input fort.21 for silicon (3s3p3d potentials)
c > 2 0 2 2 0.0     : l_loc lbeg lend lmax rld
c >.t. .t. .t. .f.  : tlgd  tkb  tiwf tnrl
c
c sample input fort.22 for silicon (LDA, linearized CV XC)
c > 14.0 3 2 8 0.0  : z nc nv iexc rnlc
c > 1   0  2.0      : n l f
c > 2   0  2.0
c > 2   1  6.0
c > 3   0  2.0
c > 3   1  2.0
c excess lines are not read
c 
c-----------------------------------------------------------------------
c
c defaults
c output unit
      iu=iopslp
      lmax=2
      lbeg=0
      lend=lmax
      l_loc=lmax
      rld=0.d0
c do log derivatives tlgd=.true. 
      tlgd=.true.
      tkb=.true.
      tiwf=.true.
      tnrl=.false.
      tsic=.false.
      irl=1
      tnlc=.false.
      iexc=8

c header file
      read(21,*,err=10,end=10) l_loc,lbeg,lend,lmax,rld
   10 read(21,'(a)',err=12,end=12) line21
      read(line21,*,err=11,end=11) tlgd,tkb,tiwf,tnrl,tsic
      goto 12
   11 tsic=.false.
      read(line21,*,err=12,end=12) tlgd,tkb,tiwf,tnrl

   12 call read_xc_header(22,zfull,nc,nv,iexc,rnlc,ierr_xc)
      if(ierr_xc .ne. 0) goto 14
      zfull=abs(zfull)
      nc=abs(nc)
      nv=abs(nv)
      do i=1,nc+nv
        read(22,*,err=14,end=14) np(i),lp(i),fp(i)
        fp(i)=abs(fp(i))
        if(np(i) .le. lp(i)) stop 'pslp - data: l .le. n'
        if(lp(i) .gt. 3)     stop 'pslp - data: l .gt. 3'
        npmax=max(np(i),npmax)
      enddo

   14 if(tnrl) irl=2
      if(abs(rnlc) .gt. 0.0) tnlc=.true.
      igr=xc_get_igr(iexc)

      lmax=max(0,lmax)
      l_loc=max(0,min(l_loc,lmax))
      lbeg=max(0,lbeg)
      lend=max(lbeg,min(lend,5))
      llmx=lmax+1
      llbeg=lbeg+1
      llend=lend+1
      ll_loc=l_loc+1

      do ll=1,llmx
        n(ll)=ll
        l(ll)=ll-1
        f(ll)=0.d0
      enddo

      cval=0.d0
      norb=0
      do i=nc+1,nc+nv
        norb=norb+1
        n(norb)=lp(i)+1
        do j=1,norb-1
          if(l(j) .eq. lp(i)) n(norb)=n(norb)+1
        enddo
        l(norb)=lp(i)
        f(norb)=fp(i)
        cval=cval+fp(i)
d       print *, 'norb,n,l,f',norb,n(norb),l(norb),f(norb)
      enddo

c pseudopotentials, radial meshs assumed to be the same throughout !!!
c format same as for fhi94md 
      mmax=mx
      do ll=1,llmx
        terr=.true.
        read(31,*,end=58,err=58) mmax,amesh
        do i=1,mmax
          read(31,*,end=58,err=58) iunused,r(i),uu(i,ll),vbare(i,ll)
        enddo
        terr=.false.
   58   if(i .le. mmax) terr=.true.
        if(abs(amesh-r(2)/r(1)) .gt. 1e-10) terr=.true.
        if(terr) then
          write(ie,*) '& pslp - stop: bad pseudopotential file fort.31'
          write(ie,*) '&        current l,mmax,i ',ll-1,mmax,i
          stop
        endif
      enddo
      do i=1,mmax
        read(31,*,end=60,err=60)  r(i),dc(i),dcp(i),dcpp(i)
      enddo
   60 if(tnlc .and. i .eq. 1) then 
        write(ie,*) '& pslp - stop: bad pseudopotential file fort.31'
        write(ie,*) '&        error reading pseudo core density'
        stop
      endif
      if(.not. tnlc .and. i .gt. 1) then
        write(ie,*) '& pslp - pseudocore present (fort.31)'
        tnlc=.true.
      endif

c restrict range of radial mesh
      amesh=r(2)/r(1)
      al=log(amesh)
      do i=mmax,1,-1
        if(r(i) .lt. rmx) goto 69
      enddo
  69  mmax=i
      if(mod(mmax,2) .eq. 0) mmax=mmax-1

c self-consistent pseudoatom 
c initial eigenvalues
c     call atomini(norb,mmax,cval,npmax,f,r,vi,e)     !old
c     call dnuv(mx,1,mmax,0.d0,vi)                    !old
      do i=1,mmax
        vi(i)=-max(1.d0,sqrt(cval))/r(i)
      enddo

      do i=1,norb
        e(i)=-0.5d0*max(1.d0,sqrt(cval))
        do ll=1,llmx
          if(l(i)+1 .eq. ll ) then
            call dcpv(mx,1,mmax,vbare(1,ll),vorb(1,i))
          else if(l(i)+1 .gt. llmx ) then
            call dcpv(mx,1,mmax,vbare(1,ll_loc),vorb(1,i))
          endif
        enddo
      enddo

      it=itmx
      if(tsic) then
        call psatom_sic(it,igr,iexc,0.d0,0,norb,n,l,f,e,nin,de,mmax,r,vi
     &,   vorb,rho,rhop,rhopp,dc,dcp,dcpp,ups,vsic,esic)
      else
        call psatom(it,igr,iexc,0.d0,0,norb,n,l,f,e,nin,de,mmax,r,vi
     &,   vorb,rho,rhop,rhopp,dc,dcp,dcpp,ups)
      endif

c total charges
      tc_val=fmom(0,mmax,al,1.d0,r,rho)
      if(tnlc) then
        tc_core=fmom(0,mmax,al,1.d0,r,dc)
        if(igr .eq. 1) then
          t1c=-fmom(1,mmax,al,tc_core,r,dcp)/3.d0
          t2c=fmom(2,mmax,al,tc_core,r,dcpp)/12.d0
        endif
      endif

c total energy components
c hartree energy
      call vestat(mmax,cval,eeel,r,rho,ves,.true.)

c xc energy
      if(tnlc) then
        do i=1,mmax
          rho(i)=rho(i)+dc(i)
          rhop(i)=rhop(i)+dcp(i)
          rhopp(i)=rhopp(i)+dcpp(i)
        enddo
      endif
      call vexcor(iexc,mmax,r,rho,rhop,rhopp,vxc,eexc,ex,ec,.true.)
      if(tnlc) then
        do i=1,mmax
          rho(i)=rho(i)-dc(i)
          rhop(i)=rhop(i)-dcp(i)
          rhopp(i)=rhopp(i)-dcpp(i)
        enddo
      endif
      evxc=dmelm(mmax,al,r,vxc,rho)
      vexc=dmelm(mmax,al,r,dexc,rho)
      cexc=ex+ec-vexc

c output model core density

c ionic pseudopotential energy 
      evps=0.d0
      esic_sum=0.d0
      esic_pot=0.d0
      do i=1,norb
        if(f(i) .gt. 0.0) then
          ep(i)=gltfmv(mmax,al,r,ups(1,i),vorb(1,i),ups(1,i))
          evps=evps+f(i)*ep(i)
          if(tsic) then
            esic_pot=esic_pot
     &        +f(i)*gltfmv(mmax,al,r,ups(1,i),vsic(1,i),ups(1,i))
            esic_sum=esic_sum+f(i)*esic(i)
          endif
        endif
      enddo
c local pseudopotential energy
      evps_loc=dmelm(mmax,al,r,vbare(1,ll_loc),rho)
c screened pseudopotential energy
      epsp=evps+dmelm(mmax,al,r,vi,rho)+esic_pot
c kinetic energy from eigenvalues
      ekin=dspv(ms,1,norb,f,e)-epsp
      etot=ekin+.5*eeel+evps+ex+ec+esic_sum
c
      call labelmap(int(zfull),symz,iexc,symxc)
      write(iu,619) srev
      write(iu,'(a30,2x,a2)')   'chemical symbol', symz
      write(iu,'(a30,2x,f5.2)') 'nuclear charge', zfull
      write(iu,'(a30,2x,f5.2)') 'number of valence electrons',cval
      write(iu,'(a30,2x,i2)')   'number of valence states', nv
      if(iexc .lt. 0) then
        write(iu,'(a30,2x,i10,2x,a40)')
     &    'exchange-correlation model', iexc,symxc
      else
        write(iu,'(a30,2x,i2,2x,a30)')
     &    'exchange-correlation model', iexc,symxc
      endif
      if(tnlc) write(iu,'(a30)') 'nonlinear core-valence XC'
      if(tsic) write(iu,'(a30)') 'self-interaction corrected'
      write(iu,'(a30,2x,i4,f12.6,2x,e12.6)')
     &   'parameters radial mesh',mmax,amesh,r(1)
      call labels(1,llmx-1,1,sn,sl,sm)
      write(iu,'(a30,3x,a1)') 'input pseudopotentials up to',sl
      
      write(iu,620)
  619 format(/'fhi pseudopotential tool pslp - version ',a10,/)
  620 format(/10x,'=== pseudo atom (Hartree a.u.) ===',//
     &  '<        n     l   occupation  eigenvalue(eV)  ',
     &  'potential energy')
      do i=1,nv
        write(iu,630) i,n(i),l(i),f(i),e(i)*ry2,ep(i)
      enddo
  630 format('< ',i2,4x,2(i2,4x),f8.4,2x,f12.4,4x,f12.5)

  608 format(a30,2x,f12.5)
      write(iu,*) 
      write(iu,608) 'total energy',etot
      write(iu,608) 'kinetic energy',ekin
      write(iu,608) 'ionic pseudopotential energy',evps
      write(iu,608) 'hartree energy',0.5*eeel
      write(iu,608) 'xc energy',ex+ec
      if(tsic) write(iu,608) 'sic energy correction',esic_sum
      write(iu,608) 'local potential energy',evps_loc
      write(iu,608) 'xc potential energy',evxc
      if(tnlc) then
        write(iu,608) 'xc energy core',cexc
        write(iu,608) 'xc energy valence',vexc
      endif
      write(iu,608) 'integrated valence density', tc_val
      write(iu,'(a30,2x,i12,2x,a12,1pe9.1)')
     &  'number of iterations', it, 'convergence', de
      if(tnlc) then
        write(iu,608) 'integrated core density', tc_core
        if(igr.eq.1) then
          write(iu,608) ' ... 1st derivative test',t1c
          write(iu,608) ' ... 2nd derivative test',t2c
        endif
        do i=nin-10,1,-1
          if(rho(i) .le. dc(i)) goto 590
        enddo
 590    write(iu,608) 'estimated equidensity radius >',r(i+1)
      endif
     
      do ll=1,llmx
        ntl(ll)=0
        do i=1,norb
          if(n(i) .eq. ll) ntl(ll)=i
        enddo
c pseudopotential output with calculated wavefunctions
        if(ntl(ll) .gt. 0) then
          call dcpv(mx,1,mmax,ups(1,ntl(ll)),uout(1,ll))
        else
          call dnuv(mx,1,mmax,0.d0,uout(1,ll))
        endif
        call dadv(mx,1,mmax,vbare(1,ll),vi,vorb(1,ll))
      enddo
      call outpot(40,mx,mmax,llmx,cval,rc,r,uout,vbare,vorb)
      if(tnlc) call outcore(27,mmax,1,r,dc,dcp,dcpp)
c for xvgr x y
      vl=1.d20
      vh=-1.d20
      do ll=1,llmx
        call dextv(mx,1,mmax,vbare(1,ll),bl,bh)
        vl=min(bl,vl)
        vh=max(bh,vh)
      enddo
      i=int(vl-int(vl/5)*5)-1+int(vl/5)*5
      j=int(vh-int(vh/5)*5)+1+int(vh/5)*5
      ll=max(1,(j-i)/4)
      write(iu,637) 'y range xvgr',i,j,ll
  637 format(a30,6x,3i4)

c radial pseudo-wavefunctions [the u(r)]
      do i=1,nv
        ninu(i)=nin
      enddo
      call out38(mx,1,nv,ninu,n,l,r,ups)

      if(.not. tlgd .and. .not. tkb) stop 'pslp - pseudoatom done'

      write(iu,*) 
      write(iu,*) 'pslp - pseudoatom done - now testing'

c logarithmic derivatives and ghost state test
c read all-electron potential
      if(tlgd) then
        call dnuv(mx,1,mmax,0.d0,vae)
        if(irl .eq. 1) then
          write(iu,638) 
        else if( irl .eq. 2) then
          write(iu,639) 
        endif
        terr=.true.
        read(37,*,end=50,err=50) xxx,mmaxtmp,iexcae,irlae
        if(iexc .ne. iexcae) 
     &    write(ie,*)'& pslp - XC-type mismatch - using IEXC', iexc
        if(irlae .ne. irl) 
     &    write(ie,*)'& pslp - Relativity type mismatch - using IRL',irl
        do i=1,mmaxtmp
          read(37,*,end=48,err=48) rxx(i),vae(i)
        enddo
        terr=.false.
   48   if(i .le. mmaxtmp) terr=.true.
        if( abs(amesh-rxx(2)/rxx(1)) .gt. 5e-6 )
     &    write(ie,*)
     &      '& pslp - warning: grid from unit fort.37 incompatible'
   50   if(terr) then
          write(ie,*) 
     &      '& pslp - warning: bad/missing full potential file fort.37'
        endif
      endif
  638 format(/' --- assuming scalar-relativistic all-electron atom ---')
  639 format(/' --- assuming nonrelativistic all-electron atom ---')

c input or calculated wavefunctions for kb projectors
      call labels(1,l_loc,1,sn,sl,sm)
      write(iu,645) sl
      if(tkb) then
        if(tiwf) then 
          write(iu,641)
        else 
          write(iu,643)
        endif 
      endif
  641 format(' --- input wavefunctions used for kb potentials ---')
  643 format(' --- calculated wavefunctions used for kb potentials ---')
  645 format(/' --- ',a1,' component taken as local potential ---') 

      do ll=1,llmx
        if(.not. tiwf) call dcpv(mx,1,mmax,ups(1,ntl(ll)),uu(1,ll))
        ep(ll)=e(ntl(ll))
      enddo

c diagnostic radius
      if(rld .le. 0.0) rld=rcovalent(int(zfull))*1.3

      call ppcheck(iu,tnrl,tlgd,tkb,l_loc,lmax,lbeg,lend,mmax,rld,ep,r
     &,  vae,vi,uu(1,1),vbare(1,1))

c reciprocal space analysis (occupied states)
      write(iu,652)
 652  format(/' --- kinetic energy convergence in momentum space ---',//
     & 5x,'l  n  bracket   cutoff    norm   kinet. energy',/
     & 12x,'(eV)      (Ry)               (Hartree)')

      do ll=llbeg,llend
        neff=ll
        do i=1,nv
          if(l(i) .eq. ll-1 .and. f(i) .gt. 0.0) then
            call dadv(mx,1,mmax,vi,vbare(1,ll),vsl)
            call kinkon(iu,mmax,169.d0,0.05d0,neff,ll-1,e(i),r,vsl)
            neff=neff+1
          endif
        enddo
      enddo
c            
      end
c
