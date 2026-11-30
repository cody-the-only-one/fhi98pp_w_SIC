c $Header:$
c***********************************************************************
c normconserving pseudopotentials
c gradient-corrections
c nonlinear core-valence XC
c self-interaction correction (definitely experimental!)
c
c input
c im ............ channel no. for monitoring output
c irl ........... relativity mode of all-electron calculation
c                 1 = scalar-relativistic, 2 = non-relativistic
c iexc .......... exchange-correlation mode
c zin ........... full nuclear charge
c zc ............ number of core electrons
c zv ............ number of valence electrons
c lmax .......... highest angular momentum quantum number to generate
c                 pseudopotentials for 
c                 lmax < 4
c i_pp_type() ... pseudopotential scheme
c                 h = Hamann, t = Troullier-Martins 
c np() .......... principal quantum number of reference state
c e() ........... eigenvalues
c f() ........... occupancy
c rc() .......... pseudoization cutoff radii
c v() ........... effective potential
c mmax .......... maximum used index radial grid 
c r() ........... logarithmic radial grid
c rnlc .......... partial core cutoff radius
c dc() .......... core charge density
c dcp() ......... dto. 1st derivative
c dcpp() ........ dto. 2nd derivative
c tsic .......... flag for self-interaction corrected pseudopotentials
c                 (additive BKP correction on standard LDA-based PPs)
c tsicref ....... via common/sicopt: SIC as all-electron reference state.
c                 The AE atom (sratom) was solved with Perdew-Zunger SIC;
c                 inversion uses the SIC channel potential
c                 v - v_sic,ref(r)*exp(-(r/rcut_sic)^7) per occupied channel
c tsicps ........ via common/sicopt: SIC reference atom AND SIC pseudoatom.
c                 Inversion uses the SIC channel potential without cutoff
c                 (per-orbital, or occupation-weighted spherical average if
c                 sicps_avg/=0); the self-repulsion term is added back to the
c                 ionic PP after unscreening so the PP itself is bare. A
c                 self-consistent SIC pseudoatom then verifies that the SIC
c                 levels of the pseudoatom reproduce the AE-SIC reference.
c vorb() ........ orbitwise sic self-repulsion potentials v_H[n_i]+v_xc[n_i]
c
c output
c dc() .......... model core charge density (if any)
c dcp() ......... dto.
c dcpp() ........ dto.
c ups() ......... pseudo wavefunctions
c
c files
c fort.[iu] ..... monitoring data
c fort.25 ....... pseudo valence density (integrated over solid angle)
c fort.27 ....... model core density (integrated over solid angle)
c fort.28 ....... monitoring unscreening 
c fort.4[0,1,...] ionic pseudopotentials & wavefunctions for l=0,1,...
c fort.4[5,6,...] screened pseudopotentials 
c
c Martin Fuchs, FHI der MPG, Berlin, 09-1996
c***********************************************************************

      subroutine ncpp(iu,irl,iexc,zin,zc,zv,lmax,i_pp_type,np,e,f,rc,v
     1,  mmax,r
     1,  rnlc,dc,dcp,dcpp,rho,rhop,rhopp
     1,  tsic,vorb,ups
     1,  nval,ncore,nae,lae,eae,fae)

      implicit none
      include  'parameter.h'
      include  'default.h'
   
      real*8    eps_cut
      parameter (eps_cut=1.d-3)
c     sicref: bisection tolerance 10^-2 Ry = 0.005 Ha for reproducing the
c     pure AE-SIC eigenvalue with the cutoff SIC channel potential
      real*8    tol_sic
      parameter (tol_sic=0.005d0)

      character spp*20,symz*2,symxc*40
      integer   iu,i,iexc,j,l,l1,lmax,mch,mchf,mmax,mode,nin,ninmx,nrc
      integer   it
      integer   irl,iequidensity,io,ist
      integer   np(ms),i_pp_type(ms),ninu(ms),modmap(7)
      real*8    al,als,amesh,de,ekin,ex,ec,eeel,eeig,eexc,etest,gam,gpr
      real*8    umch,uld,etot,evps,zin,zc,zv,cval,tc,t1,t2,fmom,dmelm
      real*8    rnlc,wm,upmch,uldf,sgrad,pi4,rcut_global
      real*8    f(ms),e(ms),rc(ms)
      real*8    r(mx),rho(mx),rhop(mx),rhopp(mx),u(mx),up(mx),upp(mx)
      real*8    v(mx),vin(mx),ves(mx),vxc(mx),dc(mx),dcp(mx),dcpp(mx)
      real*8    drh(mx,ms),drhp(mx,ms),drhpp(mx,ms),ups(mx,ms)
      real*8    vps(mx,ms),wa(mx),wb(mx),uu(mx,ms),vscr(mx,ms)
      real*8    vunscr(mx),vl,vh,bl,bh
      real*8    vch(mx),ubin(mx),sic_rc(5),sic_ep(5)
      real*8    rcsic,eps_p,rc_lo,rc_hi,rc_mid,xval,etrial_s

      integer   nval,ncore,nae(ms),lae(ms)
      real*8    eae(ms),fae(ms)

      logical   tsic,tsicref,tsicps,tdo(10)
      integer   icut(10)
      real*8    rshift,rcut,e_sic,epot_sic,epot_sic_ref,emax,fwidth
      real*8    vesi(mx),vxc_spin(mx,2),dorb(mx,2),dnil(mx,2)
      real*8    esic(5),vorb(mx,5),vsic(mx,5),wsic(mx,5),fcut(mx)
      real*8    dc_mod(mx),dcp_mod(mx),dcpp_mod(mx)
      integer   ivshift_auto,sicps_avg
      real*8    vshift_in,rcut_sic(5)
      common/sicopt/vshift_in,rcut_sic,ivshift_auto,tsicref,
     1            tsicps,sicps_avg
c     sicps: bare-PP SIC-reference mode
      integer   sicps_has(5),norb2,mup
      integer   nps(ms),lps(ms),icnt(5),npref(ms)
      real*8    sicps_corr(mx,ms),vsph(mx),wt
      real*8    f2(ms),epl(ms),esi(ms),eae_sic_p(ms)
      real*8    vip(mx),rho_t(mx),rhop_t(mx),rhopp_t(mx),dcz(mx)
      real*8    uu_t(mx,ms),vsic_t(mx,ms),esic_t(ms)
      character*1 psn,psl,psm

csic exchange-correlation energy pp
      real*8    des
      common/xcpp/des(mx)

      external  fmom,dmelm,spp,psatom,psatom_sic,labels
      data (modmap(i),i=1,7)/2,2,4,4,5,7,7/

      al=0.1d0*log(r(11)/r(1))
      als=al*al
      amesh=exp(al)

      do i=1,10
        tdo(i)=.true.
        icut(i)=0
      enddo
      wm=1.d0
      do i=1,mmax
        wa(i)=0.d0
        wb(i)=1.d0
        dnil(i,1)=0.d0
        dnil(i,2)=0.d0
        dorb(i,2)=0.d0
        vxc_spin(i,2)=0.d0
      enddo

c save full potential
      call dcpv(mx,1,mmax,v,vin)

c find ionic cutoff radius: 
c unscreen full potential
      call vestat(mmax,zv,eeel,r,rho,ves,.false.)
      if(rnlc .gt. 0.0) then
        do i=1,mmax
          rho(i)=rho(i)+dc(i)
          rhop(i)=rhop(i)+dcp(i)
          rhopp(i)=rhopp(i)+dcpp(i)
        enddo
      endif
      call vexcor(iexc,mmax,r,rho,rhop,rhopp,vxc,tc,ex,ec,.false.)
      do i=1,mmax
       vunscr(i)=vin(i)-vxc(i)-ves(i)
      enddo
      do i=mmax,1,-1
        tc=abs(1.d0+(vin(i)-vxc(i)-ves(i))*r(i)/(zin-zc))
        if(tc .gt. eps_cut) goto 100
      enddo
  100 rcut_global=r(i)
      rcut_global=r(mmax)+1.0

c null eigenvalue energy accumulator
      ninmx=0
      eeig=0.0d0
      evps=0.0d0

c null charge accumulator & derivatives
      cval=0.d0
      do i=1,mmax
        rhopp(i)=0.d0
        rhop(i)=0.d0
        rho(i)=0.d0
      enddo

      write(iu,630)
  630 format(/'          === pseudo atom ===',
     1       //'  l  type  rcore       rmatch          eigenvalue(eV)',
     1       '      norm test   slope test',
     1      /'                                 all-electron     pseudo')

c loop to construct pseudopotential for each state
c
c sicref: uniform reference shift (Hartree); 'auto' is not defined for a
c pure SIC reference (fhipp already forces V_shift = 0 in that case)
      if(tsicref) then
        if(ivshift_auto .ne. 0) then
          rshift=0.d0
        else
          rshift=vshift_in/ry2
        endif
        do l1=1,lmax+1
          sic_rc(l1)=0.d0
          sic_ep(l1)=0.d0
        enddo
      endif

c sicps: initialize channel flags; for sicps_avg/=0 precompute the
c occupation-weighted spherical average of the occupied-valence-state
c self-repulsion potentials <v_H+v_xc> = sum_i f_i v_i / sum_i f_i
      do l1=1,5
        sicps_has(l1)=0
      enddo
      do i=1,mmax
        vsph(i)=0.d0
      enddo
      if(tsicps .and. sicps_avg .ne. 0) then
        wt=0.d0
        do i=1,nval
          if(fae(i) .gt. 0.d0) then
            wt=wt+fae(i)
            do j=1,mmax
              vsph(j)=vsph(j)+fae(i)*vorb(j,i+ncore)
            enddo
          endif
        enddo
        if(wt .gt. 0.d0) then
          do j=1,mmax
            vsph(j)=vsph(j)/wt
          enddo
        endif
      endif
c
      do l1=1,lmax+1
        l=l1-1
        etest=e(l1)
        nrc=log(rc(l1)/r(1))/al+1
        if(f(l1) .ne. 0.0d0) then
          mode=irl
        else
          mode=3*irl
          if(i_pp_type(l1) .eq. 1) mch=log(2.5*rc(l1)/r(1))/al
          if(i_pp_type(l1) .eq. 2) mch=nrc+1
        endif

c --- sicref: reference channel potential
c     v_l(r) = v_AE(r) - v_sic,ref(r) * exp(-(r/rcut_l)^7)
c     using the AE-SIC (Perdew-Zunger) self-repulsion potential of the
c     occupied reference state of this channel. rcut_l (input rcut_sic,
c     Bohr) is reduced by bisection to the smallest radius whose truncated
c     channel potential still reproduces the pure AE-SIC eigenvalue within
c     1e-2 Ry, so the SIC term vanishes smoothly beyond rcut_l and the
c     ionic pseudopotential keeps the plain -Z_val/r Coulomb tail.
c     With this v_l the Troullier-Martins / Hamann inversion below is
c     exact: the pseudoatom reproduces the reference eigenvalue and the
c     SIC orbital by construction.
        do i=1,mmax
          vch(i)=v(i)
        enddo
        if(tsicref .and. f(l1) .gt. 0.d0) then
          ist=0
          do i=1,nval
            if(lae(i) .eq. l) ist=i
          enddo
c         vorb columns are indexed by full state number: add core offset
          if(ist .gt. 0) ist=ist+ncore
          if(ist .gt. 0) then
            eps_p=e(l1)
            sic_ep(l1)=eps_p
            if(rcut_sic(l1) .gt. 0.d0) then
c             user-specified cutoff radius: use as given
              rcsic=rcut_sic(l1)
            else
              rc_lo=rc(l1)
              rc_hi=20.0d0
c             shallow end: SIC term truncated at the PP core radius
              do i=1,mmax
                xval=r(i)/rc_lo
                if(xval .gt. 5.d0) then
                  fcut(i)=0.d0
                else
                  fcut(i)=exp(-xval**7)
                endif
                vch(i)=v(i)-vorb(i,ist)*fcut(i)
              enddo
              etrial_s=eps_p
              call dftseq(irl,zin,mmax,r,np(l1),l,wm,vch,wa,wb,
     1          nin,mch,uldf,etrial_s,ubin,up,upp)
              if(abs(etrial_s-eps_p) .gt. tol_sic) then
c               bisect for the smallest radius within tolerance
                do j=1,30
                  rc_mid=0.5d0*(rc_lo+rc_hi)
                  do i=1,mmax
                    xval=r(i)/rc_mid
                    if(xval .gt. 5.d0) then
                      fcut(i)=0.d0
                    else
                      fcut(i)=exp(-xval**7)
                    endif
                    vch(i)=v(i)-vorb(i,ist)*fcut(i)
                  enddo
                  etrial_s=eps_p
                  call dftseq(irl,zin,mmax,r,np(l1),l,wm,vch,wa,wb,
     1              nin,mch,uldf,etrial_s,ubin,up,upp)
                  if(abs(etrial_s-eps_p) .le. tol_sic) then
                    rc_hi=rc_mid
                  else
                    rc_lo=rc_mid
                  endif
                enddo
                rcsic=rc_hi
              else
                rcsic=rc_lo
              endif
            endif
            sic_rc(l1)=rcsic
c           final channel potential at the selected cutoff radius
            do i=1,mmax
              xval=r(i)/rcsic
              if(xval .gt. 5.d0) then
                fcut(i)=0.d0
              else
                fcut(i)=exp(-xval**7)
              endif
              vch(i)=v(i)-vorb(i,ist)*fcut(i)
            enddo
          endif
        endif

c sicps: SIC-at-both-ends construction with a bare ionic pseudopotential.
c     Invert in the AE-SIC channel potential without any cutoff/shift:
c       per-orbital:  v_l(r) = v_AE(r) - (v_H+v_xc)[n_ref](r)      (default)
c       avg          :  v_l(r) = v_AE(r) - <v_H+v_xc>_avg(r)        (sicps_avg)
c     so dftseq reproduces the AE-SIC reference orbital/eigenvalue and the
c     TM/Hamann pseudopotential is node-conserving w.r.t. the SIC orbital.
c     After unscreening, the same self-repulsion term is added back (see
c     below) so the ionic PP contains no SIC at all: the per-orbital SIC
c     operator acts only at the pseudoatom level (here) and, in use, at the
c     level of the downstream SIC calculation. No double counting.
        if(tsicps .and. f(l1) .gt. 0.d0) then
          ist=0
          do i=1,nval
            if(lae(i) .eq. l) ist=i
          enddo
          if(ist .gt. 0) then
            ist=ist+ncore
            sicps_has(l1)=1
            do i=1,mmax
              if(sicps_avg .eq. 0) then
                sicps_corr(i,l1)=vorb(i,ist)
              else
                sicps_corr(i,l1)=vsph(i)
              endif
              vch(i)=v(i)-sicps_corr(i,l1)
            enddo
          endif
        endif

c full potential solution (in the reference channel potential vch,
c equal to v except for sicref occupied channels)
        call dftseq(mode,zin,mmax,r,np(l1),l,wm,vch,wa,wb,
     1    ninu(l1),mch,uldf,e(l1),uu(1,l1),up,upp)

        ninmx=max(ninmx,ninu(l1))

        if(i_pp_type(l1) .eq. 1) mchf=mch
        if(i_pp_type(l1) .eq. 2) mchf=nrc+1
        uldf=up(mchf)/uu(mchf,l1)
        upmch=up(mchf)
        umch=uu(mchf,l1)

        mode=modmap(mode)

d       write(ie,*) '& ncpp -- mode           ',mode
d       write(ie,*) '& ncpp -- ae wfct        ',l,etest,e(l1)
d       write(ie,*) '& ncpp -- mchf,umch,upmch',mchf,umch,upmch
d       write(ie,*) '& ncpp -- i_pp_type      ',i_pp_type(l1)

c call potential subroutines
        call dcpv(mx,1,mmax,uu(1,l1),u)
        if(i_pp_type(l1) .eq. 1) then
          call hamann(iu,0.d0,epspp,l,rc(l1),e(l1),mode,mchf,mmax,r,
     1      u,up,upp,vch,vps(1,l1))
        else if(i_pp_type(l1) .eq. 2) then
          call tromar(l,rc(l1),nrc,e(l1),mmax,r,u,up,upp,vch,vps(1,l1))
        else
          stop 'ncpp - pseudopotential scheme not implemented'
        endif

        call dcpv(mx,1,mmax,u,ups(1,l1))

c accumulate charge, derivatives & eigenvalues
        cval=cval+f(l1)
        if(f(l1) .gt. 0.0) then
          do j=1,ninu(l1)
            drh(j,l1)=(u(j)/r(j))**2
            rho(j)=rho(j)+f(l1)*drh(j,l1)
          enddo
          do j=1,ninu(l1)
            drhp(j,l1)=2.d0*(up(j)/al-u(j))*u(j)/(r(j)**3)
            drhpp(j,l1)=2.d0*((up(j)/al-u(j))*(up(j)/al
     1               -3.d0*u(j))+(upp(j)-al*up(j))*u(j)/als )/r(j)**4
            rhop(j)=rhop(j)+f(l1)*drhp(j,l1)
            rhopp(j)=rhopp(j)+f(l1)*drhpp(j,l1)
          enddo
        endif

        mch=mchf
        call dftseq(mode,0.d0,mmax,r,l+1,l,wm,vps(1,l1),wa,wb,
     1    nin,mch,uldf,etest,u,up,upp)
        call dcpv(mx,1,mmax,u,ups(1,l1))
        eeig=eeig+f(l1)*e(l1)
        evps=evps+f(l1)*dmelm(mmax,al,r,vps(1,l1),drh(1,l1))
c
c diagnostic output
        gam=abs(umch/u(mchf))
        gpr=abs(upmch/up(mchf))
        rc(l1)=r(nrc)

        write(iu,'(i3,2x,a1,(2x,6f12.7))') 
     1   l,spp(i_pp_type(l1)),rc(l1),r(mchf),e(l1)*ry2,etest*ry2,gam,gpr

c excess occupied states
        do i=1,nval
          
          if(l.eq.lae(i) .and. np(l1).ne.nae(i)) then

            cval=cval+fae(i)
            etest=eae(i)
            call dftseq(2,0.d0,mmax,r,l+2,l,wm,vps(1,l1),wa,wb,
     1        nin,mch,uldf,etest,u,up,upp)
            gam=etest
c for consistent unscreening: augment density w/ full potential wavefunction
c (in sicref mode use the SIC channel potential, as for the reference state)
            call dftseq(irl,0.d0,mmax,r,nae(i),l,wm,vch,wa,wb,
     1        nin,mch,uldf,gam,u,up,upp)

            do j=1,nin
              rhopp(j)=rhopp(j)+fae(i)*2.d0*((up(j)/al-u(j))*(up(j)/al
     1               -3.d0*u(j))+(upp(j)-al*up(j))*u(j)/als )/r(j)**4
              rhop(j)=rhop(j)+fae(i)*2.d0*(up(j)/al-u(j))*u(j)/(r(j)**3)
              u(j)=(u(j)/r(j))**2
              rho(j)=rho(j)+fae(i)*u(j)
            enddo

            eeig=eeig+fae(i)*etest
            evps=evps+fae(i)*dmelm(mmax,al,r,vps(1,l1),u)

            write(iu,'(i3,2x,1a,26x,2f12.7,3x,16a)') 
     1      l,spp(i_pp_type(l1)),eae(i)*ry2,etest*ry2,'(excited state!)'

          endif

        enddo

      enddo

c sicref: summary of SIC reference-state channel construction
      if(tsicref) then
        write(iu,'(/a)')
     &  '     === SIC reference state: inversion vs AE-SIC ==='
        write(iu,'(/a,a)')
     &  '  l   rcut_SIC(Bohr)  eps_SIC_AE(eV)',
     &  '  eps_match(eV)   diff(mRy)   target+V_shift(eV)'
        do l1=1,lmax+1
          if(sic_rc(l1) .gt. 0.d0) then
            write(iu,'(i3,3x,f10.4,4x,f14.4,3x,f14.4,'
     &      // '3x,f10.3,3x,f14.4)')
     &      l1-1,sic_rc(l1),sic_ep(l1)*ry2,e(l1)*ry2,
     &      2000.d0*(e(l1)-sic_ep(l1)),(e(l1)+rshift)*ry2
          endif
        enddo
        write(iu,'(a30,2x,f16.5)') 'SIC V_shift (eV)',rshift*ry2
      endif

c pseudopotentials done

c test: 1 = Integral(rho)/charge
      tc=fmom(0,mmax,al,1.d0,r,rho)

c test: 1 = -Integral(r*rho')/(3*charge)
      t1=-fmom(1,mmax,al,cval,r,rhop)/3.d0

c test: 1 = Integral(r**2 * rho'')/(12*charge)
      t2=fmom(2,mmax,al,cval,r,rhopp)/12.d0

      if(abs(cval-zv) .gt. 1e-12) 
     1  write(ie,*) '& ncpp -- warning: valency mismatch?',zv,cval

c potential energy (before unscreening)
      ekin=eeig-evps 

c unscreen pseudopotentials
      call outcore(25,mmax,1,r,rho,rhop,rhopp)
      if(cval .gt. 0.0) then
        
        call vestat(mmax,cval,eeel,r,rho,ves,.true.)
        if(rnlc .gt. 0.0) then

c nonlinear core correction
c can subject core + pseudo valence density the partial core construction TOGETHER and
c obtain very smoothly varying (GGA) pseudopotentials (restricting the shape of the
c total pseudo density)
c this option is taken out as it may lead to different pseudo core densities for different
c valence configurations and hence to transferability problems when PPs from different
c configurations are combined 
c         do i=1,mmax
c           dc(i)=rho(i)+dc(i)
c           dcp(i)=rhop(i)+dcp(i)
c           dcpp(i)=rhopp(i)+dcpp(i)
c         enddo

          do i=mmax,1,-1
            if(dc(i)-rho(i)*0.0 .gt. rho(i)) goto 81
          enddo
   81     iequidensity=i+1
          if(rnlc .gt. r(1)) call dnlcc7(mmax,rnlc,r,rho,dc,dcp,dcpp,24)
          do i=1,mmax
c output pseudo core density
c when restoring the core + pseudo valence density partial core construction version
c           write(27,'(e20.14,3(1x,e20.14))') r(i),dc(i)-rho(i),dcp(i)-rhop(i),dcpp(i)-rhopp(i)
            write(27,'(e20.14,3(1x,e20.14))') r(i),dc(i),dcp(i),dcpp(i)
            dc_mod(i)=dc(i)
            dcp_mod(i)=dcp(i)
            dcpp_mod(i)=dcpp(i)
            dc(i)=dc(i)+rho(i)
            dcp(i)=dcp(i)+rhop(i)
            dcpp(i)=dcpp(i)+rhopp(i)
          enddo
          close(27)
        else
          do i=1,mmax
            dc_mod(i)=0.d0
            dcp_mod(i)=0.d0
            dcpp_mod(i)=0.d0
            dc(i)=rho(i)
            dcp(i)=rhop(i)
            dcpp(i)=rhopp(i)
          enddo
        endif
        call vexcor(iexc,mmax,r,dc,dcp,dcpp,vxc,eexc,ex,ec,.true.)

        call dadv(mx,1,mmax,ves,vxc,vin)
        do l1=1,lmax+1
          do i=1,mmax
            vscr(i,l1)=vps(i,l1)
            vps(i,l1)=vps(i,l1)-vin(i)
          enddo
c enforce coulomb like tail beyond rcut_global
          do i=mmax,1,-1
            if(r(i) .lt. rcut_global) goto 110
            vps(i,l1)=vunscr(i)+exp(-5*(r(i)-rcut_global)**2)
     1              *(vps(i,l1)-vunscr(i))
            if(i .eq. mmax) 
     1        write(ie,*) '& ncpp - warning: global tail cutoff applied'
          enddo
  110     continue  
        enddo

c sicps: add the self-repulsion term back -> bare ionic PP (tail restored
c to plain -Z_val/r, no SIC anywhere in the pseudopotential)
      if(tsicps) then
        do l1=1,lmax+1
          if(sicps_has(l1) .eq. 1) then
            do i=1,mmax
              vps(i,l1)=vps(i,l1)+sicps_corr(i,l1)
            enddo
          endif
        enddo
      endif

      else
        do i=1,mmax
          dc_mod(i)=0.d0
          dcp_mod(i)=0.d0
          dcpp_mod(i)=0.d0
        enddo
      endif

c sicref: uniform reference shift V_shift on all ionic channels (constant
c potential offset -> every downstream eigenvalue moves by V_shift; the
c SIC term itself is already contained in the channel potentials above)
      if(tsicref .and. abs(rshift) .gt. 0.d0) then
        do l1=1,lmax+1
          do i=1,mmax
            vps(i,l1)=vps(i,l1)+rshift
            vscr(i,l1)=vscr(i,l1)+rshift
          enddo
        enddo
        evps=evps+rshift*cval
      endif

c apply self-interaction correction (PRB 73, 195205) to ionic pseudopotentials
      if(tsic) then
        call ncpp_sic(iu,1,iexc,mmax,r,zc,zv,lmax,vps,
     1    dc_mod,dcp_mod,dcpp_mod,rnlc,nval,lae,fae,eae,
     1    ivshift_auto,vshift_in,rcut_sic,ups)
      endif

c sicps: verification -- self-consistent SIC pseudoatom (full-range
c per-orbital -(v_H+v_xc)[rho_i] operator, V_shift = 0) evaluated with the
c bare ionic pseudopotentials, compared against the AE-SIC reference
c eigenvalues. The plain (non-SIC) pseudoatom is also shown: its levels sit
c near the LDA values while the SIC pseudoatom should reproduce the AE-SIC
c levels to within pseudization / nonlinear-core effects.
      if(tsicps) then
c       state list with hydrogenic effective n = l + (occurrence index),
c       the pslp.x / ncpp_sic convention: dftseq matches the number of
c       radial nodes n-l-1, so each channel takes its lowest bound state
c       (pseudo states carry the PP nodes inside the matching radius)
        norb2=0
        do l1=1,5
          icnt(l1)=0
        enddo
        do l1=1,lmax+1
          if(f(l1) .gt. 0.d0 .and. sicps_has(l1) .eq. 1) then
            norb2=norb2+1
            icnt(l1)=icnt(l1)+1
            nps(norb2)=icnt(l1)+l1-1
            lps(norb2)=l1-1
            npref(norb2)=np(l1)
            f2(norb2)=f(l1)
            epl(norb2)=e(l1)
            esi(norb2)=e(l1)
            eae_sic_p(norb2)=e(l1)
          endif
        enddo
        if(norb2 .gt. 0) then
          do i=1,mmax
            vip(i)=-max(1.d0,sqrt(cval))/r(i)
            dcz(i)=0.d0
          enddo
c         robust hydrogen-like initial eigenvalues (as in pslp.x); the
c         AE-SIC targets are kept separately in eae_sic_p() for comparison
          do i=1,norb2
            epl(i)=-0.5d0*max(1.d0,sqrt(cval))
            esi(i)=-0.5d0*max(1.d0,sqrt(cval))
          enddo
          it=itmx
          call psatom(it,1,iexc,0.d0,0,norb2,nps,lps,f2,epl,mup,de,
     1      mmax,r,vip,vps,rho_t,rhop_t,rhopp_t,dcz,dcz,dcz,uu_t)
          do i=1,mmax
            vip(i)=-max(1.d0,sqrt(cval))/r(i)
          enddo
          do i=1,norb2
            esi(i)=-0.5d0*max(1.d0,sqrt(cval))
          enddo
          it=itmx
          call psatom_sic(it,1,iexc,0.d0,0,norb2,nps,lps,f2,esi,mup,de,
     1      mmax,r,vip,vps,rho_t,rhop_t,rhopp_t,dcz,dcz,dcz,uu_t,
     1      vsic_t,esic_t)
          write(iu,'(/a)')
     &    '    === SIC pseudoatom vs AE-SIC reference (bare PP) ==='
          write(iu,'(/a,a)')
     &    '  state   l    eps_AE-SIC(eV)  eps_ps-plain(eV)',
     &    '  eps_ps-SIC(eV)   diff(eV)'
          do i=1,norb2
            call labels(npref(i),lps(i),1,psn,psl,psm)
            write(iu,'(3x,a2,4x,i2,3(3x,f13.4),3x,f10.4)')
     &      psn//psl,lps(i),eae_sic_p(i)*ry2,epl(i)*ry2,esi(i)*ry2,
     &      (esi(i)-eae_sic_p(i))*ry2
          enddo
          write(iu,*)
          write(iu,'(a30,i8,2x,a12,1pe9.1)')
     &      'SIC pseudoatom iterations',it,'convergence',de
          write(iu,'(a30,a)') 'SIC pseudoatom: full-range',
     &      ' per-orbital SIC, V_shift = 0'
        endif
      endif

c external potential energy (i.e. unscreened pseudopotentials)
      evps=evps-dmelm(mmax,al,r,vin,rho)
      etot=ekin+.5*eeel+evps+ex+ec

c pseudoatom output
      write(iu,*)
      if(rcut_global .lt. r(mmax))
     1  write(iu,608)'-- global tail cutoff beyond',rcut_global
      if(rnlc .gt. 0.) then
        write(iu,608)'-- nlcv XC cutoff radius',rnlc
        write(iu,608)'cv equidensity radius',r(iequidensity)
        write(iu,608)'integrated model core density',
     1    fmom(0,mmax,al,1.d0,r,dc)-tc
        write(iu,608)'true core charge',zc
      endif

      write(iu,631)
      write(iu,608) 'total energy',etot
      write(iu,608) 'kinetic energy',ekin
      write(iu,608) 'potential energy',evps
      write(iu,608) 'hartree energy',0.5*eeel
      write(iu,608) 'xc energy',ex+ec
      write(iu,608) 'integrated valence density',tc
c
  631 format(/34x,'(Hartree a.u.)')
  608 format(a30,2x,f16.5)
  632 format(a20,f18.6)
  633 format(a20,f18.6,2x,f18.6)
      write(iu,608)'... 1st derivative test 1 =',t1
      write(iu,608)'... 2nd derivative test 1 =',t2
c
  635 format(a20,2x,i1,2x,a20)

c output pseudopotentials & pseudowavefunctions
      call outpot(40,mx,mmax,lmax+1,zin-zc,rc,r,ups,vps,vscr)
      call out39(mx,lmax,ninu,np,rc,r,ups,uu)
c for xvgr x y
      vl=1.d20
      vh=-1.d20
      do l1=1,lmax+1
        call dextv(mx,1,mmax,vps(1,l1),bl,bh)
        vl=min(bl,vl)
        vh=max(bh,vh)
      enddo
      i=max(-100,int(vl-int(vl/5)*5)-1+int(vl/5)*5)
      j=min(50,int(vh-int(vh/5)*5)+1+int(vh/5)*5)
      l1=max(1,(j-i)/4)
      write(iu,637) 'y range xvgr',i,j,l1
  637 format(a30,6x,3i4)

c output for monitoring unscreening in case of GGAs
      pi4=16*atan(1.0)
      do i=1,mmax,max(mmax/100,1)
        sgrad=0.16*abs(dcp(i)/pi4)/(dc(i)/pi4)**1.33
        write(28,'(5(e12.6,1x))') r(i),dc(i),sgrad,ves(i),vxc(i)
      enddo
      close(28)

      return
      end
c
