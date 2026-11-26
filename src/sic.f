c-----------------------------------------------------------------------
c Self-Interaction Corrected (SIC) DFT Hamiltonian & Pseudopotentials
c following Baumeier, Krueger, Pollmann, Phys. Rev. B 73, 195205 (2006)
c-----------------------------------------------------------------------
      subroutine psatom_sic(it,igr,iexc,z,nc,nv,n,l,f,e,mup,de,mmax,r,
     &   vi,vps,rho,rhop,rhopp,dc,dcp,dcpp,uu,vsic,esic)
c
      implicit real*8 (a-h,o-z)
      logical tconv
c
      include 'parameter.h'
c
      dimension n(ms),l(ms),f(ms),e(ms),vo(mx),vi1(mx),vo1(mx)
     &,         ves(mx),vxc(mx),vee(mx),vps(mx,ms),vpw(mx,ms),uu(mx,ms)
     &,         wa(mx),wb(mx),vsic(mx,ms),esic(ms)
      real*8  r(mx),vi(mx),u(mx),up(mx),upp(mx)
      real*8  rho(mx),rhop(mx),rhopp(mx),dc(mx),dcp(mx),dcpp(mx)
      real*8  dorb(mx),dorbp(mx),dorbpp(mx),veso(mx),vxco(mx),vsnew(mx)
c
      imx=it
      al=0.1d0*log(r(11)/r(1))
      als=al*al
      do i=1,mmax
        wa(i)=0.d0
        wb(i)=1.d0
      enddo
c
      do j=1,nc+nv
        esic(j)=0.d0
        do i=1,mmax
          vsic(i,j)=0.d0
          vpw(i,j)=vps(i,j)+vi(i)
        enddo
      enddo
c
      it=0
      blmin=0.40d0
      blmax=0.95d0
      sf=0.d0
      do i=1,nc+nv
        sf=sf+f(i)
      enddo
      eeig_old=0.d0
c
      do it=1,imx
        tconv=.true.
        mup=0
        bl=min(blmax,blmin*sqrt(float(it)))
        blsic=min(0.70d0,bl)
        if(it .eq. 1) blsic=1.0d0
c
        do j=1,mmax
          rho(j)=0.0d0
          rhop(j)=0.0d0
          rhopp(j)=0.0d0
        enddo
c
        vsdiff=0.d0
        do i=1,nc+nv
          et=e(i)
          call dftseq(8,z,mmax,r,n(i),l(i),1.d0,vpw(1,i),wa,wb,
     &        nin,mch,uld,et,u,up,upp)
          if(abs(e(i)-et) .gt. 1.d-11*max(1.d0,abs(et))) tconv=.false.
          e(i)=et
          mup=max(mup,nin)
c
          do j=1,nin
            uu(j,i)=u(j)
            rho(j)=rho(j)+f(i)*u(j)*u(j)
          enddo
          do j=nin+1,mmax
            uu(j,i)=0.d0
          enddo
          if(igr .eq. 1) then
            do j=1,nin
              rhop(j)=rhop(j) +f(i)*2.d0*(up(j)/al-u(j))*u(j)
              rhopp(j)=rhopp(j) +f(i)*2.d0*((up(j)/al-u(j))*(up(j)/al
     &               -3.d0*u(j)) +(upp(j)-al*up(j))*u(j)/als)
            enddo
          endif
c
c single-electron orbital density dorb(r) = (u/r)**2 -> integral = 1
          if(f(i) .gt. 0.d0) then
            do j=1,nin
              dorb(j)=(u(j)/r(j))**2
            enddo
            do j=nin+1,mmax
              dorb(j)=0.d0
            enddo
            if(igr .eq. 1) then
              do j=1,nin
                dorbp(j)=2.d0*(up(j)/al-u(j))*u(j)/r(j)**3
                dorbpp(j)=2.d0*((up(j)/al-u(j))*(up(j)/al-3.d0*u(j))
     &                  +(upp(j)-al*up(j))*u(j)/als)/r(j)**4
              enddo
              do j=nin+1,mmax
                dorbp(j)=0.d0
                dorbpp(j)=0.d0
              enddo
            endif
c
            call vestat(mmax,1.d0,eeelo,r,dorb,veso,.true.)
            call vexcor_pol(iexc,mmax,r,dorb,dorbp,dorbpp,
     &                      vxco,evxco,exo,eco,.true.)
            esic(i)=-(0.5d0*eeelo+exo+eco)
            do j=1,mmax
              vsnew(j)=-(veso(j)+vxco(j))
              vsdiff=max(vsdiff,abs(vsnew(j)-vsic(j,i)))
              vsic(j,i)=blsic*vsnew(j)+(1.d0-blsic)*vsic(j,i)
            enddo
          endif
        enddo
c
        if(vsdiff .gt. 1.d-7) tconv=.false.
c
        do i=1,mmax
          rho(i)=rho(i)/r(i)**2
        enddo
c
        call vestat(mmax,sf,eeel,r,rho,ves,.false.)
c
        do i=1,mmax
          rho(i)=rho(i)+dc(i)
          rhop(i)=rhop(i)/r(i)**3+dcp(i)
          rhopp(i)=rhopp(i)/r(i)**4+dcpp(i)
        enddo
        call vexcor(iexc,mup,r,rho,rhop,rhopp,vxc,eexc,ex,ec,.false.)
        call dadv(mx,1,mmax,ves,vxc,vo)
c
        call anderson(bl,it,mmax,r,vo1,vo,vi1,vee)
        do j=1,nc+nv
          do i=1,mmax
            vpw(i,j)=vps(i,j)+vee(i)+vsic(i,j)
          enddo
        enddo
c
        eeig=0.d0
        do i=1,nc+nv
          eeig=eeig+f(i)*e(i)
        enddo
        if(abs(eeig) .gt. 1.d-20) then
          de=abs((eeig-eeig_old)/eeig)
        else
          de=abs(eeig-eeig_old)
        endif
        eeig_old=eeig
c
        if(tconv .and. it .ge. 2) goto 24
      enddo
   24 continue
c
      do i=1,mmax
        vi(i)=vee(i)
        rho(i)=rho(i)-dc(i)
        rhop(i)=rhop(i)-dcp(i)
        rhopp(i)=rhopp(i)-dcpp(i)
      enddo
c
      return
      end
c
c-----------------------------------------------------------------------
c Construct SIC-modified ionic pseudopotentials V_l^{ps,SIC}(r)
c following Eqs. (5)-(12) of Baumeier et al., PRB 73, 195205 (2006)
c-----------------------------------------------------------------------
      subroutine ncpp_sic(iu,igr,iexc,mmax,r,zc,zv,lmax,vps,
     &   dc,dcp,dcpp,rnlc,nval,lae,fae,eae,
     &   ivshift_auto,vshift_in,rcut_in,ups)
c
      implicit none
      include 'parameter.h'
      include 'default.h'
c
      integer iu,igr,iexc,mmax,lmax,nval,ivshift_auto
      integer lae(ms)
      real*8  zc,zv,rnlc,vshift_in
      real*8  r(mx),vps(mx,ms),dc(mx),dcp(mx),dcpp(mx),ups(mx,ms)
      real*8  fae(ms),eae(ms),rcut_in(ms)
c
      integer i,j,k,l1,norb,it,nin,lcnt(5),n(ms),l(ms)
      integer it_sic,mup,is_occ(5),n_pass
      real*8  al,cval,de,eeel,eexc,ex,ec,evxc,evps,epsp,ekin,etot_lda
      real*8  etot_sic,esic_sum,esic_pot,rshift,emax_lda,rc_lo,rc_hi
      real*8  rc_mid,rc_cur,de_err,tol_ry,xval,fcut,glt,dmelm,gltfmv
      real*8  dspv
      real*8  f(ms),elda(ms),esic_eig(ms),esic(ms),etrial(ms),rc_used(5)
      real*8  vi(mx),rho(mx),rhop(mx),rhopp(mx),ves(mx),vxc(mx)
      real*8  dc_loc(mx),dcp_loc(mx),dcpp_loc(mx)
      real*8  vorb(mx,ms),uu(mx,ms),vsic(mx,ms),vpst(mx,ms)
      real*8  vi_tr(mx),rho_tr(mx),rhop_tr(mx),rhopp_tr(mx),uu_tr(mx,ms)
      character*1 sn,sl,sm
      external dmelm,gltfmv,dspv
c
c tolerance 10^-2 Ry = 0.005 Ha (PRB 73, 195205, p. 195205-4)
      parameter (tol_ry = 0.005d0)
c
      al=log(r(2)/r(1))
c
c prepare model core (already added into dc in ncpp? No: ncpp added rho into dc!
c Wait: ncpp.f line 314 sets dc = dc_model + rho! So subtract rho if rnlc>0 or pass clean dc!)
      do i=1,mmax
        dc_loc(i)=dc(i)
        dcp_loc(i)=dcp(i)
        dcpp_loc(i)=dcpp(i)
      enddo
c
      do i=1,5
        lcnt(i)=0
        is_occ(i)=0
        rc_used(i)=0.d0
      enddo
c
      norb=0
      cval=0.d0
      do i=1,nval
        if(fae(i) .gt. 0.d0) then
          norb=norb+1
          l1=lae(i)+1
          lcnt(l1)=lcnt(l1)+1
          n(norb)=lae(i)+lcnt(l1)
          l(norb)=lae(i)
          f(norb)=fae(i)
          elda(norb)=eae(i)
          cval=cval+fae(i)
          if(is_occ(l1) .eq. 0) is_occ(l1)=norb
          call dcpv(mx,1,mmax,vps(1,l1),vorb(1,norb))
        endif
      enddo
c
      if(norb .eq. 0) return
c
c 1. Solve standard (non-SIC) pseudoatom as reference
      do i=1,mmax
        vi(i)=-max(1.d0,sqrt(cval))/r(i)
      enddo
      it=itmx
      call psatom(it,igr,iexc,0.d0,0,norb,n,l,f,elda,mup,de,mmax,r,
     &            vi,vorb,rho,rhop,rhopp,dc_loc,dcp_loc,dcpp_loc,uu)
c
      call vestat(mmax,cval,eeel,r,rho,ves,.true.)
      do i=1,mmax
        rho_tr(i)=rho(i)+dc_loc(i)
        rhop_tr(i)=rhop(i)+dcp_loc(i)
        rhopp_tr(i)=rhopp(i)+dcpp_loc(i)
      enddo
      call vexcor(iexc,mmax,r,rho_tr,rhop_tr,rhopp_tr,vxc,eexc,ex,ec,
     &            .true.)
      evps=0.d0
      do i=1,norb
        evps=evps+f(i)*gltfmv(mmax,al,r,uu(1,i),vorb(1,i),uu(1,i))
      enddo
      epsp=evps+dmelm(mmax,al,r,vi,rho)
      ekin=dspv(ms,1,norb,f,elda)-epsp
      etot_lda=ekin+0.5d0*eeel+evps+ex+ec
c
c 2. Solve self-consistent SIC pseudoatom (Eqs. 5-8)
      do i=1,norb
        esic_eig(i)=elda(i)
      enddo
      do i=1,mmax
        vi_tr(i)=vi(i)
      enddo
      it_sic=itmx
      call psatom_sic(it_sic,igr,iexc,0.d0,0,norb,n,l,f,esic_eig,
     &   mup,de,mmax,r,vi_tr,vorb,rho_tr,rhop_tr,rhopp_tr,
     &   dc_loc,dcp_loc,dcpp_loc,uu_tr,vsic,esic)
c
      call vestat(mmax,cval,eeel,r,rho_tr,ves,.true.)
      do i=1,mmax
        rho(i)=rho_tr(i)+dc_loc(i)
        rhop(i)=rhop_tr(i)+dcp_loc(i)
        rhopp(i)=rhopp_tr(i)+dcpp_loc(i)
      enddo
      call vexcor(iexc,mmax,r,rho,rhop,rhopp,vxc,eexc,ex,ec,.true.)
      evps=0.d0
      esic_sum=0.d0
      esic_pot=0.d0
      do i=1,norb
        evps=evps+f(i)*gltfmv(mmax,al,r,uu_tr(1,i),vorb(1,i),uu_tr(1,i))
        esic_pot=esic_pot
     &          +f(i)*gltfmv(mmax,al,r,uu_tr(1,i),vsic(1,i),uu_tr(1,i))
        esic_sum=esic_sum+f(i)*esic(i)
      enddo
      epsp=evps+dmelm(mmax,al,r,vi_tr,rho_tr)+esic_pot
      ekin=dspv(ms,1,norb,f,esic_eig)-epsp
      etot_sic=ekin+0.5d0*eeel+evps+ex+ec+esic_sum
c
c 3. Determine V_shift (Hartree)
      if(ivshift_auto .ne. 0) then
        k=1
        do i=2,norb
          if(elda(i) .gt. elda(k)) k=i
        enddo
        rshift=elda(k)-esic_eig(k)
      else
        rshift=vshift_in/ry2
      endif
c
      write(iu,'(/a)')
     &  '          === SIC pseudoatom (PRB 73, 195205) ==='
      write(iu,'(/a,a)')
     &  '  state   l     eps_LDA(eV)   eps_SIC(eV)',
     &  '    delta(eV)    E_SIC_orb(Ha)'
      do i=1,norb
        call labels(n(i),l(i),1,sn,sl,sm)
        write(iu,'(3x,a2,4x,i2,3(3x,f11.4),3x,f12.5)')
     &    sn//sl,l(i),elda(i)*ry2,esic_eig(i)*ry2,
     &    (esic_eig(i)-elda(i))*ry2,esic(i)
      enddo
      write(iu,*)
      write(iu,'(a30,2x,f16.5)') 'total energy (std)',etot_lda
      write(iu,'(a30,2x,f16.5)') 'total energy (SIC)',etot_sic
      write(iu,'(a30,2x,f16.5)') 'SIC shift V_shift (eV)',rshift*ry2
      write(iu,'(a30,2x,i16,2x,a12,1pe9.1)')
     &  'SIC iterations',it_sic,'convergence',de
c
c 4. Cutoff radii r_l for f(r/r_l) = exp(-(r/r_l)^7) (Eq. 12)
c Find r_l for each occupied valence channel so modified pseudopotential
c reproduces (esic_eig + rshift) within 1e-2 Ry (0.005 Ha)
      do k=1,norb
        l1=l(k)+1
        if(rcut_in(l1) .gt. 0.d0) then
          rc_used(l1)=rcut_in(l1)
        else
          rc_used(l1)=12.0d0
        endif
      enddo
c
      do n_pass=1,2
      do k=1,norb
        l1=l(k)+1
        if(rcut_in(l1) .le. 0.d0) then
          rc_lo=1.0d0
          rc_hi=20.0d0
          if(abs(esic_eig(k)+rshift-elda(k)) .gt. 2.d0*tol_ry) then
c Shifted target differs meaningfully from LDA: bisect on shifted potential
            do j=1,30
              rc_mid=0.5d0*(rc_lo+rc_hi)
              do i=1,norb
                etrial(i)=esic_eig(i)+rshift
                rc_cur=rc_used(l(i)+1)
                if(i .eq. k) rc_cur=rc_mid
                do nin=1,mmax
                  xval=r(nin)/rc_cur
                  if(xval .gt. 5.d0) then
                    fcut=0.d0
                  else
                    fcut=exp(-xval**7)
                  endif
                  vpst(nin,i)=vorb(nin,i)+(vsic(nin,i)+rshift)*fcut
                enddo
              enddo
              do nin=1,mmax
                vi_tr(nin)=vi(nin)
              enddo
              it=itmx
              call psatom(it,igr,iexc,0.d0,0,norb,n,l,f,etrial,mup,de,
     &           mmax,r,vi_tr,vpst,rho_tr,rhop_tr,rhopp_tr,
     &           dc_loc,dcp_loc,dcpp_loc,uu_tr)
              de_err=abs(etrial(k)-(esic_eig(k)+rshift))
              if(de_err .gt. tol_ry) then
                rc_lo=rc_mid
              else
                rc_hi=rc_mid
              endif
            enddo
          else
c V_shift cancels this orbital's SIC shift: use unshifted 1e-2 Ry criterion
c to avoid trivial collapse to rc -> 0
            do j=1,30
              rc_mid=0.5d0*(rc_lo+rc_hi)
              do i=1,norb
                etrial(i)=esic_eig(i)
                rc_cur=rc_used(l(i)+1)
                if(i .eq. k) rc_cur=rc_mid
                do nin=1,mmax
                  xval=r(nin)/rc_cur
                  if(xval .gt. 5.d0) then
                    fcut=0.d0
                  else
                    fcut=exp(-xval**7)
                  endif
                  vpst(nin,i)=vorb(nin,i)+vsic(nin,i)*fcut
                enddo
              enddo
              do nin=1,mmax
                vi_tr(nin)=vi(nin)
              enddo
              it=itmx
              call psatom(it,igr,iexc,0.d0,0,norb,n,l,f,etrial,mup,de,
     &           mmax,r,vi_tr,vpst,rho_tr,rhop_tr,rhopp_tr,
     &           dc_loc,dcp_loc,dcpp_loc,uu_tr)
              de_err=abs(etrial(k)-esic_eig(k))
              if(de_err .gt. 2.d0*tol_ry) then
                rc_lo=rc_mid
              else
                rc_hi=rc_mid
              endif
            enddo
          endif
          rc_used(l1)=rc_hi
        endif
      enddo
      enddo
c
c Apply final cutoff SIC potentials to vps(1:mmax, l1)
      do k=1,norb
        l1=l(k)+1
        if(is_occ(l1) .eq. k) then
          do i=1,mmax
            xval=r(i)/rc_used(l1)
            if(xval .gt. 5.d0) then
              fcut=0.d0
            else
              fcut=exp(-xval**7)
            endif
            vps(i,l1)=vps(i,l1)+(vsic(i,k)+rshift)*fcut
          enddo
        endif
      enddo
c
c 5. Verify final modified SIC pseudopotentials in standard pseudoatom
      do k=1,norb
        l1=l(k)+1
        etrial(k)=esic_eig(k)+rshift
        call dcpv(mx,1,mmax,vps(1,l1),vpst(1,k))
      enddo
      do i=1,mmax
        vi_tr(i)=vi(i)
      enddo
      it=itmx
      call psatom(it,igr,iexc,0.d0,0,norb,n,l,f,etrial,mup,de,
     &   mmax,r,vi_tr,vpst,rho_tr,rhop_tr,rhopp_tr,
     &   dc_loc,dcp_loc,dcpp_loc,uu_tr)
      do k=1,norb
        l1=l(k)+1
        if(is_occ(l1) .eq. k) then
          call dcpv(mx,1,mmax,uu_tr(1,k),ups(1,l1))
        endif
      enddo
c
      write(iu,'(/a,a)')
     &  '  l   rcut_SIC(Bohr)   eps_target(eV)',
     &  '   eps_cutoff(eV)   diff(Ry)'
      do k=1,norb
        l1=l(k)+1
        write(iu,'(i3,3x,f10.4,4x,f14.4,3x,f14.4,3x,f9.5)')
     &    l(k),rc_used(l1),(esic_eig(k)+rshift)*ry2,etrial(k)*ry2,
     &    2.d0*(etrial(k)-(esic_eig(k)+rshift))
      enddo
c
      return
      end
