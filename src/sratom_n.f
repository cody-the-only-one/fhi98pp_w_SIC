c $Header:$
c**********************************************************************
c self-consistent scalar-relativistic spherical all-electron atom 
c 1st & 2nd radial derivatives 
c frozen-core
c non-spinpolarized
c self-interaction correction
c
c Martin Fuchs, FHI der MPG, Berlin, 11-1996
c***********************************************************************
      subroutine sratom(
     1    it,irl,igr,iexc,tcore,z,nc,nv,n,l,f,e,ninu,de
     1,   mmax,r,rpk,vi,rho,rhop,rhopp,dc,dcp,dcpp,uu
     1,   tsic,esic,vsic)
c
      implicit none
      include  'parameter.h'

      logical  tconv,tcore
      integer  i,iexc,it,j,mch,mmax,nc,nv,nin,ninmx,igr,irl,nstart,imx
      integer  ninu(ms),n(ms),l(ms)
      real*8   al,als,amesh,bl,z,sf,eeel,eexc,ex,ec,et,uld,de,dmelm
      real*8   eeig,eeig_old
      real*8   e(ms),f(ms),rpk(ms),r(mx),rho(mx),rhop(mx),rhopp(mx)
      real*8   dc(mx),dcp(mx),dcpp(mx),vi(mx),vi1(mx),vn(mx),vo(mx)
      real*8   vo1(mx),u(mx),up(mx),upp(mx),uu(mx,ms)
      real*8   ves(mx),vxc(mx),wa(mx),wb(mx),rnode(ms)

      logical  tsic
      real*8   esic(ms),vsic(mx,ms),dorb(mx,2),dnil(mx,2)
      real*8   blcom,blsic
      real*8   vglob(mx)
      real*8   veso(mx),vxco(mx),dorbp(mx),dorbpp(mx)
      real*8   eeelo,exo,eco,evxco
      external dmelm
c
      imx=it
      amesh=r(2)/r(1)
      al=log(amesh)
c
c sic initialize
      do i=1,mmax
        wa(i)=0.d0
        wb(i)=1.d0
        dorb(i,2)=0.d0
        dnil(i,1)=0.d0
        dnil(i,2)=0.d0
      enddo
      do i=1,nc+nv
        esic(i)=0.d0
        do j=1,mmax
          vsic(j,i)=0.d0
        enddo
      enddo
c
c begin, bl is the mxing factor for the potential in the
c self-consistency loop
      bl=0.5d0
      blcom=1.d0-bl
      als=al*al
      sf=0.d0
      do i=1,nc+nv
        sf=sf+f(i)
        ninu(i)=1
      enddo
c
c return point for self-consistency loop
      nstart=nc+1
      if(tcore) nstart=1
      do it=1,imx
c
c initialize for new iteration
        tconv=.true.
        ninmx=0
        do j=1,mmax
          rho(j)=0.0d0
          rhop(j)=0.0d0
          rhopp(j)=0.0d0
        enddo
c
        if(tsic) call dcpv(mx,1,mmax,vi,vglob)

        do i=nstart,nc+nv
          et=e(i)
          if(tsic) call dsuv(mx,1,mmax,vglob,vsic(1,i),vi)
          call dftseq(irl,z,mmax,r,n(i),l(i),1.d0,vi,wa,wb,
     1        nin,mch,uld,e(i),u,up,upp)
          call dcpv(mx,1,nin,u,uu(1,i))
          if(e(i) .ne. et) tconv=.false.
          ninu(i)=nin
          if(nin .gt. ninmx) ninmx=nin
c
c accumulate charge & radial derivatives, rhop & rhopp are calculated as
c derivatives w.r.t. r, while up & upp are in terms of the logarithmic
c radial variable
          do j=1,nin
            rho(j)=rho(j)+f(i)*u(j)*u(j)
          enddo
          if(igr .eq. 1) then
            do j=1,nin
              rhop(j)=rhop(j) +f(i)*2.d0*(up(j)/al-u(j))*u(j)
              rhopp(j)=rhopp(j) +f(i)*2.d0*( (up(j)/al-u(j))*(up(j)/al
     1               -3.d0*u(j)) +(upp(j)-al*up(j))*u(j)/als )
            enddo
          endif
c
c sic: self-repulsion potential of orbital i, v_sic_i = v_H[n_i] + v_xc[n_i]
c      (subtracted from the global potential when solving orbital i).
c      Perdew-Zunger SIC, fully (spin-)polarized orbital density,
c      same machinery as psatom_sic (src/sic.f).
          if(tsic .and. f(i) .gt. 0.d0) then
            do j=1,nin
              dorb(j,1)=(u(j)/r(j))**2
            enddo
            do j=nin+1,mmax
              dorb(j,1)=0.d0
            enddo
            if(igr .eq. 1) then
              do j=1,nin
                dorbp(j)=2.d0*(up(j)/al-u(j))*u(j)/r(j)**3
                dorbpp(j)=2.d0*((up(j)/al-u(j))*(up(j)/al-3.d0*u(j))
     &              +(upp(j)-al*up(j))*u(j)/als)/r(j)**4
              enddo
              do j=nin+1,mmax
                dorbp(j)=0.d0
                dorbpp(j)=0.d0
              enddo
            else
              do j=1,mmax
                dorbp(j)=0.d0
                dorbpp(j)=0.d0
              enddo
            endif
            call vestat(mmax,1.d0,eeelo,r,dorb(1,1),veso,.true.)
            call vexcor_pol(iexc,mmax,r,dorb(1,1),dorbp,dorbpp,
     &                      vxco,evxco,exo,eco,.true.)
            blsic=1.d0
            if(it .gt. 1) blsic=min(0.70d0,0.4d0*sqrt(float(it)))
            do j=1,mmax
              vsic(j,i)=blsic*(veso(j)+vxco(j))
     &            +(1.d0-blsic)*vsic(j,i)
            enddo
            esic(i)=-(0.5d0*eeelo+exo+eco)
          endif
c

          if(i .eq. nc) then
            do j=1,ninmx
              dc(j)=rho(j)/r(j)**2
              dcp(j)=rhop(j)/r(j)**3
              dcpp(j)=rhopp(j)/r(j)**4
              rho(j)=0.d0
              rhop(j)=0.d0
              rhopp(j)=0.d0
            enddo
            do j=ninmx+1,mmax
              dc(j)=0.d0
              dcp(j)=0.d0
              dcpp(j)=0.d0
            enddo
          endif
c
c find outermost peak of wavefunction (needed for peseudopotentials)
          if(tconv .or. it .ge. imx) then
            do j=nin-1,1,-1
              if(up(j)*up(j+1) .lt. 0.0d0) goto 341
            enddo
  341       rpk(i)=r(j)
          endif
c
        enddo
c
c make total density rho()
        do i=1,mmax
          rho(i)=rho(i)/r(i)**2 +dc(i)
          rhop(i)=rhop(i)/r(i)**3 +dcp(i)
          rhopp(i)=rhopp(i)/r(i)**4 +dcpp(i)
        enddo
c
c global effective potential
        call vestat(mmax,sf-z,eeel,r,rho,ves,.false.)
        call vexcor(iexc,mmax,r,rho,rhop,rhopp,vxc,eexc,ex,ec,.false.)
        call dadv(mx,1,mmax,ves,vxc,vo)
c
c generate next iteration's potential using anderson method
        if(tsic) call dcpv(mx,1,mmax,vglob,vi)
        call anderson(bl,it,mmax,r,vo1,vo,vi1,vi)
c
c total energy
        eeig=0.d0
        do i=nstart,nc+nv
          eeig=eeig+f(i)*e(i)
        enddo
        de=abs((eeig-eeig_old)/eeig)
        eeig_old=eeig

      if(tconv) goto 24
      enddo
  24  continue

      return
      end
c
