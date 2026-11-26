c $Header:$
c
c-----------------------------------------------------------------------
c self-consistent (pseudo-) atom calculation
c using log mesh 
c sphericalized, 1st & 2nd radial derivatives 
c
c M. Fuchs, FHI Berlin, 08-1993
c-----------------------------------------------------------------------
c
      subroutine psatom(it,igr,iexc,z,nc,nv,n,l,f,e,mup,de,mmax,r,vi
     1,   vps,rho,rhop,rhopp,dc,dcp,dcpp,uu)
c
      implicit real*8 (a-h,o-z)
      logical tconv
c
      include 'parameter.h'
c
      dimension n(ms),l(ms),f(ms),e(ms),rpk(ms),vo(mx),vi1(mx),vo1(mx)
     &,         ves(mx),vxc(mx),vee(mx),vps(mx,ms),vpw(mx,ms),uu(mx,ms)
     &,         wa(mx),wb(mx)
      real*8  r(mx),vi(mx),u(mx),up(mx),upp(mx)
      real*8  rho(mx),rhop(mx),rhopp(mx),dc(mx),dcp(mx),dcpp(mx)

      imx=it
      al=0.1d0*log(r(11)/r(1))
      do i=1,mmax
        wa(i)=0.d0
        wb(i)=1.d0
      enddo
c
c initial potential
      do j=1,nc+nv
        do i=1,mmax
          vpw(i,j)=vps(i,j)+vi(i)
        enddo
      enddo
c
c bl is the mxing factor for the sc-potential 
c
      it=0
      blmin=0.40d0
      blmax=0.95d0
      als=al*al
      sf=0.d0
      do i=1,nc+nv
        sf=sf+f(i)
      enddo
c
c
c return point for self-consistency loop
c
      do it=1,imx
        tconv=.true.
        mup=0
        bl=min(blmax,blmin*sqrt(float(it)))
c
c initialize for new iteration
c
        do j=1,mmax
          rho(j)=0.0d0
          rhop(j)=0.0d0
          rhopp(j)=0.0d0
        enddo
c
c solve for pseudo states, rho() is the valence density
c
        do i=1,nc+nv

            et=e(i)
            call dftseq(8,z,mmax,r,n(i),l(i),1.d0,vpw(1,i),wa,wb,
     1          nin,mch,uld,et,u,up,upp)
            if(e(i) .ne. et) tconv=.false.
            e(i)=et
            mup=max(mup,nin)
c
c accumulate charge & radial derivatives, rhop & rhopp are calculated as
c derivatives w.r.t. r, while up & upp are in terms of the logarithmic
c radial variable
c
            do j=1,nin
              uu(j,i)=u(j)
              rho(j)=rho(j)+f(i)*u(j)*u(j)
            enddo
            if(igr .eq. 1) then
              do j=1,nin
                rhop(j)=rhop(j) +f(i)*2.d0*(up(j)/al-u(j))*u(j)
                rhopp(j)=rhopp(j) +f(i)*2.d0*( (up(j)/al-u(j))*(up(j)/al
     1                 -3.d0*u(j)) +(upp(j)-al*up(j))*u(j)/als )
              enddo
            endif

        enddo
c
c output change of electronic part of the effective potential
c vestat(sf... w/out z/r, vestat(sf-z... w/ z/r potential
c
        do i=1,mmax
          rho(i)=rho(i)/r(i)**2
        enddo

        call vestat(mmax,sf,eeel,r,rho,ves,.false.)
c
c make total density rho()
c
        do i=1,mmax
          rho(i)=rho(i)+dc(i)
          rhop(i)=rhop(i)/r(i)**3+dcp(i)
          rhopp(i)=rhopp(i)/r(i)**4+dcpp(i)
        enddo
        call vexcor(iexc,mup,r,rho,rhop,rhopp,vxc,eexc,ex,ec,.false.)
        call dadv(mx,1,mmax,ves,vxc,vo)
c
c updating the potentials
c
        call anderson(bl,it,mmax,r,vo1,vo,vi1,vee)
        do j=1,nc+nv
          do i=1,mmax
            vpw(i,j)=vps(i,j)+vee(i)
          enddo
        enddo
c
c total energy
c
        eeig=0.d0
        do i=1,nc+nv
          eeig=eeig+f(i)*e(i)
        enddo
        de=abs((eeig-eeig_old)/eeig)
        eeig_old=eeig
c      
        if(tconv) goto 24
      enddo
  24  continue
c
c output (screening) electronic potential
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
