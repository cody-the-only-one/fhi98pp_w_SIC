c $Header:$
c***********************************************************************
c output exchange-correlation potential
c 
c input
c    iexc        xc scheme
c    mmax        max. index to evaluate
c    r()         radial grid
c    rho()       density array
c    rhop()      1st derivative of density w.r.t. r
c    rhopp()     2st derivative of density w.r.t. r
c    flag        .true. : evaluate xc-energy 
c
c output 
c    vpxc()      xc potential 
c    evxc        xc potential energy
c    ex          exchange energy
c    ec          correlation energy
c
c Martin Fuchs, FHI der MPG, Berlin, 01-1993
c***********************************************************************
c
      subroutine vexcor(iexc,mmax,r,rho,rhop,rhopp,vpxc,evxc,ex,ec,flag)
c
      implicit none
      include  'parameter.h'

      logical flag
      integer iexc,mmax,i,j,ix
      real*8  al,ecp,evxc,exc,fxc,pi4,rh,rs,cen,xen,fvx,fex
      real*8  ec,fx,ex,aln,x,vcuplsd,vcdnlsd,vxup,vcup,dmelm 
      real*8  r(mmax),d(2),dp(2),dpp(2),xpot(2),cpot(2)
      real*8  rho(mmax),rhop(mmax),rhopp(mmax),vpxc(mmax)
      real*8  dex(mx),dec(mx),dork(3)

      real*8  dexc
      common/xced/dexc(mx)
      external dmelm
c
      pi4=16.0d0*atan(1.0d0)
c
c exchange-correlation potential 
c
c libxc functional (iexc < 0)
      if(iexc .lt. 0) then
        call xc_eval_libxc(iexc,mmax,r,rho,rhop,rhopp,vpxc,dex,dec)
c
c x only
      else if(iexc .eq. 11) then
        do i=1,mmax
          rh=rho(i)/pi4
          call xlda(rh,vpxc(i),dex(i))
          dec(i)=0.d0
        enddo
c          
c C Wigner 
      else if(iexc .eq. 1) then
        do i=1,mmax
          rh=rho(i)/pi4
          call wigner(rh,ex,fx,exc,fxc)
          vpxc(i)=fxc
          dex(i)=ex
          dec(i)=exc-ex
        enddo  
c
c C Hedin-Lundqvist
      else if(iexc .eq. 2) then
        do i=1,mmax
          rh=rho(i)/pi4
          if(rh .ne. 0.0d0) then
            rs=0.62035049d0*rh**(-0.3333333333333333d0)
            x=rs/21.0d0
            aln=dlog(1.0d0 + 1.0d0/x)
            ecp = aln+(x**3*aln-x*x)+x/2-1.0d0/3.0d0
            dex(i)=-0.458175d0/rs - 0.0225d0*ecp
            vpxc(i)=-0.6109d0/rs - 0.0225d0*aln
          else
            dex(i)=0.d0
            vpxc(i)=0.d0
          endif
        enddo  
c
c XC Ceperley - Alder 
c as parameterized by Perdew and Zunger, Phys. Rev. B23, 5048 (1981)
      else if(iexc .eq. 3) then
        do i=1,mmax
          rh=rho(i)/pi4
          call cepal(rh,ex,fx,exc,fxc)
          vpxc(i)=fxc
          dex(i)=ex
          dec(i)=exc-ex
        enddo
c
c X Perdew, C Perdew, generalized gradient approximation 1992
      else if(iexc .eq. 4) then
        do i=1,mmax
          rh=rho(i)/pi4
          do j=1,2
            d(j)=.5d0*rho(i)/pi4 
            dp(j)=.5d0*rhop(i)/pi4
            dpp(j)=.5d0*rhopp(i)/pi4
          enddo
          call ggaxrad(3,r(i),d,dp,dpp,xpot,dex(i))
          call ggacrad(2,r(i),d,dp,dpp,cpot,dec(i))
          vpxc(i)=xpot(1)+cpot(1)
        enddo
c
c X Becke, C Perdew, generalized gradient approximation
      else if(iexc .eq. 5) then
        do i=1,mmax
          do j=1,2
            d(j)=0.5d0*rho(i)/pi4
            dp(j)=0.5d0*rhop(i)/pi4
            dpp(j)=0.5d0*rhopp(i)/pi4
          enddo
          call ggaxrad(2,r(i),d,dp,dpp,xpot,dex(i))
          call ggacrad(3,r(i),d,dp,dpp,cpot,dec(i))
          vpxc(i)=xpot(1)+cpot(1)
        enddo
c XC Ceperley-Alder in Perdew-Wang parametrization of 1991
c + MacDonald-Vosko relativistic correction to exchange
      else if(iexc .eq. 7) then
        do i=1,mmax
          d(1)=0.5d0*rho(i)/pi4
          d(2)=0.5d0*rho(i)/pi4
          dork(1)=d(1)
          dork(2)=d(2)
          dork(3)=d(1)+d(2)
          call ggaxrad(1,r(i),d,dp,dpp,xpot,dex(i))
          call ggacrad(1,r(i),d,dp,dpp,cpot,dec(i))
          d(1)=2.d0*d(1)
          call relxc(1,d(1),fex,fvx)
          dex(i)=fex*dex(i)
          dec(i)=ec
          vpxc(i)=fvx*xpot(1)+cpot(1)
        enddo
c
c XC Ceperley-Alder in Perdew-Wang parametrization of 1991
      else if(iexc .eq. 8) then
        do j=1,2
          dp(j)=0.d0
          dpp(j)=0.d0
        enddo
        do i=1,mmax
          do j=1,2
            d(j)=0.5d0*rho(i)/pi4
          enddo
          call ggaxrad(1,r(i),d,dp,dpp,xpot,dex(i))
          call ggacrad(1,r(i),d,dp,dpp,cpot,dec(i))
          vpxc(i)=xpot(1)+cpot(1)
        enddo

c C Lee-Yang-Parr
      else if(iexc .eq. 9 .or. iexc .eq. 10) then
c X Becke gga, C Lee-Yang-Parr gga
        ix=2
c X Perdew-Wang gga, C Lee-Yang-Parr gga
        if(iexc .eq. 10) ix=3 
        do i=1,mmax
          do j=1,2
            d(j)=0.5d0*rho(i)/pi4
            dp(j)=0.5d0*rhop(i)/pi4
            dpp(j)=0.5d0*rhopp(i)/pi4
          enddo
          call ggaxrad(ix,r(i),d,dp,dpp,xpot,dex(i))
          call ggacrad(4,r(i),d,dp,dpp,cpot,dec(i))
          vpxc(i)=xpot(1)+cpot(1)
        enddo
c
c XC burke-perdew-ernzerhof gga 1996
      else if(iexc .eq. 6) then
        do i=1,mmax
          do j=1,2
            d(j)=0.5d0*rho(i)/pi4
            dp(j)=0.5d0*rhop(i)/pi4
            dpp(j)=0.5d0*rhopp(i)/pi4
          enddo
          call ggaxrad(5,r(i),d,dp,dpp,xpot,dex(i))
          call ggacrad(5,r(i),d,dp,dpp,cpot,dec(i))
          vpxc(i)=xpot(1)+cpot(1)
        enddo

      else 
 
        write(ie,*) '& vexcor - stop: xc option not implemented',iexc
        stop

      endif
c    
c total energy components
      if(flag) then
        do i=1,mmax
          dexc(i)=dex(i)+dec(i)
        enddo
        al=log(r(2)/r(1))
        ex=dmelm(mmax,al,r,rho,dex)
        ec=dmelm(mmax,al,r,rho,dec)
        evxc=dmelm(mmax,al,r,rho,vpxc)
      endif

      return
      end
c
c***********************************************************************
c spin-polarized (fully polarized, n_up = rho/4pi, n_dn = 0)
c exchange-correlation potential & energy for single-orbital SIC
c***********************************************************************
      subroutine vexcor_pol(iexc,mmax,r,rho,rhop,rhopp,
     &                      vpxc,evxc,ex,ec,flag)
      implicit none
      include 'parameter.h'

      logical flag
      integer iexc,mmax,i,ix,im,ierr
      real*8  al,evxc,ex,ec,pi4,fex,fvx,dmelm
      real*8  r(mmax),d(2),dp(2),dpp(2),xpot(2),cpot(2)
      real*8  rho(mmax),rhop(mmax),rhopp(mmax),vpxc(mmax)
      real*8  dex(mx),dec(mx)
      external dmelm

      pi4=16.0d0*atan(1.0d0)

      if(iexc .lt. 0 .or. iexc .le. 3) then
        call xc_eval_libxc_pol(iexc,mmax,r,rho,rhop,rhopp,
     &                         vpxc,dex,dec,ierr)
        if(ierr .ne. 0) stop 'vexcor_pol - libxc evaluation failed'
      else if(iexc .eq. 11) then
        do i=1,mmax
          call xlda(2.d0*rho(i)/pi4,vpxc(i),dex(i))
          dec(i)=0.d0
        enddo
      else if(iexc .eq. 7 .or. iexc .eq. 8) then
        dp(1)=0.d0
        dp(2)=0.d0
        dpp(1)=0.d0
        dpp(2)=0.d0
        d(2)=0.d0
        do i=1,mmax
          d(1)=rho(i)/pi4
          call ggaxrad(1,r(i),d,dp,dpp,xpot,dex(i))
          call ggacrad(1,r(i),d,dp,dpp,cpot,dec(i))
          if(iexc .eq. 7) then
            call relxc(1,2.d0*d(1),fex,fvx)
            dex(i)=fex*dex(i)
            xpot(1)=fvx*xpot(1)
          endif
          vpxc(i)=xpot(1)+cpot(1)
        enddo
      else if(iexc .eq. 4 .or. iexc .eq. 5 .or. iexc .eq. 6
     &   .or. iexc .eq. 9 .or. iexc .eq. 10) then
        if(iexc .eq. 4) then
          ix=3
          im=2
        else if(iexc .eq. 5) then
          ix=2
          im=3
        else if(iexc .eq. 6) then
          ix=5
          im=5
        else if(iexc .eq. 9) then
          ix=2
          im=4
        else
          ix=3
          im=4
        endif
        d(2)=0.d0
        dp(2)=0.d0
        dpp(2)=0.d0
        do i=1,mmax
          d(1)=rho(i)/pi4
          dp(1)=rhop(i)/pi4
          dpp(1)=rhopp(i)/pi4
          call ggaxrad(ix,r(i),d,dp,dpp,xpot,dex(i))
          call ggacrad(im,r(i),d,dp,dpp,cpot,dec(i))
          vpxc(i)=xpot(1)+cpot(1)
        enddo
      else
        write(ie,*) '& vexcor_pol - stop: xc option not implemented',
     &              iexc
        stop
      endif

      if(flag) then
        al=log(r(2)/r(1))
        ex=dmelm(mmax,al,r,rho,dex)
        ec=dmelm(mmax,al,r,rho,dec)
        evxc=dmelm(mmax,al,r,rho,vpxc)
      endif

      return
      end
c
