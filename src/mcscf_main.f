c-----------------------------------------------------------------------
c Standalone atomic MCSCF energy-level verification tool (mcscf.x)
c Reads fort.22 (or optional CLI .ini path) and prints HF + MCSCF levels
c-----------------------------------------------------------------------
      program mcscf_tool
      implicit none
      include 'parameter.h'
      include 'default.h'

      integer nc,nv,iexc,i,ierr,nargs,iu_in
      integer n(ms),l(ms)
      real*8  z,rnlc,f(ms)
      character*256 fname
      character*2 symz,symxc*40

      nargs=command_argument_count()
      if(nargs .ge. 1) then
        call get_command_argument(1,fname)
        iu_in=29
        open(unit=iu_in,file=trim(fname),status='old',err=90)
      else
        iu_in=22
      endif

      call read_xc_header(iu_in,z,nc,nv,iexc,rnlc,ierr)
      if(ierr .ne. 0) goto 90
      z=abs(z)
      nc=abs(nc)
      nv=abs(nv)
      do i=1,nc+nv
        read(iu_in,*,end=90,err=90) n(i),l(i),f(i)
        n(i)=abs(n(i))
        l(i)=abs(l(i))
        f(i)=abs(f(i))
      enddo
      if(iu_in .eq. 29) close(iu_in)

      call labelmap(int(z),symz,iexc,symxc)
      write(6,'(/a,a2,a,f5.2,a,i2,a,i2)')
     &  'mcscf.x - atom ',symz,'  Z=',z,'  nc=',nc,'  nv=',nv

      call run_mcscf_verify(6,z,nc,nv,n,l,f)
      stop

   90 stop 'mcscf.x - error reading input .ini / fort.22'
      end
