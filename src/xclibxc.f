c-----------------------------------------------------------------------
c LibXC bridge and input header parser for fhi98PP
c-----------------------------------------------------------------------
      subroutine read_xc_header(iu,z,nc,nv,iexc,rnlc,ierr)
      implicit none
      integer iu,nc,nv,iexc,ierr
      real*8  z,rnlc
      character*256 line
      character*128 tok(5)
      character*40  symxc
      integer ntok,i,slen,in_tok,igr
      character*1 ch,quote_ch

      ierr=0
   10 read(iu,'(a)',end=90,err=90) line
      slen=len_trim(line)
      if(slen .eq. 0) goto 10

      ntok=0
      in_tok=0
      quote_ch=' '
      do i=1,5
        tok(i)=' '
      enddo

      i=1
      do while(i .le. slen .and. ntok .lt. 5)
        ch=line(i:i)
        if(in_tok .eq. 0) then
          if(ch .ne. ' ' .and. ch .ne. char(9) .and. ch .ne. ',') then
            if(ch .eq. ':' .or. ch .eq. '!') goto 20
            ntok=ntok+1
            in_tok=1
            if(ch .eq. '''' .or. ch .eq. '"') then
              quote_ch=ch
            else
              quote_ch=' '
              tok(ntok)=ch
            endif
          endif
        else
          if(quote_ch .ne. ' ') then
            if(ch .eq. quote_ch) then
              in_tok=0
              quote_ch=' '
            else
              tok(ntok)=tok(ntok)(1:len_trim(tok(ntok)))//ch
            endif
          else
            if(ch .eq. ' ' .or. ch .eq. char(9) .or. ch .eq. ',') then
              in_tok=0
            else
              tok(ntok)=tok(ntok)(1:len_trim(tok(ntok)))//ch
            endif
          endif
        endif
        i=i+1
      enddo
   20 continue

      if(ntok .lt. 5) goto 90

      read(tok(1),*,err=90) z
      read(tok(2),*,err=90) nc
      read(tok(3),*,err=90) nv
      read(tok(5),*,err=90) rnlc

      call xc_parse_token(tok(4),iexc,igr,symxc,ierr)
      if(ierr .ne. 0) goto 90
      return

   90 ierr=1
      return
      end

      subroutine xc_parse_token(tok,iexc,igr,symxc,ierr)
      use, intrinsic :: iso_c_binding
      implicit none
      character*(*) tok,symxc
      integer iexc,igr,ierr
      integer(c_int) :: c_tlen,c_iexc,c_igr,c_llen,c_err

      interface
        subroutine c_xc_parse(tok_in,tok_len,iexc,igr,label,
     &                        label_len,ierr) bind(C,name='c_xc_parse')
          import :: c_char, c_int
          character(kind=c_char), dimension(*), intent(in) :: tok_in
          integer(c_int), value :: tok_len
          integer(c_int), intent(out) :: iexc,igr,ierr
          character(kind=c_char), dimension(*), intent(out) :: label
          integer(c_int), value :: label_len
        end subroutine c_xc_parse
      end interface

      c_tlen=len_trim(tok)
      c_llen=len(symxc)
      call c_xc_parse(tok,c_tlen,c_iexc,c_igr,symxc,c_llen,c_err)
      iexc=c_iexc
      igr=c_igr
      ierr=c_err
      return
      end

      integer function xc_get_igr(iexc)
      use, intrinsic :: iso_c_binding
      implicit none
      integer iexc
      integer(c_int) :: c_iexc,c_igr,c_err

      interface
        subroutine c_xc_igr(iexc,igr,ierr) bind(C,name='c_xc_igr')
          import :: c_int
          integer(c_int), intent(in) :: iexc
          integer(c_int), intent(out) :: igr,ierr
        end subroutine c_xc_igr
      end interface

      c_iexc=iexc
      call c_xc_igr(c_iexc,c_igr,c_err)
      if(c_err .ne. 0) stop 'xc_get_igr - invalid XC functional'
      xc_get_igr=c_igr
      return
      end

      subroutine xc_get_label(iexc,symxc)
      use, intrinsic :: iso_c_binding
      implicit none
      integer iexc
      character*(*) symxc
      integer(c_int) :: c_iexc,c_llen

      interface
        subroutine c_xc_label(iexc,label,label_len)
     &                        bind(C,name='c_xc_label')
          import :: c_char, c_int
          integer(c_int), intent(in) :: iexc
          character(kind=c_char), dimension(*), intent(out) :: label
          integer(c_int), value :: label_len
        end subroutine c_xc_label
      end interface

      c_iexc=iexc
      c_llen=len(symxc)
      call c_xc_label(c_iexc,symxc,c_llen)
      return
      end

      subroutine xc_eval_libxc(iexc,mmax,r,rho,rhop,rhopp,vpxc,dex,dec)
      use, intrinsic :: iso_c_binding
      implicit none
      integer iexc,mmax
      real*8  r(mmax),rho(mmax),rhop(mmax),rhopp(mmax)
      real*8  vpxc(mmax),dex(mmax),dec(mmax)
      integer(c_int) :: c_iexc,c_mmax,c_err

      interface
        subroutine c_xc_eval(iexc,mmax,r,rho,rhop,rhopp,
     &                       vpxc,dex,dec,ierr) bind(C,name='c_xc_eval')
          import :: c_int, c_double
          integer(c_int), intent(in) :: iexc,mmax
          real(c_double), dimension(*), intent(in) :: r,rho,rhop,rhopp
          real(c_double), dimension(*), intent(out) :: vpxc,dex,dec
          integer(c_int), intent(out) :: ierr
        end subroutine c_xc_eval
      end interface

      c_iexc=iexc
      c_mmax=mmax
      call c_xc_eval(c_iexc,c_mmax,r,rho,rhop,rhopp,vpxc,dex,dec,c_err)
      if(c_err .ne. 0) stop 'vexcor - libxc evaluation failed'
      return
      end

      subroutine xc_eval_libxc_pol(iexc,mmax,r,rho,rhop,rhopp,
     &                             vpxc,dex,dec,ierr)
      use, intrinsic :: iso_c_binding
      implicit none
      integer iexc,mmax,ierr
      real*8  r(mmax),rho(mmax),rhop(mmax),rhopp(mmax)
      real*8  vpxc(mmax),dex(mmax),dec(mmax)
      integer(c_int) :: c_iexc,c_mmax,c_err

      interface
        subroutine c_xc_eval_pol(iexc,mmax,r,rho,rhop,rhopp,
     &                           vpxc,dex,dec,ierr)
     &                           bind(C,name='c_xc_eval_pol')
          import :: c_int, c_double
          integer(c_int), intent(in) :: iexc,mmax
          real(c_double), dimension(*), intent(in) :: r,rho,rhop,rhopp
          real(c_double), dimension(*), intent(out) :: vpxc,dex,dec
          integer(c_int), intent(out) :: ierr
        end subroutine c_xc_eval_pol
      end interface

      c_iexc=iexc
      c_mmax=mmax
      call c_xc_eval_pol(c_iexc,c_mmax,r,rho,rhop,rhopp,
     &                   vpxc,dex,dec,c_err)
      ierr=c_err
      return
      end
