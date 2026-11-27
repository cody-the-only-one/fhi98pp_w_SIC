c-----------------------------------------------------------------------
c Fortran bridge for atomic MCSCF verification solver (src/mcscf.c)
c-----------------------------------------------------------------------
      subroutine run_mcscf_verify(iu,z,nc,nv,n,l,f)
      use, intrinsic :: iso_c_binding
      implicit none
      include 'parameter.h'
      include 'default.h'

      integer iu,nc,nv
      integer n(ms),l(ms)
      real*8  z,f(ms)

      integer(c_int) :: c_nc,c_nv,c_nsh,c_ndet,c_ml,c_twos,c_it,c_err
      integer(c_int) :: c_n(ms),c_l(ms),c_shn(ms),c_shl(ms)
      real(c_double) :: c_z,c_f(ms),c_occ(ms),c_hf(ms),c_ekt(ms)
      real(c_double) :: c_nat(ms),c_dmc(ms),c_ehf,c_emc,c_ecor
      integer i
      character*1 sn,sl,sm,l_sym(6)
      data l_sym/'S','P','D','F','G','H'/

      interface
        subroutine c_mcscf_verify(z_in,nc_in,nv_in,n_arr,l_arr,f_arr,
     &    n_sh_out,sh_n_out,sh_l_out,sh_occ_out,sh_hf_out,sh_ekt_out,
     &    sh_nat_out,sh_dmcscf_out,e_hf_out,e_mcscf_out,e_corr_out,
     &    n_det_out,ml_out,twos_out,iters_out,ierr_out)
     &    bind(C,name='c_mcscf_verify')
          import :: c_int, c_double
          real(c_double), intent(in) :: z_in
          integer(c_int), intent(in) :: nc_in,nv_in
          integer(c_int), dimension(*), intent(in) :: n_arr,l_arr
          real(c_double), dimension(*), intent(in) :: f_arr
          integer(c_int), intent(out) :: n_sh_out,n_det_out,ml_out
          integer(c_int), intent(out) :: twos_out,iters_out,ierr_out
          integer(c_int), dimension(*), intent(out) :: sh_n_out,sh_l_out
          real(c_double), dimension(*), intent(out) :: sh_occ_out
          real(c_double), dimension(*), intent(out) :: sh_hf_out
          real(c_double), dimension(*), intent(out) :: sh_ekt_out
          real(c_double), dimension(*), intent(out) :: sh_nat_out
          real(c_double), dimension(*), intent(out) :: sh_dmcscf_out
          real(c_double), intent(out) :: e_hf_out,e_mcscf_out,e_corr_out
        end subroutine c_mcscf_verify
      end interface

      c_z=z
      c_nc=nc
      c_nv=nv
      do i=1,nc+nv
        c_n(i)=n(i)
        c_l(i)=l(i)
        c_f(i)=f(i)
      enddo

      call c_mcscf_verify(c_z,c_nc,c_nv,c_n,c_l,c_f,
     &  c_nsh,c_shn,c_shl,c_occ,c_hf,c_ekt,c_nat,c_dmc,
     &  c_ehf,c_emc,c_ecor,c_ndet,c_ml,c_twos,c_it,c_err)

      if(c_err .ne. 0) then
        write(iu,'(/a)')
     &    '& mcscf - warning: MCSCF verification failed'
        return
      endif

      write(iu,'(/a)')
     &  ' === MCSCF all-electron verification (non-relativistic) ==='
      if(c_ml .ge. 0 .and. c_ml .le. 5) then
        write(iu,'(a30,2x,i2,a1,3x,a4,i2,2x,a6,i6)')
     &    'target LS term',c_twos+1,l_sym(c_ml+1),
     &    'ML =',c_ml,'ndet =',c_ndet
      endif
      write(iu,'(a30,2x,f16.6)') 'HF total energy (Ha)',c_ehf
      write(iu,'(a30,2x,f16.6)') 'MCSCF total energy (Ha)',c_emc
      write(iu,'(a30,2x,f16.6)') 'correlation energy (Ha)',c_ecor
      write(iu,'(a30,2x,i16)')   'MCSCF macro iterations',c_it
      write(iu,'(/a,a)')
     &  '  state  occ    nat_occ     eps_HF(eV)',
     &  '    eps_EKT(eV)  Delta_MCSCF(eV)'
      do i=1,c_nsh
        call labels(c_shn(i),c_shl(i),1,sn,sl,sm)
        if(i .gt. nc .and. c_occ(i) .gt. 0.5d0) then
          write(iu,'(3x,a2,2x,f5.2,2x,f8.4,3(2x,f12.4))')
     &      sn//sl,c_occ(i),c_nat(i),
     &      c_hf(i)*ry2,c_ekt(i)*ry2,c_dmc(i)*ry2
        else
          write(iu,'(3x,a2,2x,f5.2,2x,f8.4,2(2x,f12.4),10x,a3)')
     &      sn//sl,c_occ(i),c_nat(i),
     &      c_hf(i)*ry2,c_ekt(i)*ry2,'---'
        endif
      enddo

      return
      end
