subroutine COCAL_ID_IO_input_CF_grav_export(filenm,coc2cac_readformat,psi,alph,bvxd,bvyd,bvzd)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long, nnrg, nntg, nnpg
implicit none
  integer :: ir, it, ip, nrtmp, nttmp, nptmp
  real(8), pointer :: psi(:,:,:), alph(:,:,:), bvxd(:,:,:), bvyd(:,:,:), bvzd(:,:,:)
  character(len=*) :: filenm, coc2cac_readformat
!
  write(cocal_msg,'(5a)') 'Reading psi, alpha, beta_i from ', trim(filenm(index(filenm, '/', back=.true.)+1:)), ' (', trim(coc2cac_readformat), ' format)'
  call COCAL_ID_info(cocal_msg)
  if (coc2cac_readformat/="23.15" .and. coc2cac_readformat/="20.12") then
      write(cocal_msg,'(2a)') 'Unknown COCAL export format ', trim(coc2cac_readformat)
      call CCTK_WARN(CCTK_WARN_ABORT, trim(cocal_msg))
  end if
! --- Metric potentials.
  open(13,file=trim(filenm),status='old')
  read(13,'(5i5)') nrtmp, nttmp, nptmp
  if (coc2cac_readformat=="23.15") then
      do ip = 0, nptmp
         do it = 0, nttmp
            do ir = 0, nrtmp
               read(13,'(1p,6e23.15)')  psi(ir,it,ip), &
               &                           alph(ir,it,ip), &
               &                           bvxd(ir,it,ip), &
               &                           bvyd(ir,it,ip), &
               &                           bvzd(ir,it,ip)
            end do
         end do
      end do
   else if (coc2cac_readformat=="20.12") then
      do ip = 0, nptmp
         do it = 0, nttmp
            do ir = 0, nrtmp
               read(13,'(1p,6e20.12)')  psi(ir,it,ip), &
               &                           alph(ir,it,ip), &
               &                           bvxd(ir,it,ip), &
               &                           bvyd(ir,it,ip), &
               &                           bvzd(ir,it,ip)
            end do
         end do
      end do
   end if
  close(13)
!
end subroutine COCAL_ID_IO_input_CF_grav_export
