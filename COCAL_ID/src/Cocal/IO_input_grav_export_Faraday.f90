subroutine COCAL_ID_IO_input_grav_export_Faraday(filenm,coc2cac_readformat,fxd,fyd,fzd,fxyd,fxzd,fyzd)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long
implicit none
  integer :: ir, it, ip, nrtmp, nttmp, nptmp
  real(8), pointer :: fxd(:,:,:), fyd(:,:,:), fzd(:,:,:), fxyd(:,:,:), fxzd(:,:,:), fyzd(:,:,:)
  character(len=*) :: filenm,coc2cac_readformat
!
  write(cocal_msg,'(5a)') 'Reading Faraday tensor from ', trim(filenm(index(filenm, '/', back=.true.)+1:)), ' (', trim(coc2cac_readformat), ' format)'
  call COCAL_ID_info(cocal_msg)
! --- Faraday potentials.
  open(13,file=trim(filenm),status='old')
  read(13,'(5i5)') nrtmp, nttmp, nptmp
  if (coc2cac_readformat == "20.12") then
    do ip = 0, nptmp
      do it = 0, nttmp
         do ir = 0, nrtmp
            read(13,'(1p,6e20.12)')   fxd(ir,it,ip), &
            &                         fyd(ir,it,ip), &
            &                         fzd(ir,it,ip), &
            &                        fxyd(ir,it,ip), &
            &                        fxzd(ir,it,ip), &
            &                        fyzd(ir,it,ip)
            end do
      end do
   end do
  else if (coc2cac_readformat == "23.15") then
   do ip = 0, nptmp
      do it = 0, nttmp
         do ir = 0, nrtmp
            read(13,'(1p,6e23.15)')   fxd(ir,it,ip), &
            &                         fyd(ir,it,ip), &
            &                         fzd(ir,it,ip), &
            &                        fxyd(ir,it,ip), &
            &                        fxzd(ir,it,ip), &
            &                        fyzd(ir,it,ip)
            end do
      end do
   end do
  end if
  close(13)
!
end subroutine COCAL_ID_IO_input_grav_export_Faraday
