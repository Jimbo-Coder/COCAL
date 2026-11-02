subroutine COCAL_ID_IO_input_grav_export_Ai(filenm,coc2cac_readformat,va,vaxd,vayd,vazd)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long
implicit none
  integer :: ir, it, ip, nrtmp, nttmp, nptmp
  real(8), pointer :: va(:,:,:), vaxd(:,:,:), vayd(:,:,:), vazd(:,:,:)
  character(len=*) :: filenm,coc2cac_readformat
!
  write(cocal_msg,'(5a)') 'Reading va, vaxd, vayd, vazd from ', trim(filenm(index(filenm, '/', back=.true.)+1:)), ' (', trim(coc2cac_readformat), ' format)'
  call COCAL_ID_info(cocal_msg)
! --- EMF potentials.
  open(13,file=trim(filenm),status='old')
  read(13,'(5i5)') nrtmp, nttmp, nptmp
  if (coc2cac_readformat == "20.12") then
   do ip = 0, nptmp
      do it = 0, nttmp
         do ir = 0, nrtmp
            read(13,'(1p,6e20.12)')    va(ir,it,ip), &
            &                        vaxd(ir,it,ip), &
            &                        vayd(ir,it,ip), &
            &                        vazd(ir,it,ip)
         end do
      end do
   end do
   else if (coc2cac_readformat == "23.15") then
    do ip = 0, nptmp
      do it = 0, nttmp
         do ir = 0, nrtmp
            read(13,'(1p,6e23.15)')    va(ir,it,ip), &
            &                        vaxd(ir,it,ip), &
            &                        vayd(ir,it,ip), &
            &                        vazd(ir,it,ip)
         end do
      end do
    end do
   end if
  close(13)
!
end subroutine COCAL_ID_IO_input_grav_export_Ai
