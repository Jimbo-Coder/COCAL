subroutine COCAL_ID_IO_input_CF_star_export(filenm,coc2cac_readformat,emd,rs,omef,ome,ber,radi)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long, nnrg, nntg, nnpg
implicit none
  integer :: ir, it, ip, nrtmp, nttmp, nptmp
  real(8), pointer :: emd(:,:,:), rs(:,:), omef(:,:,:)
  real(8) :: ome, ber, radi
  character(len=*) :: filenm,coc2cac_readformat
!
! --- Matter
    write(cocal_msg,'(5a)') 'Reading emd, rs, omef from ', trim(filenm(index(filenm, '/', back=.true.)+1:)), ' (', trim(coc2cac_readformat), ' format)'
    call COCAL_ID_info(cocal_msg)
    if (coc2cac_readformat/="23.15" .and. coc2cac_readformat/="20.12") then
       write(cocal_msg,'(2a)') 'Unknown COCAL export format ', trim(coc2cac_readformat)
       call CCTK_WARN(CCTK_WARN_ABORT, trim(cocal_msg))
    end if
    open(12,file=trim(filenm),status='old')
    read(12,'(5i5)')  nrtmp, nttmp, nptmp
    if (coc2cac_readformat == "20.12") then
      do ip = 0, nptmp
         do it = 0, nttmp
            do ir = 0, nrtmp
               read(12,'(1p,6e20.12)') emd(ir,it,ip), rs(it,ip), omef(ir,it,ip)
            end do
         end do
      end do
      read(12,'(1p,6e20.12)') ome, ber, radi
   else if (coc2cac_readformat == "23.15") then
      do ip = 0, nptmp
         do it = 0, nttmp
            do ir = 0, nrtmp
               read(12,'(1p,6e23.15)') emd(ir,it,ip), rs(it,ip), omef(ir,it,ip)
            end do
         end do
      end do
      read(12,'(1p,6e23.15)') ome, ber, radi
   end if
    close(12)
!
end subroutine COCAL_ID_IO_input_CF_star_export
