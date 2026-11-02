subroutine COCAL_ID_IO_input_grav_export_Kij(filenm,kxx,kxy,kxz,kyy,kyz,kzz)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long
implicit none
  integer :: irg, itg, ipg, nrtmp, nttmp, nptmp
  real(8), pointer :: kxx(:,:,:), kxy(:,:,:), kxz(:,:,:), &
      &               kyy(:,:,:), kyz(:,:,:), kzz(:,:,:)
  character(len=*) :: filenm
!
  write(cocal_msg,'(2a)') 'Reading Kij from ', trim(filenm(index(filenm, '/', back=.true.)+1:))
  call COCAL_ID_info(cocal_msg)
! --- Metric potentials.
  open(13,file=trim(filenm),status='old')
  read(13,'(5i5)')  nrtmp, nttmp, nptmp
  do ipg = 0, nptmp
    do itg = 0, nttmp
      do irg = 0, nrtmp
        read(13,'(1p,6e23.15)')  kxx(irg,itg,ipg), &
        &                        kxy(irg,itg,ipg), &
        &                        kxz(irg,itg,ipg), &
        &                        kyy(irg,itg,ipg), &
        &                        kyz(irg,itg,ipg), &
        &                        kzz(irg,itg,ipg)
      end do
    end do
  end do
  close(13)
!
end subroutine COCAL_ID_IO_input_grav_export_Kij
