subroutine COCAL_ID_read_parameter_binary_excision_mpt(impt)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long
use COCAL_ID_grid_parameter, only : nrf
use COCAL_ID_coordinate_grav_r, only : rg
use COCAL_ID_grid_parameter_binary_excision, only : ex_nrg, ex_ndis
implicit none
  integer,intent(in)  :: impt
  character(len=1) :: np(5) = (/'1', '2','3', '4', '5'/)
  open(1,file='bin_ex_par_mpt'//np(impt)//'.dat',status='old')
  read(1,'(2i5)') ex_nrg, ex_ndis
  close(1)
!  if (nrf.ge.ex_nrg) stop ' nrf > ex_nrg '
  if (ex_nrg.ne.0) then 
    if (nrf.ge.ex_nrg) then
      write(cocal_msg,'(a,i0,a,i0)') 'Patch ', impt, ': binary excision within the fluid grid, nrf >= ex_nrg = ', ex_nrg
      call COCAL_ID_info(cocal_msg)
    end if
  end if
  if (ex_nrg.eq.0) then
    write(cocal_msg,'(a,i0,a)') 'Patch ', impt, ': no binary excision'
    call COCAL_ID_info(cocal_msg)
  end if
end subroutine COCAL_ID_read_parameter_binary_excision_mpt

subroutine COCAL_ID_read_parameter_binary_excision_mpt_cactus(impt, dir_path)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long
use COCAL_ID_grid_parameter, only : nrf
use COCAL_ID_coordinate_grav_r, only : rg
use COCAL_ID_grid_parameter_binary_excision, only : ex_nrg, ex_ndis
implicit none
  integer,intent(in)  :: impt
  character(len=*), intent(in) :: dir_path
  character(len=1) :: np(5) = (/'1', '2','3', '4', '5'/)
  open(1,file=trim(dir_path)//"/bin_ex_par_mpt"//np(impt)//".dat",status='old')
  read(1,'(2i5)') ex_nrg, ex_ndis
  close(1)
!  if (nrf.ge.ex_nrg) stop ' nrf > ex_nrg '
  if (ex_nrg.ne.0) then 
    if (nrf.ge.ex_nrg) then
      write(cocal_msg,'(a,i0,a,i0)') 'Patch ', impt, ': binary excision within the fluid grid, nrf >= ex_nrg = ', ex_nrg
      call COCAL_ID_info(cocal_msg)
    end if
  end if
  if (ex_nrg.eq.0) then
    write(cocal_msg,'(a,i0,a)') 'Patch ', impt, ': no binary excision'
    call COCAL_ID_info(cocal_msg)
  end if
end subroutine COCAL_ID_read_parameter_binary_excision_mpt_cactus
