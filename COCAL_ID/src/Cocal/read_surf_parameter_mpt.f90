subroutine COCAL_ID_read_surf_parameter_mpt(impt)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long
use COCAL_ID_grid_parameter
use COCAL_ID_def_matter_parameter, only : omespx, omespy, omespz
implicit none
  integer,intent(in)  :: impt
  character(len=1) :: np(5) = (/'1', '2','3', '4', '5'/)

  if(impt==1 .or. impt==2) then
    open(1,file='rnspar_surf_mpt'//np(impt)//'.dat',status='old')
    read(1,'(i5,4x,a1,3i5)') nrg_1, sw_eos, sw_sepa, sw_quant, sw_spin
!    read(1,'(1p,e14.6)') r_surf
    read(1,'(1p,1e23.15)') r_surf
    read(1,'(1p,1e23.15)') target_sepa
    read(1,'(1p,1e23.15)') target_qt
    read(1,'(1p,1e23.15)') target_sx
    read(1,'(1p,1e23.15)') target_sy
    read(1,'(1p,1e23.15)') target_sz
    read(1,'(1p,1e23.15)') omespx
    read(1,'(1p,1e23.15)') omespy
    read(1,'(1p,1e23.15)') omespz
    close(1)
!
    if (indata_type.eq.'3D') then
      open(2,file='r_surf_mpt'//np(impt)//'.dat',status='old')
      read(2,'(1p,1e23.15)') r_surf
      close(2)
    end if
    write(cocal_msg,'(a,i0,a,es12.5,a,3es12.5,a)') 'Patch ', impt, ': r_surf =', r_surf, &
      ', omesp = (', omespx, omespy, omespz, ')'
    call COCAL_ID_info(cocal_msg)
  end if
end subroutine COCAL_ID_read_surf_parameter_mpt


subroutine COCAL_ID_read_surf_parameter_mpt_cactus(impt, dir_path)

use COCAL_ID_log
use COCAL_ID_phys_constant, only : long
use COCAL_ID_grid_parameter
use COCAL_ID_def_matter_parameter, only : omespx, omespy, omespz
implicit none
  integer,intent(in)  :: impt
  character(len=*), intent(in) :: dir_path
  character(len=1) :: np(5) = (/'1', '2','3', '4', '5'/)

  if(impt==1 .or. impt==2) then
    open(1,file=trim(dir_path)//"/rnspar_surf_mpt"//np(impt)//".dat",status='old')
    read(1,'(i5,4x,a1,3i5)') nrg_1, sw_eos, sw_sepa, sw_quant, sw_spin
!    read(1,'(1p,e14.6)') r_surf
    read(1,'(1p,1e23.15)') r_surf
    read(1,'(1p,1e23.15)') target_sepa
    read(1,'(1p,1e23.15)') target_qt
    read(1,'(1p,1e23.15)') target_sx
    read(1,'(1p,1e23.15)') target_sy
    read(1,'(1p,1e23.15)') target_sz
    read(1,'(1p,1e23.15)') omespx
    read(1,'(1p,1e23.15)') omespy
    read(1,'(1p,1e23.15)') omespz
    close(1)
!
    if (indata_type.eq.'3D') then
      open(2,file=trim(dir_path)//"/r_surf_mpt"//np(impt)//".dat",status='old')
      read(2,'(1p,1e23.15)') r_surf
      close(2)
    end if
    write(cocal_msg,'(a,i0,a,es12.5,a,3es12.5,a)') 'Patch ', impt, ': r_surf =', r_surf, &
      ', omesp = (', omespx, omespy, omespz, ')'
    call COCAL_ID_info(cocal_msg)
  end if
end subroutine COCAL_ID_read_surf_parameter_mpt_cactus

