subroutine COCAL_ID_teos_initialize
!

use COCAL_ID_log
use COCAL_ID_phys_constant        !g,c,solmas,nnteos
use COCAL_ID_def_teos_parameter   !prei,enei,kappa_crust,gamma_crust
implicit none
!
  real(8) :: facrho
  real(8) :: ene, pre, hh, rho
  integer :: ii, iphase, idum, i0
  real(8), external :: COCAL_ID_lagint_4th
  real(8)           :: x4(4), f4(4)
!
  facrho = (g/c**2)**3*solmas**2

  open(850,file='teos_parameter.dat',status='old')
  read(850,'(i5)') idum
  nphase=idum-1
  do ii=0,nphase
    read(850,'(1p,4e23.15)') ene, pre, hh, rho
    enei(ii) = ene
    rhoi(ii) = rho
    prei(ii) = pre
    hi(ii)   = hh
    qi(ii)   = prei(ii)/rhoi(ii)
  end do
  close(850)
  write(cocal_msg,'(a,i0,a,1p,4es12.5)') 'TEOS table entry ', 0, ': rho, p, h, q =', rhoi(0), prei(0), hi(0), qi(0)
  call COCAL_ID_info(cocal_msg)
  write(cocal_msg,'(a,i0,a,1p,4es12.5)') 'TEOS table entry ', nphase, ': rho, p, h, q =', rhoi(nphase), prei(nphase), hi(nphase), qi(nphase)
  call COCAL_ID_info(cocal_msg)
!
  open(850,file='peos_parameter.dat',status='old')
  read(850,'(8x,1i5,es13.5)') idum, rhoini_cgs
  read(850,'(2es13.5)') kappa_crust, gamma_crust
  close(850)
  write(cocal_msg,'(a,1p,es12.5)') 'TEOS rhoini (g/cm^3) =', rhoini_cgs
  call COCAL_ID_info(cocal_msg)
  rhoini_gcm1 = facrho*rhoini_cgs

  call COCAL_ID_teos_lookup(rhoini_gcm1,rhoi,iphase)
  i0 = min0(max0(iphase-2,0),nphase-3)
  x4(1:4) = rhoi(i0:i0+3)
  f4(1:4) = qi(i0:i0+3)
  emdini_gcm1 = COCAL_ID_lagint_4th(x4,f4,rhoini_gcm1)
  write(cocal_msg,'(a,1p,2es12.5)') 'TEOS rhoini, emdini (G = c = M_sun = 1) =', rhoini_gcm1, emdini_gcm1
  call COCAL_ID_info(cocal_msg)
!
end subroutine COCAL_ID_teos_initialize

subroutine COCAL_ID_teos_initialize_cactus(dir_path)
!

use COCAL_ID_log
use COCAL_ID_phys_constant        !g,c,solmas,nnteos
use COCAL_ID_def_teos_parameter   !prei,enei,kappa_crust,gamma_crust
implicit none
  character*400, intent(in) :: dir_path
  real(8) :: facrho
  real(8) :: ene, pre, hh, rho
  integer :: ii, iphase, idum, i0
  real(8), external :: COCAL_ID_lagint_4th
  real(8)           :: x4(4), f4(4)
!
  facrho = (g/c**2)**3*solmas**2

  open(850,file=trim(dir_path)//'/'//'teos_parameter.dat',status='old')
  read(850,'(i5)') idum
  nphase=idum-1
  do ii=0,nphase
    read(850,'(1p,4e23.15)') ene, pre, hh, rho
    enei(ii) = ene
    rhoi(ii) = rho
    prei(ii) = pre
    hi(ii)   = hh
    qi(ii)   = prei(ii)/rhoi(ii)
  end do
  close(850)
  write(cocal_msg,'(a,i0,a,1p,4es12.5)') 'TEOS table entry ', 0, ': rho, p, h, q =', rhoi(0), prei(0), hi(0), qi(0)
  call COCAL_ID_info(cocal_msg)
  write(cocal_msg,'(a,i0,a,1p,4es12.5)') 'TEOS table entry ', nphase, ': rho, p, h, q =', rhoi(nphase), prei(nphase), hi(nphase), qi(nphase)
  call COCAL_ID_info(cocal_msg)
!
  open(850,file=trim(dir_path)//'/'//'peos_parameter.dat',status='old')
  read(850,'(8x,1i5,es13.5)') idum, rhoini_cgs
  read(850,'(2es13.5)') kappa_crust, gamma_crust
  close(850)
  write(cocal_msg,'(a,1p,es12.5)') 'TEOS rhoini (g/cm^3) =', rhoini_cgs
  call COCAL_ID_info(cocal_msg)
  rhoini_gcm1 = facrho*rhoini_cgs

  call COCAL_ID_teos_lookup(rhoini_gcm1,rhoi,iphase)
  i0 = min0(max0(iphase-2,0),nphase-3)
  x4(1:4) = rhoi(i0:i0+3)
  f4(1:4) = qi(i0:i0+3)
  emdini_gcm1 = COCAL_ID_lagint_4th(x4,f4,rhoini_gcm1)
  write(cocal_msg,'(a,1p,2es12.5)') 'TEOS rhoini, emdini (G = c = M_sun = 1) =', rhoini_gcm1, emdini_gcm1
  call COCAL_ID_info(cocal_msg)
!
end subroutine COCAL_ID_teos_initialize_cactus

subroutine COCAL_ID_teos_initialize_mpt_cactus(impt, dir_path)
!

use COCAL_ID_log
use COCAL_ID_phys_constant        !g,c,solmas,nnteos
use COCAL_ID_def_teos_parameter   !prei,enei,kappa_crust,gamma_crust
implicit none
  integer, intent(in)       :: impt
  character*400, intent(in) :: dir_path
  character(len=1)          :: np(2) = (/'1', '2'/)
  real(8)                   :: facrho
  real(8)                   :: ene, pre, hh, rho
  integer                   :: ii, iphase, idum, i0
  real(8), external         :: COCAL_ID_lagint_4th
  real(8)                   :: x4(4), f4(4)
!
  facrho = (g/c**2)**3*solmas**2

  open(850,file=trim(dir_path)//'/'//'teos_parameter_mpt'//np(impt)//'.dat',status='old')
  read(850,'(i5)') idum
  nphase=idum-1
  do ii=0,nphase
    read(850,'(1p,4e23.15)') ene, pre, hh, rho
    enei(ii) = ene
    rhoi(ii) = rho
    prei(ii) = pre
    hi(ii)   = hh
    qi(ii)   = prei(ii)/rhoi(ii)
  end do
  close(850)
  write(cocal_msg,'(a,i0,a,1p,4es12.5)') 'TEOS table entry ', 0, ': rho, p, h, q =', rhoi(0), prei(0), hi(0), qi(0)
  call COCAL_ID_info(cocal_msg)
  write(cocal_msg,'(a,i0,a,1p,4es12.5)') 'TEOS table entry ', nphase, ': rho, p, h, q =', rhoi(nphase), prei(nphase), hi(nphase), qi(nphase)
  call COCAL_ID_info(cocal_msg)
!
  open(850,file=trim(dir_path)//'/'//'peos_parameter_mpt'//np(impt)//'.dat',status='old')
  read(850,'(8x,1i5,es13.5)') idum, rhoini_cgs
  read(850,'(2es13.5)') kappa_crust, gamma_crust
  close(850)
  write(cocal_msg,'(a,1p,es12.5)') 'TEOS rhoini (g/cm^3) =', rhoini_cgs
  call COCAL_ID_info(cocal_msg)
  rhoini_gcm1 = facrho*rhoini_cgs

  call COCAL_ID_teos_lookup(rhoini_gcm1,rhoi,iphase)
  i0 = min0(max0(iphase-2,0),nphase-3)
  x4(1:4) = rhoi(i0:i0+3)
  f4(1:4) = qi(i0:i0+3)
  emdini_gcm1 = COCAL_ID_lagint_4th(x4,f4,rhoini_gcm1)
  write(cocal_msg,'(a,1p,2es12.5)') 'TEOS rhoini, emdini (G = c = M_sun = 1) =', rhoini_gcm1, emdini_gcm1
  call COCAL_ID_info(cocal_msg)
!
end subroutine COCAL_ID_teos_initialize_mpt_cactus
