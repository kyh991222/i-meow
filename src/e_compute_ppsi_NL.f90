!
! Copyright (C) 2006 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!
!----------------------------------------------------------------------
!> I-MEOW CHANGED
!> 1. input parameters
!> 2. gauge transformation
SUBROUTINE e_compute_ppsi_NL(psi_, ppsi, ipol, becp, becp2)
  !----------------------------------------------------------------------
  !
  ! (important: vkb and evc must have been initialized for this k-point)
  !
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npw, npwx, nbnd
  USE noncollin_module, ONLY: npol
  USE uspp, ONLY: vkb
  USE becmod, ONLY: bec_type, calbec
  USE e_wvfct, ONLY: iks
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(INOUT)::ppsi(npwx*npol, nbnd)
  INTEGER, INTENT(IN)::ipol
  REAL(DP)::vers(3)
  COMPLEX(DP)::dpsi(npwx*npol, nbnd)
  TYPE(bec_type)::becp
  TYPE(bec_type)::becp2
  !
  !> I-MEOW CHANGED
  CALL start_clock('e_ppsi_NL')
  CALL calbec(npw, vkb, psi_, becp, nbnd)

  vers = 0.D0
  vers(ipol) = 1.D0
  CALL e_commutator_Hx_psi(iks, nbnd, vers, becp, becp2, dpsi, psi_)
  ! CALL commutator_Hx_psi(iks, nbnd, vers, becp, becp2, dpsi)
  !
  ! commutator_Hx_psi calculates [H, x], here we need i/2 [H, x]
  ppsi = ppsi + dpsi*(0.0_DP, 0.5_DP)
  !> I-MEOW CHANGED
  CALL stop_clock('e_ppsi_NL')
END SUBROUTINE e_compute_ppsi_NL
