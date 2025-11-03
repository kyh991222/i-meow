!> Compute the total energy
SUBROUTINE e_v_of_rho(charge)
  USE kinds, ONLY: DP
  USE scf, ONLY: rho, rho_core, rhog_core, v
  USE ldaU, ONLY: eth
  USE ener, ONLY: ehart, etxc, vtxc
  USE extfield, ONLY: etotefield
  IMPLICIT NONE
  REAL(DP), INTENT(INOUT)::charge
  CALL v_of_rho(rho, rho_core, rhog_core, &
                ehart, etxc, vtxc, eth, etotefield, charge, v)
  ! CALL e_add_bfield()
  ! CALL e_add_efield()
END SUBROUTINE
