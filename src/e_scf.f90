MODULE e_scf
  USE kinds, ONLY: DP
  USE scf, ONLY: e_rho => rho, e_vrs => vrs
  IMPLICIT NONE
  REAL(DP)::e_charge
  PUBLIC::e_rho
  PUBLIC::e_vrs
CONTAINS

END MODULE e_scf
