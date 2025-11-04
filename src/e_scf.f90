MODULE e_scf
  USE kinds, ONLY: DP
  USE scf, ONLY: e_rho => rho, e_vrs => vrs
  IMPLICIT NONE
  REAL(DP)::e_charge
  PUBLIC::e_rho
  PUBLIC::e_vrs
CONTAINS
  SUBROUTINE e_update_vrs()
    !< update rho and coresponding v, vrs
    USE fft_base, ONLY: dfftp
    USE klist, ONLY: nks
    USE wvfct, ONLY: iks => current_k
    USE gvecs, ONLY: doublegrid
    USE scf, ONLY: v, vnew, vltot, kedtau
    USE lsda_mod, ONLY: nspin
    ! USE dfunct, ONLY: newd
    ! USE ions_base, ONLY: nat
    ! USE paw_variables, ONLY: okpaw, ddd_paw
    ! USE paw_onecenter, ONLY: PAW_potential
    ! USE ener, ONLY: epaw
    USE e_wvfct, ONLY: e_iks_start
    ! REAL(DP)::etot_cmp_paw(nat, 2, 2)
    !
    CALL start_clock('e_update_vrs')
    CALL e_update_rho()
    ! ... 1) Compute Hartree and XC contribution is saved in v
    ! ... 2) vnew contains V(new) - V(old)
    e_charge = 0.0_DP
    vnew%of_r(:, :) = v%of_r(:, :)
    CALL e_v_of_rho(e_charge)
    vnew%of_r(:, :) = v%of_r(:, :) - vnew%of_r(:, :)
    ! TODO: code changes not coresponding to move to imeow.
    ! IF (okpaw) THEN
    !   CALL PAW_potential(e_rho%bec, ddd_paw, epaw, etot_cmp_paw)
    ! END IF

    ! ... Compute total local potential
    CALL set_vrs(e_vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, nspin, doublegrid)
    ! TODO: code changes not coresponding to move to imeow.
    ! CALL newd()
    CALL stop_clock('e_update_vrs')
  END SUBROUTINE e_update_vrs
END MODULE e_scf
