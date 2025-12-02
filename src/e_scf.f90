MODULE e_scf
  USE kinds, ONLY: DP
  USE scf, ONLY: e_rho => rho, e_vrs => vrs
  IMPLICIT NONE
  REAL(DP)::e_charge
  PUBLIC::e_rho
  PUBLIC::e_vrs
CONTAINS
  ! Ref. PW/src/update_pot.f90
  SUBROUTINE e_update_vrs()
    !< update rho and coresponding v, vrs
    USE control_flags, ONLY: use_gpu
    USE fft_base, ONLY: dfftp
    USE klist, ONLY: nks
    USE wvfct, ONLY: iks => current_k
    USE gvecs, ONLY: doublegrid
    USE gvect, ONLY: ngm, g, eigts1, eigts2, eigts3
    USE scf, ONLY: v, vnew, vltot, kedtau, vrs, rho
    USE vlocal, ONLY: strf
    USE lsda_mod, ONLY: nspin
    USE ldaU, ONLY: lda_plus_u
    USE wannier_new, ONLY: use_wannier
    USE ions_base, ONLY: nat, tau, nsp, ityp
    USE cell_base, ONLY: bg
    USE cellmd, ONLY: lmovecell
    USE dfunct, ONLY: newd
    USE dfunct_gpum, ONLY: newd_gpu
    USE uspp, ONLY: okvan
    USE paw_variables, ONLY: okpaw, ddd_paw
    USE paw_onecenter, ONLY: PAW_potential
    USE paw_symmetry, ONLY: paw_symmetrize_ddd
    USE ener, ONLY: epaw
    USE e_wvfct, ONLY: e_iks_start
    USE e_motion, ONLY: lmotion
    REAL(DP)::etot_cmp_paw(nat, 2, 2)
    !
    CALL start_clock('e_update_vrs')
    CALL e_update_rho()
    !
    IF (lmotion) THEN
      IF (lmovecell) CALL scale_h()
      CALL struc_fact(nat, tau, nsp, ityp, ngm, g, bg, &
                      dfftp%nr1, dfftp%nr2, dfftp%nr3, strf, eigts1, eigts2, eigts3)
      CALL set_rhoc()
    END IF
    !
    ! ... 1) Compute Hartree and XC contribution is saved in v
    ! ... 2) vnew contains V(new) - V(old)
    e_charge = 0.0_DP
    vnew%of_r(:, :) = v%of_r(:, :)
    CALL e_v_of_rho(e_charge)
    vnew%of_r(:, :) = v%of_r(:, :) - vnew%of_r(:, :)

    !... Ref. hinit1
    CALL set_vrs(vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, nspin, &
                 doublegrid)
    !
    !... TODO: not properly implemented yet
    ! IF (okpaw) THEN
    !   CALL compute_becsum(1) !< TODO: it contains get_buffer
    !... TODO: evc from argument
    !   CALL PAW_potential(rho%bec, ddd_paw)
    !   CALL PAW_symmetrize_ddd(ddd_paw)
    ! END IF
    !
    ! IF (.NOT. use_gpu) CALL newd()
    ! IF (use_gpu) CALL newd_gpu()
    ! !
    ! IF (lda_plus_u) CALL orthoUwfc(.FALSE.)
    ! IF (use_wannier) CALL orthoatwfc(.TRUE.)

    CALL stop_clock('e_update_vrs')
  END SUBROUTINE e_update_vrs
END MODULE e_scf
