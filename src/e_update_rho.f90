!> Update rho and potentials
!> Ref 1. PW/src/sum_band.f90
!> Ref 2. PP/src/local_dos.f90
!> Ref 3. PW/src/electrons.f90 (vnew)
SUBROUTINE e_update_rho()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: inter_pool_comm, inter_bgrp_comm
  USE fft_base, ONLY: dffts, dfftp
  USE fft_rho, ONLY: rho_r2g, rho_g2r
  !
  USE gvecs, ONLY: doublegrid
  USE wvfct, ONLY: npwx, npw, nbnd, wg
  !
  USE scf, ONLY: v, vnew, vltot, kedtau, rhoz_or_updw
  USE lsda_mod, ONLY: lsda, nspin
  USE noncollin_module, ONLY: noncolin
  !
  USE e_scf, ONLY: e_charge, e_rho, e_vrs
  IMPLICIT NONE
  INTEGER::ibnd_start, ibnd_end
  !
  CALL start_clock('e_update_rho')

  ! ... for band parallelization: set band computed by this processor
  !
  CALL divide(inter_bgrp_comm, nbnd, ibnd_start, ibnd_end)
  !
  ! ... Build rho
  IF (.NOT. noncolin) THEN
    CALL e_update_rho_collin()
  ELSE
    CALL e_update_rho_noncolin()
  END IF
  CALL mp_sum(e_rho%of_r, inter_pool_comm)
  CALL mp_sum(e_rho%of_r, inter_bgrp_comm)

  ! ... convert to G-space (optimized)
  CALL rho_r2g(dffts, e_rho%of_r, e_rho%of_g)
  CALL rho_g2r(dfftp, e_rho%of_g, e_rho%of_r)
  IF (lsda) CALL rhoz_or_updw(e_rho, 'r_and_g', '->rhoz')

  ! ... Compute Hartree and XC contribution of charge density
  e_charge = 0.0_DP
  vnew%of_r(:, :) = v%of_r(:, :)
  CALL e_v_of_rho(e_charge)
  vnew%of_r(:, :) = v%of_r(:, :) - vnew%of_r(:, :)

  ! ... Compute total local potential
  CALL set_vrs(e_vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, nspin, doublegrid)
  !
  CALL stop_clock('e_update_rho')
  RETURN

CONTAINS
  SUBROUTINE e_update_rho_collin()
    USE fft_wave, ONLY: wave_g2r
    USE fft_interfaces, ONLY: fft_interpolate
    USE cell_base, ONLY: omega
    USE klist, ONLY: igk_k, ngk, nks
    USE wavefunctions, ONLY: psic
    USE lsda_mod, ONLY: lsda, isk, current_spin
    USE e_wvfct, ONLY: e_evc
    INTEGER::idx_ks, ibnd
    REAL(DP)::w1
    !
    e_rho%of_r = 0.0_DP
    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      IF (lsda) current_spin = isk(idx_ks)
      DO ibnd = ibnd_start, ibnd_end
        w1 = wg(ibnd, idx_ks)/omega
        IF (w1 == 0.0_DP) CYCLE
        ! ... FFT from G-space to R-space
        CALL wave_g2r(e_evc(1:npw, ibnd:ibnd, idx_ks), &
                      psic, dffts, igk=igk_k(:, idx_ks))
        !
        ! ... increment the charge density ...
        !
        CALL get_rho(e_rho%of_r(:, current_spin), &
                     dffts%nnr, w1, psic)
      END DO
    END DO
  END SUBROUTINE e_update_rho_collin
  !
  SUBROUTINE e_update_rho_noncolin()
    USE fft_wave, ONLY: wave_g2r
    USE fft_interfaces, ONLY: fft_interpolate
    USE cell_base, ONLY: omega
    USE klist, ONLY: igk_k, ngk, nks
    USE wavefunctions, ONLY: psic_nc
    USE noncollin_module, ONLY: domag, npol
    USE e_wvfct, ONLY: e_evc
    INTEGER::idx_ks, ibnd, ipol
    REAL(DP)::w1
    !
    e_rho%of_r = 0.0_DP
    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      DO ibnd = ibnd_start, ibnd_end
        w1 = wg(ibnd, idx_ks)/omega
        IF (w1 == 0.0_DP) CYCLE
        ! Noncollinear case without task groups
        !
        CALL wave_g2r(e_evc(1:npw, ibnd:ibnd, idx_ks), &
                      psic_nc(:, 1), dffts, igk=igk_k(:, idx_ks))
        CALL wave_g2r(e_evc(npwx + 1:npwx + npw, ibnd:ibnd, idx_ks), &
                      psic_nc(:, 2), dffts, igk=igk_k(:, idx_ks))
        !
        ! increment the charge density ...
        !
        DO ipol = 1, npol
          CALL get_rho(e_rho%of_r(:, 1), dffts%nnr, w1, psic_nc(:, ipol))
        END DO
        !
        ! In this case, calculate also the three
        ! components of the magnetization (stored in rho%of_r(ir,2-4))
        !
        IF (domag) THEN
          CALL get_rho_domag(e_rho%of_r(:, :), dffts%nnr, w1, psic_nc(:, :))
        END IF
      END DO
    END DO
  END SUBROUTINE e_update_rho_noncolin
END SUBROUTINE e_update_rho
! ================================================== !
SUBROUTINE get_rho(rho_loc, nrxxs_loc, w1_loc, psic_loc)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER :: nrxxs_loc
  REAL(DP) :: rho_loc(nrxxs_loc)
  REAL(DP) :: w1_loc
  COMPLEX(DP) :: psic_loc(nrxxs_loc)
  INTEGER :: ir
  !$omp parallel do
  DO ir = 1, nrxxs_loc
    !
    rho_loc(ir) = rho_loc(ir) + &
                  w1_loc*(DBLE(psic_loc(ir))**2 + &
                          AIMAG(psic_loc(ir))**2)
    !
  END DO
  !$omp end parallel do
END SUBROUTINE get_rho
! ================================================== !
SUBROUTINE get_rho_domag(rho_loc, nrxxs_loc, w1_loc, psic_loc)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER :: nrxxs_loc
  REAL(DP) :: rho_loc(:, :)
  REAL(DP) :: w1_loc
  COMPLEX(DP) :: psic_loc(:, :)
  INTEGER :: ir
  !$omp parallel do
  DO ir = 1, nrxxs_loc
    !
    rho_loc(ir, 2) = rho_loc(ir, 2) + w1_loc*2.D0* &
                     (DBLE(psic_loc(ir, 1))*DBLE(psic_loc(ir, 2)) + &
                      AIMAG(psic_loc(ir, 1))*AIMAG(psic_loc(ir, 2)))

    rho_loc(ir, 3) = rho_loc(ir, 3) + w1_loc*2.D0* &
                     (DBLE(psic_loc(ir, 1))*AIMAG(psic_loc(ir, 2)) - &
                      DBLE(psic_loc(ir, 2))*AIMAG(psic_loc(ir, 1)))

    rho_loc(ir, 4) = rho_loc(ir, 4) + w1_loc* &
                     (DBLE(psic_loc(ir, 1))**2 + AIMAG(psic_loc(ir, 1))**2 &
                      - DBLE(psic_loc(ir, 2))**2 - AIMAG(psic_loc(ir, 2))**2)
    !
  END DO
  !$omp end parallel do
END SUBROUTINE get_rho_domag
