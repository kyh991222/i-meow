! ================================================== !
! Update charge density (rho)
! Ref 1. PW/src/sum_band.f90
! Ref 2. PP/src/local_dos.f90
! TODO: rho%kin_r/g (Meta-GGA) and rho%ns (DFT+Hubbard) (FUTURE)
! ================================================== !
!
!... I-MEOW only implement w/o task groups.
!
SUBROUTINE e_add_rho_r_k(psi_)
  !< Add charge density to rho%of_r
  !< for given k-point
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npwx, nbnd
  USE noncollin_module, ONLY: npol, noncolin
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
  CALL start_clock('e_add_rho_r_k')
  IF (noncolin) THEN
    CALL e_add_rho_noncolin()
  ELSE
    CALL e_add_rho_collin()
  END IF
  CALL stop_clock('e_add_rho_r_k')
CONTAINS
  !> Add charge density to rho%of_r
  !> for collinear case
  SUBROUTINE e_add_rho_collin()
    USE kinds, ONLY: DP
    USE fft_base, ONLY: dffts
    USE fft_wave, ONLY: wave_g2r
    USE cell_base, ONLY: omega
    USE klist, ONLY: igk_k
    USE wvfct, ONLY: wg
    USE wavefunctions, ONLY: psic
    USE uspp, ONLY: okvan
    USE lsda_mod, ONLY: current_spin
    USE e_wvfct, ONLY: npw, npwx, npol, nbnd, iks
    USE e_scf, ONLY: e_rho
    INTEGER::ibnd
    REAL(DP)::w1
    !
    DO ibnd = 1, nbnd
      w1 = wg(ibnd, iks)/omega
      IF (w1 == 0.0_DP) CYCLE
      ! ... FFT from G-space to R-space
      CALL wave_g2r(psi_(1:npw, ibnd:ibnd), &
                    psic, dffts, igk=igk_k(:, iks))
      !
      ! ... increment the charge density ...
      !
      CALL get_rho(e_rho%of_r(:, current_spin), &
                   dffts%nnr, w1, psic)
    END DO
    !
    ! ... If we have a US pseudopotential we compute here the becsum term
    !
    ! TODO: not implemented properly
    ! IF (okvan) CALL sum_bec(iks, current_spin, 1, nbnd, nbnd)
  END SUBROUTINE e_add_rho_collin
  ! ================================================== !
  SUBROUTINE e_add_rho_noncolin()
    !< WARN: DO NOT CALL DIRECTLY \
    !< Add charge density to rho%of_r
    !< for noncollinear case
    !< for given k-point
    USE kinds, ONLY: DP
    USE fft_base, ONLY: dffts
    USE fft_wave, ONLY: wave_g2r
    USE cell_base, ONLY: omega
    USE klist, ONLY: igk_k
    USE wvfct, ONLY: wg
    USE wavefunctions, ONLY: psic_nc
    USE uspp, ONLY: okvan
    USE lsda_mod, ONLY: current_spin
    USE noncollin_module, ONLY: domag, npol
    USE e_wvfct, ONLY: npw, npwx, npol, nbnd, iks
    USE e_scf, ONLY: e_rho
    INTEGER::ibnd, ipol
    REAL(DP)::w1
    !
    DO ibnd = 1, nbnd
      w1 = wg(ibnd, iks)/omega
      IF (w1 == 0.0_DP) CYCLE
      ! Noncollinear case without task groups
      !
      CALL wave_g2r(psi_(1:npw, ibnd:ibnd), &
                    psic_nc(:, 1), dffts, igk=igk_k(:, iks))
      CALL wave_g2r(psi_(npwx + 1:npwx + npw, ibnd:ibnd), &
                    psic_nc(:, 2), dffts, igk=igk_k(:, iks))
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
    !
    ! ... If we have a US pseudopotential we compute here the becsum term
    !
    ! TODO: not implemented properly
    ! IF (okvan) CALL sum_bec(iks, current_spin, 1, nbnd, nbnd)
  END SUBROUTINE e_add_rho_noncolin
  ! ================================================== !
  !
  !... I-MEOW not changed. just to call private subroutine.
  !
  SUBROUTINE get_rho(rho_loc, nrxxs_loc, w1_loc, psic_loc)
    USE kinds, ONLY: DP
    USE fft_base, ONLY: dfftp
    INTEGER :: nrxxs_loc
    REAL(DP) :: rho_loc(dfftp%nnr)
    REAL(DP) :: w1_loc
    COMPLEX(DP) :: psic_loc(dfftp%nnr)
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
    USE fft_base, ONLY: dfftp
    INTEGER :: nrxxs_loc
    REAL(DP) :: rho_loc(dfftp%nnr, 4)
    REAL(DP) :: w1_loc
    COMPLEX(DP) :: psic_loc(dfftp%nnr, 2)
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

END SUBROUTINE e_add_rho_r_k
! ================================================== !
SUBROUTINE e_sync_rho()
  !< update rho%of_g from rho%of_r \
  !< update rho%of_r from rho%of_g
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: inter_pool_comm
  USE fft_base, ONLY: dffts, dfftp
  USE fft_rho, ONLY: rho_g2r, rho_r2g
  USE scf, ONLY: rhoz_or_updw
  USE symme, ONLY: sym_rho
  USE uspp, ONLY: okvan, becsum
  USE paw_variables, ONLY: okpaw
  USE paw_symmetry, ONLY: PAW_symmetrize
  USE lsda_mod, ONLY: lsda
  USE noncollin_module, ONLY: nspin_mag
  USE e_scf, ONLY: e_rho
  IMPLICIT NONE
  CALL start_clock('e_sync_rho')
  ! ... sum charge density over pools
  CALL mp_sum(e_rho%of_r, inter_pool_comm)
  ! ... bring the unsymmetrized rho(r) to G-space
  CALL rho_r2g(dffts, e_rho%of_r, e_rho%of_g)
  !
  ! TODO: not implemented properly
  ! IF (okvan) THEN
  !   CALL mp_sum(becsum, inter_pool_comm)
  !   IF (okpaw) THEN
  !     e_rho%bec(:, :, :) = becsum(:, :, :)
  !     CALL PAW_symmetrize(e_rho%bec)
  !   END IF
  !   CALL addusdens(e_rho%of_g(:, :))
  ! END IF
  ! ... symmetrize rho(G)
  CALL sym_rho(nspin_mag, e_rho%of_g)
  ! ... synchronize rho%of_r to the calculated rho%of_g (use psic as work array)
  CALL rho_g2r(dfftp, e_rho%of_g, e_rho%of_r)
  ! ... if LSDA rho%of_r and rho%of_g are converted from (up,dw) to
  ! ... (up+dw,up-dw) format.
  IF (lsda) CALL rhoz_or_updw(e_rho, 'r_and_g', '->rhoz')
  CALL stop_clock('e_sync_rho')
END SUBROUTINE e_sync_rho
! ================================================== !
SUBROUTINE e_update_rho()
  !< update rho%of_r and rho%of_g
  !< using e_evc
  USE kinds, ONLY: DP
  USE mp_global, ONLY: intra_bgrp_comm
  USE klist, ONLY: nks
  USE uspp, ONLY: okvan, becsum, nkb
  USE becmod, ONLY: allocate_bec_type, becp, deallocate_bec_type
  USE e_wvfct, ONLY: nbnd, iks, e_evc, e_iks_start
  USE e_scf, ONLY: e_rho
  IMPLICIT NONE
  e_rho%of_r = 0.0_DP
  ! TODO: not implemented properly
  ! IF (okvan) THEN
  !   CALL allocate_bec_type(nkb, nbnd, becp, intra_bgrp_comm)
  !   becsum(:, :, :) = 0.D0
  ! END IF
  DO iks = 1, nks
    CALL e_iks_start()
    CALL e_add_rho_r_k(e_evc(:, :, iks))
  END DO
  CALL e_sync_rho()
  ! TODO: not implemented properly
  ! IF (okvan) CALL deallocate_bec_type(becp)
END SUBROUTINE e_update_rho
!================================================== !
SUBROUTINE e_rho_print_clock()
  USE io_files, ONLY: stdout
  IMPLICIT NONE
  WRITE (stdout, '(/5x,"Called by e_rho:")')
  CALL print_clock('e_add_rho_r_k')
  CALL print_clock('e_sync_rho')
END SUBROUTINE e_rho_print_clock
