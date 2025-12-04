MODULE i_ppsi
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: npw, npwx, npol, nbnd, iks
  USE becmod, ONLY: bec_type
  IMPLICIT NONE
  PUBLIC
  !... pi = (k+G) + (im/hbar)[V_nl, r] (+correction) + (e/c)A
  LOGICAL::lMomentum = .TRUE. !< (k+G) term
  LOGICAL::lNonlocal = .TRUE. !< non-local potential term
  LOGICAL::lUS = .TRUE. !< US-correction if okvan=.TRUE.

  !... becp for non-local terms and US-correction
  TYPE(bec_type)::becp1 !< becp for [V_NL, r]
  TYPE(bec_type)::becp2 !< becp for [V_NL, r]
CONTAINS
  SUBROUTINE i_ppsi_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    CALL mp_bcast(lMomentum, ionode_id, intra_image_comm)
    CALL mp_bcast(lNonlocal, ionode_id, intra_image_comm)
    CALL mp_bcast(lUS, ionode_id, intra_image_comm)
  END SUBROUTINE i_ppsi_bcast
  !
  SUBROUTINE i_ppsi_setup()
    USE io_files, ONLY: stdout
    USE uspp, ONLY: okvan
    CHARACTER(LEN=100)::msg
    IF (lUS) lUS = okvan
    IF (.NOT. (lMomentum .OR. lNonlocal &
               .OR. lUS)) THEN
      CALL errore('i_ppsi_init', &
                  "At least one of lMomentum, lNonlocal, lUS must be .TRUE.", &
                  1)
    END IF
    WRITE (msg, '(A)') 'momentum pi:'
    IF (lMomentum) msg = TRIM(msg)//' p'
    IF (lNonlocal) msg = TRIM(msg)//' V_NL'
    IF (lUS) msg = TRIM(msg)//' US-corr'
    WRITE (stdout, '(5X,A)') TRIM(msg)
  END SUBROUTINE i_ppsi_setup
  !
  SUBROUTINE i_ppsi_print_clock()
    USE io_files, ONLY: stdout
    WRITE (stdout, '(/5x,"Called by i_ppsi:")')
    CALL print_clock('i_ppsi_kGA')
    CALL print_clock('e_ppsi_NL')
    CALL print_clock('e_ppsi_US')
    CALL print_clock('e_Hx_psi')
  END SUBROUTINE i_ppsi_print_clock
  ! ================================================== !
  !> p_psi <- (k+G+(e/c)A) psi_
  SUBROUTINE i_ppsi_kGA(psi_in, p_psi, ipol)
    USE klist, ONLY: xk, igk_k
    USE gvect, ONLY: g
    USE cell_base, ONLY: tpiba
    USE noncollin_module, ONLY: noncolin
    USE i_const, ONLY: C_RY, e1
    USE i_gauge_vel, ONLY: vec_pot
    COMPLEX(DP), INTENT(IN)::psi_in(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(INOUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    REAL(DP)::A_factor, kA_val
    INTEGER:: ibnd, ipw
    !
    CALL start_clock('i_ppsi_kGA')
    A_factor = e1/C_RY/tpiba
    kA_val = xk(ipol, iks) + vec_pot(ipol)*A_factor
    !
    DO ibnd = 1, nbnd
      DO ipw = 1, npw
        p_psi(ipw, ibnd) = (kA_val + g(ipol, igk_k(ipw, iks)))*tpiba* &
                           psi_in(ipw, ibnd)
        IF (noncolin) THEN
          p_psi(ipw + npwx, ibnd) = (kA_val + g(ipol, igk_k(ipw, iks)))*tpiba* &
                                    psi_in(ipw + npwx, ibnd)
        END IF
      END DO
    END DO
    CALL stop_clock('i_ppsi_kGA')
  END SUBROUTINE i_ppsi_kGA
  ! ==================================================
  !> ppsi (req. init.)
  SUBROUTINE i_calc_ppsi(psi_, p_psi, ipol)
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    !
    IF (lMomentum) THEN
      CALL i_ppsi_kGA(psi_, p_psi, ipol)
    END IF
    IF (lNonlocal) THEN
      CALL e_compute_ppsi_NL(psi_, p_psi, ipol, becp1, becp2)
    END IF
    !
  END SUBROUTINE i_calc_ppsi
  !
  !> ppsi (auto init.)
  SUBROUTINE i_compute_ppsi(psi_, p_psi, ipol)
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    p_psi = (0.0_DP, 0.0_DP)
    CALL i_ppsi_becp_init()
    CALL i_calc_ppsi(psi_, p_psi, ipol)
    CALL i_ppsi_becp_fin()
  END SUBROUTINE i_compute_ppsi
  ! ================================================== !
  SUBROUTINE i_compute_pmat(psi_, p_psi, p_mat)
    USE mp, ONLY: mp_sum
    USE mp_global, ONLY: intra_bgrp_comm
    USE wvfct, ONLY: et
    USE noncollin_module, ONLY: noncolin
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
    COMPLEX(DP), INTENT(OUT)::p_mat(nbnd, nbnd, 3)
    COMPLEX(DP), ALLOCATABLE::ppsi_us(:, :)
    COMPLEX(DP), ALLOCATABLE::ppsi_nl(:, :)
    REAL(DP)::jet
    INTEGER::ibnd, jbnd, ipw, ipol
    COMPLEX(DP)::zc = (0.0_DP, 0.5_DP)
    !
    p_mat = (0.0_DP, 0.0_DP)
    p_psi = (0.0_DP, 0.0_DP)
    CALL i_ppsi_becp_init()
    IF (lUS) THEN
      ALLOCATE (ppsi_us(npwx*npol, nbnd))
      ALLOCATE (ppsi_nl(npwx*npol, nbnd))
    END IF
    !
    DO ipol = 1, 3
      IF (.NOT. lUS) THEN
        CALL i_calc_ppsi(psi_, p_psi(:, :, ipol), ipol)
      ELSE
        IF (lMomentum) THEN
          CALL i_ppsi_kGA(psi_, p_psi(:, :, ipol), ipol)
        END IF
        !
        ppsi_nl = (0.0_DP, 0.0_DP)
        CALL e_compute_ppsi_NL(psi_, ppsi_nl, ipol, becp1, becp2)
        IF (lNonlocal) THEN
          p_psi(:, :, ipol) = p_psi(:, :, ipol) + ppsi_nl
        END IF
        !
        CALL e_compute_ppsi_US(ppsi_us, ipol, becp1, becp2)
        CALL i_observ_G(psi_, ppsi_us, p_mat(:, :, ipol))
        DO jbnd = 1, nbnd
          jet = et(jbnd, iks)
          p_mat(1:nbnd, jbnd, ipol) = p_mat(1:nbnd, jbnd, ipol)*zc*(et(1:nbnd, iks) - jet)
        END DO
      END IF
      !
      CALL i_observ_G(psi_, p_psi(:, :, ipol), p_mat(:, :, ipol))
    END DO
    !
    IF (lUS) THEN
      DEALLOCATE (ppsi_us)
      DEALLOCATE (ppsi_nl)
    END IF
    CALL i_ppsi_becp_fin()
    CALL mp_sum(p_mat, intra_bgrp_comm)
  END SUBROUTINE i_compute_pmat
  SUBROUTINE i_pmat_diag(psi_, p_mat_diag)
    USE mp, ONLY: mp_sum
    USE mp_global, ONLY: intra_bgrp_comm
    USE noncollin_module, ONLY: noncolin
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_mat_diag(nbnd, 3)
    COMPLEX(DP)::p_psi(npwx*npol, nbnd)
    INTEGER::ibnd, ipw, ipol
    !
    ! TODO: apply US-correction
    DO ipol = 1, 3
      CALL i_compute_ppsi(psi_, p_psi, ipol)
      CALL i_observ_G_diag(psi_, p_psi, p_mat_diag(:, ipol))
    END DO
    CALL mp_sum(p_mat_diag, intra_bgrp_comm)
  END SUBROUTINE i_pmat_diag
  ! ================================================== !
  SUBROUTINE i_ppsi_becp_init()
    USE klist, ONLY: igk_k, xk
    USE uspp, ONLY: nkb, vkb
    USE uspp_init, ONLY: init_us_2
    USE becmod, ONLY: allocate_bec_type
    USE i_gauge_vel, ONLY: i_Eext_gauge
    !
    IF (lNonlocal .OR. lUS) THEN
      CALL allocate_bec_type(nkb, nbnd, becp1)
      CALL allocate_bec_type(nkb, nbnd, becp2)
      CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
      CALL i_Eext_gauge(vkb)
    END IF
  END SUBROUTINE i_ppsi_becp_init
  !
  SUBROUTINE i_ppsi_becp_fin()
    USE becmod, ONLY: deallocate_bec_type
    IF (lNonlocal .OR. lUS) THEN
      CALL deallocate_bec_type(becp1)
      CALL deallocate_bec_type(becp2)
    END IF
  END SUBROUTINE i_ppsi_becp_fin
END MODULE i_ppsi
