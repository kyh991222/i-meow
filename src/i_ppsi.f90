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
  TYPE(bec_type)::becp1 !< becp for [V_NL, r]
  TYPE(bec_type)::becp2 !< becp for [V_NL, r]
CONTAINS
  SUBROUTINE i_ppsi_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    USE uspp, ONLY: okvan
    CALL mp_bcast(lMomentum, ionode_id, intra_image_comm)
    CALL mp_bcast(lNonlocal, ionode_id, intra_image_comm)
    CALL mp_bcast(lUS, ionode_id, intra_image_comm)
    IF (.NOT. (lMomentum .OR. lNonlocal &
               .OR. (lUS .AND. okvan))) THEN
      CALL errore('i_ppsi_init', &
                  "At least one of lMomentum, lNonlocal, lUS must be .TRUE.", &
                  1)
    END IF
  END SUBROUTINE i_ppsi_bcast
  !
  SUBROUTINE i_ppsi_setup()
    USE io_files, ONLY: stdout
    CHARACTER(LEN=100)::msg
    WRITE (msg, '(A)') 'momentum pi:'
    IF (lMomentum) msg = TRIM(msg)//' p'
    IF (lNonlocal) msg = TRIM(msg)//' V_NL'
    IF (lUS) msg = TRIM(msg)//' US-corr'
    WRITE (stdout, '(6X,A)') TRIM(msg)
  END SUBROUTINE i_ppsi_setup
  !
  SUBROUTINE i_ppsi_print_clock()
    USE io_files, ONLY: stdout
    WRITE (stdout, '(/5x,"Called by i_ppsi:")')
    CALL print_clock('i_ppsi_kGA')
    CALL print_clock('e_compute_ppsi_NL')
    CALL print_clock('e_compute_ppsi_US')
  END SUBROUTINE i_ppsi_print_clock
  ! ================================================== !
  !> p_psi <- (k+G+(e/c)A) psi_
  SUBROUTINE i_ppsi_kGA(psi_in, p_psi, ipol)
    USE klist, ONLY: xk, igk_k
    USE gvect, ONLY: g
    USE cell_base, ONLY: tpiba
    USE e_wvfct, ONLY: npw, npwx, npol, nbnd, iks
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
  !> w/o allocation
  SUBROUTINE i_calc_ppsi(psi_, p_psi, ipol)
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    !
    p_psi = (0.0_DP, 0.0_DP)
    IF (lMomentum) THEN
      CALL i_ppsi_kGA(psi_, p_psi, ipol)
    END IF
    IF (lNonlocal) THEN
      CALL e_compute_ppsi_NL(psi_, p_psi, ipol, becp1, becp2)
    END IF
    !
  END SUBROUTINE i_calc_ppsi
  !
  SUBROUTINE i_compute_ppsi(psi_, p_psi, ipol)
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    CALL i_ppsi_becp_init()
    CALL i_calc_ppsi(psi_, p_psi, ipol)
    CALL i_ppsi_becp_fin()
  END SUBROUTINE i_compute_ppsi
  !
  SUBROUTINE i_compute_pmat(p_psi, p_mat)
    USE wavefunctions, ONLY: psi_ => evc
    USE noncollin_module, ONLY: noncolin
    USE uspp, ONLY: okvan
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
    COMPLEX(DP), INTENT(OUT)::p_mat(nbnd, nbnd, 3)
    COMPLEX(DP)::ppsi_us(npwx*npol, nbnd)
    INTEGER::ibnd, jbnd, ipw, ipol
    !
    IF (lNonlocal .OR. (lUS .AND. okvan)) THEN
      CALL i_ppsi_becp_init()
    END IF
    !
    p_mat = (0.0_DP, 0.0_DP)
    DO ipol = 1, 3
      CALL i_calc_ppsi(psi_, p_psi(:, :, ipol), ipol)
      CALL i_observ_G(psi_, p_psi(:, :, ipol), p_mat(:, :, ipol))
      !
      IF (lUS .AND. okvan) THEN
        !> Compute becp2.
        !> TODO:seperate compute of ppsi_NL and becp2
        IF (.NOT. lNonlocal) THEN
          CALL e_compute_ppsi_NL(psi_, ppsi_us, ipol, becp1, becp2)
        END IF
        CALL e_compute_ppsi_US(psi_, ppsi_us, ipol, becp1, becp2)
        CALL i_observ_G(psi_, ppsi_us, p_mat(:, :, ipol))
      END IF
    END DO
    !
    IF (lNonlocal .OR. (lUS .AND. okvan)) THEN
      CALL i_ppsi_becp_fin()
    END IF
  END SUBROUTINE i_compute_pmat
  SUBROUTINE i_pmat_diag(psi_, p_mat_diag)
    USE noncollin_module, ONLY: noncolin
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_mat_diag(nbnd, 3)
    COMPLEX(DP)::p_psi(npwx*npol, nbnd)
    INTEGER::ibnd, ipw, ipol
    !
    DO ipol = 1, 3
      CALL i_compute_ppsi(psi_, p_psi, ipol)
      CALL i_observ_G_diag(psi_, p_psi, p_mat_diag(:, ipol))
    END DO
  END SUBROUTINE i_pmat_diag
  ! ================================================== !
  SUBROUTINE i_ppsi_becp_init()
    USE klist, ONLY: igk_k, xk
    USE uspp, ONLY: nkb
    USE uspp, ONLY: vkb
    USE uspp_init, ONLY: init_us_2
    USE becmod, ONLY: allocate_bec_type
    USE i_gauge_vel, ONLY: i_Eext_gauge
    CALL allocate_bec_type(nkb, nbnd, becp1)
    CALL allocate_bec_type(nkb, nbnd, becp2)
    CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
    CALL i_Eext_gauge(vkb)
  END SUBROUTINE i_ppsi_becp_init
  !
  SUBROUTINE i_ppsi_becp_fin()
    USE becmod, ONLY: deallocate_bec_type
    CALL deallocate_bec_type(becp1)
    CALL deallocate_bec_type(becp2)
  END SUBROUTINE i_ppsi_becp_fin
END MODULE i_ppsi
