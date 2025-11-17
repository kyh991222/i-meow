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
  SUBROUTINE i_compute_pmat(p_psi, p_mat)
    USE mp, ONLY: mp_sum
    USE mp_bands, ONLY: intra_bgrp_comm
    USE wavefunctions, ONLY: psi_ => evc
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
    COMPLEX(DP), INTENT(OUT)::p_mat(nbnd, nbnd, 3)
    INTEGER::ipol
    CALL start_clock('i_compute_pmat')
    IF (.NOT. lUS) THEN
      p_psi = (0.0_DP, 0.0_DP)
      p_mat = (0.0_DP, 0.0_DP)
      CALL i_ppsi_becp_init()
      DO ipol = 1, 3
        CALL i_calc_ppsi(psi_, p_psi(:, :, ipol), ipol)
      END DO
      CALL i_ppsi_becp_fin()
      CALL i_observ_G_pol(p_psi, p_mat)
      CALL mp_sum(p_mat, intra_bgrp_comm)
    ELSE
      CALL i_compute_p(p_psi, p_mat)
    END IF
    CALL stop_clock('i_compute_pmat')
  END SUBROUTINE i_compute_pmat
  ! ================================================== !
  !> Ref. PP/src/write_p_avg.f90
  SUBROUTINE i_compute_p(p_psi, p_mat)
    USE kinds, ONLY: DP
    USE mp, ONLY: mp_sum
    USE mp_bands, ONLY: intra_bgrp_comm
    USE wavefunctions, ONLY: evc
    USE io_files, ONLY: restart_dir
    USE e_wvfct, ONLY: nbnd, npwx, npol, iks
    USE wvfct, ONLY: et, npw
    USE klist, ONLY: xk, igk_k
    USE uspp, ONLY: vkb, nkb
    USE becmod, ONLY: allocate_bec_type, deallocate_bec_type
    USE uspp_init, ONLY: init_us_2
    USE becmod, ONLY: becp, calbec
    USE pw_restart_new, ONLY: read_collected_wfc
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
    COMPLEX(DP), INTENT(OUT)::p_mat(nbnd, nbnd, 3)
    COMPLEX(DP), ALLOCATABLE :: ppsi(:, :), ppsi_us(:, :)
    REAL(DP)::jet
    INTEGER::ipol, jbnd, ndim
    COMPLEX(DP)::za, zb, zc
    za = (1.D0, 0.D0)
    zb = (0.D0, 0.D0)
    zc = (0.D0, 0.5D0)
    ndim = npwx*npol
    ALLOCATE (ppsi(npwx*npol, nbnd))
    ALLOCATE (ppsi_us(npwx*npol, nbnd))
    CALL allocate_bec_type(nkb, nbnd, becp)
    CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
    CALL calbec(npw, vkb, evc, becp, nbnd)
    !
    p_mat = CMPLX(0._DP, 0._DP, kind=dp)
    DO ipol = 1, 3
      CALL start_clock('compute_ppsi')
      CALL compute_ppsi(ppsi, ppsi_us, iks, ipol, nbnd, 1)
      CALL stop_clock('compute_ppsi')
      !... \sum_G evc^H * ppsi_us * i/2(et_m - et_n)
      IF (lUS) THEN
        CALL zgemm('C', 'N', nbnd, nbnd, ndim, za, evc(1, 1), SIZE(evc, 1), &
                   ppsi_us(1, 1), SIZE(ppsi_us, 1), &
                   zb, p_mat(1, 1, ipol), nbnd)
        DO jbnd = 1, nbnd
          jet = et(jbnd, iks)
          p_mat(1:nbnd, jbnd, ipol) = p_mat(1:nbnd, jbnd, ipol)*zc*(et(1:nbnd, iks) - jet)
        END DO
        zb = (1.D0, 0.D0)
      END IF

      !... \sum_G evc^H * ppsi
      IF (.NOT. (lMomentum .OR. lNonlocal)) THEN
        ! nothing
      ELSE
        IF (lMomentum .AND. lNonlocal) THEN
          p_psi(:, :, ipol) = ppsi
        ELSE IF (lMomentum) THEN
          CALL i_ppsi_kGA(evc, p_psi(:, :, ipol), ipol)
        ELSE IF (lNonlocal) THEN
          CALL i_ppsi_kGA(evc, p_psi(:, :, ipol), ipol)
          p_psi(:, :, ipol) = ppsi - p_psi(:, :, ipol)
        END IF

        CALL zgemm('C', 'N', nbnd, nbnd, ndim, za, evc(1, 1), SIZE(evc, 1), &
                   p_psi(1, 1, ipol), SIZE(ppsi, 1), &
                   zb, p_mat(1, 1, ipol), nbnd)
      END IF
    END DO
    DEALLOCATE (ppsi)
    DEALLOCATE (ppsi_us)
    CALL mp_sum(p_mat, intra_bgrp_comm)
    CALL deallocate_bec_type(becp)
  END SUBROUTINE i_compute_p
  !
  ! TODO: code changes not coresponding to move to imeow.
  ! SUBROUTINE i_compute_pmat(p_psi, p_mat)
  !   USE mp, ONLY: mp_sum
  !   USE mp_global, ONLY: intra_bgrp_comm
  !   USE wvfct, ONLY: et
  !   USE wavefunctions, ONLY: psi_ => evc
  !   USE noncollin_module, ONLY: noncolin
  !   COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
  !   COMPLEX(DP), INTENT(OUT)::p_mat(nbnd, nbnd, 3)
  !   COMPLEX(DP), ALLOCATABLE::ppsi_us(:, :)
  !   REAL(DP)::jet
  !   INTEGER::ibnd, jbnd, ipw, ipol
  !   LOGICAL::lNonlocal_tmp
  !   COMPLEX(DP)::zc = (0.0_DP, 0.5_DP)
  !   !
  !   p_mat = (0.0_DP, 0.0_DP)
  !   p_psi = (0.0_DP, 0.0_DP)
  !   CALL i_ppsi_becp_init()
  !   IF (lUS) ALLOCATE (ppsi_us(npwx*npol, nbnd))
  !   lNonlocal_tmp = lNonlocal
  !   !
  !   DO ipol = 1, 3
  !     IF (lUS) THEN
  !       !> Compute becp2.
  !       !> TODO: seperate compute of ppsi_NL and becp2
  !       CALL e_compute_ppsi_NL(psi_, p_psi(:, :, ipol), ipol, becp1, becp2)
  !       CALL e_compute_ppsi_US(ppsi_us, ipol, becp1, becp2)
  !       CALL i_observ_G(psi_, ppsi_us, p_mat(:, :, ipol))
  !       DO jbnd = 1, nbnd
  !         jet = et(jbnd, iks)
  !         p_mat(1:nbnd, jbnd, ipol) = p_mat(1:nbnd, jbnd, ipol)*zc*(et(1:nbnd, iks) - jet)
  !       END DO
  !       lNonlocal = .FALSE.
  !     END IF
  !     CALL i_calc_ppsi(psi_, p_psi(:, :, ipol), ipol)
  !     CALL i_observ_G(psi_, p_psi(:, :, ipol), p_mat(:, :, ipol))
  !     !
  !   END DO
  !   !
  !   lNonlocal = lNonlocal_tmp
  !   IF (lUS) DEALLOCATE (ppsi_us)
  !   CALL i_ppsi_becp_fin()
  !   CALL mp_sum(p_mat, intra_bgrp_comm)
  ! END SUBROUTINE i_compute_pmat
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
