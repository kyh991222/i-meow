!> observ_mn += \sum_G <apsi_mG | bpsi_nG>
SUBROUTINE i_observ_G(apsi, bpsi, observ)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npwx, nbnd, npw
  USE noncollin_module, ONLY: noncolin, npol
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)  :: apsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(IN)  :: bpsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(INOUT) :: observ(nbnd, nbnd)
  !
  CALL zgemm('C', 'N', nbnd, nbnd, npw, (1.D0, 0.D0), &
             apsi(1, 1), SIZE(apsi, 1), &
             bpsi(1, 1), SIZE(bpsi, 1), (1.D0, 0.D0), &
             observ(1, 1), nbnd)
  IF (noncolin) THEN
    CALL zgemm('C', 'N', nbnd, nbnd, npw, (1.D0, 0.D0), &
               apsi(npwx + 1, 1), SIZE(apsi, 1), &
               bpsi(npwx + 1, 1), SIZE(bpsi, 1), (1.D0, 0.D0), &
               observ(1, 1), nbnd)
  END IF
END SUBROUTINE i_observ_G
! ================================================== !
!> O_mat += < evc | bpsi > \
!> wrapper for each pol
SUBROUTINE i_observ_G_pol(bpsi, O_mat)
  USE kinds, ONLY: DP
  USE wavefunctions, ONLY: evc
  USE wvfct, ONLY: npwx, nbnd
  USE noncollin_module, ONLY: npol
  COMPLEX(DP), INTENT(IN) :: bpsi(npwx*npol, nbnd, 3)
  COMPLEX(DP), INTENT(INOUT) :: O_mat(nbnd, nbnd, 3)
  INTEGER::ipol
  DO ipol = 1, 3
    CALL i_observ_G(evc, bpsi(:, :, ipol), O_mat(:, :, ipol))
  END DO
END SUBROUTINE i_observ_G_pol
! ================================================== !
SUBROUTINE i_observ_G_diag(apsi, bpsi, observ)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npw, npwx, nbnd
  USE noncollin_module, ONLY: npol, noncolin
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)  :: apsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(IN)  :: bpsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT) :: observ(nbnd)
  INTEGER::ibnd, ipw
  !
  observ = 0.0_DP
  DO ibnd = 1, nbnd
    DO ipw = 1, npw
      observ(ibnd) = observ(ibnd) + CONJG(apsi(ipw, ibnd))*bpsi(ipw, ibnd)
      IF (noncolin) THEN
        observ(ibnd) = observ(ibnd) + CONJG(apsi(ipw + npwx, ibnd))*bpsi(ipw + npwx, ibnd)
      END IF
    END DO
  END DO
END SUBROUTINE i_observ_G_diag
! ================================================== !
!> C_mn = A_mk * B_kn
SUBROUTINE i_observ_n(A_mat, B_mat, C_mat)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: nbnd
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::A_mat(nbnd, nbnd)
  COMPLEX(DP), INTENT(IN)::B_mat(nbnd, nbnd)
  COMPLEX(DP), INTENT(INOUT)::C_mat(nbnd, nbnd)
  !
  CALL zgemm('N', 'N', nbnd, nbnd, nbnd, (1.D0, 0.D0), A_mat(1, 1), nbnd, &
             B_mat(1, 1), nbnd, (1.D0, 0.D0), C_mat(1, 1), nbnd)
END SUBROUTINE i_observ_n
