SUBROUTINE i_prjwfc(wfc1, wfc2, Wmk, nbnd2, k_shift)
  ! projects wavefunction wfc1 onto wfc2
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_bands, ONLY: intra_bgrp_comm
  !
  ! Assume wg1 equals to wg2
  USE wvfct, ONLY: wg1 => wg
  USE e_wvfct, ONLY: npw1 => npw, nbnd1 => nbnd, iks1 => iks, &
                     npwx, npol, noncolin
  USE klist, ONLY: nkstot
  USE mp_pools, ONLY: me_pool
  !
  IMPLICIT NONE
  INTEGER, EXTERNAL::global_kpoint_index
  COMPLEX(DP), INTENT(IN)::wfc1(npwx*npol, nbnd1)
  COMPLEX(DP), INTENT(IN)::wfc2(npwx*npol, nbnd2)
  REAL(DP), INTENT(OUT)::Wmk(nbnd2)
  INTEGER, INTENT(IN)::nbnd2, k_shift
  COMPLEX(DP)::prj_factor
  INTEGER::ibnd1, ibnd2, ipw1, ipw2
  ! TODO: k_shift for lsda & otherwise case.
  ! INTEGER::iks2, npw2
  IF (k_shift /= 0) &
    CALL errore('i_prjwfc', 'k_shift != 0 not implemented yet', 1)
  !
  Wmk = 0.0_DP
  DO ibnd1 = 1, nbnd1
    !... Skip if the weight is zero
    IF (wg1(ibnd1, iks1) < 1.0E-12_DP) CYCLE

    DO ibnd2 = 1, nbnd2
      prj_factor = (0.0_DP, 0.0_DP)
      DO ipw1 = 1, npw1
        ipw2 = ipw1
        !
        prj_factor = prj_factor + &
                     CONJG(wfc2(ipw2, ibnd2))*wfc1(ipw1, ibnd1)
        IF (noncolin) THEN
          prj_factor = prj_factor + &
                       CONJG(wfc2(ipw2 + npwx, ibnd2))* &
                       wfc1(ipw1 + npwx, ibnd1)
        END IF
      END DO
      CALL mp_sum(prj_factor, intra_bgrp_comm)

      Wmk(ibnd2) = Wmk(ibnd2) &
                   + wg1(ibnd1, iks1) &
                   *DBLE(CONJG(prj_factor)*prj_factor)
    END DO
  END DO
END SUBROUTINE i_prjwfc
