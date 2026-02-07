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
  ! INTEGER::iks2, npw2
  !
  Wmk = 0.0_DP
  DO ibnd1 = 1, nbnd1
    DO ibnd2 = 1, nbnd2
      prj_factor = (0.0_DP, 0.0_DP)
      DO ipw1 = 1, npw1
        IF (k_shift == 0) THEN
          ipw2 = ipw1
        ELSE
          CALL errore('i_prjwfc', 'k_shift != 0 not implemented yet')
          ! ! TODO: lsda 인 경우 spin 고려 필요
          ! iks2 = iks1 + k_shift
          ! npw2 = ngk(iks2)
          ! DO ipw2 = 1, npw2
          !   ! TODO: idx 매칭하기. igk_k가 동일한 경우 찾기?
          ! END DO
        END IF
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
