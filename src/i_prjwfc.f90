SUBROUTINE i_prjwfc(wfc1, wfc2, Wmk, nbnd2, k_shift)
  ! projects wavefunction wfc1 onto wfc2
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_bands, ONLY: intra_bgrp_comm
  !
  USE wvfct, ONLY: wg1 => wg
  USE e_wvfct, ONLY: npw1 => npw, nbnd1 => nbnd, iks1 => iks, &
                     npwx, npol, noncolin
  !
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::wfc1(npwx*npol, nbnd1)
  COMPLEX(DP), INTENT(IN)::wfc2(npwx*npol, nbnd2)
  REAL(DP), INTENT(OUT)::Wmk(nbnd2)
  INTEGER, INTENT(IN)::nbnd2, k_shift
  COMPLEX(DP)::prj_factor
  INTEGER::ibnd1, ibnd2, ipw1, ipw2
  INTEGER, ALLOCATABLE:: map12(:)
  !
  ALLOCATE (map12(npw1))
  CALL map_g12(iks1, k_shift, map12)

  Wmk = 0.0_DP
  DO ibnd1 = 1, nbnd1
    !... Skip if the weight is zero
    IF (wg1(ibnd1, iks1) < 1.0E-12_DP) CYCLE

    DO ibnd2 = 1, nbnd2
      prj_factor = (0.0_DP, 0.0_DP)
      DO ipw1 = 1, npw1
        ipw2 = map12(ipw1)
        IF (ipw2 == 0) CYCLE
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

  DEALLOCATE (map12)
END SUBROUTINE i_prjwfc

FUNCTION shifted_iks(iks, k_shift) RESULT(iks_shifted)
  USE klist, ONLY: nkstot
  USE lsda_mod, ONLY: lsda
  IMPLICIT NONE
  INTEGER, INTENT(IN)::iks, k_shift
  INTEGER::iks_shifted
  INTEGER::nkstot_half, ispin_offset, iks_local
  ! If no k-shift, return the original iks.
  IF (k_shift == 0) THEN
    iks_shifted = iks
    RETURN
  END IF

  ! For non-LSDA, the k-shift is applied to the whole k-point list.
  IF (.NOT. lsda) THEN
    iks_shifted = MODULO(iks + k_shift - 1, nkstot) + 1
    RETURN
  END IF

  ! For LSDA, the k-shift is applied for each spin channel separately.
  IF (MOD(nkstot, 2) /= 0) THEN
    CALL errore('shifted_iks', 'nkstot must be even for LSDA k_shift', 1)
  END IF

  nkstot_half = nkstot/2

  IF (iks <= nkstot_half) THEN
    ispin_offset = 0
    iks_local = iks
  ELSE
    ispin_offset = nkstot_half
    iks_local = iks - nkstot_half
  END IF

  iks_shifted = ispin_offset + MODULO(iks_local + k_shift - 1, nkstot_half) + 1
END FUNCTION shifted_iks

SUBROUTINE map_g12(iks1, k_shift, map12)
  USE kinds, ONLY: DP
  USE klist, ONLY: nkstot, igk_k, ngk, xk
  USE gvect, ONLY: mill, ngm
  USE e_wvfct, ONLY: npw1 => npw
  USE cell_base, ONLY: bg
  IMPLICIT NONE
  INTEGER, INTENT(IN)::iks1, k_shift
  INTEGER, INTENT(OUT)::map12(npw1)
  INTEGER::raw0, wrap_z
  INTEGER::ipw1, ipw2, iig1, iig2, iks2, npw2
  INTEGER::m1_min, m1_max, m2_min, m2_max, m3_min, m3_max
  INTEGER::n1, n2, n3, im1, im2, im3, ig
  INTEGER::target_mill(3), ig_tgt
  INTEGER, ALLOCATABLE::ig_to_ipw2(:)
  INTEGER, ALLOCATABLE::ig_by_mill(:, :, :)
  REAL(DP)::b3_z, k1_z, k2_z, dk_z, k_unfold_z
  INTEGER, EXTERNAL::shifted_iks

  map12 = 0
  !--------------------------------------------------
  ! If no k-shift, iig1 = iig2. So, map is trivial.
  !--------------------------------------------------
  IF (k_shift == 0) THEN
    map12 = [(ipw1, ipw1=1, npw1)]
    RETURN
  END IF

  ALLOCATE (ig_to_ipw2(ngm))
  ig_to_ipw2 = 0

  !--------------------------------------------------
  ! Map global G-index -> ipw2 for the target k-point.
  !--------------------------------------------------

  iks2 = shifted_iks(iks1, k_shift)
  npw2 = ngk(iks2)

  b3_z = bg(3, 3)
  k1_z = xk(3, iks1)/b3_z
  k2_z = xk(3, iks2)/b3_z

  dk_z = 1.0_DP/REAL(nkstot, DP)
  k_unfold_z = k1_z + REAL(k_shift, DP)*dk_z

  wrap_z = NINT(k_unfold_z - k2_z)
  DO ipw2 = 1, npw2
    iig2 = igk_k(ipw2, iks2)

    IF (iig2 < 1 .OR. iig2 > ngm) THEN
      CALL errore('i_prjwfc', 'invalid igk_k for k2: ', iig2)
    END IF

    ig_to_ipw2(iig2) = ipw2
  END DO

  !--------------------------------------------------
  ! Non-boundary case:
  !   k2 = k1 + dk inside the same BZ.
  !   Then G2 = G1.
  !--------------------------------------------------
  IF (wrap_z == 0) THEN

    DO ipw1 = 1, npw1
      iig1 = igk_k(ipw1, iks1)

      IF (iig1 < 1 .OR. iig1 > ngm) THEN
        CALL errore('i_prjwfc', 'invalid igk_k for k1: ', iig1)
      END IF

      map12(ipw1) = ig_to_ipw2(iig1)
    END DO
    DEALLOCATE (ig_to_ipw2)
    RETURN
  END IF

  !--------------------------------------------------
  ! Boundary case:
  !   k2 is folded back into the BZ.
  !   Then G2 = G1 + wrap_z*b3.
  !   Need Miller-index lookup.
  !--------------------------------------------------

  ! Build Miller-index -> global G-index lookup table.
  m1_min = MINVAL(mill(1, 1:ngm))
  m1_max = MAXVAL(mill(1, 1:ngm))
  m2_min = MINVAL(mill(2, 1:ngm))
  m2_max = MAXVAL(mill(2, 1:ngm))
  m3_min = MINVAL(mill(3, 1:ngm))
  m3_max = MAXVAL(mill(3, 1:ngm))

  n1 = m1_max - m1_min + 1
  n2 = m2_max - m2_min + 1
  n3 = m3_max - m3_min + 1

  ALLOCATE (ig_by_mill(n1, n2, n3))
  ig_by_mill = 0

  DO ig = 1, ngm
    im1 = mill(1, ig) - m1_min + 1
    im2 = mill(2, ig) - m2_min + 1
    im3 = mill(3, ig) - m3_min + 1
    ig_by_mill(im1, im2, im3) = ig
  END DO

  DO ipw1 = 1, npw1
    iig1 = igk_k(ipw1, iks1)

    IF (iig1 < 1 .OR. iig1 > ngm) THEN
      CALL errore('i_prjwfc', 'invalid igk_k for k1: ', iig1)
    END IF

    target_mill(:) = mill(:, iig1)
    target_mill(3) = target_mill(3) + wrap_z

    ! If target G is outside the global G list, no matching component.
    IF (target_mill(1) < m1_min .OR. target_mill(1) > m1_max .OR. &
        target_mill(2) < m2_min .OR. target_mill(2) > m2_max .OR. &
        target_mill(3) < m3_min .OR. target_mill(3) > m3_max) THEN
      map12(ipw1) = 0
    ELSE
      im1 = target_mill(1) - m1_min + 1
      im2 = target_mill(2) - m2_min + 1
      im3 = target_mill(3) - m3_min + 1

      ig_tgt = ig_by_mill(im1, im2, im3)

      IF (ig_tgt > 0) THEN
        map12(ipw1) = ig_to_ipw2(ig_tgt)
      ELSE
        map12(ipw1) = 0
      END IF
    END IF
  END DO

  DEALLOCATE (ig_to_ipw2)
  DEALLOCATE (ig_by_mill)
END SUBROUTINE map_g12
