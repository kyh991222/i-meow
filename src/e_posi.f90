MODULE e_posi
  USE kinds, ONLY: DP
  IMPLICIT NONE
  ! relative positions from atomic charge center
  REAL(DP), ALLOCATABLE::posi_d(:, :)
  REAL(DP), ALLOCATABLE::posi_s(:, :)
CONTAINS
! ==================================================
  SUBROUTINE e_posi_init()
    !> Ref1) Modules/makov_payne.f90
    !> Ref2) Modules/compute_dipole.f90
    USE io_global, ONLY: stdout
    USE fft_base, ONLY: dfftp, dffts
    USE fft_types, ONLY: fft_index_to_3d
    USE cell_base, ONLY: at
    USE ions_base, ONLY: nat, tau, ityp, zv
    IMPLICIT NONE
    INTEGER::iat, iir, nnr, ipol
    INTEGER::idx, jdx, kdx
    LOGICAL::offrange
    REAL(DP)::inv_nr1, inv_nr2, inv_nr3
    REAL(DP)::zv_tot, zv_center(3), position(3)
    !
    ALLOCATE (posi_s(3, dffts%nnr))
    ALLOCATE (posi_d(3, dfftp%nnr))
    zv_tot = 0.0_DP
    DO iat = 1, nat
      zv_tot = zv_tot + zv(ityp(iat))
      zv_center(:) = zv_center(:) + tau(:, iat)*zv(ityp(iat))
    END DO
    WRITE (stdout, '(5x,"zv_center: ",3F12.7)') zv_center

    !... smooth grid
    inv_nr1 = 1.0_DP/DBLE(dffts%nr1)
    inv_nr2 = 1.0_DP/DBLE(dffts%nr2)
    inv_nr3 = 1.0_DP/DBLE(dffts%nr3)
    nnr = MIN(dffts%nnr, dffts%nr1x*dffts%my_nr2p*dffts%my_nr3p)
    DO iir = 1, nnr
      CALL fft_index_to_3d(iir, dfftp, idx, jdx, kdx, offrange)
      IF (offrange) CYCLE
      DO ipol = 1, 3
        position(ipol) = DBLE(idx)*inv_nr1*at(ipol, 1) + &
                         DBLE(jdx)*inv_nr2*at(ipol, 2) + &
                         DBLE(kdx)*inv_nr3*at(ipol, 3)
      END DO
      posi_s(1:3, iir) = position(1:3) - zv_center(1:3)
    END DO

    !... dense grid
    inv_nr1 = 1.0_DP/DBLE(dfftp%nr1)
    inv_nr2 = 1.0_DP/DBLE(dfftp%nr2)
    inv_nr3 = 1.0_DP/DBLE(dfftp%nr3)
    nnr = MIN(dfftp%nnr, dfftp%nr1x*dfftp%my_nr2p*dfftp%my_nr3p)
    DO iir = 1, nnr
      CALL fft_index_to_3d(iir, dfftp, idx, jdx, kdx, offrange)
      IF (offrange) CYCLE
      DO ipol = 1, 3
        position(ipol) = DBLE(idx)*inv_nr1*at(ipol, 1) + &
                         DBLE(jdx)*inv_nr2*at(ipol, 2) + &
                         DBLE(kdx)*inv_nr3*at(ipol, 3)
      END DO
      posi_d(1:3, iir) = position(1:3) - zv_center(1:3)
    END DO
  END SUBROUTINE e_posi_init
END MODULE e_posi
