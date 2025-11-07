!
! Copyright (C) 2006 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!
!----------------------------------------------------------------------
!> I-MEOW CHANGED
!> 1. input parameters
!> 2. nbnd_occ -> nbnd (TODO: check correctness)
!> 3. TODO: check for gauge transformation
SUBROUTINE e_compute_ppsi_US(ppsi_us, ipol, becp, becp2)
  !----------------------------------------------------------------------
  !
  !            ppsi_us contains the additional term required for US PP.
  !            See J. Chem. Phys. 120, 9935 (2004) Eq. 10.
  !
  ! (important: vkb and evc must have been initialized for this k-point)
  !
  USE kinds, ONLY: DP
  USE ions_base, ONLY: nat, ityp, ntyp => nsp
  USE wvfct, ONLY: npw, npwx, nbnd
  USE noncollin_module, ONLY: npol
  USE lsda_mod, ONLY: nspin
  USE noncollin_module, ONLY: noncolin, lspinorb
  USE uspp, ONLY: okvan, vkb, nkb, qq_so, qq_nt
  USE uspp_param, ONLY: nh, nhm
  USE becmod, ONLY: bec_type
  IMPLICIT NONE
  COMPLEX(DP), INTENT(INOUT)::ppsi_us(npwx, npol, nbnd)
  INTEGER, INTENT(IN)::ipol
  INTEGER :: na, ibnd, ikb, jkb, nt, ih, jh, ip, ijkb0
  COMPLEX(DP), ALLOCATABLE :: ps(:), ps_nc(:, :), dpqq_so(:, :, :, :, :)
  REAL(DP), ALLOCATABLE :: dpqq(:, :, :, :)
  TYPE(bec_type)::becp
  TYPE(bec_type)::becp2
  !
  IF (okvan) THEN
    !> I-MEOW CHANGED
    CALL start_clock('e_compute_ppsi_US')
    ppsi_us = (0.D0, 0.D0)
    ALLOCATE (dpqq(nhm, nhm, 3, ntyp))
    CALL compute_qdipol(dpqq)
    IF (noncolin) THEN
      ALLOCATE (ps_nc(nbnd, npol))
      IF (lspinorb) THEN
        ALLOCATE (dpqq_so(nhm, nhm, nspin, 3, ntyp))
        CALL compute_qdipol_so(dpqq, dpqq_so)
      END IF
    ELSE
      ALLOCATE (ps(nbnd))
    END IF
    ijkb0 = 0
    DO nt = 1, ntyp
      DO na = 1, nat
        IF (ityp(na) == nt) THEN
          DO ih = 1, nh(nt)
            ikb = ijkb0 + ih
            IF (noncolin) THEN
              ps_nc = (0.D0, 0.D0)
            ELSE
              ps = (0.D0, 0.D0)
            END IF
            DO jh = 1, nh(nt)
              jkb = ijkb0 + jh
              DO ibnd = 1, nbnd
                IF (noncolin) THEN
                  DO ip = 1, npol
                    IF (lspinorb) THEN
                      ps_nc(ibnd, ip) = ps_nc(ibnd, ip) + &
                                        (0.D0, 1.D0)*(becp2%nc(jkb, 1, ibnd)* &
                                                      qq_so(ih, jh, 1 + (ip - 1)*2, nt) + &
                                                      becp2%nc(jkb, 2, ibnd)* &
                                                      qq_so(ih, jh, 2 + (ip - 1)*2, nt)) &
                                        + becp%nc(jkb, 1, ibnd)* &
                                        dpqq_so(ih, jh, 1 + (ip - 1)*2, ipol, nt) &
                                        + becp%nc(jkb, 2, ibnd)* &
                                        dpqq_so(ih, jh, 2 + (ip - 1)*2, ipol, nt)
                    ELSE
                      ps_nc(ibnd, ip) = ps_nc(ibnd, ip) + &
                                        becp2%nc(jkb, ip, ibnd)*(0.D0, 1.D0)* &
                                        qq_nt(ih, jh, nt) + becp%nc(jkb, ip, ibnd) &
                                        *dpqq(ih, jh, ipol, nt)
                    END IF
                  END DO
                ELSE
                  ps(ibnd) = ps(ibnd) + becp2%k(jkb, ibnd)* &
                             (0.D0, 1.D0)*qq_nt(ih, jh, nt) + &
                             becp%k(jkb, ibnd)*dpqq(ih, jh, ipol, nt)
                END IF
              END DO
            END DO
            DO ibnd = 1, nbnd
              IF (noncolin) THEN
                DO ip = 1, npol
                  CALL zaxpy(npw, ps_nc(ibnd, ip), vkb(1, ikb), 1, &
                             ppsi_us(1, ip, ibnd), 1)
                END DO
              ELSE
                CALL zaxpy(npw, ps(ibnd), vkb(1, ikb), 1, ppsi_us(1, 1, ibnd), 1)
              END IF
            END DO
          END DO
          ijkb0 = ijkb0 + nh(nt)
        END IF
      END DO
    END DO
    !
    IF (jkb /= nkb) CALL errore('compute_ppsi', 'unexpected error', 1)
    !
    DEALLOCATE (dpqq)
    IF (noncolin) THEN
      DEALLOCATE (ps_nc)
      IF (lspinorb) DEALLOCATE (dpqq_so)
    ELSE
      DEALLOCATE (ps)
    END IF
    !> I-MEOW CHANGED
    CALL stop_clock('e_compute_ppsi_US')
  END IF
  !> I-MEOW CHANGED
  ! CALL deallocate_bec_type(becp2)
  !
  RETURN
END SUBROUTINE e_compute_ppsi_US
