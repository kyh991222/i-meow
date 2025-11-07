!... Ref. PW/src/commutator_Hx_psi.f90 \
!... remove kinetic term. \
!... and evc from input.
!
! Copyright (C) 2001-2018 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------
SUBROUTINE e_commutator_Hx_psi(ik, nbnd_calc, vpol, becp1, becp2, dpsi, evc)
  !----------------------------------------------------------------------
  !
  ! On output: dpsi contains [H, r \dot vpol] | psi_ik >
  !
  ! vpol is the polarization vector in Cartesian coordinates.
  ! For crystal coordinate, use vpol = at(:, ipol).
  ! For Cartesian coordinate, use vpol = (1.0, 0.0, 0.0) or other permutations.
  !
  ! vkb and evc must be properly set for the appropriate k-point
  ! in addition becp1 must be set equal to becp1 = <vkb|evc>
  ! as it is done in PH/phq_init.f90 for the k-point ik
  ! NB: here the last index of becp1 is missing, hence it refers
  !     to a single k-point
  !
  !    CALL calbec (npw, vkb, evc, becp1(:,:) )
  !
  USE kinds, ONLY: DP
  USE cell_base, ONLY: tpiba
  USE ions_base, ONLY: nat, ityp, ntyp => nsp
  USE klist, ONLY: xk, igk_k, ngk
  USE gvect, ONLY: g
  USE wvfct, ONLY: npwx, nbnd, et
  USE lsda_mod, ONLY: nspin
  USE noncollin_module, ONLY: noncolin, npol
  USE becmod, ONLY: bec_type, calbec
  USE uspp, ONLY: nkb, vkb
  USE uspp_param, ONLY: nh, nhm
  USE uspp_init, ONLY: gen_us_dj, gen_us_dy
  USE control_flags, ONLY: gamma_only
  USE ldaU, ONLY: lda_plus_u
  !> I-MEOW CHANGED
  USE i_gauge_vel, ONLY: i_Eext_gauge
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::evc(npwx*npol, nbnd_calc)
  COMPLEX(DP), INTENT(OUT)    :: dpsi(npwx*npol, nbnd_calc)
  TYPE(bec_type), INTENT(IN)  :: becp1 ! dimensions ( nkb, nbnd )
  TYPE(bec_type), INTENT(INOUT) :: becp2 ! dimensions ( nkb, nbnd )
  !
  INTEGER, INTENT(IN) :: ik, nbnd_calc
  REAL(DP), INTENT(IN) :: vpol(3)
  !! polarization vector in Cartesian coordinates
  !
  ! Local variables
  !
  INTEGER :: npw, ig, na, ibnd, ikb, jkb, nt, ih, jh, ijkb0, &
             is, js, ijs
  ! counters
  REAL(DP) :: gk_ig(3)
  REAL(DP), ALLOCATABLE  :: g2k(:), gk_vpol(:)
  ! the derivative of |k+G|
  COMPLEX(DP), ALLOCATABLE :: ps2(:, :, :), dvkb(:, :), dvkb1(:, :), &
                              work(:, :), psc(:, :, :, :), deff_nc(:, :, :, :)
  REAL(DP), ALLOCATABLE :: deff(:, :, :)

  CALL start_clock('commutator_Hx_psi')
  !... I-MEOW CHANGED
  IF (nkb == 0) go to 111
  ! dpsi = (0.D0, 0.D0)
  !
  npw = ngk(ik)
  ALLOCATE (gk_vpol(npw), g2k(npw))
  DO ig = 1, npw
    gk_ig(1:3) = (xk(1:3, ik) + g(1:3, igk_k(ig, ik)))*tpiba
    g2k(ig) = SUM(gk_ig**2)
    !
    ! Take the component along the vpol vector
    gk_vpol(ig) = SUM(vpol*gk_ig(:))
  END DO
  !... I-MEOW CHANGED
  !
  ! this is  the kinetic contribution to [H,x]:  -2i (k+G)_ipol * psi
  !
  ! DO ibnd = 1, nbnd_calc
  !   DO ig = 1, npw
  !     dpsi(ig, ibnd) = gk_vpol(ig)*(0.D0, -2.D0)*evc(ig, ibnd)
  !   END DO
  !   IF (noncolin) THEN
  !     DO ig = 1, npw
  !       dpsi(ig + npwx, ibnd) = gk_vpol(ig)*(0.D0, -2.D0)*evc(ig + npwx, ibnd)
  !     END DO
  !   END IF
  ! END DO
  !
  ! Uncomment this goto and the continue below to calculate
  ! the matrix elements of p without the commutator with the
  ! nonlocal potential.
  !
  ! goto 111
  !
  ! and this is the contribution from nonlocal pseudopotentials
  !
  ! IF (nkb == 0) go to 111
  !
  ALLOCATE (work(npwx, nkb))
  IF (noncolin) THEN
    ALLOCATE (deff_nc(nhm, nhm, nat, nspin))
  ELSE
    ALLOCATE (deff(nhm, nhm, nat))
  END IF
  ALLOCATE (dvkb(npwx, nkb), dvkb1(npwx, nkb))
  dvkb(:, :) = (0.D0, 0.D0)
  dvkb1(:, :) = (0.D0, 0.D0)

  CALL gen_us_dj(ik, dvkb)
  CALL gen_us_dy(ik, vpol, dvkb1)
  DO ig = 1, npw
    IF (g2k(ig) < 1.0D-10) THEN
      gk_vpol(ig) = 0.D0
    ELSE
      gk_vpol(ig) = gk_vpol(ig)/SQRT(g2k(ig))
    END IF
  END DO

  jkb = 0
  work = (0.D0, 0.D0)
  DO nt = 1, ntyp
    DO na = 1, nat
      IF (nt == ityp(na)) THEN
        DO ikb = 1, nh(nt)
          jkb = jkb + 1
          DO ig = 1, npw
            work(ig, jkb) = dvkb1(ig, jkb) + dvkb(ig, jkb)*gk_vpol(ig)
          END DO
        END DO
      END IF
    END DO
  END DO
  CALL i_Eext_gauge(work)
  ! I-MEOW CHANGED ...!
  DEALLOCATE (g2k, gk_vpol)

  ! In the case of gamma point systems becp2 is real
  ! so we have to include a factor of i before calling
  ! calbec otherwise we would be stuck with the wrong component
  ! of becp2 later on.
  IF (gamma_only) work = (0.0_DP, 1.0_DP)*work
  CALL calbec(npw, work, evc, becp2)

  IF (noncolin) THEN
    ALLOCATE (psc(nkb, npol, nbnd, 2))
    psc = (0.D0, 0.D0)
  ELSE
    ALLOCATE (ps2(nkb, nbnd, 2))
    ps2 = (0.D0, 0.D0)
  END IF
  DO ibnd = 1, nbnd_calc
    IF (noncolin) THEN
      CALL compute_deff_nc(deff_nc, et(ibnd, ik))
    ELSE
      CALL compute_deff(deff, et(ibnd, ik))
    END IF
    ijkb0 = 0
    DO nt = 1, ntyp
      DO na = 1, nat
        IF (nt == ityp(na)) THEN
          DO ih = 1, nh(nt)
            ikb = ijkb0 + ih
            DO jh = 1, nh(nt)
              jkb = ijkb0 + jh
              IF (noncolin) THEN
                ijs = 0
                DO is = 1, npol
                  DO js = 1, npol
                    ijs = ijs + 1
                    psc(ikb, is, ibnd, 1) = psc(ikb, is, ibnd, 1) + &
                                            (0.D0, -1.D0)* &
                                            becp2%nc(jkb, js, ibnd)*deff_nc(ih, jh, na, ijs)
                    psc(ikb, is, ibnd, 2) = psc(ikb, is, ibnd, 2) + &
                                            (0.D0, -1.D0)* &
                                            becp1%nc(jkb, js, ibnd)*deff_nc(ih, jh, na, ijs)
                  END DO
                END DO
              ELSEIF (gamma_only) THEN
                ! Note the different prefactors due to the factor
                ! of i introduced to work(:,:), as becp[1,2] are
                ! real.
                ps2(ikb, ibnd, 1) = ps2(ikb, ibnd, 1) + becp2%r(jkb, ibnd)* &
                                    (1.0D0, 0.0D0)*deff(ih, jh, na)
                ps2(ikb, ibnd, 2) = ps2(ikb, ibnd, 2) + becp1%r(jkb, ibnd)* &
                                    (-1.0D0, 0.0D0)*deff(ih, jh, na)
              ELSE
                ps2(ikb, ibnd, 1) = ps2(ikb, ibnd, 1) + becp2%k(jkb, ibnd)* &
                                    (0.0D0, -1.0D0)*deff(ih, jh, na)
                ps2(ikb, ibnd, 2) = ps2(ikb, ibnd, 2) + becp1%k(jkb, ibnd)* &
                                    (0.0D0, -1.0D0)*deff(ih, jh, na)
              END IF
            END DO
          END DO
          ijkb0 = ijkb0 + nh(nt)
        END IF
      END DO  ! na
    END DO  ! nt
  END DO ! nbnd
  IF (ikb /= nkb .OR. jkb /= nkb) CALL errore('commutator_Hx_psi', 'unexpected error', 1)
  IF (noncolin) THEN
    CALL zgemm('N', 'N', npw, nbnd_calc*npol, nkb, &
               (1.D0, 0.D0), vkb(1, 1), npwx, psc(1, 1, 1, 1), nkb, (1.D0, 0.D0), &
               dpsi, npwx)
    CALL zgemm('N', 'N', npw, nbnd_calc*npol, nkb, &
               (1.D0, 0.D0), work(1, 1), npwx, psc(1, 1, 1, 2), nkb, (1.D0, 0.D0), &
               dpsi, npwx)
  ELSE
    CALL zgemm('N', 'N', npw, nbnd_calc, nkb, &
               (1.D0, 0.D0), vkb(1, 1), npwx, ps2(1, 1, 1), nkb, (1.D0, 0.D0), &
               dpsi(1, 1), npwx)
    CALL zgemm('N', 'N', npw, nbnd_calc, nkb, &
               (1.D0, 0.D0), work(1, 1), npwx, ps2(1, 1, 2), nkb, (1.D0, 0.D0), &
               dpsi(1, 1), npwx)
  END IF

  IF (noncolin) THEN
    DEALLOCATE (psc)
    DEALLOCATE (deff_nc)
  ELSE
    DEALLOCATE (ps2)
    DEALLOCATE (deff)
  END IF
  DEALLOCATE (work)

  IF (nkb > 0) THEN
    DEALLOCATE (dvkb1, dvkb)
  END IF
  !
  ! Compute the commutator between the non-local Hubbard potential
  ! and the position operator
  !
  IF (lda_plus_u) CALL commutator_Vhubx_psi(ik, nbnd_calc, vpol, dpsi)
  !
111 CONTINUE
  !
  CALL stop_clock('commutator_Hx_psi')
  RETURN
END SUBROUTINE e_commutator_Hx_psi
