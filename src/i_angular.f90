MODULE i_angular
  IMPLICIT NONE
CONTAINS
  ! ================================================== !
  !... Subroutines for Spin Angular Momentum Operation
  !
  !> Apply Pauli Matrices to wavefunctions
  SUBROUTINE i_Pauli(psi_, s_psi, apol)
    USE kinds, ONLY: DP
    USE i_const, ONLY: zi, hbar
    USE e_wvfct, ONLY: npwx, npol, nbnd, lsda, noncolin, iks
    USE lsda_mod, ONLY: isk
    IMPLICIT NONE
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::s_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::apol
    !
    IF (lsda) THEN
      IF (apol == 3) THEN !> sigma_z
        IF (isk(iks) == 1) THEN
          s_psi(1:npwx, :) = psi_(1:npwx, :)
        ELSE IF (isk(iks) == 2) THEN
          s_psi(1:npwx, :) = -psi_(1:npwx, :)
        END IF
      END IF
    ELSE IF (noncolin) THEN
      SELECT CASE (apol)
      CASE (1) !> sigma_x
        s_psi(1:npwx, :) = psi_(npwx + 1:2*npwx, :)
        s_psi(npwx + 1:2*npwx, :) = psi_(1:npwx, :)
      CASE (2) !> sigma_y
        s_psi(1:npwx, :) = -zi*psi_(npwx + 1:2*npwx, :)
        s_psi(npwx + 1:2*npwx, :) = zi*psi_(1:npwx, :)
      CASE (3) !> sigma_z
        s_psi(1:npwx, :) = psi_(1:npwx, :)
        s_psi(npwx + 1:2*npwx, :) = -psi_(npwx + 1:2*npwx, :)
      END SELECT
    ELSE
      CALL errore("i_Pauli", "spinless calculation (nspin=1) is given", 1)
    END IF
  END SUBROUTINE i_Pauli
  !> Apply Spin operator
  SUBROUTINE i_Spin(psi_, S_psi, apol)
    USE kinds, ONLY: DP
    USE i_const, ONLY: hbar
    USE e_wvfct, ONLY: npwx, npol, nbnd
    IMPLICIT NONE
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::S_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::apol
    CALL i_Pauli(psi_, S_psi, apol)
    S_psi = S_psi*(hbar/2) !< S = (hbar/2)sigma
  END SUBROUTINE i_Spin
  ! ================================================== !
  !... Subroutines for field of Spin-Lattice Interaction (SLI) Operation
  ! Ref. PRL 134, 256303 (2025)
  SUBROUTINE i_SLI(p_mat, SLI)
    USE kinds, ONLY: DP
    USE i_const, ONLY: zi, m_e, hbar
    USE wvfct, ONLY: et
    USE e_wvfct, ONLY: nbnd, iks
    COMPLEX(DP), INTENT(IN)::p_mat(nbnd, nbnd, 3)
    COMPLEX(DP), INTENT(OUT)::SLI(nbnd, nbnd, 3)
    INTEGER::ipol, jpol, kpol, ibnd, jbnd, kbnd
    REAL(DP)::dE_nk, dE_mk
    REAL(DP), PARAMETER::a0 = 1.0_DP
    REAL(DP), PARAMETER::eta = m_e*a0**4/hbar**2
    COMPLEX(DP), PARAMETER::factor = eta/(2*zi*hbar)

    DO kpol = 1, 3
      ipol = MOD(kpol, 3) + 1
      jpol = MOD(kpol + 1, 3) + 1
      DO jbnd = 1, nbnd
        DO kbnd = 1, nbnd
          dE_nk = et(jbnd, iks) - et(kbnd, iks)
          DO ibnd = 1, nbnd
            dE_mk = et(ibnd, iks) - et(kbnd, iks)
            !
            SLI(ibnd, jbnd, kpol) = SLI(ibnd, jbnd, kpol) &
                                    + factor*(dE_nk + dE_mk) &
                                    *(p_mat(ibnd, kbnd, ipol)*p_mat(kbnd, jbnd, jpol) &
                                      - p_mat(ibnd, kbnd, jpol)*p_mat(kbnd, jbnd, ipol))
          END DO
        END DO
      END DO
    END DO
  END SUBROUTINE

  SUBROUTINE i_SLI_diag(p_mat, SLI)
    USE kinds, ONLY: DP
    USE i_const, ONLY: zi, m_e, hbar
    USE wvfct, ONLY: et
    USE e_wvfct, ONLY: nbnd, iks
    COMPLEX(DP), INTENT(IN)::p_mat(nbnd, nbnd, 3)
    REAL(DP), INTENT(OUT)::SLI(nbnd, 3)
    INTEGER::ipol, jpol, kpol, ibnd, kbnd
    REAL(DP)::dE_mk
    REAL(DP), PARAMETER::a0 = 1.0_DP
    REAL(DP), PARAMETER::eta = m_e*a0**4/hbar**2
    COMPLEX(DP), PARAMETER::factor = eta/(2*zi*hbar)

    DO kpol = 1, 3
      ipol = MOD(kpol, 3) + 1
      jpol = MOD(kpol + 1, 3) + 1
      DO kbnd = 1, nbnd
        DO ibnd = 1, nbnd
          dE_mk = (et(ibnd, iks) - et(kbnd, iks))*2
          !
          SLI(ibnd, kpol) = SLI(ibnd, kpol) &
                            + DBLE(factor*(dE_mk) &
                                   *(p_mat(ibnd, kbnd, ipol)*p_mat(kbnd, ibnd, jpol) &
                                     - p_mat(ibnd, kbnd, jpol)*p_mat(kbnd, ibnd, ipol)))
        END DO
      END DO
    END DO
  END SUBROUTINE i_SLI_diag
  ! ================================================== !
  !... Subroutines for Orbital Angular Momentum Operation
  !
  !> Apply OAM Operator (L) (modern theory) \
  !> L_mn = Im{sum_k (v1_mk x v2_kn) / (dE_mk+dE_nk)}
  SUBROUTINE i_L_mod(p_mat1, p_mat2, L_mat)
    USE kinds, ONLY: DP
    USE wvfct, ONLY: et
    USE i_const, ONLY: zi, m_inv
    USE i_var, ONLY: eps_et
    USE e_wvfct, ONLY: nbnd, iks
    IMPLICIT NONE
    COMPLEX(DP), INTENT(IN)::p_mat1(nbnd, nbnd, 3)
    COMPLEX(DP), INTENT(IN)::p_mat2(nbnd, nbnd, 3)
    COMPLEX(DP), INTENT(OUT)::L_mat(nbnd, nbnd, 3)
    INTEGER::ibnd, jbnd, kbnd
    INTEGER::ipol, jpol, kpol
    COMPLEX(DP)::factor
    REAL(DP)::dE_mk, dE_nk, dE_nk_inv, dE_inv_sum
    L_mat = (0.0_DP, 0.0_DP)
    factor = -(zi/2/m_inv)
    DO kpol = 1, 3
      ipol = MOD(kpol, 3) + 1
      jpol = MOD(kpol + 1, 3) + 1
      DO jbnd = 1, nbnd
        DO kbnd = 1, nbnd
          dE_nk = et(jbnd, iks) - et(kbnd, iks)
          IF (ABS(dE_nk) <= eps_et) CYCLE
          dE_nk_inv = 1.D0/dE_nk
          DO ibnd = 1, nbnd
            dE_mk = et(ibnd, iks) - et(kbnd, iks)
            IF (ABS(dE_mk) <= eps_et) CYCLE
            dE_inv_sum = dE_nk_inv + 1.D0/dE_mk
            !
            L_mat(ibnd, jbnd, kpol) = L_mat(ibnd, jbnd, kpol) &
                                      + factor*dE_inv_sum &
                                      *(p_mat1(ibnd, kbnd, ipol)*p_mat2(kbnd, jbnd, jpol) &
                                        - p_mat1(ibnd, kbnd, jpol)*p_mat2(kbnd, jbnd, ipol))
          END DO
        END DO
      END DO
    END DO
  END SUBROUTINE i_L_mod
  SUBROUTINE i_L_mod_diag(p_mat1, p_mat2, L_mat)
    USE kinds, ONLY: DP
    USE wvfct, ONLY: et
    USE i_const, ONLY: zi, m_inv
    USE i_var, ONLY: eps_et
    USE e_wvfct, ONLY: nbnd, iks
    IMPLICIT NONE
    COMPLEX(DP), INTENT(IN)::p_mat1(nbnd, nbnd, 3)
    COMPLEX(DP), INTENT(IN)::p_mat2(nbnd, nbnd, 3)
    REAL(DP), INTENT(OUT)::L_mat(nbnd, 3)
    INTEGER::ibnd, kbnd
    INTEGER::ipol, jpol, kpol
    REAL(DP)::factor, dE_nk
    L_mat = 0.0_DP
    ! zi -> AIMAG
    ! (1/dE_nk+1/dE_nk) = 2/dE_nk
    factor = 1.D0/m_inv
    DO kpol = 1, 3
      ipol = MOD(kpol, 3) + 1
      jpol = MOD(kpol + 1, 3) + 1
      DO ibnd = 1, nbnd
        DO kbnd = 1, nbnd
          dE_nk = et(ibnd, iks) - et(kbnd, iks)
          IF (ABS(dE_nk) <= eps_et) CYCLE
          L_mat(ibnd, kpol) = L_mat(ibnd, kpol) &
                              + AIMAG((p_mat1(ibnd, kbnd, ipol)*p_mat2(kbnd, ibnd, jpol) &
                                       - p_mat1(ibnd, kbnd, jpol)*p_mat2(kbnd, ibnd, ipol))) &
                              *factor/dE_nk
        END DO
      END DO
    END DO
  END SUBROUTINE i_L_mod_diag
  SUBROUTINE i_L_mod_proj_diag(p_mat1, p_mat2, L_mat)
    USE kinds, ONLY: DP
    USE wvfct, ONLY: et
    USE i_const, ONLY: m_inv
    USE i_var, ONLY: eps_et
    USE e_wvfct, ONLY: nbnd, iks
    IMPLICIT NONE
    COMPLEX(DP), INTENT(IN)::p_mat1(nbnd, nbnd, 3)
    COMPLEX(DP), INTENT(IN)::p_mat2(nbnd, nbnd, 3)
    REAL(DP), INTENT(OUT)::L_mat(nbnd, 3)
    INTEGER::ibnd, kbnd
    INTEGER::ipol, jpol, kpol
    REAL(DP)::factor, dE_nk
    L_mat = 0.0_DP
    factor = 1.D0/m_inv
    DO kpol = 1, 3
      ipol = MOD(kpol, 3) + 1
      jpol = MOD(kpol + 1, 3) + 1
      DO ibnd = 1, nbnd
        DO kbnd = 1, nbnd
          dE_nk = et(ibnd, iks) - et(kbnd, iks)
          IF (ABS(dE_nk) <= eps_et) CYCLE
          ! <P_a psi_n|p_i|psi_m><psi_m|p_j|P_b psi_n>
          L_mat(ibnd, kpol) = L_mat(ibnd, kpol) &
                              + AIMAG(CONJG(p_mat1(kbnd, ibnd, ipol)) &
                                      *p_mat2(kbnd, ibnd, jpol) &
                                      - CONJG(p_mat1(kbnd, ibnd, jpol)) &
                                      *p_mat2(kbnd, ibnd, ipol)) &
                              *factor/dE_nk
        END DO
      END DO
    END DO
  END SUBROUTINE i_L_mod_proj_diag
  !> (deprecated: invalid value.)
  !> L_nn = Im <r_a u_nk | (E_nk-H) | r_b u_nk>
  SUBROUTINE i_rHr_mat(Lmat)
    USE kinds, ONLY: DP
    USE fft_types, ONLY: fft_index_to_3d
    USE fft_base, ONLY: dffts
    USE fft_wave, ONLY: wave_g2r, wave_r2g
    USE cell_base, ONLY: at, alat
    USE ions_base, ONLY: tau, amass, nat, ityp, cdmi, ions_cofmass
    USE wvfct, ONLY: et
    USE wavefunctions, ONLY: evc
    USE klist, ONLY: igk_k
    USE i_const, ONLY: zi
    USE e_wvfct, ONLY: nbnd, npw, npwx, npol, noncolin, iks
    USE uspp, ONLY: nkb
    USE becmod, ONLY: allocate_bec_type, deallocate_bec_type, becp
    IMPLICIT NONE
    REAL(DP), INTENT(OUT)::Lmat(nbnd, 3)
    INTEGER::iir, i0, j0, k0, ipol, jpol, kpol, ibnd, ipw
    LOGICAL::offrange
    REAL(DP)::pos_s(dffts%nnr, 3)
    COMPLEX(DP)::evc_r(dffts%nnr, npol)
    COMPLEX(DP)::r_psi_r(dffts%nnr, 3, npol)
    COMPLEX(DP)::r_psi_G(npwx*npol, 1, 3)
    COMPLEX(DP)::Hr_psi(npwx*npol, 1, 3)
    CALL errore('i_rHr_mat', "This subroutine is deprecated.", 1)
    RETURN
    !
    Lmat = 0.0_DP
    CALL allocate_bec_type(nkb, nbnd, becp)
    ! compute r
    CALL ions_cofmass(tau, amass, nat, ityp, cdmi)
    pos_s = 0.0_DP
    DO iir = 1, dffts%nnr
      CALL fft_index_to_3d(iir, dffts, i0, j0, k0, offrange)
      IF (offrange) CYCLE
      DO kpol = 1, 3
        pos_s(iir, kpol) = (REAL(i0 - 1, DP)/REAL(dffts%nr1, DP)*at(kpol, 1) &
                            + REAL(j0 - 1, DP)/REAL(dffts%nr2, DP)*at(kpol, 2) &
                            + REAL(k0 - 1, DP)/REAL(dffts%nr3, DP)*at(kpol, 3) &
                            - cdmi(kpol))*alat !< center of mass
      END DO
    END DO
    DO ibnd = 1, nbnd
      ! compute |u> in r
      CALL wave_g2r(evc(1:npw, ibnd:ibnd), &
                    evc_r(:, 1), dffts, igk=igk_k(:, iks))
      IF (noncolin) &
        CALL wave_g2r(evc(1:npw, ibnd:ibnd), &
                      evc_r(:, 1), dffts, igk=igk_k(:, iks))
      ! compute r|u>
      DO kpol = 1, 3
        DO iir = 1, dffts%nnr
          r_psi_r(iir, kpol, 1) = pos_s(iir, kpol)*evc_r(iir, 1)
          IF (noncolin) THEN
            r_psi_r(iir, kpol, 2) = pos_s(iir, kpol)*evc_r(iir, 2)
          END IF
        END DO
      END DO
      ! compute r|u> in k
      DO kpol = 1, 3
        CALL wave_r2g(r_psi_r(:, 1, 1), r_psi_G(1:npw, 1:1, kpol), dffts, igk=igk_k(:, iks))
        IF (noncolin) &
          CALL wave_r2g(r_psi_r(:, 1, 2), r_psi_G(npwx + 1:npwx + npw, 1:1, kpol), dffts, igk=igk_k(:, iks))
      END DO
      ! compute Hr|u>
      DO kpol = 1, 3
        CALL h_psi(npwx, npw, 1, r_psi_G(:, :, kpol), Hr_psi(:, :, kpol))
      END DO
      DO kpol = 1, 3
        ipol = MOD(kpol, 3) + 1
        jpol = MOD(kpol + 1, 3) + 1
        DO ipw = 1, npw
          ! <u|rr|u> term
          Lmat(ibnd, kpol) = &
            Lmat(ibnd, kpol) + et(ibnd, iks) &
            *AIMAG(CONJG(r_psi_G(ipw, 1, ipol))*r_psi_G(ipw, 1, jpol) &
                   - CONJG(r_psi_G(ipw, 1, jpol))*r_psi_G(ipw, 1, ipol))
          IF (noncolin) THEN
            Lmat(ibnd, kpol) = &
              Lmat(ibnd, kpol) + et(ibnd, iks) &
              *AIMAG(CONJG(r_psi_G(npwx + ipw, 1, ipol))*r_psi_G(npwx + ipw, 1, jpol) &
                     - CONJG(r_psi_G(npwx + ipw, 1, jpol))*r_psi_G(npwx + ipw, 1, ipol))
          END IF
          ! <u|rHr|u> term
          Lmat(ibnd, kpol) = &
            Lmat(ibnd, kpol) - AIMAG(CONJG(r_psi_G(ipw, 1, ipol))*Hr_psi(ipw, 1, jpol) &
                                     - CONJG(r_psi_G(ipw, 1, jpol))*Hr_psi(ipw, 1, ipol))
          IF (noncolin) THEN
            Lmat(ibnd, kpol) = &
              Lmat(ibnd, kpol) - AIMAG(CONJG(r_psi_G(npwx + ipw, 1, ipol))*Hr_psi(npwx + ipw, 1, jpol) &
                                       - CONJG(r_psi_G(npwx + ipw, 1, jpol))*Hr_psi(npwx + ipw, 1, ipol))
          END IF
        END DO
      END DO
    END DO
    CALL deallocate_bec_type(becp)
  END SUBROUTINE i_rHr_mat

  !> L = r x p
  !> Apply L operator with r and p operators
  SUBROUTINE i_rxp_mat(rxp_mat, psi_in)
    USE kinds, ONLY: DP
    USE mp, ONLY: mp_sum
    USE mp_global, ONLY: intra_bgrp_comm
    USE fft_types, ONLY: fft_index_to_3d
    USE fft_base, ONLY: dffts
    USE fft_wave, ONLY: wave_g2r, wave_r2g
    USE klist, ONLY: igk_k
    USE cell_base, ONLY: at, alat
    USE ions_base, ONLY: tau, amass, nat, ityp, cdmi, ions_cofmass
    USE wavefunctions
    USE e_wvfct, ONLY: npw, npwx, npol, nbnd, noncolin, iks
    USE i_ppsi, ONLY: i_compute_ppsi
    IMPLICIT NONE
    COMPLEX(DP), INTENT(OUT)::rxp_mat(nbnd, nbnd, 3)
    COMPLEX(DP), INTENT(IN), OPTIONAL::psi_in(npwx*npol, nbnd)
    INTEGER::iir, i0, j0, k0
    LOGICAL::offrange
    INTEGER::ibnd, ipol, jpol, kpol
    REAL(DP)::pos_s(dffts%nnr, 3)
    COMPLEX(DP)::p_psi(npwx*npol, nbnd, 3)
    COMPLEX(DP)::p_psi_r(dffts%nnr, 3, npol)
    COMPLEX(DP)::rxp_psi_r(dffts%nnr, 3, npol)
    COMPLEX(DP)::rxp_psi_G(npwx*npol, nbnd, 3)
    COMPLEX(DP)::psi(npwx*npol, nbnd)
    !
    ! compute pos_s (r in Cartesian)
    CALL ions_cofmass(tau, amass, nat, ityp, cdmi)
    pos_s = 0.0_DP
    ! cdmi = 0.0_DP
    DO iir = 1, dffts%nnr
      CALL fft_index_to_3d(iir, dffts, i0, j0, k0, offrange)
      IF (offrange) CYCLE
      DO kpol = 1, 3
        pos_s(iir, kpol) = (REAL(i0 - 1, DP)/REAL(dffts%nr1, DP)*at(kpol, 1) &
                            + REAL(j0 - 1, DP)/REAL(dffts%nr2, DP)*at(kpol, 2) &
                            + REAL(k0 - 1, DP)/REAL(dffts%nr3, DP)*at(kpol, 3) &
                            - cdmi(kpol))*alat !< center of mass
      END DO
    END DO
    IF (PRESENT(psi_in)) THEN
      psi = psi_in
    ELSE
      psi = evc
    END IF

    ! p_psi
    DO kpol = 1, 3
      CALL i_compute_ppsi(psi, p_psi(:, :, kpol), kpol)
    END DO

    DO ibnd = 1, nbnd
      DO kpol = 1, 3
        ! p_psi_r
        CALL wave_g2r(p_psi(1:npw, ibnd:ibnd, kpol), &
                      p_psi_r(:, kpol, 1), dffts, igk=igk_k(:, iks))
        IF (noncolin) &
          CALL wave_g2r(p_psi(npwx + 1:npwx + npw, ibnd:ibnd, kpol), &
                        p_psi_r(:, kpol, 2), dffts, igk=igk_k(:, iks))
      END DO

      ! r x p
      DO kpol = 1, 3
        ipol = MOD(kpol, 3) + 1
        jpol = MOD(kpol + 1, 3) + 1
        !
        DO iir = 1, dffts%nnr
          rxp_psi_r(iir, kpol, 1) = pos_s(iir, ipol)*p_psi_r(iir, jpol, 1) - &
                                    pos_s(iir, jpol)*p_psi_r(iir, ipol, 1)
          IF (noncolin) THEN
            rxp_psi_r(iir, kpol, 2) = pos_s(iir, ipol)*p_psi_r(iir, jpol, 2) - &
                                      pos_s(iir, jpol)*p_psi_r(iir, ipol, 2)
          END IF
        END DO
        !
        CALL wave_r2g(rxp_psi_r(:, kpol, 1), rxp_psi_G(1:npw, ibnd:ibnd, kpol), &
                      dffts, igk=igk_k(:, iks))
        IF (noncolin) &
          CALL wave_r2g(rxp_psi_r(:, kpol, 2), &
                        rxp_psi_G(npwx + 1:npwx + npw, ibnd:ibnd, kpol), &
                        dffts, igk=igk_k(:, iks))
        !
      END DO
    END DO
    rxp_mat = (0.0_DP, 0.0_DP)
    DO kpol = 1, 3
      CALL i_observ_G(psi, rxp_psi_G(:, :, kpol), rxp_mat(:, :, kpol))
    END DO
    CALL mp_sum(rxp_mat, intra_bgrp_comm)
  END SUBROUTINE i_rxp_mat
END MODULE i_angular
