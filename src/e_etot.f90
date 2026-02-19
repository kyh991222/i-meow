!> Call i_Eext_calc before calling this subroutine
SUBROUTINE e_etot()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm, inter_pool_comm
  USE control_flags, ONLY: gamma_only
  USE wvfct, ONLY: npw, nbnd, &
                   iks => current_k, eigen => et, wg
  USE klist, ONLY: nks, ngk, igk_k, xk, nkstot
  USE gvect, ONLY: g, gg, ngm, gcutm, gstart
  USE fft_base, ONLY: dfftp
  USE cell_base, ONLY: omega, alat, at, bg
  USE ions_base, ONLY: nat, nsp, ityp, zv, tau
  !
  USE lsda_mod, ONLY: isk, current_spin, lsda
  USE becmod, ONLY: becp, allocate_bec_type, deallocate_bec_type
  USE uspp, ONLY: nkb, vkb
  USE uspp_init, ONLY: init_us_2
  USE paw_variables, ONLY: okpaw, ddd_paw
  !
  USE scf, ONLY: v, rho
  USE vlocal, ONLY: strf
  USE extfield, ONLY: etotefield
  USE ener, ONLY: etot, eband, deband, ehart, etxc, ewld, epaw
  USE i_const, ONLY: ZERO_DCMPLX
  USE e_wvfct, ONLY: e_evc
  USE e_scf, ONLY: e_charge
  IMPLICIT NONE
  REAL(DP), EXTERNAL::ewald
  INTEGER::ibnd
  !
  eband = 0.0_DP
  CALL allocate_bec_type(nkb, nbnd, becp, intra_bgrp_comm)
  DO iks = 1, nks
    npw = ngk(iks)
    current_spin = isk(iks)

    ! ... Kinetic energy
    CALL init_us_2(npw, igk_k(1, iks), xk(:, iks), vkb)
    CALL i_g2kin(vkb)

    ! ... eigenvalue energy

    DO ibnd = 1, nbnd
      CALL e_compute_eigen(e_evc(:, ibnd, iks), eigen(ibnd, iks))
    END DO
  END DO
  CALL deallocate_bec_type(becp)
  DO iks = 1, nks
    DO ibnd = 1, nbnd
      eband = eband + eigen(ibnd, iks)*wg(ibnd, iks)
    END DO
  END DO
  CALL poolrecover(eigen, nbnd, nkstot, nks)
  CALL mp_sum(eband, inter_pool_comm)
  deband = delta_e()

  ! ... ewald energy
  ewld = ewald(alat, nat, nsp, ityp, zv, at, bg, tau, &
               omega, g, gg, ngm, gcutm, gstart, gamma_only, strf)

  ! ... total energy
  etot = eband + etxc + ewld + ehart + deband + etotefield
  IF (okpaw) etot = etot + epaw
  !
  RETURN
CONTAINS
  !> Ref. PW/src/electrons.f90
  FUNCTION delta_e()
    ! This function computes delta_e, where:
    !
    ! ... delta_e =  - \int rho%of_r(r)  v%of_r(r)
    !                - \sum becsum       D1_Hxc     [for PAW]
    USE noncollin_module, ONLY: nspin_mag
    INTEGER::ir
    REAL(DP)::delta_e
    delta_e = 0.0_DP
    !
    IF (lsda) THEN
      DO ir = 1, dfftp%nnr
        delta_e = delta_e - (rho%of_r(ir, 1) + rho%of_r(ir, 2))*v%of_r(ir, 1) &  ! up
                  - (rho%of_r(ir, 1) - rho%of_r(ir, 2))*v%of_r(ir, 2)    ! dw
      END DO
      delta_e = 0.5_DP*delta_e
    ELSE
      delta_e = -SUM(rho%of_r(:, 1:nspin_mag)*v%of_r(:, 1:nspin_mag))
    END IF
    delta_e = omega*delta_e/(dfftp%nr1*dfftp%nr2*dfftp%nr3)
    CALL mp_sum(delta_e, intra_bgrp_comm)
    !
    !
    IF (okpaw) delta_e = delta_e - SUM(ddd_paw(:, :, :)*rho%bec(:, :, :))
    RETURN
  END FUNCTION
END SUBROUTINE e_etot

SUBROUTINE e_compute_eigen(psi_nk, eigen)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_bands, ONLY: intra_bgrp_comm
  USE e_wvfct, ONLY: npwx, npw, npol, noncolin
  USE uspp, ONLY: okvan
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi_nk(npwx*npol)
  REAL(DP), INTENT(OUT)::eigen
  INTEGER::ipw
  REAL(DP)::h_sum, s_sum
  COMPLEX(DP)::H_evc(npwx*npol), S_evc(npwx*npol)
  !
  CALL e_hs_1psi(psi_nk, H_evc, S_evc)
  h_sum = 0.0_DP
  s_sum = 0.0_DP
  DO ipw = 1, npw
    h_sum = h_sum + DBLE(CONJG(psi_nk(ipw))*H_evc(ipw))
    IF (okvan) THEN
      s_sum = s_sum + DBLE(CONJG(psi_nk(ipw))*S_evc(ipw))
    END IF

    IF (noncolin) THEN
      h_sum = h_sum + DBLE(CONJG(psi_nk(npwx + ipw))*H_evc(npwx + ipw))
      IF (okvan) THEN
        s_sum = s_sum + DBLE(CONJG(psi_nk(npwx + ipw))*S_evc(npwx + ipw))
      END IF
    END IF
  END DO

  CALL mp_sum(h_sum, intra_bgrp_comm)
  IF (okvan) THEN
    CALL mp_sum(s_sum, intra_bgrp_comm)
    eigen = h_sum/s_sum
  ELSE
    eigen = h_sum
  END IF
END SUBROUTINE e_compute_eigen
