! Copyright (C) 2002-2023 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------
SUBROUTINE e_force_hub(forceh)
  !----------------------------------------------------------------------
  !! This routine computes the Hubbard contribution to the force. It gives
  !! as output the product:
  !! $$ \frac{dE_\text{hub}}{dn_{ij}^\alpha}\cdot\frac{dn_{ij}^\alpha}
  !! {du}(\alpha,\text{ipol}) \ ,$$
  !! which is the force acting on the atom at \(\text{tau_alpha}\)
  !! (in the unit cell) along the direction \(\text{ipol}\).
  !!  Note: DFT+U+V force does not support OpenMP.
  !
  USE kinds, ONLY: DP
  USE ions_base, ONLY: nat, ntyp => nsp, ityp
  USE cell_base, ONLY: at, bg
  USE ldaU, ONLY: hubbard_lmax, hubbard_l, Hubbard_projectors, &
                  nwfcU, wfcU, is_hubbard, lda_plus_u_kind, &
                  offsetU, is_hubbard_back, ldim_back, ldmx_b, &
                  ldmx_tot, nsg, v_nsg, max_num_neighbors, &
                  ldim_u, Hubbard_V, at_sc, neighood, Hubbard_J
  USE basis, ONLY: natomwfc, wfcatom, swfcatom
  USE symme, ONLY: symvector
  USE wvfct, ONLY: nbnd, npwx
  USE control_flags, ONLY: gamma_only, offload_type
  USE lsda_mod, ONLY: lsda, nspin, current_spin, isk
  USE scf, ONLY: v
  USE becmod, ONLY: bec_type, becp, calbec, allocate_bec_type_acc, &
                    deallocate_bec_type_acc
  USE uspp, ONLY: nkb, vkb, ofsbeta
  USE uspp_param, ONLY: nh
  USE wavefunctions, ONLY: evc
  USE klist, ONLY: nks, xk, ngk, igk_k
  USE io_files, ONLY: nwordwfc, iunwfc
  USE buffers, ONLY: get_buffer
  USE mp_bands, ONLY: use_bgrp_in_hpsi
  USE noncollin_module, ONLY: noncolin, npol
  USE force_mod, ONLY: eigenval, eigenvect, overlap_inv
  USE uspp_init, ONLY: init_us_2
  USE mp_bands, ONLY: intra_bgrp_comm
  USE constants, ONLY: eps16
  USE mp_pools, ONLY: inter_pool_comm, intra_pool_comm, me_pool, &
                      nproc_pool
  USE mp, ONLY: mp_sum, mp_size
  USE mp_bands, ONLY: intra_bgrp_comm
  !
  USE e_wvfct, ONLY: e_evc
  IMPLICIT NONE
  !
  REAL(DP) :: forceh(3, nat)
  !! the Hubbard forces
  !
  ! ... local variables
  !
  TYPE(bec_type) :: proj   ! proj(nwfcU,nbnd)
  COMPLEX(DP), ALLOCATABLE :: spsi(:, :)
  REAL(DP), ALLOCATABLE :: dns(:, :, :, :), dnsb(:, :, :, :)
  COMPLEX(DP), ALLOCATABLE ::  dns_nc(:, :, :, :)
  COMPLEX(DP), ALLOCATABLE ::  dnsg(:, :, :, :, :)
  ! dns(ldim,ldim,nspin,nat) ! the derivative of the atomic occupations
  INTEGER :: npw, alpha, na, nt, is, is2, m1, m2, ipol, ldim, ik, ijkb0
  INTEGER :: na1, na2, equiv_na2, nt1, nt2, ldim1, ldim2, viz
  INTEGER :: nb_s, nb_e, mykey, ldimb, ierr
  LOGICAL :: lhubb
  LOGICAL :: save_flag
  INTEGER, EXTERNAL :: find_viz
  !
  !
  CALL start_clock_gpu('force_hub')
  !
  !$acc data  present(vkb) copyin(wfcU) present_or_create(evc)
  save_flag = use_bgrp_in_hpsi; use_bgrp_in_hpsi = .FALSE.
  !
  IF (.NOT. ((Hubbard_projectors == "atomic") .OR. (Hubbard_projectors == "ortho-atomic"))) &
    CALL errore("force_hub", &
                " forces for this Hubbard_projectors type not implemented", 1)
  !
  IF (ANY(Hubbard_J(:, :) > eps16)) CALL errore("force_hub", &
                                                " forces in the DFT+U+J scheme are not implemented", 1)
  !
  IF (lda_plus_u_kind == 0) THEN
    ! ... DFT+U
    lhubb = .FALSE.
    ldim = 2*Hubbard_lmax + 1
    IF (noncolin) THEN
      ALLOCATE (dns_nc(ldim, ldim, nspin, nat))
    ELSE
      ALLOCATE (dns(ldim, ldim, nspin, nat))
    END IF
    DO nt = 1, ntyp
      IF (is_hubbard_back(nt)) lhubb = .TRUE.
    END DO

    IF (lhubb) THEN
      IF (noncolin) CALL errore("force_hub", "Noncollinear and background are not supported", 1)
      ldimb = ldmx_b
      ALLOCATE (dnsb(ldimb, ldimb, nspin, nat))
    END IF
  ELSEIF (lda_plus_u_kind == 2) THEN
    ! ... DFT+U+V
    ldim = ldmx_tot
    ALLOCATE (dnsg(ldim, ldim, max_num_neighbors, nat, nspin))
  END IF
  !
  ALLOCATE (spsi(npwx*npol, nbnd))
  !$acc enter data create(spsi)
  ALLOCATE (wfcatom(npwx*npol, natomwfc))
  IF (Hubbard_projectors == "ortho-atomic") THEN
    ALLOCATE (swfcatom(npwx*npol, natomwfc))
    ALLOCATE (eigenval(natomwfc))
    ALLOCATE (eigenvect(natomwfc, natomwfc))
    ALLOCATE (overlap_inv(natomwfc, natomwfc))
  END IF
  !
  IF (noncolin) THEN
    ALLOCATE (proj%k(nwfcU, nbnd), STAT=ierr)
    IF (ierr /= 0) &
      CALL errore(' allocate_bec_type_acc ', ' cannot allocate proj%k ', ABS(ierr))
    proj%k(:, :) = (0.0D0, 0.0D0)
    !$acc enter data copyin(proj)
    !$acc enter data copyin(proj%k)
  ELSE
    CALL allocate_bec_type_acc(nwfcU, nbnd, proj)
  END IF
  !
  ! ... poor-man parallelization over bands:
  !      - if nproc_pool=1 : nb_s=1, nb_e=nbnd, mykey=0;
  !      - if nproc_pool<=nbnd: each processor calculates band nb_s to nb_e; mykey=0;
  !      - if nproc_pool>nbnd :each processor takes care of band na_s=nb_e;
  !        mykey labels how many times each band appears (mykey=0 first time etc.)
  !
  CALL block_distribute(nbnd, me_pool, nproc_pool, nb_s, nb_e, mykey)
  !
  forceh(:, :) = 0.D0
  !
  ! ... we start a loop on k-points
  !
  DO ik = 1, nks
    !
    IF (lsda) current_spin = isk(ik)
    npw = ngk(ik)
    !
    !> I-MEOW CHANGED
    evc(:, :) = e_evc(:, :, ik)
    ! IF (nks > 1) CALL get_buffer( evc, nwordwfc, iunwfc, ik )
    !$acc update device(evc)
    !
    CALL init_us_2(npw, igk_k(1, ik), xk(1, ik), vkb, .TRUE.)
    ! ... FIXME this update is needed for ortho-atomic case
    !$acc update self(vkb)
    ! ... Compute spsi = S * psi
    CALL allocate_bec_type_acc(nkb, nbnd, becp)
    CALL calbec(offload_type, npw, vkb, evc, becp)
    !$acc host_data use_device(spsi, evc)
    CALL s_psi_acc(npwx, npw, nbnd, evc, spsi)
    !$acc end host_data
    CALL deallocate_bec_type_acc(becp)
    !
    ! ... Set up various quantities, in particular wfcU which
    ! ... contains Hubbard-U (ortho-)atomic wavefunctions (without ultrasoft S)
    CALL orthoUwfc_k(ik, .TRUE.)
    !$acc update device(wfcU)
    !
    ! ... proj=<wfcU|S|evc>
    IF (noncolin) THEN
      !$acc host_data use_device(wfcU, spsi, proj%k)
      CALL MYZGEMM('C', 'N', nwfcU, nbnd, npwx*npol, (1.0_DP, 0.0_DP), wfcU, &
                   npwx*npol, spsi, npwx*npol, (0.0_DP, 0.0_DP), proj%k, nwfcU)
      !$acc end host_data
      !Workaround: mp_sum does not like proj%k on device for obscure reasons
      !$acc update self(proj%k)
      CALL mp_sum(proj%k(:, 1:nbnd), intra_bgrp_comm)
      !$acc update device(proj%k)
    ELSE
      CALL calbec(offload_type, npw, wfcU, spsi, proj)
    END IF
    !
    IF (gamma_only) THEN
      !$acc update self(proj%r)
    ELSE
      !$acc update self(proj%k)
    END IF
    !
    !$acc data copyin(wfcatom,overlap_inv)
    !
    ! ... now we need the first derivative of proj with respect to tau(alpha,ipol)
    !
    DO alpha = 1, nat  ! forces are calculated by displacing atom alpha ...
      !
      ijkb0 = ofsbeta(alpha) ! positions of beta functions for atom alpha
      !
      IF (lda_plus_u_kind == 0) THEN
        !
        DO ipol = 1, 3  ! forces are calculated for coordinate ipol ...
          !
          IF (noncolin) THEN
            CALL dndtau_k_nc(ldim, proj%k, spsi, alpha, ijkb0, ipol, ik, &
                             nb_s, nb_e, mykey, 1, dns_nc)
            DO na = 1, nat
              nt = ityp(na)
              IF (is_hubbard(nt)) THEN
                DO is = 1, npol
                  DO is2 = 1, npol
                    DO m2 = 1, 2*Hubbard_l(nt) + 1
                      DO m1 = 1, 2*Hubbard_l(nt) + 1
                        forceh(ipol, alpha) = forceh(ipol, alpha) - &
                                              DBLE(v%ns_nc(m2, m1, npol*(is - 1) + is2, na)* &
                                                   dns_nc(m1, m2, npol*(is2 - 1) + is, na))
                      END DO
                    END DO
                  END DO
                END DO
              END IF
            END DO
          ELSE
            IF (gamma_only) THEN
              CALL dndtau_gamma(ldim, proj%r, spsi, alpha, ijkb0, ipol, ik, &
                                nb_s, nb_e, mykey, 1, dns)
            ELSE
              CALL dndtau_k(ldim, proj%k, spsi, alpha, ijkb0, ipol, ik, &
                            nb_s, nb_e, mykey, 1, dns)
            END IF
            DO na = 1, nat
              nt = ityp(na)
              IF (is_hubbard(nt)) THEN
                DO is = 1, nspin
                  DO m2 = 1, 2*Hubbard_l(nt) + 1
                    DO m1 = 1, 2*Hubbard_l(nt) + 1
                      forceh(ipol, alpha) = forceh(ipol, alpha) - &
                                            v%ns(m2, m1, is, na)*dns(m1, m2, is, na)
                    END DO
                  END DO
                END DO
              END IF
            END DO
          END IF
          !
          IF (lhubb) THEN
            IF (gamma_only) THEN
              CALL dndtau_gamma(ldimb, proj%r, spsi, alpha, ijkb0, ipol, ik, &
                                nb_s, nb_e, mykey, 2, dnsb)
            ELSE
              CALL dndtau_k(ldimb, proj%k, spsi, alpha, ijkb0, ipol, ik, &
                            nb_s, nb_e, mykey, 2, dnsb)
            END IF
            !
            DO na = 1, nat
              nt = ityp(na)
              IF (is_hubbard_back(nt)) THEN
                DO is = 1, nspin
                  DO m2 = 1, ldim_back(nt)
                    DO m1 = 1, ldim_back(nt)
                      forceh(ipol, alpha) = forceh(ipol, alpha) - &
                                            v%nsb(m2, m1, is, na)*dnsb(m1, m2, is, na)
                    END DO
                  END DO
                END DO
              END IF
            END DO
          END IF
        END DO ! ipol
        !
      ELSEIF (lda_plus_u_kind == 2) THEN
        !
        DO ipol = 1, 3  ! forces are calculated for coordinate ipol ...
          !
          IF (noncolin) THEN
            CALL dngdtau_k_nc(ldim, proj%k, spsi, alpha, ijkb0, ipol, ik, &
                              nb_s, nb_e, mykey, dnsg)
            DO is = 1, npol
              DO is2 = 1, npol
                DO na1 = 1, nat
                  nt1 = ityp(na1)
                  IF (is_hubbard(nt1)) THEN
                    ldim1 = ldim_u(nt1)
                    DO viz = 1, neighood(na1)%num_neigh
                      na2 = neighood(na1)%neigh(viz)
                      equiv_na2 = at_sc(na2)%at
                      nt2 = ityp(equiv_na2)
                      ldim2 = ldim_u(nt2)
                      IF (Hubbard_V(na1, na2, 1) /= 0.D0) THEN
                        DO m1 = 1, ldim1
                          DO m2 = 1, ldim2
                            forceh(ipol, alpha) = forceh(ipol, alpha) &
                                                  - DBLE((v_nsg(m2, m1, viz, na1, npol*(is - 1) + is2)) &
                                                         *(dnsg(m2, m1, viz, na1, npol*(is - 1) + is2)))
                          END DO
                        END DO
                      END IF
                    END DO ! viz
                  END IF
                END DO ! na1
              END DO
            END DO ! is
          ELSE
            IF (gamma_only) THEN
              CALL dngdtau_gamma(ldim, proj%r, spsi, alpha, ijkb0, ipol, ik, &
                                 nb_s, nb_e, mykey, dnsg)
            ELSE
              CALL dngdtau_k(ldim, proj%k, spsi, alpha, ijkb0, ipol, ik, &
                             nb_s, nb_e, mykey, dnsg)
            END IF
            !
            DO is = 1, nspin
              DO na1 = 1, nat
                nt1 = ityp(na1)
                IF (is_hubbard(nt1)) THEN
                  ldim1 = ldim_u(nt1)
                  DO viz = 1, neighood(na1)%num_neigh
                    na2 = neighood(na1)%neigh(viz)
                    equiv_na2 = at_sc(na2)%at
                    nt2 = ityp(equiv_na2)
                    ldim2 = ldim_u(nt2)
                    IF (Hubbard_V(na1, na2, 1) /= 0.D0 .OR. &
                        Hubbard_V(na1, na2, 2) /= 0.D0 .OR. &
                        Hubbard_V(na1, na2, 3) /= 0.D0 .OR. &
                        Hubbard_V(na1, na2, 4) /= 0.D0) THEN
                      DO m1 = 1, ldim1
                        DO m2 = 1, ldim2
                          forceh(ipol, alpha) = forceh(ipol, alpha) &
                                                - DBLE(v_nsg(m2, m1, viz, na1, is)*dnsg(m2, m1, viz, na1, is))
                        END DO
                      END DO
                    END IF
                  END DO ! viz
                END IF
              END DO ! na1
            END DO ! is
          END IF
          !
        END DO ! ipol
        !
      END IF
      !
    END DO ! alpha
    !
    !$acc end data
    !
  END DO ! ik
  !
  CALL mp_sum(forceh, inter_pool_comm)
  !
  CALL deallocate_bec_type_acc(proj)
  !
  IF (lda_plus_u_kind == 0) THEN
    IF (noncolin) THEN
      DEALLOCATE (dns_nc)
    ELSE
      DEALLOCATE (dns)
    END IF
    IF (ALLOCATED(dnsb)) DEALLOCATE (dnsb)
  ELSEIF (lda_plus_u_kind == 2) THEN
    DEALLOCATE (dnsg)
  END IF
  !
  !$acc end data
  !$acc exit data delete(spsi) finalize
  !
  DEALLOCATE (spsi)
  DEALLOCATE (wfcatom)
  IF (Hubbard_projectors == "ortho-atomic") THEN
    DEALLOCATE (swfcatom)
    DEALLOCATE (eigenval)
    DEALLOCATE (eigenvect)
    DEALLOCATE (overlap_inv)
  END IF
  !
  IF (nspin == 1) forceh(:, :) = 2.D0*forceh(:, :)
  !
  ! symmetrize
  !
  CALL symvector(nat, forceh)
  !
#if defined(__DEBUG)
  WRITE (66, '("Hubbard contribution Begin")')
  WRITE (66, '(3f12.6)') forceh(:, :)
  WRITE (66, '("Hubbard contribution End")')
#endif
  use_bgrp_in_hpsi = save_flag
  !
  CALL stop_clock_gpu('force_hub')
  !
  RETURN
  !
END SUBROUTINE e_force_hub
