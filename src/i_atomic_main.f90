MODULE i_atomic
  USE constants, ONLY: DP
  USE klist, ONLY: nkstot
  USE wvfct, ONLY: nbnd
  USE basis, ONLY: natomwfc
  USE ions_base, ONLY: nat
  USE noncollin_module, ONLY: lspinorb
  USE projections, ONLY: wfc_label, proj
  IMPLICIT NONE
  LOGICAL, PRIVATE::latom_orbital = .FALSE.
  !< requires atomic orbital calculation
  LOGICAL::lwrite_atomic = .FALSE.
  !< write atomic orbital coefficients
  LOGICAL::latomic_oam_nk = .FALSE.
  !< write atomic orbital angular momentum and spin angular momentum for each k-point
  LOGICAL::latomic_rxp_nk = .FALSE.
  !< write five real-space OAM decompositions for each band and k-point
  LOGICAL::latomic_oam_site = .FALSE.
  !< write occupied atomic orbital angular momentum resolved by atomic site
  LOGICAL::latomic_delta_lq = .FALSE.
  !< write the q_h-free quantum correction to atomic L_z
  LOGICAL::latomic_oam_tot = .FALSE.
  !< write total sum of atomic orbital angular momentum and spin angular momentum
  CHARACTER(len=4)::atomic_oam_basis = 'cart'
  !< 'cart' or 'mlms'

  LOGICAL::atomic_lc_enabled = .FALSE.
  INTEGER::atomic_lc_nin = 0, atomic_lc_nout = 0
  COMPLEX(DP), ALLOCATABLE::atomic_lc_coeff(:, :)

  COMPLEX(DP), ALLOCATABLE :: wfcatom(:, :, :)
  COMPLEX(DP), ALLOCATABLE::proj0(:, :)
  INTEGER, ALLOCATABLE::unit(:)
  INTEGER::am_unit(16)
  REAL(DP), ALLOCATABLE::OAM_nk(:, :, :), SAM_nk(:, :, :), JAM_nk(:, :, :)
  REAL(DP), ALLOCATABLE::OAM_site(:, :)
  REAL(DP), ALLOCATABLE::OAM_nk_site(:, :, :, :), SAM_nk_site(:, :, :, :)
  REAL(DP), ALLOCATABLE::delta_LQ_z(:, :)
  REAL(DP), ALLOCATABLE::rxp_nk(:, :, :), rxp_intrinsic_nk(:, :, :), &
                          rxp_rc_nk(:, :, :), rxp_rc_operator_nk(:, :, :), &
                          rxp_rc_alpha_diag_nk(:, :, :), &
                          rxp_prj_cross_nk(:, :, :), &
                          rxp_prj_diag_nk(:, :, :), rxp_prj_offdiag_nk(:, :, :)
  REAL(DP)::OAM_tot(3), SAM_tot(3), JAM_tot(3)
  ! TYPE(wfc_label), ALLOCATABLE::nlmchi_mlms(:)
CONTAINS
  SUBROUTINE i_atomic_set_orbital_lc(coefficients)
    COMPLEX(DP), INTENT(IN)::coefficients(:, :)
    INTEGER::irow
    REAL(DP)::norm

    atomic_lc_nin = SIZE(coefficients, 1)
    atomic_lc_nout = SIZE(coefficients, 2)
    IF (ALLOCATED(atomic_lc_coeff)) DEALLOCATE (atomic_lc_coeff)
    ALLOCATE (atomic_lc_coeff(atomic_lc_nout, atomic_lc_nin))
    DO irow = 1, atomic_lc_nout
      norm = SQRT(SUM(ABS(coefficients(:, irow))**2))
      atomic_lc_coeff(irow, :) = coefficients(:, irow)/norm
    END DO
    atomic_lc_enabled = .TRUE.
  END SUBROUTINE i_atomic_set_orbital_lc

  SUBROUTINE i_atomic_print_clock()
    USE io_global, ONLY: stdout
    WRITE (stdout, '(/5x,"Called by i_atomic:")')
    CALL print_clock('i_atomic_init')
    CALL print_clock('i_atomic_calc')
    CALL print_clock('i_atomic_basis_convert')
    CALL print_clock('i_atomic_angular')
    CALL print_clock('i_atomic_rxp')
  END SUBROUTINE i_atomic_print_clock

  SUBROUTINE i_atomic_init()
    USE io_global, ONLY: ionode_id, stdout
    USE mp_global, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE klist, ONLY: nks
    USE wvfct, ONLY: npwx
    USE noncollin_module, ONLY: npol
    USE projections, ONLY: nlmchi
    USE e_atomic, ONLY: e_atomic_init, e_atomic_calc, e_atomic_fin
    INTEGER::ik, na, l, istart, iend, nblock, expected
    INTEGER, PARAMETER::num_spin = 2
    CHARACTER(len=2)::els
    INTEGER, EXTERNAL::find_free_unit
    CALL mp_bcast(lwrite_atomic, ionode_id, intra_image_comm)
    CALL mp_bcast(atomic_lc_enabled, ionode_id, intra_image_comm)
    IF (atomic_lc_enabled) THEN
      CALL mp_bcast(atomic_lc_nin, ionode_id, intra_image_comm)
      CALL mp_bcast(atomic_lc_nout, ionode_id, intra_image_comm)
      IF (.NOT. ALLOCATED(atomic_lc_coeff)) THEN
        ALLOCATE (atomic_lc_coeff(atomic_lc_nout, atomic_lc_nin))
      END IF
      CALL mp_bcast(atomic_lc_coeff, ionode_id, intra_image_comm)
      lwrite_atomic = .TRUE.
      WRITE (stdout, '(5X,A,I0,A,I0,A)') '- custom atomic orbitals: ', &
        atomic_lc_nout, ' normalized combinations of ', atomic_lc_nin, &
        ' QE atomic orbitals'
    END IF
    CALL mp_bcast(latomic_oam_nk, ionode_id, intra_image_comm)
    CALL mp_bcast(latomic_rxp_nk, ionode_id, intra_image_comm)
    CALL mp_bcast(latomic_oam_site, ionode_id, intra_image_comm)
    CALL mp_bcast(latomic_delta_lq, ionode_id, intra_image_comm)
    CALL mp_bcast(latomic_oam_tot, ionode_id, intra_image_comm)
    CALL mp_bcast(atomic_oam_basis, ionode_id, intra_image_comm)

    IF (latomic_oam_nk) latomic_oam_tot = .TRUE.
    latom_orbital = lwrite_atomic .OR. latomic_oam_tot .OR. &
                    latomic_oam_site .OR. latomic_delta_lq .OR. latomic_rxp_nk
    IF (.NOT. latom_orbital) RETURN

    WRITE (stdout, "(5X,A)") "Atomic-projected Angular Momentum"
    IF (lspinorb) THEN
      WRITE (stdout, "(5X,A)") "- basis conversion: (j,m_j) to "//TRIM(atomic_oam_basis)
    ELSE
      WRITE (stdout, "(5X,A)") "- basis conversion: QE real harmonics to "//TRIM(atomic_oam_basis)
    END IF

    CALL start_clock('i_atomic_init')
    CALL start_clock('e_atomic')

    CALL e_atomic_init
    IF (atomic_lc_enabled) THEN
      DEALLOCATE (proj)
      ALLOCATE (proj(atomic_lc_nout, nbnd, nkstot))
    END IF
    ALLOCATE (wfcatom(npwx*npol, natomwfc, nks))
    DO ik = 1, nks
      CALL e_atomic_calc(ik, wfcatom(:, :, ik))
    END DO
    CALL e_atomic_fin()
    CALL stop_clock('e_atomic')

    ! check nlmchi
    istart = 1
    IF (lspinorb) THEN
    DO WHILE (istart <= natomwfc)
      na = nlmchi(istart)%na
      l = nlmchi(istart)%l
      els = nlmchi(istart)%els
      iend = istart
      DO WHILE (iend < natomwfc)
        IF (nlmchi(iend + 1)%na /= na) EXIT
        IF (nlmchi(iend + 1)%l /= l) EXIT
        IF (nlmchi(iend + 1)%els /= els) EXIT
        iend = iend + 1
      END DO
      nblock = iend - istart + 1
      expected = num_spin*(2*l + 1)
      IF (nblock /= expected) THEN
        CALL errore('i_atomic_mlms', &
                    'incomplete j manifold for j,m_j to m_l,m_s transformation', &
                    nblock)
      END IF
      IF (nlmchi(istart)%jj < nlmchi(iend)%jj) THEN
        CALL errore('i_atomic_mlms', &
                    'nlmchi is not sorted by jj', &
                    nlmchi(istart)%jj)
      END IF

      istart = iend + 1
    END DO
    END IF

    ALLOCATE (proj0(natomwfc, nbnd))

    IF (lwrite_atomic) CALL i_write_atomic_init()
    IF (latomic_oam_site) THEN
      am_unit(6) = find_free_unit()
      OPEN (am_unit(6), file='atomic_oam_site.dat')
      WRITE (am_unit(6), 1528)
      ALLOCATE (OAM_site(3, nat))
      OAM_site = 0.0_DP
      am_unit(7) = find_free_unit()
      OPEN (am_unit(7), file='atomic_oam_nk_site.dat')
      WRITE (am_unit(7), 1529)
      am_unit(8) = find_free_unit()
      OPEN (am_unit(8), file='atomic_spin_nk_site.dat')
      WRITE (am_unit(8), 1530)
      ALLOCATE (OAM_nk_site(3, nat, nbnd, nkstot), SAM_nk_site(3, nat, nbnd, nkstot))
      OAM_nk_site = 0.0_DP
      SAM_nk_site = 0.0_DP
    END IF
    IF (latomic_rxp_nk) THEN
      CALL i_atomic_rxp_init()
    END IF
    IF (latomic_delta_lq) THEN
      am_unit(5) = find_free_unit()
      OPEN (am_unit(5), file='atomic_delta_lqrot_z.dat')
      WRITE (am_unit(5), 1527)
      ALLOCATE (delta_LQ_z(nbnd, nkstot))
      delta_LQ_z = 0.0_DP
    END IF
    IF (latomic_oam_tot) THEN
      am_unit(4) = find_free_unit()
      OPEN (am_unit(4), file='atomic_am_tot.dat')
      WRITE (am_unit(4), '("# (idx,) OAM_xyz, SAM_xyz (, JAM_xyz) [hbar]")')
      OAM_tot = 0.0_DP
      SAM_tot = 0.0_DP
      IF (lspinorb) JAM_tot = 0.0_DP

      IF (latomic_oam_nk) THEN
        am_unit(1) = find_free_unit()
        OPEN (am_unit(1), file='atomic_oam.dat')
        WRITE (am_unit(1), 1526)
        ALLOCATE (OAM_nk(3, nbnd, nkstot))
        OAM_nk = 0.0_DP

        am_unit(2) = find_free_unit()
        OPEN (am_unit(2), file='atomic_sam.dat')
        WRITE (am_unit(2), 1526)
        ALLOCATE (SAM_nk(3, nbnd, nkstot))
        SAM_nk = 0.0_DP

        ! IMPORTANT: lspinorb is assigned after read_xml
        IF (lspinorb) THEN
          am_unit(3) = find_free_unit()
          OPEN (am_unit(3), file='atomic_jam.dat')
          WRITE (am_unit(3), 1526)
          ALLOCATE (JAM_nk(3, nbnd, nkstot))
          JAM_nk = 0.0_DP
        END IF
      END IF
    END IF
    CALL stop_clock('i_atomic_init')
1526 FORMAT("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")
1527 FORMAT("# q_h=2*pi/c: (idx,) ik, ibnd, delta_LQrot_z")
1528 FORMAT("# (idx,) iatom, OAM_x, OAM_y, OAM_z, OAM_r [hbar], OAM_theta, OAM_phi [deg]")
1529 FORMAT("# (idx,) ik, ibnd, iatom, OAM_x, OAM_y, OAM_z, OAM_r [hbar], OAM_theta, OAM_phi [deg]")
1530 FORMAT("# (idx,) ik, ibnd, iatom, Spin_x, Spin_y, Spin_z, Spin_r [hbar], Spin_theta, Spin_phi [deg]")
  END SUBROUTINE i_atomic_init

  !> for each k
  SUBROUTINE i_atomic_calc(ik, evc)
    USE klist, ONLY: ngk
    USE lsda_mod, ONLY: nspin
    USE projections, ONLY: nlmchi, proj
    USE becmod, ONLY: calbec
    USE wvfct, ONLY: nbnd, npwx, wg, et
    USE noncollin_module, ONLY: noncolin, npol
    USE io_files, ONLY: ionode
    USE constants, ONLY: tpi
    USE cell_base, ONLY: alat, at
    USE i_const, ONLY: m_inv
    USE i_var, ONLY: eps_et
    USE i_ppsi, ONLY: i_compute_pmat
    INTEGER, INTENT(in)::ik
    COMPLEX(DP), INTENT(IN)::evc(:, :)
    INTEGER::npw_, ikstot, ibnd, jbnd, lbnd, istart, iend, na, l
    INTEGER, EXTERNAL::global_kpoint_index
    COMPLEX(DP)::proj0_tmp(natomwfc, nbnd)
    COMPLEX(DP), ALLOCATABLE::proj0_cart(:, :)
    INTEGER, PARAMETER::num_spin = 2
    REAL(DP)::OAM_bnd(3), SAM_bnd(3), JAM_bnd(3)
    COMPLEX(DP)::OAM_nm(3), qrot_sum
    COMPLEX(DP), ALLOCATABLE::Lz_nm(:, :)
    COMPLEX(DP), ALLOCATABLE::p_psi(:, :, :), p_mat(:, :, :)
    REAL(DP)::dE_nm, q_h
    IF (.NOT. latom_orbital) RETURN
    CALL start_clock('i_atomic_calc')

    npw_ = ngk(ik)
    IF (noncolin) npw_ = npol*npwx
    CALL calbec(npw_, wfcatom(:, :, ik), evc, proj0)

    ! IF (ionode) THEN
    !   proj(:, :, ik) = ABS(proj0)**2
    !   DO istart = 1, nbnd
    !     WRITE (*, '(3I,4I)', advance='no') global_kpoint_index(nkstot, ik), istart
    !     DO iend = 1, natomwfc
    !       WRITE (*, '(*(1X,F6.3))', advance='no') proj(iend, istart, ik)
    !     END DO
    !     WRITE (*, *)
    !   END DO
    ! END IF

    IF (lwrite_atomic) THEN
      IF (atomic_lc_enabled) THEN
        proj(:, :, ik) = ABS(MATMUL(CONJG(atomic_lc_coeff), proj0))**2
      ELSE
        proj(:, :, ik) = ABS(proj0(:, :))**2
      END IF
    END IF

    IF (latomic_rxp_nk) CALL i_atomic_rxp_calc(ik, evc)

    IF (.NOT. (latomic_oam_tot .OR. latomic_oam_site .OR. &
               latomic_delta_lq)) GOTO 5125

    IF (nspin /= 4) THEN
      CALL errore('i_atomic_calc', 'Not implemented for nspin /= 4', nspin)
    END IF

    ikstot = global_kpoint_index(nkstot, ik)
    IF (latomic_delta_lq) THEN
      ALLOCATE (Lz_nm(nbnd, nbnd))
      Lz_nm = (0.0_DP, 0.0_DP)
    END IF
    istart = 1
    DO WHILE (istart <= natomwfc)
      na = nlmchi(istart)%na
      l = nlmchi(istart)%l
      iend = istart + num_spin*(2*l + 1) - 1

      IF (.NOT. lspinorb) THEN
        ALLOCATE (proj0_cart(num_spin*(2*l + 1), nbnd))
        CALL i_atomic_qe_real_to_cart(l, nbnd, num_spin, proj0(istart:iend, :), proj0_cart)
      END IF

      ! Get OAM and SAM
      SELECT CASE (atomic_oam_basis)
      CASE ('cart')
        IF (lspinorb) THEN
          CALL i_atomic_jmj_to_cart(l, nbnd, proj0(istart:iend, :), proj0_tmp(istart:iend, :))
        ELSE
          proj0_tmp(istart:iend, :) = proj0_cart
        END IF
        !
        IF (latomic_delta_lq) THEN
          DO jbnd = 1, nbnd
            DO ibnd = 1, jbnd
              CALL i_atomic_angular_cart_nmk(l, num_spin, &
                                             proj0_tmp(istart:iend, ibnd), proj0_tmp(istart:iend, jbnd), OAM_nm)
              Lz_nm(ibnd, jbnd) = Lz_nm(ibnd, jbnd) + OAM_nm(3)
              IF (ibnd /= jbnd) &
                Lz_nm(jbnd, ibnd) = Lz_nm(jbnd, ibnd) + CONJG(OAM_nm(3))
            END DO
          END DO
        END IF
        IF (latomic_oam_tot .OR. latomic_oam_site) THEN
        DO ibnd = 1, nbnd
          CALL i_atomic_angular_cart(l, num_spin, proj0_tmp(istart:iend, ibnd), OAM_bnd, SAM_bnd)
          IF (latomic_oam_nk) THEN
            OAM_nk(:, ibnd, ikstot) = OAM_nk(:, ibnd, ikstot) + OAM_bnd
            SAM_nk(:, ibnd, ikstot) = SAM_nk(:, ibnd, ikstot) + SAM_bnd
          END IF
          IF (lspinorb) THEN
            CALL compute_JAM_bnd(proj0(istart:iend, ibnd), JAM_bnd)
            IF (latomic_oam_nk) JAM_nk(:, ibnd, ikstot) = JAM_nk(:, ibnd, ikstot) + JAM_bnd
          END IF
          IF (latomic_oam_site) THEN
            OAM_site(:, na) = OAM_site(:, na) + wg(ibnd, ik)*OAM_bnd
            OAM_nk_site(:, na, ibnd, ikstot) = OAM_nk_site(:, na, ibnd, ikstot) + OAM_bnd
            SAM_nk_site(:, na, ibnd, ikstot) = SAM_nk_site(:, na, ibnd, ikstot) + SAM_bnd
          END IF
          IF (latomic_oam_tot) THEN
            OAM_tot = OAM_tot + wg(ibnd, ik)*OAM_bnd
            SAM_tot = SAM_tot + wg(ibnd, ik)*SAM_bnd
            IF (lspinorb) JAM_tot = JAM_tot + wg(ibnd, ik)*JAM_bnd
          END IF
        END DO
        END IF

      CASE ('mlms')
        IF (lspinorb) THEN
          CALL i_atomic_jmj_to_mlms(l, nbnd, proj0(istart:iend, :), proj0_tmp(istart:iend, :))
        ELSE
          CALL i_atomic_cart_to_mlms(l, nbnd, num_spin, proj0_cart, proj0_tmp(istart:iend, :))
        END IF
        !
        IF (latomic_delta_lq) THEN
          DO jbnd = 1, nbnd
            DO ibnd = 1, jbnd
              CALL i_atomic_angular_mlms_nmk(l, num_spin, &
                                             proj0_tmp(istart:iend, ibnd), proj0_tmp(istart:iend, jbnd), OAM_nm)
              Lz_nm(ibnd, jbnd) = Lz_nm(ibnd, jbnd) + OAM_nm(3)
              IF (ibnd /= jbnd) &
                Lz_nm(jbnd, ibnd) = Lz_nm(jbnd, ibnd) + CONJG(OAM_nm(3))
            END DO
          END DO
        END IF
        IF (latomic_oam_tot .OR. latomic_oam_site) THEN
        DO ibnd = 1, nbnd
          CALL i_atomic_angular_mlms(l, num_spin, proj0_tmp(istart:iend, ibnd), OAM_bnd, SAM_bnd)
          IF (latomic_oam_nk) THEN
            OAM_nk(:, ibnd, ikstot) = OAM_nk(:, ibnd, ikstot) + OAM_bnd
            SAM_nk(:, ibnd, ikstot) = SAM_nk(:, ibnd, ikstot) + SAM_bnd
          END IF
          IF (lspinorb) THEN
            CALL compute_JAM_bnd(proj0(istart:iend, ibnd), JAM_bnd)
            IF (latomic_oam_nk) JAM_nk(:, ibnd, ikstot) = JAM_nk(:, ibnd, ikstot) + JAM_bnd
          END IF
          IF (latomic_oam_site) THEN
            OAM_site(:, na) = OAM_site(:, na) + wg(ibnd, ik)*OAM_bnd
            OAM_nk_site(:, na, ibnd, ikstot) = OAM_nk_site(:, na, ibnd, ikstot) + OAM_bnd
            SAM_nk_site(:, na, ibnd, ikstot) = SAM_nk_site(:, na, ibnd, ikstot) + SAM_bnd
          END IF
          IF (latomic_oam_tot) THEN
            OAM_tot = OAM_tot + wg(ibnd, ik)*OAM_bnd
            SAM_tot = SAM_tot + wg(ibnd, ik)*SAM_bnd
            IF (lspinorb) JAM_tot = JAM_tot + wg(ibnd, ik)*JAM_bnd
          END IF
        END DO
        END IF
      CASE DEFAULT
        CALL errore('i_atomic_calc', 'Unknown atomic_oam_basis', 1)
      END SELECT
      IF (ALLOCATED(proj0_cart)) DEALLOCATE (proj0_cart)
      istart = iend + 1
    END DO

    IF (iend /= natomwfc) THEN
      CALL errore('i_atomic_calc', 'Not all atomic orbitals are processed', iend)
    END IF
    IF (latomic_delta_lq) THEN
      ALLOCATE (p_psi(npwx*npol, nbnd, 3), p_mat(nbnd, nbnd, 3))
      CALL i_compute_pmat(evc, p_psi, p_mat)
      q_h = tpi/(alat*SQRT(SUM(at(:, 3)**2)))

      ! Previous expression (q_h omitted):
      ! delta_LQ_z(:, ibnd, ikstot) = -2*v_{nk,s}*Lz_sum
      ! Lz_sum = SUM_{m /= n} ABS(Lz_nm(n,m))**2/(et(n,k)-et(m,k))

      ! delta L_{nk,z}^{Q-rot} = -Re SUM_{m /= n,l} Lz_nm(n,m)
      !   * [v_z(m,l)*Lz_nm(l,n) + Lz_nm(m,l)*v_z(l,n)]
      !   / [et(n,k)-et(m,k)], where q_h = 2*pi/c and
      !   c = alat*|at(:,3)|.
      DO ibnd = 1, nbnd
        qrot_sum = (0.0_DP, 0.0_DP)
        DO jbnd = 1, nbnd
          IF (ibnd == jbnd) CYCLE
          dE_nm = et(ibnd, ik) - et(jbnd, ik)
          IF (ABS(dE_nm) <= eps_et) CYCLE
          DO lbnd = 1, nbnd
            qrot_sum = qrot_sum + Lz_nm(ibnd, jbnd)*m_inv* &
                       (p_mat(jbnd, lbnd, 3)*Lz_nm(lbnd, ibnd) + &
                        Lz_nm(jbnd, lbnd)*p_mat(lbnd, ibnd, 3))/dE_nm
          END DO
        END DO
        delta_LQ_z(ibnd, ikstot) = -q_h*REAL(qrot_sum, DP)
      END DO
      DEALLOCATE (Lz_nm, p_psi, p_mat)
    END IF
5125 CALL stop_clock('i_atomic_calc')
  CONTAINS
    SUBROUTINE compute_JAM_bnd(proj0_jmj, JAM_bnd)
      COMPLEX(DP), INTENT(in) :: proj0_jmj(:)
      REAL(DP), INTENT(out) :: JAM_bnd(3)
      INTEGER::two_j, j_idx
      REAL(DP)::JAM_up(3), JAM_dw(3)
      two_j = 2*l + 1
      j_idx = two_j + 1
      CALL i_atomic_angular_j(two_j, proj0_jmj(:j_idx), JAM_up)
      IF (l > 0) THEN
        two_j = 2*l - 1
        CALL i_atomic_angular_j(two_j, proj0_jmj(j_idx + 1:), JAM_dw)
        JAM_bnd = JAM_up + JAM_dw
      ELSE
        JAM_bnd = JAM_up
      END IF
    END SUBROUTINE
  END SUBROUTINE i_atomic_calc

  !> for each idx
  SUBROUTINE i_atomic_rxp_init()
    USE io_global, ONLY: stdout, ionode
    INTEGER, EXTERNAL::find_free_unit
    INTEGER::n_rxp_calls
    n_rxp_calls = 2 + nat
    WRITE (stdout, '(5X,A,I0,A,I0,A)') "Atomic rxp: ", n_rxp_calls, &
      " operator evaluations per local k-point (previously ", &
      2 + nat + natomwfc, ")"
    ALLOCATE (rxp_nk(3, nbnd, nkstot), rxp_intrinsic_nk(3, nbnd, nkstot), &
              rxp_rc_nk(3, nbnd, nkstot), rxp_rc_operator_nk(3, nbnd, nkstot), &
              rxp_rc_alpha_diag_nk(3, nbnd, nkstot), &
              rxp_prj_cross_nk(3, nbnd, nkstot), &
              rxp_prj_diag_nk(3, nbnd, nkstot), rxp_prj_offdiag_nk(3, nbnd, nkstot))
    rxp_nk = 0.0_DP
    rxp_intrinsic_nk = 0.0_DP
    rxp_rc_nk = 0.0_DP
    rxp_rc_operator_nk = 0.0_DP
    rxp_rc_alpha_diag_nk = 0.0_DP
    rxp_prj_cross_nk = 0.0_DP
    rxp_prj_diag_nk = 0.0_DP
    rxp_prj_offdiag_nk = 0.0_DP

    am_unit(9:16) = -1
    IF (ionode) THEN
      am_unit(9) = find_free_unit()
      OPEN (am_unit(9), file='atomic_rxp.dat')
      WRITE (am_unit(9), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
      am_unit(10) = find_free_unit()
      OPEN (am_unit(10), file='atomic_rxp_intrinsic.dat')
      WRITE (am_unit(10), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
      am_unit(11) = find_free_unit()
      OPEN (am_unit(11), file='atomic_rxp_rc.dat')
      WRITE (am_unit(11), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
      am_unit(12) = find_free_unit()
      OPEN (am_unit(12), file='atomic_rxp_projection_cross.dat')
      WRITE (am_unit(12), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
      am_unit(13) = find_free_unit()
      OPEN (am_unit(13), file='atomic_rxp_projection_diag.dat')
      WRITE (am_unit(13), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
      am_unit(14) = find_free_unit()
      OPEN (am_unit(14), file='atomic_rxp_projection_offdiag.dat')
      WRITE (am_unit(14), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
      am_unit(15) = find_free_unit()
      OPEN (am_unit(15), file='atomic_rxp_rc_operator.dat')
      WRITE (am_unit(15), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
      am_unit(16) = find_free_unit()
      OPEN (am_unit(16), file='atomic_rxp_rc_alpha_diag.dat')
      WRITE (am_unit(16), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
    END IF
  END SUBROUTINE i_atomic_rxp_init

  SUBROUTINE i_atomic_rxp_calc(ik, evc_in)
    USE mp, ONLY: mp_sum
    USE mp_global, ONLY: intra_bgrp_comm
    USE io_global, ONLY: stdout
    USE ions_base, ONLY: tau, amass, ityp, cdmi, ions_cofmass
    USE cell_base, ONLY: alat
    USE noncollin_module, ONLY: npol
    USE wvfct, ONLY: npwx
    USE projections, ONLY: nlmchi
    USE i_angular, ONLY: i_rxp_mat
    USE i_ppsi, ONLY: i_compute_ppsi
    INTEGER, INTENT(IN)::ik
    COMPLEX(DP), INTENT(IN)::evc_in(npwx*npol, nbnd)
    INTEGER::ibnd, iwfc, na, ipol, jpol, kpol, ikstot
    INTEGER, EXTERNAL::global_kpoint_index
    REAL(DP)::rc(3)
    COMPLEX(DP)::rxp_mat(nbnd, nbnd, 3)
    COMPLEX(DP)::psi_prj(npwx*npol, nbnd), psi_alpha(npwx*npol, nbnd)
    COMPLEX(DP)::p_psi(npwx*npol, nbnd), rcxp_psi(npwx*npol, nbnd)
    COMPLEX(DP)::p_diag(nbnd, 3), p_alpha_diag(nbnd, 3), rcxp_diag(nbnd, 3)

    CALL start_clock('i_atomic_rxp')
    ikstot = global_kpoint_index(nkstot, ik)
    CALL ions_cofmass(tau, amass, nat, ityp, cdmi)

    ! 1. Direct expectation value from the unprojected wavefunction.
    CALL i_rxp_mat(rxp_mat, evc_in)
    CALL store_rxp_diag(rxp_mat, rxp_nk(:, :, ikstot))

    ! 3a. P L P, including all cross terms between atomic projections.
    psi_prj = MATMUL(wfcatom(:, :, ik), proj0)
    CALL i_rxp_mat(rxp_mat, psi_prj)
    CALL store_rxp_diag(rxp_mat, rxp_prj_cross_nk(:, :, ikstot))

    ! Atomic-block diagonal: sum_A <P_A psi|L|P_A psi>.
    ! This includes all mu,nu cross terms within the same atom, but excludes A != B.
    ! The atom-resolved rxp evaluation below is reused for the intrinsic + rc split.

    ! 2. Sum atoms after projection, separating (r-r_c) x p and r_c x p.
    DO na = 1, nat
      psi_prj = (0.0_DP, 0.0_DP)
      DO iwfc = 1, natomwfc
        IF (nlmchi(iwfc)%na /= na) CYCLE
        DO ibnd = 1, nbnd
          psi_prj(:, ibnd) = psi_prj(:, ibnd) &
                             + wfcatom(:, iwfc, ik)*proj0(iwfc, ibnd)
        END DO
      END DO

      ! 3b. Atomic-block diagonal: sum_A <P_A psi|L|P_A psi>.
      CALL i_rxp_mat(rxp_mat, psi_prj)
      DO ibnd = 1, nbnd
        DO kpol = 1, 3
          rxp_prj_diag_nk(kpol, ibnd, ikstot) = &
            rxp_prj_diag_nk(kpol, ibnd, ikstot) &
            + REAL(rxp_mat(ibnd, ibnd, kpol), DP)
        END DO
      END DO

      p_diag = (0.0_DP, 0.0_DP)
      DO kpol = 1, 3
        CALL i_compute_ppsi(psi_prj, p_psi, kpol)
        CALL i_observ_G_diag(psi_prj, p_psi, p_diag(:, kpol))
      END DO
      CALL mp_sum(p_diag, intra_bgrp_comm)

      rc = (tau(:, na) - cdmi(:))*alat

      ! Orbital diagonal within atom A: sum_alpha <P_Aalpha psi|p|P_Aalpha psi>.
      DO iwfc = 1, natomwfc
        IF (nlmchi(iwfc)%na /= na) CYCLE
        DO ibnd = 1, nbnd
          psi_alpha(:, ibnd) = wfcatom(:, iwfc, ik)*proj0(iwfc, ibnd)
        END DO
        p_alpha_diag = (0.0_DP, 0.0_DP)
        DO kpol = 1, 3
          CALL i_compute_ppsi(psi_alpha, p_psi, kpol)
          CALL i_observ_G_diag(psi_alpha, p_psi, p_alpha_diag(:, kpol))
        END DO
        CALL mp_sum(p_alpha_diag, intra_bgrp_comm)
        DO kpol = 1, 3
          ipol = MOD(kpol, 3) + 1
          jpol = MOD(kpol + 1, 3) + 1
          DO ibnd = 1, nbnd
            rxp_rc_alpha_diag_nk(kpol, ibnd, ikstot) = &
              rxp_rc_alpha_diag_nk(kpol, ibnd, ikstot) &
              + REAL(rc(ipol)*p_alpha_diag(ibnd, jpol) &
                     - rc(jpol)*p_alpha_diag(ibnd, ipol), DP)
          END DO
        END DO
      END DO

      ! Explicit operator form: <P_A psi|r_A x p|P_A psi>.
      rcxp_diag = (0.0_DP, 0.0_DP)
      DO kpol = 1, 3
        ipol = MOD(kpol, 3) + 1
        jpol = MOD(kpol + 1, 3) + 1
        CALL i_compute_ppsi(psi_prj, p_psi, jpol)
        rcxp_psi = rc(ipol)*p_psi
        CALL i_compute_ppsi(psi_prj, p_psi, ipol)
        rcxp_psi = rcxp_psi - rc(jpol)*p_psi
        CALL i_observ_G_diag(psi_prj, rcxp_psi, rcxp_diag(:, kpol))
      END DO
      CALL mp_sum(rcxp_diag, intra_bgrp_comm)
      DO kpol = 1, 3
        ipol = MOD(kpol, 3) + 1
        jpol = MOD(kpol + 1, 3) + 1
        DO ibnd = 1, nbnd
          rxp_rc_nk(kpol, ibnd, ikstot) = &
            rxp_rc_nk(kpol, ibnd, ikstot) &
            + REAL(rc(ipol)*p_diag(ibnd, jpol) &
                   - rc(jpol)*p_diag(ibnd, ipol), DP)
          rxp_rc_operator_nk(kpol, ibnd, ikstot) = &
            rxp_rc_operator_nk(kpol, ibnd, ikstot) &
            + REAL(rcxp_diag(ibnd, kpol), DP)
          rxp_intrinsic_nk(kpol, ibnd, ikstot) = &
            rxp_intrinsic_nk(kpol, ibnd, ikstot) &
            + REAL(rxp_mat(ibnd, ibnd, kpol), DP) &
            - REAL(rc(ipol)*p_diag(ibnd, jpol) &
                   - rc(jpol)*p_diag(ibnd, ipol), DP)
        END DO
      END DO
    END DO
    rxp_prj_offdiag_nk(:, :, ikstot) = rxp_prj_cross_nk(:, :, ikstot) &
                                       - rxp_prj_diag_nk(:, :, ikstot)
    WRITE (stdout, '(5X,A,I0,A,I0)') &
      'Atomic rxp completed: local k = ', ik, ', global k = ', ikstot
    FLUSH (stdout)
    CALL stop_clock('i_atomic_rxp')
  CONTAINS
    SUBROUTINE store_rxp_diag(mat, val)
      COMPLEX(DP), INTENT(IN)::mat(nbnd, nbnd, 3)
      REAL(DP), INTENT(OUT)::val(3, nbnd)
      INTEGER::ibnd, kpol
      DO ibnd = 1, nbnd
        DO kpol = 1, 3
          val(kpol, ibnd) = REAL(mat(ibnd, ibnd, kpol), DP)
        END DO
      END DO
    END SUBROUTINE store_rxp_diag

  END SUBROUTINE i_atomic_rxp_calc

  SUBROUTINE i_atomic_write(idx)
    USE mp, ONLY: mp_sum
    USE mp_pools, ONLY: intra_pool_comm, inter_pool_comm
    USE klist, ONLY: nks
    INTEGER, INTENT(in)::idx
    IF (.NOT. latom_orbital) RETURN
    IF (lwrite_atomic) THEN
      CALL poolrecover(proj, nbnd*SIZE(proj, 1), nkstot, nks)
      CALL i_write_atomic_do(idx)
    END IF

    IF (latomic_oam_tot) THEN
      CALL mp_sum(OAM_tot, inter_pool_comm)
      CALL mp_sum(SAM_tot, inter_pool_comm)
      IF (lspinorb) CALL mp_sum(JAM_tot, inter_pool_comm)
      CALL i_write_am_tot(am_unit(4), OAM_tot, SAM_tot, JAM_tot)
      OAM_tot = 0.0_DP
      SAM_tot = 0.0_DP
      IF (lspinorb) JAM_tot = 0.0_DP
    END IF

    IF (latomic_oam_nk) THEN
      CALL mp_sum(OAM_nk, inter_pool_comm)
      CALL mp_sum(SAM_nk, inter_pool_comm)
      IF (lspinorb) CALL mp_sum(JAM_nk, inter_pool_comm)
      CALL i_write_atomic_angular(am_unit(1), OAM_nk)
      CALL i_write_atomic_angular(am_unit(2), SAM_nk)
      IF (lspinorb) THEN
        CALL i_write_atomic_angular(am_unit(3), JAM_nk)
      END IF
      IF (idx >= 0) THEN
        OAM_nk = 0.0_DP
        SAM_nk = 0.0_DP
        IF (lspinorb) JAM_nk = 0.0_DP
      END IF
    END IF

    IF (latomic_oam_site) THEN
      CALL mp_sum(OAM_site, inter_pool_comm)
      CALL mp_sum(OAM_nk_site, inter_pool_comm)
      CALL mp_sum(SAM_nk_site, inter_pool_comm)
      CALL i_write_atomic_oam_site(am_unit(6), OAM_site)
      CALL i_write_atomic_am_nk_site(am_unit(7), OAM_nk_site)
      CALL i_write_atomic_am_nk_site(am_unit(8), SAM_nk_site)
      OAM_site = 0.0_DP
      OAM_nk_site = 0.0_DP
      SAM_nk_site = 0.0_DP
    END IF

    IF (latomic_rxp_nk) THEN
      CALL mp_sum(rxp_nk, inter_pool_comm)
      CALL mp_sum(rxp_intrinsic_nk, inter_pool_comm)
      CALL mp_sum(rxp_rc_nk, inter_pool_comm)
      CALL mp_sum(rxp_rc_operator_nk, inter_pool_comm)
      CALL mp_sum(rxp_rc_alpha_diag_nk, inter_pool_comm)
      CALL mp_sum(rxp_prj_cross_nk, inter_pool_comm)
      CALL mp_sum(rxp_prj_diag_nk, inter_pool_comm)
      CALL mp_sum(rxp_prj_offdiag_nk, inter_pool_comm)
      CALL i_write_atomic_angular(am_unit(9), rxp_nk)
      CALL i_write_atomic_angular(am_unit(10), rxp_intrinsic_nk)
      CALL i_write_atomic_angular(am_unit(11), rxp_rc_nk)
      CALL i_write_atomic_angular(am_unit(12), rxp_prj_cross_nk)
      CALL i_write_atomic_angular(am_unit(13), rxp_prj_diag_nk)
      CALL i_write_atomic_angular(am_unit(14), rxp_prj_offdiag_nk)
      CALL i_write_atomic_angular(am_unit(15), rxp_rc_operator_nk)
      CALL i_write_atomic_angular(am_unit(16), rxp_rc_alpha_diag_nk)
      IF (idx >= 0) THEN
        rxp_nk = 0.0_DP
        rxp_intrinsic_nk = 0.0_DP
        rxp_rc_nk = 0.0_DP
        rxp_rc_operator_nk = 0.0_DP
        rxp_rc_alpha_diag_nk = 0.0_DP
        rxp_prj_cross_nk = 0.0_DP
        rxp_prj_diag_nk = 0.0_DP
        rxp_prj_offdiag_nk = 0.0_DP
      END IF
    END IF

    IF (latomic_delta_lq) THEN
      CALL mp_sum(delta_LQ_z, inter_pool_comm)
      CALL i_write_atomic_delta_lq(am_unit(5), delta_LQ_z)
      IF (idx >= 0) delta_LQ_z = 0.0_DP
    END IF
  CONTAINS
    SUBROUTINE i_write_am_tot(io_unit, OAM_tot, SAM_tot, JAM_tot)
      USE io_files, ONLY: ionode
      INTEGER, INTENT(in)::io_unit
      REAL(dp), INTENT(in)::OAM_tot(3), SAM_tot(3), JAM_tot(3)
      IF (.NOT. ionode) RETURN
      IF (lspinorb) THEN
        IF (idx >= 0) THEN
          WRITE (io_unit, '(I7,9F12.6)') idx, OAM_tot(1:3), SAM_tot(1:3), JAM_tot(1:3)
        ELSE
          WRITE (io_unit, '(9F12.6)') OAM_tot(1:3), SAM_tot(1:3), JAM_tot(1:3)
        END IF
      ELSE
        IF (idx >= 0) THEN
          WRITE (io_unit, '(I7,9F12.6)') idx, OAM_tot(1:3), SAM_tot(1:3)
        ELSE
          WRITE (io_unit, '(9F12.6)') OAM_tot(1:3), SAM_tot(1:3)
        END IF
      END IF
    END SUBROUTINE
    !
    SUBROUTINE i_write_atomic_angular(io_unit, angular)
      USE io_files, ONLY: ionode
      INTEGER, INTENT(in)::io_unit
      REAL(DP), INTENT(in)::angular(3, nbnd, nkstot)
      INTEGER::ibnd, ikstot
      INTEGER, EXTERNAL::global_kpoint_index
      IF (.NOT. ionode) RETURN
      DO ikstot = 1, nkstot
        DO ibnd = 1, nbnd
          IF (idx >= 0) THEN
            WRITE (io_unit, '(2I7, I4, 3ES14.5E3)') &
              idx, ikstot, ibnd, angular(1:3, ibnd, ikstot)
          ELSE
            WRITE (io_unit, '(I7, I4, 3ES14.5E3)') &
              ikstot, ibnd, angular(1:3, ibnd, ikstot)
          END IF
        END DO
      END DO
    END SUBROUTINE i_write_atomic_angular
    !
    SUBROUTINE i_write_atomic_delta_lq(io_unit, delta_lq)
      USE io_files, ONLY: ionode
      INTEGER, INTENT(in)::io_unit
      REAL(DP), INTENT(in)::delta_lq(nbnd, nkstot)
      INTEGER::ibnd, ikstot
      IF (.NOT. ionode) RETURN
      DO ikstot = 1, nkstot
        DO ibnd = 1, nbnd
          IF (idx >= 0) THEN
            WRITE (io_unit, '(2I7,I6,ES14.5E3)') &
              idx, ikstot, ibnd, delta_lq(ibnd, ikstot)
          ELSE
            WRITE (io_unit, '(I7,I6,ES14.5E3)') &
              ikstot, ibnd, delta_lq(ibnd, ikstot)
          END IF
        END DO
      END DO
    END SUBROUTINE i_write_atomic_delta_lq
    !
    SUBROUTINE i_write_atomic_oam_site(io_unit, oam)
      USE io_files, ONLY: ionode
      USE ions_base, ONLY: nat
      INTEGER, INTENT(in)::io_unit
      REAL(DP), INTENT(in)::oam(3, nat)
      INTEGER::na
      REAL(DP)::oam_r, oam_theta, oam_phi
      IF (.NOT. ionode) RETURN
      DO na = 1, nat
        oam_r = SQRT(SUM(oam(:, na)**2))
        IF (oam_r > TINY(1.0_DP)) THEN
          oam_theta = ACOS(MAX(-1.0_DP, MIN(1.0_DP, oam(3, na)/oam_r))) &
                      *180.0_DP/ACOS(-1.0_DP)
          oam_phi = ATAN2(oam(2, na), oam(1, na)) &
                    *180.0_DP/ACOS(-1.0_DP)
        ELSE
          oam_theta = 0.0_DP
          oam_phi = 0.0_DP
        END IF
        IF (idx >= 0) THEN
          WRITE (io_unit, '(2I7,4ES14.5E3, 2F9.2)') &
            idx, na, oam(:, na), oam_r, oam_theta, oam_phi
        ELSE
          WRITE (io_unit, '(I7,4ES14.5E3, 2F9.2)') &
            na, oam(:, na), oam_r, oam_theta, oam_phi
        END IF
      END DO
    END SUBROUTINE i_write_atomic_oam_site
    !
    SUBROUTINE i_write_atomic_am_nk_site(io_unit, am)
      USE io_files, ONLY: ionode
      USE ions_base, ONLY: nat
      INTEGER, INTENT(in)::io_unit
      REAL(DP), INTENT(in)::am(3, nat, nbnd, nkstot)
      INTEGER::na, ibnd, ikstot
      REAL(DP)::am_r, am_theta, am_phi
      IF (.NOT. ionode) RETURN
      DO ikstot = 1, nkstot
        DO ibnd = 1, nbnd
          DO na = 1, nat
            CALL cart_to_spherical(am(:, na, ibnd, ikstot), am_r, am_theta, am_phi)
            IF (idx >= 0) THEN
              WRITE (io_unit, '(4I7,4ES14.5E3,2F9.2)') &
                idx, ikstot, ibnd, na, am(:, na, ibnd, ikstot), am_r, am_theta, am_phi
            ELSE
              WRITE (io_unit, '(3I7,4ES14.5E3,2F9.2)') &
                ikstot, ibnd, na, am(:, na, ibnd, ikstot), am_r, am_theta, am_phi
            END IF
          END DO
        END DO
      END DO
    END SUBROUTINE i_write_atomic_am_nk_site
    !
    SUBROUTINE cart_to_spherical(vec, r, theta, phi)
      REAL(DP), INTENT(in)::vec(3)
      REAL(DP), INTENT(out)::r, theta, phi
      r = SQRT(SUM(vec**2))
      IF (r > TINY(1.0_DP)) THEN
        theta = ACOS(MAX(-1.0_DP, MIN(1.0_DP, vec(3)/r)))*180.0_DP/ACOS(-1.0_DP)
        phi = ATAN2(vec(2), vec(1))*180.0_DP/ACOS(-1.0_DP)
      ELSE
        theta = 0.0_DP
        phi = 0.0_DP
      END IF
    END SUBROUTINE cart_to_spherical
  END SUBROUTINE i_atomic_write

  SUBROUTINE i_atomic_end()
    USE e_atomic, ONLY: e_atomic_fin
    USE io_global, ONLY: ionode
    IF (.NOT. latom_orbital) RETURN
    DEALLOCATE (wfcatom)
    DEALLOCATE (proj0)
    IF (lwrite_atomic) CALL i_write_atomic_end()
    IF (latomic_oam_nk) THEN
      CLOSE (am_unit(1))
      CLOSE (am_unit(2))
      DEALLOCATE (OAM_nk, SAM_nk)
      IF (lspinorb) THEN
        CLOSE (am_unit(3))
        DEALLOCATE (JAM_nk)
      END IF
    END IF
    IF (latomic_oam_site) THEN
      CLOSE (am_unit(6))
      CLOSE (am_unit(7))
      CLOSE (am_unit(8))
      DEALLOCATE (OAM_site, OAM_nk_site, SAM_nk_site)
    END IF
    IF (latomic_delta_lq) THEN
      CLOSE (am_unit(5))
      DEALLOCATE (delta_LQ_z)
    END IF
    IF (latomic_rxp_nk) THEN
      IF (ionode) THEN
        CLOSE (am_unit(9))
        CLOSE (am_unit(10))
        CLOSE (am_unit(11))
        CLOSE (am_unit(12))
        CLOSE (am_unit(13))
        CLOSE (am_unit(14))
        CLOSE (am_unit(15))
        CLOSE (am_unit(16))
      END IF
      DEALLOCATE (rxp_nk, rxp_intrinsic_nk, rxp_rc_nk, &
                  rxp_rc_operator_nk, rxp_rc_alpha_diag_nk, rxp_prj_cross_nk, rxp_prj_diag_nk, &
                  rxp_prj_offdiag_nk)
    END IF
    IF (ALLOCATED(atomic_lc_coeff)) DEALLOCATE (atomic_lc_coeff)
  END SUBROUTINE i_atomic_end

  ! ================================================== !
  !... Ref. PP/src/partialdos.f90
  FUNCTION i_get_atomic_fname(nwfc) RESULT(fileout)
    ! Get .atm#{na}_{atom}_wfc#{n}({l}) file name for nwfc-th projection.
    USE ions_base, ONLY: ityp, atm
    USE noncollin_module, ONLY: lspinorb
    USE projections, ONLY: nlmchi
    INTEGER, INTENT(IN)::nwfc
    CHARACTER(len=256):: fileout
    CHARACTER(len=33) :: filextension
    CHARACTER(len=1)  :: l_label(0:3) = (/'s', 'p', 'd', 'f'/)
    INTEGER::c_tab
    IF (atomic_lc_enabled) THEN
      WRITE (fileout, '("orbital.lc#",I0)') nwfc
      RETURN
    END IF
    filextension = '.atm#'
    c_tab = 6
    IF (nlmchi(nwfc)%na < 10) THEN
      WRITE (filextension(c_tab:c_tab), '(i1)') nlmchi(nwfc)%na
      c_tab = c_tab + 1
    ELSEIF (nlmchi(nwfc)%na < 100) THEN
      WRITE (filextension(c_tab:c_tab + 1), '(i2)') nlmchi(nwfc)%na
      c_tab = c_tab + 2
    ELSEIF (nlmchi(nwfc)%na < 1000) THEN
      WRITE (filextension(c_tab:c_tab + 2), '(i3)') nlmchi(nwfc)%na
      c_tab = c_tab + 3
    ELSEIF (nlmchi(nwfc)%na < 10000) THEN
      WRITE (filextension(c_tab:c_tab + 3), '(i4)') nlmchi(nwfc)%na
      c_tab = c_tab + 4
    ELSE
      CALL errore('i_get_atomic_fname', &
                  'file extension not supporting so many atoms', nwfc)
    END IF
    WRITE (filextension(c_tab:c_tab + 4), '(a1,a)') &
      '(', TRIM(atm(ityp(nlmchi(nwfc)%na)))
    c_tab = c_tab + LEN_TRIM(atm(ityp(nlmchi(nwfc)%na))) + 1
    IF (nlmchi(nwfc)%l > 3) &
      CALL errore('i_get_atomic_fname', &
                  'file extension not supporting so many l', nwfc)
    IF (nlmchi(nwfc)%n < 10) THEN
      IF (lspinorb) THEN
        WRITE (filextension(c_tab:), '(")_wfc#",i1,"(",a1,"_j",f3.1,")")') &
          nlmchi(nwfc)%n, l_label(nlmchi(nwfc)%l), nlmchi(nwfc)%jj
      ELSE
        WRITE (filextension(c_tab:), '(")_wfc#",i1,"(",a1,")")') &
          nlmchi(nwfc)%n, l_label(nlmchi(nwfc)%l)
      END IF
    ELSE IF (nlmchi(nwfc)%n < 100) THEN
      IF (lspinorb) THEN
        WRITE (filextension(c_tab:), '(")_wfc#",i2,"(",a1,"_j",f3.1,")")') &
          nlmchi(nwfc)%n, l_label(nlmchi(nwfc)%l), nlmchi(nwfc)%jj
      ELSE
        WRITE (filextension(c_tab:), '(")_wfc#",i2,"(",a1,")")') &
          nlmchi(nwfc)%n, l_label(nlmchi(nwfc)%l)
      END IF
    ELSE
      CALL errore('i_get_atomic_fname', &
                  'file extension not supporting so many atomic wfc', nwfc)
    END IF

    fileout = 'orbital'//TRIM(filextension)
  END FUNCTION i_get_atomic_fname

  SUBROUTINE i_write_atomic_init()
    ! Open files for writing projections.
    USE io_files, ONLY: ionode
    INTEGER::nwfc, nproj
    INTEGER, EXTERNAL::find_free_unit
    CHARACTER(LEN=256)::fileout
    IF (.NOT. ionode) RETURN
    nproj = SIZE(proj, 1)
    IF (nproj == 0) RETURN
    ALLOCATE (unit(nproj))

    DO nwfc = 1, nproj
      unit(nwfc) = find_free_unit()
      OPEN (unit(nwfc), file=i_get_atomic_fname(nwfc))
      WRITE (unit(nwfc), '(A, I0)') '# Number of projections: ', nproj
      WRITE (unit(nwfc), '(A)') '# (idx,) ik, ibnd, proj '
    END DO
  END SUBROUTINE i_write_atomic_init

  SUBROUTINE i_write_atomic_do(idx)
    USE io_files, ONLY: ionode
    INTEGER, INTENT(in):: idx
    INTEGER::nproj, nwfc, ibnd, ik
    IF (.NOT. ionode) RETURN
    nproj = SIZE(proj, 1)
    DO ik = 1, nkstot
      DO ibnd = 1, nbnd
        DO nwfc = 1, nproj
          IF (idx < 0) THEN
            WRITE (unit(nwfc), '(I4, I5, ES14.5E3)') ik, ibnd, proj(nwfc, ibnd, ik)
          ELSE
            WRITE (unit(nwfc), '(I6, I4, I5, ES14.5E3)') idx, ik, ibnd, proj(nwfc, ibnd, ik)
          END IF
        END DO
      END DO
    END DO
  END SUBROUTINE i_write_atomic_do

  SUBROUTINE i_write_atomic_end()
    INTEGER::nwfc
    IF (.NOT. ALLOCATED(unit)) RETURN
    DO nwfc = 1, SIZE(unit)
      CLOSE (unit(nwfc))
    END DO
    DEALLOCATE (unit)
  END SUBROUTINE i_write_atomic_end
END MODULE i_atomic
