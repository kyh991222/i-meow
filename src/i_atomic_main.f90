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
  LOGICAL::latomic_sym_mod_oam_nk = .FALSE.
  !< write <n,k|{P_A,L_mod}/2|n,k> for every band, k-point and atom
  LOGICAL::latomic_sym_mod_oam_site = .FALSE.
  !< write the occupied, k-weighted sum of the symmetrized modern OAM
  LOGICAL::latomic_mod_oam_site = .FALSE.
  !< write same-site modern OAM, including all intra-site orbital cross terms
  LOGICAL::latomic_mod_oam_nk = .FALSE.
  !< write four directly evaluated modern-OAM projection combinations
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
  INTEGER, ALLOCATABLE::atomic_lc_atom(:)
  INTEGER, ALLOCATABLE::atomic_lc_alpha(:)
  COMPLEX(DP), ALLOCATABLE::atomic_lc_coeff(:, :)

  COMPLEX(DP), ALLOCATABLE :: wfcatom(:, :, :)
  COMPLEX(DP), ALLOCATABLE::proj0(:, :)
  INTEGER, ALLOCATABLE::unit(:)
  INTEGER::am_unit(24)
  REAL(DP), ALLOCATABLE::OAM_nk(:, :, :), SAM_nk(:, :, :), JAM_nk(:, :, :)
  REAL(DP), ALLOCATABLE::OAM_site(:, :)
  REAL(DP), ALLOCATABLE::OAM_nk_site(:, :, :, :), SAM_nk_site(:, :, :, :)
  REAL(DP), ALLOCATABLE::delta_LQ_z(:, :), delta_LQ2_z(:, :)
  REAL(DP), ALLOCATABLE::rxp_nk(:, :, :)
  ! (component, band, k-point, A relation, alpha relation, position term)
  ! relation: 1 equal, 2 different; position term: 1 rxp, 2 r_Axp
  REAL(DP), ALLOCATABLE::rxp_sector_nk(:, :, :, :, :, :)
  ! (component, band, k-point, A relation, alpha relation)
  ! relation: 1 equal, 2 different; the four sectors reconstruct the 3x3 sums.
  REAL(DP), ALLOCATABLE::mod_oam_nk(:, :, :, :, :)
  REAL(DP), ALLOCATABLE::mod_oam_nk_site(:, :, :, :), mod_oam_site(:, :)
  REAL(DP), ALLOCATABLE::sym_mod_oam_nk(:, :, :, :), sym_mod_oam_site(:, :)
  REAL(DP)::OAM_tot(3), SAM_tot(3), JAM_tot(3)
  ! TYPE(wfc_label), ALLOCATABLE::nlmchi_mlms(:)
CONTAINS
  SUBROUTINE i_atomic_set_orbital_lc(atoms, coefficients, alphas)
    INTEGER, INTENT(IN)::atoms(:)
    COMPLEX(DP), INTENT(IN)::coefficients(:, :)
    INTEGER, INTENT(IN), OPTIONAL::alphas(:)
    INTEGER::irow, jrow
    REAL(DP)::norm

    atomic_lc_nin = SIZE(coefficients, 1)
    atomic_lc_nout = SIZE(coefficients, 2)
    IF (ALLOCATED(atomic_lc_atom)) DEALLOCATE (atomic_lc_atom)
    IF (ALLOCATED(atomic_lc_alpha)) DEALLOCATE (atomic_lc_alpha)
    IF (ALLOCATED(atomic_lc_coeff)) DEALLOCATE (atomic_lc_coeff)
    ALLOCATE (atomic_lc_atom(atomic_lc_nout))
    ALLOCATE (atomic_lc_alpha(atomic_lc_nout))
    ALLOCATE (atomic_lc_coeff(atomic_lc_nout, atomic_lc_nin))
    atomic_lc_atom = atoms
    IF (PRESENT(alphas)) THEN
      IF (SIZE(alphas) /= atomic_lc_nout) &
        CALL errore('i_atomic_set_orbital_lc', 'invalid alpha-label count', 1)
      IF (ANY(alphas <= 0)) &
        CALL errore('i_atomic_set_orbital_lc', 'alpha labels must be positive', 1)
      atomic_lc_alpha = alphas
    ELSE
      ! Backward-compatible fallback. Explicit labels are required to merge
      ! spinor partners of a custom spatial orbital.
      DO irow = 1, atomic_lc_nout
        atomic_lc_alpha(irow) = 1
        DO jrow = 1, irow - 1
          IF (atomic_lc_atom(jrow) == atomic_lc_atom(irow)) &
            atomic_lc_alpha(irow) = atomic_lc_alpha(irow) + 1
        END DO
      END DO
    END IF
    DO irow = 1, atomic_lc_nout
      norm = SQRT(SUM(ABS(coefficients(:, irow))**2))
      atomic_lc_coeff(irow, :) = coefficients(:, irow)/norm
    END DO
    atomic_lc_enabled = .TRUE.
  END SUBROUTINE i_atomic_set_orbital_lc

  SUBROUTINE i_atomic_print_clock()
    USE io_global, ONLY: stdout
    WRITE (stdout, '(/5x,"Called by i_atomic:")')
    CALL print_clock('i_atomic_sym_mod_oam')
    CALL print_clock('i_atomic_mod_oam')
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
      IF (.NOT. ALLOCATED(atomic_lc_atom)) ALLOCATE (atomic_lc_atom(atomic_lc_nout))
      IF (.NOT. ALLOCATED(atomic_lc_alpha)) ALLOCATE (atomic_lc_alpha(atomic_lc_nout))
      IF (.NOT. ALLOCATED(atomic_lc_coeff)) THEN
        ALLOCATE (atomic_lc_coeff(atomic_lc_nout, atomic_lc_nin))
      END IF
      CALL mp_bcast(atomic_lc_atom, ionode_id, intra_image_comm)
      CALL mp_bcast(atomic_lc_alpha, ionode_id, intra_image_comm)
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
    CALL mp_bcast(latomic_mod_oam_site, ionode_id, intra_image_comm)
    CALL mp_bcast(latomic_mod_oam_nk, ionode_id, intra_image_comm)
    CALL mp_bcast(latomic_sym_mod_oam_nk, ionode_id, intra_image_comm)
    CALL mp_bcast(latomic_sym_mod_oam_site, ionode_id, intra_image_comm)
    CALL mp_bcast(atomic_oam_basis, ionode_id, intra_image_comm)
    IF (latomic_rxp_nk .AND. atomic_lc_enabled) THEN
      WRITE (stdout, '(5X,A)') &
        '- atomic rxp projections use the custom atomic orbitals'
    END IF

    IF (latomic_oam_nk) latomic_oam_tot = .TRUE.
    latom_orbital = lwrite_atomic .OR. latomic_oam_tot .OR. &
                    latomic_oam_site .OR. latomic_delta_lq .OR. latomic_rxp_nk .OR. &
                    latomic_mod_oam_nk .OR. latomic_mod_oam_site .OR. &
                    latomic_sym_mod_oam_nk .OR. latomic_sym_mod_oam_site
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
      IF (latomic_oam_nk) THEN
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
    END IF
    IF (latomic_rxp_nk) THEN
      CALL i_atomic_rxp_init()
    END IF
    IF (latomic_mod_oam_nk .OR. latomic_mod_oam_site) THEN
      CALL i_atomic_mod_oam_init()
    END IF
    IF (latomic_sym_mod_oam_nk .OR. latomic_sym_mod_oam_site) CALL i_atomic_sym_mod_oam_init()
    IF (latomic_delta_lq) THEN
      am_unit(5) = find_free_unit()
      OPEN (am_unit(5), file='atomic_delta_lqrot_z.dat')
      WRITE (am_unit(5), 1527)
      am_unit(22) = find_free_unit()
      OPEN (am_unit(22), file='atomic_delta_lqrot_z_qh2.dat')
      WRITE (am_unit(22), 1531)
      ALLOCATE (delta_LQ_z(nbnd, nkstot), delta_LQ2_z(nbnd, nkstot))
      delta_LQ_z = 0.0_DP
      delta_LQ2_z = 0.0_DP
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
1531 FORMAT("# q_h=2*pi/c: (idx,) ik, ibnd, delta_LQrot_z_qh2")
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
    COMPLEX(DP)::OAM_nm(3), qrot_sum, qrot2_sum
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
    IF (latomic_mod_oam_nk .OR. latomic_mod_oam_site) CALL i_atomic_mod_oam_calc(ik, evc)

    IF (latomic_sym_mod_oam_nk .OR. latomic_sym_mod_oam_site) CALL i_atomic_sym_mod_oam_calc(ik, evc)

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
            IF (latomic_oam_nk) THEN
              OAM_nk_site(:, na, ibnd, ikstot) = OAM_nk_site(:, na, ibnd, ikstot) + OAM_bnd
              SAM_nk_site(:, na, ibnd, ikstot) = SAM_nk_site(:, na, ibnd, ikstot) + SAM_bnd
            END IF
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
            IF (latomic_oam_nk) THEN
              OAM_nk_site(:, na, ibnd, ikstot) = OAM_nk_site(:, na, ibnd, ikstot) + OAM_bnd
              SAM_nk_site(:, na, ibnd, ikstot) = SAM_nk_site(:, na, ibnd, ikstot) + SAM_bnd
            END IF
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

      ! delta L_{nk,z}^{Q-rot,2} = q_h**2/m_e Re SUM_{m /= n,l}
      !   Lz_nm(n,m)*Lz_nm(m,l)*Lz_nm(l,n)
      !   / [et(n,k)-et(m,k)].
      ! delta L_{nk,z}^{Q-rot} = -Re SUM_{m /= n,l} Lz_nm(n,m)
      !   * [v_z(m,l)*Lz_nm(l,n) + Lz_nm(m,l)*v_z(l,n)]
      !   / [et(n,k)-et(m,k)], where q_h = 2*pi/c and
      !   c = alat*|at(:,3)|.
      DO ibnd = 1, nbnd
        qrot_sum = (0.0_DP, 0.0_DP)
        qrot2_sum = (0.0_DP, 0.0_DP)
        DO jbnd = 1, nbnd
          IF (ibnd == jbnd) CYCLE
          dE_nm = et(ibnd, ik) - et(jbnd, ik)
          IF (ABS(dE_nm) <= eps_et) CYCLE
          DO lbnd = 1, nbnd
            qrot_sum = qrot_sum + Lz_nm(ibnd, jbnd)*m_inv* &
                       (p_mat(jbnd, lbnd, 3)*Lz_nm(lbnd, ibnd) + &
                        Lz_nm(jbnd, lbnd)*p_mat(lbnd, ibnd, 3))/dE_nm
            qrot2_sum = qrot2_sum + Lz_nm(ibnd, jbnd)*m_inv* &
                        Lz_nm(jbnd, lbnd)*Lz_nm(lbnd, ibnd)/dE_nm
          END DO
        END DO
        delta_LQ_z(ibnd, ikstot) = -q_h*REAL(qrot_sum, DP)
        delta_LQ2_z(ibnd, ikstot) = -q_h**2*REAL(qrot2_sum, DP)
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
    n_rxp_calls = 2
    WRITE (stdout, '(5X,A,I0,A)') "Atomic rxp: ", n_rxp_calls, &
      " operator evaluations per local k-point"
    ALLOCATE (rxp_nk(3, nbnd, nkstot), &
              rxp_sector_nk(3, nbnd, nkstot, 2, 2, 2))
    rxp_nk = 0.0_DP
    rxp_sector_nk = 0.0_DP
    am_unit(9:15) = -1
    IF (ionode) THEN
      am_unit(9) = find_free_unit()
      OPEN (am_unit(9), file='atomic_rxp.dat')
      WRITE (am_unit(9), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
      CALL open_rxp_sector(10, 'atomic_rxp_Aeq_alphaeq.dat')
      CALL open_rxp_sector(11, 'atomic_rxp_Aeq_alphaneq.dat')
      CALL open_rxp_sector(12, 'atomic_rxp_Aneq_alphaeq.dat')
      CALL open_rxp_sector(13, 'atomic_rxp_Aneq_alphaneq.dat')
      CALL open_rxp_sector(14, 'atomic_rxp_Aeq_alphaeq_rc.dat')
      CALL open_rxp_sector(15, 'atomic_rxp_Aeq_alphaneq_rc.dat')
    END IF
  CONTAINS
    SUBROUTINE open_rxp_sector(iunit, filename)
      INTEGER, INTENT(IN)::iunit
      CHARACTER(LEN=*), INTENT(IN)::filename
      am_unit(iunit) = find_free_unit()
      OPEN (am_unit(iunit), file=filename)
      WRITE (am_unit(iunit), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
    END SUBROUTINE open_rxp_sector
  END SUBROUTINE i_atomic_rxp_init

  SUBROUTINE i_atomic_projector_labels(nproj, proj_atom, proj_alpha)
    USE projections, ONLY: nlmchi
    USE noncollin_module, ONLY: lspinorb
    INTEGER, INTENT(IN)::nproj
    INTEGER, INTENT(OUT)::proj_atom(nproj), proj_alpha(nproj)
    INTEGER::iwfc, jwfc, next_alpha
    LOGICAL::matched

    IF (atomic_lc_enabled) THEN
      proj_atom = atomic_lc_atom
      proj_alpha = atomic_lc_alpha
      RETURN
    END IF

    DO iwfc = 1, nproj
      proj_atom(iwfc) = nlmchi(iwfc)%na
    END DO

    IF (lspinorb) THEN
      ! j,m_j projectors do not contain separable up/down partners.
      DO iwfc = 1, nproj
        proj_alpha(iwfc) = 1
        DO jwfc = 1, iwfc - 1
          IF (proj_atom(jwfc) == proj_atom(iwfc)) &
            proj_alpha(iwfc) = proj_alpha(iwfc) + 1
        END DO
      END DO
      RETURN
    END IF

    ! Identify a spatial orbital by its atomic quantum numbers, excluding
    ! nlmchi%ind: in a no-SOC spinor basis ind distinguishes up/down blocks.
    proj_alpha = 0
    next_alpha = 0
    DO iwfc = 1, nproj
      matched = .FALSE.
      DO jwfc = 1, iwfc - 1
        IF (nlmchi(jwfc)%n == nlmchi(iwfc)%n .AND. &
            nlmchi(jwfc)%l == nlmchi(iwfc)%l .AND. &
            nlmchi(jwfc)%m == nlmchi(iwfc)%m .AND. &
            nlmchi(jwfc)%els == nlmchi(iwfc)%els) THEN
          proj_alpha(iwfc) = proj_alpha(jwfc)
          matched = .TRUE.
          EXIT
        END IF
      END DO
      IF (.NOT. matched) THEN
        next_alpha = next_alpha + 1
        proj_alpha(iwfc) = next_alpha
      END IF
    END DO
  END SUBROUTINE i_atomic_projector_labels

  SUBROUTINE i_atomic_rxp_calc(ik, evc_in)
    USE mp, ONLY: mp_sum
    USE mp_global, ONLY: intra_bgrp_comm
    USE io_global, ONLY: stdout
    USE ions_base, ONLY: tau, amass, ityp, cdmi, ions_cofmass
    USE cell_base, ONLY: alat
    USE noncollin_module, ONLY: npol
    USE wvfct, ONLY: npwx
    USE i_angular, ONLY: i_rxp_mat
    USE i_ppsi, ONLY: i_compute_ppsi
    INTEGER, INTENT(IN)::ik
    COMPLEX(DP), INTENT(IN)::evc_in(npwx*npol, nbnd)
    INTEGER::ibnd, iwfc, jwfc, ipol, jpol, kpol, ikstot, nproj
    INTEGER::iarel, ialpha
    INTEGER, EXTERNAL::global_kpoint_index
    INTEGER, ALLOCATABLE::rxp_atom(:), rxp_alpha(:)
    REAL(DP)::rc_bra(3)
    COMPLEX(DP)::rxp_mat(nbnd, nbnd, 3)
    COMPLEX(DP)::psi_basis(npwx*npol, nbnd), p_basis(npwx*npol, nbnd)
    COMPLEX(DP)::p_basis_mat(nbnd, nbnd, 3), lc_left, lval, rval
    COMPLEX(DP), ALLOCATABLE::rxp_wfc(:, :), rxp_proj(:, :)

    CALL start_clock('i_atomic_rxp')
    ikstot = global_kpoint_index(nkstot, ik)
    CALL ions_cofmass(tau, amass, nat, ityp, cdmi)

    ! 1. Direct expectation value from the unprojected wavefunction.
    CALL i_rxp_mat(rxp_mat, evc_in)
    CALL store_rxp_diag(rxp_mat, rxp_nk(:, :, ikstot))

    IF (atomic_lc_enabled) THEN
      nproj = atomic_lc_nout
      ALLOCATE (rxp_wfc(npwx*npol, nproj), rxp_proj(nproj, nbnd), &
                rxp_atom(nproj), rxp_alpha(nproj))
      rxp_wfc = MATMUL(wfcatom(:, :, ik), TRANSPOSE(atomic_lc_coeff))
      rxp_proj = MATMUL(CONJG(atomic_lc_coeff), proj0)
    ELSE
      nproj = natomwfc
      ALLOCATE (rxp_wfc(npwx*npol, nproj), rxp_proj(nproj, nbnd), &
                rxp_atom(nproj), rxp_alpha(nproj))
      rxp_wfc = wfcatom(:, :, ik)
      rxp_proj = proj0
    END IF

    CALL i_atomic_projector_labels(nproj, rxp_atom, rxp_alpha)

    ! Build <w_i|L|w_j> and <w_i|p|w_j> once; unused band columns are zero.
    IF (nproj > nbnd) CALL errore('i_atomic_rxp_calc', &
                                  'number of projected orbitals exceeds number of bands', 1)
    psi_basis = (0.0_DP, 0.0_DP)
    psi_basis(:, 1:nproj) = rxp_wfc
    CALL i_rxp_mat(rxp_mat, psi_basis)
    p_basis_mat = (0.0_DP, 0.0_DP)
    DO kpol = 1, 3
      CALL i_compute_ppsi(psi_basis, p_basis, kpol)
      CALL i_observ_G(psi_basis, p_basis, p_basis_mat(:, :, kpol))
    END DO
    CALL mp_sum(p_basis_mat, intra_bgrp_comm)

    ! Six direct sectors: four rxp sectors and two on-site r_Axp sectors.
    DO iwfc = 1, nproj
      rc_bra = (tau(:, rxp_atom(iwfc)) - cdmi(:))*alat
      DO jwfc = 1, nproj
        iarel = 2
        IF (rxp_atom(iwfc) == rxp_atom(jwfc)) iarel = 1
        ialpha = 2
        IF (rxp_alpha(iwfc) == rxp_alpha(jwfc)) ialpha = 1
        DO ibnd = 1, nbnd
          lc_left = CONJG(rxp_proj(iwfc, ibnd))*rxp_proj(jwfc, ibnd)
          DO kpol = 1, 3
            ipol = MOD(kpol, 3) + 1
            jpol = MOD(kpol + 1, 3) + 1
            lval = lc_left*rxp_mat(iwfc, jwfc, kpol)
            rxp_sector_nk(kpol, ibnd, ikstot, iarel, ialpha, 1) = &
              rxp_sector_nk(kpol, ibnd, ikstot, iarel, ialpha, 1) &
              + REAL(lval, DP)
            IF (iarel == 1) THEN
              rval = lc_left*(rc_bra(ipol)*p_basis_mat(iwfc, jwfc, jpol) &
                              - rc_bra(jpol)*p_basis_mat(iwfc, jwfc, ipol))
              rxp_sector_nk(kpol, ibnd, ikstot, iarel, ialpha, 2) = &
                rxp_sector_nk(kpol, ibnd, ikstot, iarel, ialpha, 2) &
                + REAL(rval, DP)
            END IF
          END DO
        END DO
      END DO
    END DO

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

  SUBROUTINE i_atomic_mod_oam_init()
    USE io_global, ONLY: ionode
    INTEGER, EXTERNAL::find_free_unit
    IF (latomic_mod_oam_site) THEN
      ALLOCATE (mod_oam_site(3, nat))
      mod_oam_site = 0.0_DP
      IF (ionode) THEN
        am_unit(21) = find_free_unit()
        OPEN (am_unit(21), file='atomic_mod_oam_site.dat')
        WRITE (am_unit(21), '(A)') &
          '# (idx,) iatom, OAM_x, OAM_y, OAM_z, OAM_r [hbar], OAM_theta, OAM_phi [deg]'
      END IF

      IF (latomic_mod_oam_nk) THEN
        ALLOCATE (mod_oam_nk_site(3, nat, nbnd, nkstot))
        mod_oam_nk_site = 0.0_DP
        IF (ionode) THEN
          am_unit(20) = find_free_unit()
          OPEN (am_unit(20), file='atomic_mod_oam_nk_site.dat')
          WRITE (am_unit(20), '(A)') &
            '# (idx,) ik, ibnd, iatom, OAM_x, OAM_y, OAM_z, OAM_r [hbar], OAM_theta, OAM_phi [deg]'
        END IF
      END IF

    END IF
    IF (latomic_mod_oam_nk) THEN
      ALLOCATE (mod_oam_nk(3, nbnd, nkstot, 2, 2))
      mod_oam_nk = 0.0_DP
      am_unit(16:19) = -1
      IF (ionode) THEN
        CALL open_mod_oam(16, 'atomic_mod_oam_Aeq_alphaeq.dat')
        CALL open_mod_oam(17, 'atomic_mod_oam_Aeq_alphaneq.dat')
        CALL open_mod_oam(18, 'atomic_mod_oam_Aneq_alphaeq.dat')
        CALL open_mod_oam(19, 'atomic_mod_oam_Aneq_alphaneq.dat')
      END IF
    END IF
  CONTAINS
    SUBROUTINE open_mod_oam(iunit, filename)
      INTEGER, INTENT(IN)::iunit
      CHARACTER(LEN=*), INTENT(IN)::filename
      am_unit(iunit) = find_free_unit()
      OPEN (am_unit(iunit), file=filename)
      WRITE (am_unit(iunit), '("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")')
    END SUBROUTINE open_mod_oam
  END SUBROUTINE i_atomic_mod_oam_init

  SUBROUTINE i_atomic_mod_oam_calc(ik, evc_in)
    USE mp, ONLY: mp_sum
    USE mp_global, ONLY: intra_bgrp_comm
    USE io_global, ONLY: stdout
    USE noncollin_module, ONLY: npol
    USE wvfct, ONLY: npwx, wg
    USE i_angular, ONLY: i_L_mod_proj_diag
    USE i_const, ONLY: m_inv
    USE i_ppsi, ONLY: i_compute_ppsi
    INTEGER, INTENT(IN)::ik
    COMPLEX(DP), INTENT(IN)::evc_in(npwx*npol, nbnd)
    INTEGER::ibnd, iwfc, jwfc, kpol, ikstot, nproj
    INTEGER::iarel, ialpha
    INTEGER, EXTERNAL::global_kpoint_index
    INTEGER, ALLOCATABLE::mod_atom(:), mod_alpha(:)
    COMPLEX(DP)::psi_projected(npwx*npol, nbnd)
    COMPLEX(DP)::p_projected(npwx*npol, nbnd)
    COMPLEX(DP), ALLOCATABLE::p_channel(:, :, :, :)
    COMPLEX(DP), ALLOCATABLE::mod_wfc(:, :), mod_proj(:, :)
    REAL(DP)::mod_oam(nbnd, 3)

    CALL start_clock('i_atomic_mod_oam')
    ikstot = global_kpoint_index(nkstot, ik)
    IF (atomic_lc_enabled) THEN
      nproj = atomic_lc_nout
      ALLOCATE (mod_wfc(npwx*npol, nproj), mod_proj(nproj, nbnd), &
                mod_atom(nproj), mod_alpha(nproj))
      mod_wfc = MATMUL(wfcatom(:, :, ik), TRANSPOSE(atomic_lc_coeff))
      mod_proj = MATMUL(CONJG(atomic_lc_coeff), proj0)
    ELSE
      nproj = natomwfc
      ALLOCATE (mod_wfc(npwx*npol, nproj), mod_proj(nproj, nbnd), &
                mod_atom(nproj), mod_alpha(nproj))
      mod_wfc = wfcatom(:, :, ik)
      mod_proj = proj0
    END IF

    CALL i_atomic_projector_labels(nproj, mod_atom, mod_alpha)

    ! p_channel(m,n,Aalpha) = <psi_m|p|P_Aalpha psi_n>.
    ALLOCATE (p_channel(nbnd, nbnd, 3, nproj))
    p_channel = (0.0_DP, 0.0_DP)
    DO iwfc = 1, nproj
      ! Keep column n associated with band n (and therefore et(n,ik)) when
      ! i_compute_ppsi evaluates the nonlocal commutator.
      DO ibnd = 1, nbnd
        psi_projected(:, ibnd) = &
          mod_wfc(:, iwfc)*mod_proj(iwfc, ibnd)
      END DO
      DO kpol = 1, 3
        CALL i_compute_ppsi(psi_projected, p_projected, kpol)
        CALL i_observ_G(evc_in, p_projected, &
                        p_channel(:, :, kpol, iwfc))
      END DO
    END DO
    CALL mp_sum(p_channel, intra_bgrp_comm)

    ! Contract <P_Aalpha psi_n|p|psi_m> with the right-projected channel.
    ! The four direct sectors reconstruct all A/Aprime and alpha/alphaprime
    ! sums for the projected band n.
    DO iwfc = 1, nproj
      DO jwfc = 1, nproj
        iarel = 2
        IF (mod_atom(iwfc) == mod_atom(jwfc)) iarel = 1
        IF (.NOT. latomic_mod_oam_nk .AND. iarel /= 1) CYCLE
        ialpha = 2
        IF (mod_alpha(iwfc) == mod_alpha(jwfc)) ialpha = 1
        CALL i_L_mod_proj_diag(p_channel(:, :, :, iwfc), &
                               p_channel(:, :, :, jwfc), mod_oam)
        ! Convert the two momentum matrix elements to velocities in Ry units.
        mod_oam = mod_oam*(m_inv*m_inv)
        DO ibnd = 1, nbnd
          IF (latomic_mod_oam_nk) THEN
            mod_oam_nk(:, ibnd, ikstot, iarel, ialpha) = &
              mod_oam_nk(:, ibnd, ikstot, iarel, ialpha) + mod_oam(ibnd, :)
          END IF
          IF (latomic_mod_oam_site .AND. iarel == 1) THEN
            IF (latomic_mod_oam_nk) THEN
              mod_oam_nk_site(:, mod_atom(iwfc), ibnd, ikstot) = &
                mod_oam_nk_site(:, mod_atom(iwfc), ibnd, ikstot) + mod_oam(ibnd, :)
            END IF
            mod_oam_site(:, mod_atom(iwfc)) = &
              mod_oam_site(:, mod_atom(iwfc)) + wg(ibnd, ik)*mod_oam(ibnd, :)
          END IF
        END DO
      END DO
    END DO
    DEALLOCATE (p_channel, mod_wfc, mod_proj, mod_atom, mod_alpha)
    WRITE (stdout, '(5X,A,I0,A,I0)') &
      'Atomic modern OAM completed: local k = ', ik, ', global k = ', ikstot
    FLUSH (stdout)
    CALL stop_clock('i_atomic_mod_oam')
  END SUBROUTINE i_atomic_mod_oam_calc

  SUBROUTINE i_atomic_sym_mod_oam_init()
    USE io_global, ONLY: ionode
    INTEGER, EXTERNAL::find_free_unit
    IF (latomic_sym_mod_oam_nk) THEN
      ALLOCATE (sym_mod_oam_nk(3, nat, nbnd, nkstot))
      sym_mod_oam_nk = 0.0_DP
      IF (ionode) THEN
        am_unit(23) = find_free_unit()
        OPEN (am_unit(23), file='atomic_sym_mod_oam_nk.dat')
        WRITE (am_unit(23), '(A)') '# <{P_A,L_mod}/2>: (idx,) ik, ibnd, iatom, '// &
          'OAM_x, OAM_y, OAM_z, OAM_r [hbar], OAM_theta, OAM_phi [deg]'
      END IF
    END IF
    IF (latomic_sym_mod_oam_site) THEN
      ALLOCATE (sym_mod_oam_site(3, nat))
      sym_mod_oam_site = 0.0_DP
      IF (ionode) THEN
        am_unit(24) = find_free_unit()
        OPEN (am_unit(24), file='atomic_sym_mod_oam_site.dat')
        WRITE (am_unit(24), '(A)') '# sum_nk wg <{P_A,L_mod}/2>: (idx,) iatom, '// &
          'OAM_x, OAM_y, OAM_z, OAM_r [hbar], OAM_theta, OAM_phi [deg]'
      END IF
    END IF
  END SUBROUTINE i_atomic_sym_mod_oam_init

  SUBROUTINE i_atomic_sym_mod_oam_calc(ik, evc_in)
    USE noncollin_module, ONLY: npol
    USE wvfct, ONLY: npwx, wg
    USE i_angular, ONLY: i_L_mod
    USE i_const, ONLY: m_inv
    USE i_ppsi, ONLY: i_compute_pmat
    INTEGER, INTENT(IN)::ik
    COMPLEX(DP), INTENT(IN)::evc_in(npwx*npol, nbnd)
    INTEGER::nproj, na, iwfc, ibnd, jbnd, kpol, ikstot
    INTEGER, EXTERNAL::global_kpoint_index
    INTEGER, ALLOCATABLE::proj_atom(:), proj_alpha(:)
    COMPLEX(DP), ALLOCATABLE::coeff(:, :), p_psi(:, :, :), p_mat(:, :, :), L_mat(:, :, :)
    COMPLEX(DP)::P_A(nbnd, nbnd)
    REAL(DP)::val(3, nbnd)

    CALL start_clock('i_atomic_sym_mod_oam')
    ikstot = global_kpoint_index(nkstot, ik)
    nproj = natomwfc
    IF (atomic_lc_enabled) nproj = atomic_lc_nout
    ALLOCATE (coeff(nproj, nbnd), proj_atom(nproj), proj_alpha(nproj))
    IF (atomic_lc_enabled) THEN
      coeff = MATMUL(CONJG(atomic_lc_coeff), proj0)
    ELSE
      coeff = proj0
    END IF
    CALL i_atomic_projector_labels(nproj, proj_atom, proj_alpha)

    ALLOCATE (p_psi(npwx*npol, nbnd, 3), p_mat(nbnd, nbnd, 3), L_mat(nbnd, nbnd, 3))
    CALL i_compute_pmat(evc_in, p_psi, p_mat)
    DEALLOCATE (p_psi)
    ! i_L_mod expects velocities; use the same Ry conversion as atomic modern OAM.
    p_mat = m_inv*p_mat
    CALL i_L_mod(p_mat, p_mat, L_mat)
    DEALLOCATE (p_mat)
    DO na = 1, nat
      ! P_A(m,n) = sum_{alpha on A} <psi_m|chi_alpha><chi_alpha|psi_n>.
      ! Project the full modern-L matrix, including its off-diagonal elements.
      P_A = (0.0_DP, 0.0_DP)
      DO iwfc = 1, nproj
        IF (proj_atom(iwfc) /= na) CYCLE
        DO jbnd = 1, nbnd
          P_A(:, jbnd) = P_A(:, jbnd) + CONJG(coeff(iwfc, :))*coeff(iwfc, jbnd)
        END DO
      END DO
      DO ibnd = 1, nbnd
        DO kpol = 1, 3
          val(kpol, ibnd) = 0.5_DP*REAL( &
                            SUM(P_A(ibnd, :)*L_mat(:, ibnd, kpol)) + &
                            SUM(L_mat(ibnd, :, kpol)*P_A(:, ibnd)), DP)
        END DO
      END DO
      IF (latomic_sym_mod_oam_nk) &
        sym_mod_oam_nk(:, na, :, ikstot) = sym_mod_oam_nk(:, na, :, ikstot) + val
      IF (latomic_sym_mod_oam_site) &
        sym_mod_oam_site(:, na) = sym_mod_oam_site(:, na) + MATMUL(val, wg(:, ik))
    END DO
    DEALLOCATE (coeff, proj_atom, proj_alpha, L_mat)
    CALL stop_clock('i_atomic_sym_mod_oam')
  END SUBROUTINE i_atomic_sym_mod_oam_calc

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
      CALL i_write_atomic_oam_site(am_unit(6), OAM_site)
      OAM_site = 0.0_DP
      IF (latomic_oam_nk) THEN
        CALL mp_sum(OAM_nk_site, inter_pool_comm)
        CALL mp_sum(SAM_nk_site, inter_pool_comm)
        CALL i_write_atomic_am_nk_site(am_unit(7), OAM_nk_site)
        CALL i_write_atomic_am_nk_site(am_unit(8), SAM_nk_site)
        OAM_nk_site = 0.0_DP
        SAM_nk_site = 0.0_DP
      END IF
    END IF

    IF (latomic_rxp_nk) THEN
      CALL mp_sum(rxp_nk, inter_pool_comm)
      CALL mp_sum(rxp_sector_nk, inter_pool_comm)
      CALL i_write_atomic_angular(am_unit(9), rxp_nk)
      CALL i_write_atomic_angular(am_unit(10), rxp_sector_nk(:, :, :, 1, 1, 1))
      CALL i_write_atomic_angular(am_unit(11), rxp_sector_nk(:, :, :, 1, 2, 1))
      CALL i_write_atomic_angular(am_unit(12), rxp_sector_nk(:, :, :, 2, 1, 1))
      CALL i_write_atomic_angular(am_unit(13), rxp_sector_nk(:, :, :, 2, 2, 1))
      CALL i_write_atomic_angular(am_unit(14), rxp_sector_nk(:, :, :, 1, 1, 2))
      CALL i_write_atomic_angular(am_unit(15), rxp_sector_nk(:, :, :, 1, 2, 2))
      IF (idx >= 0) THEN
        rxp_nk = 0.0_DP
        rxp_sector_nk = 0.0_DP
      END IF
    END IF

    IF (latomic_sym_mod_oam_nk) THEN
      CALL mp_sum(sym_mod_oam_nk, inter_pool_comm)
      CALL i_write_atomic_am_nk_site(am_unit(23), sym_mod_oam_nk)
      sym_mod_oam_nk = 0.0_DP
    END IF
    IF (latomic_sym_mod_oam_site) THEN
      CALL mp_sum(sym_mod_oam_site, inter_pool_comm)
      CALL i_write_atomic_oam_site(am_unit(24), sym_mod_oam_site)
      sym_mod_oam_site = 0.0_DP
    END IF

    IF (latomic_mod_oam_site) THEN
      IF (latomic_mod_oam_nk) THEN
        CALL mp_sum(mod_oam_nk_site, inter_pool_comm)
        CALL i_write_atomic_am_nk_site(am_unit(20), mod_oam_nk_site)
        mod_oam_nk_site = 0.0_DP
      END IF
      CALL mp_sum(mod_oam_site, inter_pool_comm)
      CALL i_write_atomic_oam_site(am_unit(21), mod_oam_site)
      mod_oam_site = 0.0_DP
    END IF
    IF (latomic_mod_oam_nk) THEN
      CALL mp_sum(mod_oam_nk, inter_pool_comm)
      CALL i_write_atomic_angular(am_unit(16), mod_oam_nk(:, :, :, 1, 1))
      CALL i_write_atomic_angular(am_unit(17), mod_oam_nk(:, :, :, 1, 2))
      CALL i_write_atomic_angular(am_unit(18), mod_oam_nk(:, :, :, 2, 1))
      CALL i_write_atomic_angular(am_unit(19), mod_oam_nk(:, :, :, 2, 2))
      IF (idx >= 0) mod_oam_nk = 0.0_DP
    END IF

    IF (latomic_delta_lq) THEN
      CALL mp_sum(delta_LQ_z, inter_pool_comm)
      CALL mp_sum(delta_LQ2_z, inter_pool_comm)
      CALL i_write_atomic_delta_lq(am_unit(5), delta_LQ_z)
      CALL i_write_atomic_delta_lq(am_unit(22), delta_LQ2_z)
      IF (idx >= 0) THEN
        delta_LQ_z = 0.0_DP
        delta_LQ2_z = 0.0_DP
      END IF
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
    INTEGER::iwfc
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
      DEALLOCATE (OAM_site)
      IF (latomic_oam_nk) THEN
        CLOSE (am_unit(7))
        CLOSE (am_unit(8))
        DEALLOCATE (OAM_nk_site, SAM_nk_site)
      END IF
    END IF
    IF (latomic_delta_lq) THEN
      CLOSE (am_unit(5))
      CLOSE (am_unit(22))
      DEALLOCATE (delta_LQ_z, delta_LQ2_z)
    END IF
    IF (latomic_rxp_nk) THEN
      IF (ionode) THEN
        DO iwfc = 9, 15
          CLOSE (am_unit(iwfc))
        END DO
      END IF
      DEALLOCATE (rxp_nk, rxp_sector_nk)
    END IF
    IF (latomic_mod_oam_nk) THEN
      IF (ionode) THEN
        DO iwfc = 16, 19
          CLOSE (am_unit(iwfc))
        END DO
      END IF
      DEALLOCATE (mod_oam_nk)
    END IF
    IF (latomic_mod_oam_site) THEN
      IF (ionode) THEN
        CLOSE (am_unit(21))
        DEALLOCATE (mod_oam_site)
        IF (latomic_mod_oam_nk) THEN
          CLOSE (am_unit(20))
        END IF
        DEALLOCATE (mod_oam_nk_site)
      END IF
    END IF
    IF (latomic_sym_mod_oam_nk) THEN
      IF (ionode) CLOSE (am_unit(23))
      DEALLOCATE (sym_mod_oam_nk)
    END IF
    IF (latomic_sym_mod_oam_site) THEN
      IF (ionode) CLOSE (am_unit(24))
      DEALLOCATE (sym_mod_oam_site)
    END IF
    IF (ALLOCATED(atomic_lc_atom)) DEALLOCATE (atomic_lc_atom)
    IF (ALLOCATED(atomic_lc_alpha)) DEALLOCATE (atomic_lc_alpha)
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
