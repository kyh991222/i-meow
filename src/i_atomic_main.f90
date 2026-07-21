MODULE i_atomic
  USE constants, ONLY: DP
  USE klist, ONLY: nkstot
  USE wvfct, ONLY: nbnd
  USE basis, ONLY: natomwfc
  USE noncollin_module, ONLY: lspinorb
  USE projections, ONLY: wfc_label, proj
  IMPLICIT NONE
  LOGICAL, PRIVATE::latom_orbital = .FALSE.
  !< requires atomic orbital calculation
  LOGICAL::lwrite_atomic = .FALSE.
  !< write atomic orbital coefficients
  LOGICAL::latomic_oam = .FALSE.
  !< write atomic orbital angular momentum and spin angular momentum
  CHARACTER(len=4)::atomic_oam_basis = 'cart'
  !< 'cart' or 'mlms'

  COMPLEX(DP), ALLOCATABLE :: wfcatom(:, :, :)
  COMPLEX(DP), ALLOCATABLE::proj0(:, :)
  INTEGER, ALLOCATABLE::unit(:)
  INTEGER::am_unit(3)
  REAL(DP), ALLOCATABLE::OAM(:, :, :), SAM(:, :, :), JAM(:, :, :)
  ! TYPE(wfc_label), ALLOCATABLE::nlmchi_mlms(:)
CONTAINS
  SUBROUTINE i_atomic_print_clock()
    USE io_global, ONLY: stdout
    WRITE (stdout, '(/5x,"Called by i_atomic:")')
    CALL print_clock('i_atomic_init')
    CALL print_clock('i_atomic_calc')
    CALL print_clock('i_atomic_basis_convert')
    CALL print_clock('i_atomic_angular')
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
    CALL mp_bcast(latomic_oam, ionode_id, intra_image_comm)
    CALL mp_bcast(atomic_oam_basis, ionode_id, intra_image_comm)

    latom_orbital = lwrite_atomic .OR. latomic_oam
    IF (.NOT. latom_orbital) RETURN

    CALL start_clock('i_atomic_init')
    CALL start_clock('e_atomic')

    CALL e_atomic_init
    ALLOCATE (wfcatom(npwx*npol, natomwfc, nks))
    DO ik = 1, nks
      CALL e_atomic_calc(ik, wfcatom(:, :, ik))
    END DO
    CALL e_atomic_fin()
    CALL stop_clock('e_atomic')

    ! check nlmchi
    istart = 1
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

    ALLOCATE (proj0(natomwfc, nbnd))

    IF (lwrite_atomic) CALL i_write_atomic_init()
    IF (latomic_oam) THEN
      am_unit(1) = find_free_unit()
      OPEN (am_unit(1), file='atomic_oam.dat')
      WRITE (am_unit(1), 1526)
      ALLOCATE (OAM(3, nbnd, nkstot))
      OAM = 0.0_DP

      am_unit(2) = find_free_unit()
      OPEN (am_unit(2), file='atomic_sam.dat')
      WRITE (am_unit(2), 1526)
      ALLOCATE (SAM(3, nbnd, nkstot))
      SAM = 0.0_DP

      ! IMPORTANT: lspinorb is assigned after read_xml
      IF (lspinorb) THEN
        am_unit(3) = find_free_unit()
        OPEN (am_unit(3), file='atomic_jam.dat')
        WRITE (am_unit(3), 1526)
        ALLOCATE (JAM(3, nbnd, nkstot))
      END IF
    END IF
    CALL stop_clock('i_atomic_init')
1526 FORMAT("# (idx,) ik, ibnd, AM_x, AM_y, AM_z [hbar]")
  END SUBROUTINE i_atomic_init

  !> for each k
  SUBROUTINE i_atomic_calc(ik, evc)
    USE klist, ONLY: ngk
    USE lsda_mod, ONLY: nspin
    USE projections, ONLY: nlmchi, proj
    USE becmod, ONLY: calbec
    USE wvfct, ONLY: npwx
    USE noncollin_module, ONLY: noncolin, npol
    USE io_files, ONLY: ionode
    INTEGER, INTENT(in)::ik
    COMPLEX(DP), INTENT(IN)::evc(:, :)
    INTEGER::npw_, ikstot, istart, iend, l
    INTEGER, EXTERNAL::global_kpoint_index
    COMPLEX(DP)::proj0_tmp(natomwfc, nbnd)
    INTEGER, PARAMETER::num_spin = 2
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
      proj(:, :, ik) = ABS(proj0(:, :))**2
    END IF

    IF (.NOT. latomic_oam) GOTO 5125

    IF (nspin /= 4) THEN
      CALL errore('i_atomic_calc', 'Not implemented for nspin /= 4', nspin)
    END IF

    ikstot = global_kpoint_index(nkstot, ik)
    istart = 1
    DO WHILE (istart <= natomwfc)
      l = nlmchi(istart)%l
      iend = istart + num_spin*(2*nlmchi(istart)%l + 1) - 1

      ! Get OAM and SAM
      SELECT CASE (atomic_oam_basis)
      CASE ('cart')
        IF (lspinorb) THEN
          CALL i_atomic_jmj_to_cart(l, nbnd, proj0(istart:iend, :), proj0_tmp(istart:iend, :))
          CALL i_atomic_angular_cart(l, nbnd, num_spin, proj0_tmp(istart:iend, :), OAM(:, :, ikstot), SAM(:, :, ikstot))
        ELSE
          CALL i_atomic_angular_cart(l, nbnd, num_spin, proj0(istart:iend, :), OAM(:, :, ikstot), SAM(:, :, ikstot))
        END IF
      CASE ('mlms')
        IF (lspinorb) THEN
          CALL i_atomic_jmj_to_mlms(l, nbnd, proj0(istart:iend, :), proj0_tmp(istart:iend, :))
        ELSE
          CALL i_atomic_cart_to_mlms(l, nbnd, num_spin, proj0(istart:iend, :), proj0_tmp(istart:iend, :))
        END IF
        CALL i_atomic_angular_mlms(l, nbnd, num_spin, proj0_tmp(istart:iend, :), OAM(:, :, ikstot), SAM(:, :, ikstot))
      CASE DEFAULT
        CALL errore('i_atomic_calc', 'Unknown atomic_oam_basis', 1)
      END SELECT
      istart = iend + 1
    END DO

    IF (iend /= natomwfc) THEN
      CALL errore('i_atomic_calc', 'Not all atomic orbitals are processed', iend)
    END IF
5125 CALL stop_clock('i_atomic_calc')
  END SUBROUTINE i_atomic_calc

  !> for each idx
  SUBROUTINE i_atomic_write(idx)
    USE mp, ONLY: mp_sum
    USE mp_pools, ONLY: intra_pool_comm, inter_pool_comm
    USE klist, ONLY: nks
    INTEGER, INTENT(in)::idx
    IF (.NOT. latom_orbital) RETURN
    IF (lwrite_atomic) THEN
      CALL poolrecover(proj, nbnd*natomwfc, nkstot, nks)
      CALL i_write_atomic_do(idx)
    END IF
    IF (latomic_oam) THEN
      CALL mp_sum(OAM, inter_pool_comm)
      CALL mp_sum(SAM, inter_pool_comm)
      CALL i_write_atomic_angular(am_unit(1), OAM)
      CALL i_write_atomic_angular(am_unit(2), SAM)
      IF (lspinorb) THEN
        JAM = OAM + SAM
        CALL i_write_atomic_angular(am_unit(3), JAM)
      END IF
      IF (idx >= 0) THEN
        OAM = 0.0_DP
        SAM = 0.0_DP
      END IF
    END IF
  CONTAINS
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
  END SUBROUTINE i_atomic_write

  SUBROUTINE i_atomic_end()
    USE e_atomic, ONLY: e_atomic_fin
    IF (.NOT. latom_orbital) RETURN
    DEALLOCATE (wfcatom)
    DEALLOCATE (proj0)
    IF (lwrite_atomic) CALL i_write_atomic_end()
    IF (latomic_oam) THEN
      CLOSE (am_unit(1))
      CLOSE (am_unit(2))
      DEALLOCATE (OAM, SAM)
      IF (lspinorb) THEN
        CLOSE (am_unit(3))
        DEALLOCATE (JAM)
      END IF
    END IF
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
