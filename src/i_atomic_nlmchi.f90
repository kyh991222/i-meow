! Deprecated.

SUBROUTINE i_atomic_nlmchi_init(proj0, nlmchi_mlms)
  USE kinds, ONLY: DP
  USE basis, ONLY: natomwfc
  USE klist, ONLY: nkstot
  USE wvfct, ONLY: nbnd
  USE e_atomic, ONLY: e_atomic_init
  USE noncollin_module, ONLY: lspinorb
  USE projections, ONLY: wfc_label, nlmchi, fill_nlmchi
  IMPLICIT NONE
  COMPLEX(DP), ALLOCATABLE, INTENT(OUT)::proj0(:, :)
  TYPE(wfc_label), ALLOCATABLE, INTENT(OUT)::nlmchi_mlms(:)
  INTEGER::nwfc, lmax_wfc
  CALL e_atomic_init()
  ALLOCATE (proj0(natomwfc, nbnd))

  ! fill nlmchi w/o SOC case
  IF (lspinorb) THEN
    CALL i_atomic_nlmchi_mlms(nlmchi_mlms)
  ELSE
    nlmchi_mlms = nlmchi
    DO nwfc = 1, natomwfc
      nlmchi_mlms(nwfc)%m = nlmchi(nwfc)%m - nlmchi(nwfc)%l - 1
    END DO
  END IF
END SUBROUTINE i_atomic_nlmchi_init

SUBROUTINE i_atomic_nlmchi_mlms(nlmchi_mlms)
  USE kinds, ONLY: DP
  USE noncollin_module, ONLY: lspinorb
  USE projections, ONLY: wfc_label, nlmchi
  IMPLICIT NONE
  TYPE(wfc_label), ALLOCATABLE, INTENT(OUT)::nlmchi_mlms(:)
  INTEGER :: natomwfc
  INTEGER :: nwfc, istart, iend
  INTEGER :: na, n, l
  INTEGER :: ml, is
  INTEGER :: nblock, expected
  natomwfc = SIZE(nlmchi)
  IF (ALLOCATED(nlmchi_mlms)) DEALLOCATE (nlmchi_mlms)
  ALLOCATE (nlmchi_mlms(natomwfc))
  ! w/o SOC: nlmchi is already labelled by orbital m.
  IF (.NOT. lspinorb) THEN
    nlmchi_mlms(:) = nlmchi(:)
    RETURN
  END IF

  ! w/ SOC:
  ! Construct labels for the uncoupled |l,m_l,m_s> basis.
  ! Convention:
  !   nlmchi_mlms(:)%m  = m_l
  !   nlmchi_mlms(:)%jj = m_s = +/- 1/2
  istart = 1
  nwfc = 0
  DO WHILE (istart <= natomwfc)
    na = nlmchi(istart)%na
    n = nlmchi(istart)%n
    l = nlmchi(istart)%l

    iend = istart
    ! Check if the j manifold is complete for the given l.
    DO WHILE (iend < natomwfc)
      IF (nlmchi(iend + 1)%na /= na) EXIT
      IF (nlmchi(iend + 1)%n /= n) EXIT
      IF (nlmchi(iend + 1)%l /= l) EXIT
      iend = iend + 1
    END DO
    nblock = iend - istart + 1
    expected = 2*(2*l + 1)
    IF (nblock /= expected) THEN
      CALL errore('i_atomic_mlms', &
                  'incomplete j manifold for j,m_j to m_l,m_s transformation', &
                  nblock)
    END IF

    ! Ordering:
    !   m_l = -l,...,+l
    !      m_s = +1/2
    !      m_s = -1/2
    DO is = 1, 2
      DO ml = -l, l
        nwfc = nwfc + 1

        nlmchi_mlms(nwfc)%na = na
        nlmchi_mlms(nwfc)%n = n
        nlmchi_mlms(nwfc)%l = l
        nlmchi_mlms(nwfc)%m = ml
        nlmchi_mlms(nwfc)%ind = (is - 1)*(2*l + 1) + (ml + l + 1)
        nlmchi_mlms(nwfc)%els = nlmchi(istart)%els
        nlmchi_mlms(nwfc)%jj = 1.5_DP - is
      END DO
    END DO

    istart = iend + 1
  END DO

  IF (nwfc /= natomwfc) THEN
    CALL errore('i_atomic_mlms', &
                'wrong number of m_l,m_s atomic-wavefunction labels', &
                ABS(nwfc - natomwfc))
  END IF

END SUBROUTINE i_atomic_nlmchi_mlms
! ================================================== !

SUBROUTINE i_atomic_nlmchi_calc(ik, proj0)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: nbnd
  USE basis, ONLY: natomwfc
  ! USE parameters, ONLY: ntypx
  ! USE noncollin_module, ONLY: angle1, angle2
  USE e_atomic, ONLY: e_atomic_calc
  IMPLICIT NONE
  INTEGER, INTENT(in)::ik
  COMPLEX(DP), ALLOCATABLE, INTENT(inout)::proj0(:, :)
  ! REAL(DP)::tmp1(ntypx), tmp2(ntypx)
  ! tmp1 = angle1
  ! tmp2 = angle2
  ! angle1 = 0.0D0
  ! angle2 = 0.0D0
  CALL e_atomic_calc(ik, proj0)
  ! angle1 = tmp1
  ! angle2 = tmp2
END SUBROUTINE i_atomic_nlmchi_calc
