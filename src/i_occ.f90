! modify occupation factor.
MODULE i_occ
  USE kinds, ONLY: DP
  IMPLICIT NONE
  TYPE::occ_data
    INTEGER::ik_g
    INTEGER::ibnd
    REAL(DP)::occ
  END TYPE occ_data
  INTEGER::nocc = 0
  TYPE(occ_data), ALLOCATABLE::occ_list(:)
  LOGICAL::weighted_occ = .FALSE.
CONTAINS
  SUBROUTINE i_occ_read_card()
    USE parser, ONLY: read_line, field_count
    CHARACTER(len=256)::line
    LOGICAL::tend
    INTEGER::iocc, nfield, ik_g, ibnd
    REAL(DP)::occ

    CALL read_line(line, end_of_file=tend)
    IF (tend) CALL errore('i_occ_read_card', &
                          'missing number of occupation entries', 1)

    READ (line, *) nocc
    ALLOCATE (occ_list(nocc))

    DO iocc = 1, nocc
      CALL read_line(line, end_of_file=tend)
      IF (tend) CALL errore('i_occ_read_card', &
                            'missing occupation entry', 1)
      CALL field_count(nfield, line)
      IF (nfield /= 3) CALL errore('i_occ_read_card', &
                                   'invalid occupation entry', 1)

      READ (line, *) ik_g, ibnd, occ
      IF (ABS(occ) > 1.0_DP) THEN
        CALL errore('i_occ_read_card', 'invalid occupation factor', 1)
      END IF

      occ_list(iocc)%ik_g = ik_g
      occ_list(iocc)%ibnd = ibnd
      occ_list(iocc)%occ = occ
    END DO
  END SUBROUTINE i_occ_read_card
  !
  SUBROUTINE i_occ_apply(nelec_old, nelec_new)
    USE wvfct, ONLY: wg, nbnd
    USE io_global, ONLY: ionode
    USE klist, ONLY: wk, nkstot, nks
    REAL(DP), INTENT(OUT)::nelec_old, nelec_new
    INTEGER::iocc, jocc, ik_g, iks, ibnd
    REAL(DP)::occ
    IF (nocc <= 0) RETURN
    !... check invalid inputs
    DO iocc = 1, nocc
      ik_g = occ_list(iocc)%ik_g
      ibnd = occ_list(iocc)%ibnd
      ! read_card is called before klist is initialized,
      ! so we need to check the validity of ik_g and ibnd here.
      IF (ik_g < 1) THEN
        WRITE (*, *) 'invalid k-point index = ', ik_g
        CALL errore('i_occ_apply', 'k-point index must be a positive integer', iocc)
      ELSE IF (ik_g > nkstot) THEN
        WRITE (*, *) 'nkstot = ', nkstot, ' ik_g = ', ik_g
        CALL errore('i_occ_apply', 'k-point index out of bounds', iocc)
      END IF
      IF (ibnd < 1) THEN
        WRITE (*, *) 'invalid band index = ', ibnd
        CALL errore('i_occ_apply', 'band index must be a positive integer', iocc)
      ELSE IF (ibnd > nbnd) THEN
        WRITE (*, *) 'nbnd = ', nbnd, ' ibnd = ', ibnd
        CALL errore('i_occ_apply', 'band index out of bounds', iocc)
      END IF

      DO jocc = iocc + 1, nocc
        IF (ik_g == occ_list(jocc)%ik_g .AND. &
            ibnd == occ_list(jocc)%ibnd) THEN
          WRITE (*, *) 'ik_g = ', ik_g, ' ibnd = ', ibnd
          CALL errore('i_occ_apply', 'duplicate occupation entry', iocc)
        END IF
      END DO
    END DO

    nelec_old = 0.0_DP
    nelec_new = 0.0_DP
    IF (ionode) THEN
      nelec_old = SUM(wg(1:nbnd, 1:nkstot))
      DO iocc = 1, nocc
        ik_g = occ_list(iocc)%ik_g
        ibnd = occ_list(iocc)%ibnd
        occ = occ_list(iocc)%occ

        IF (weighted_occ) THEN
          IF (occ < 0.0_DP) THEN
            occ = wk(ik_g) - ABS(occ)
          END IF
          wg(ibnd, ik_g) = occ
        ELSE
          IF (occ < 0.0_DP) THEN
            occ = 1 - ABS(occ)
          END IF
          wg(ibnd, ik_g) = occ*wk(ik_g)
        END IF
      END DO
      nelec_new = SUM(wg(1:nbnd, 1:nkstot))
    END IF

    CALL poolscatter(nbnd, nkstot, wg, nks, wg)
  END SUBROUTINE i_occ_apply
END MODULE i_occ
