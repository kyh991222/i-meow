MODULE i_utils
  IMPLICIT NONE
  PUBLIC
CONTAINS
  SUBROUTINE capitalize(in_char)
    USE upf_utils, ONLY: capital
    CHARACTER(LEN=*), INTENT(INOUT) :: in_char
    INTEGER :: idx
    ! Convert the input string to uppercase
    DO idx = 1, LEN_TRIM(in_char)
      in_char(idx:idx) = capital(in_char(idx:idx))
    END DO
  END SUBROUTINE capitalize
  !
  FUNCTION is_empty_line(line) RESULT(bempty)
    !> Check if the line is empty
    !> or comment, slash, "END"
    LOGICAL::bempty
    CHARACTER(LEN=*), INTENT(IN)::line
    bempty = .FALSE.
    IF (line == ' ' .OR. line(1:1) == '#' .OR. &
        line == '/' .OR. line(1:1) == '!' .OR. &
        line == 'END') bempty = .TRUE.
    RETURN
  END FUNCTION is_empty_line
  !
  !> Write maximum memory usage in KB to standard output.
  SUBROUTINE i_mem_kb()
    USE kinds, ONLY: DP
    USE io_files, ONLY: stdout
    CHARACTER(len=256) :: line
    INTEGER(DP) :: rss_kb, hwm_kb
    INTEGER :: u, ios
    !
    ! IF (.NOT. ionode) RETURN
    rss_kb = -1_DP; hwm_kb = -1_DP

    OPEN (newunit=u, file="/proc/self/status", status="old", action="read", iostat=ios)
    IF (ios /= 0) RETURN

    DO
      READ (u, '(A)', iostat=ios) line
      IF (ios /= 0) EXIT
      IF (INDEX(line, "VmRSS:") == 1) READ (line(7:), *) rss_kb
      IF (INDEX(line, "VmHWM:") == 1) READ (line(7:), *) hwm_kb
    END DO
    CLOSE (u)
    WRITE (stdout, '(5X,"Maximum Memory Usage (KB): ", I8)') hwm_kb
  END SUBROUTINE i_mem_kb
END MODULE i_utils
