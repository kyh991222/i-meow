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
END MODULE i_utils
