SUBROUTINE e_env(code)
  USE mp_global, ONLY: mp_startup
  USE environment, ONLY: environment_start
  USE input_parameters, ONLY: outdir
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  CALL mp_startup()
  CALL environment_start(code)
  CALL start_clock('init')
  IF (TRIM(outdir) == ' ') outdir = './'
END SUBROUTINE e_env
! ================================================== !
SUBROUTINE e_fin()
  USE io_files, ONLY: stdout
  IMPLICIT NONE
  CALL stop_clock('calculation')
  CALL i_mem_kb()
  WRITE (stdout, '(/,A)', advance='NO') "  PW computation times:"
  CALL print_clock_pw()
  CALL print_clock('init')
  CALL print_clock('calculation')
END SUBROUTINE e_fin
! ================================================== !
SUBROUTINE e_stop(code, date, time)
  ! data = __DATA__
  ! time = __TIME__
  USE environment, ONLY: environment_end
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  CHARACTER(LEN=*), INTENT(IN) :: date
  CHARACTER(LEN=*), INTENT(IN) :: time
  !
  CALL environment_end(code)
  WRITE (stdout, *) "Compiled on: ", date, ' ', time
  CALL stop_pp()
  CALL do_stop()
END SUBROUTINE e_stop
