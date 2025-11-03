MODULE e_wvfct
  USE kinds, ONLY: DP
  USE klist, ONLY: nks
  USE wvfct, ONLY: iks => current_k, nbnd, npw, npwx
  USE lsda_mod, ONLY: lsda
  USE noncollin_module, ONLY: npol, noncolin
  IMPLICIT NONE
  COMPLEX(DP), ALLOCATABLE::e_evc(:, :, :)
  !< full wavefunctions. \
  !< size (npwx*npol, nbnd, nks)
CONTAINS
  SUBROUTINE e_iks_start(code)
    USE klist, ONLY: ngk
    USE wvfct, ONLY: npw
    USE lsda_mod, ONLY: current_spin, isk
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: code
    npw = ngk(iks)
    IF (lsda) current_spin = isk(iks)
  END SUBROUTINE e_iks_start
  ! ================================================== !
  SUBROUTINE i_print_iks(iks, code)
    USE klist, ONLY: nks
    USE io_global, ONLY: stdout, ionode
    IMPLICIT NONE
    INTEGER, INTENT(IN)::iks
    CHARACTER(LEN=*), INTENT(IN) :: code
    REAL(DP), EXTERNAL::get_clock

    IF (MOD(iks, 25) /= 1) RETURN
    IF (ionode) THEN
      WRITE (stdout, 9999) iks, nks, get_clock(code)
      FLUSH (stdout)
    END IF
9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
  END SUBROUTINE i_print_iks
  ! ================================================== !
  SUBROUTINE e_get_evc()
    !> read iks wfc to evc
    USE io_files, ONLY: restart_dir
    USE pw_restart_new, ONLY: read_collected_wfc
    USE wavefunctions, ONLY: evc
    CALL read_collected_wfc(restart_dir(), iks, evc)
  END SUBROUTINE e_get_evc
  ! ================================================== !
  SUBROUTINE e_read_wfcs(idx_time)
    !> read wfcs at idx_time to psi
    USE io_files, ONLY: restart_dir, prefix_ => prefix
    USE pw_restart_new, ONLY: read_collected_wfc
    USE klist, ONLY: nks
    USE wvfct, ONLY: npwx, nbnd
    USE noncollin_module, ONLY: npol
    INTEGER, INTENT(IN)::idx_time
    INTEGER::iks
    CHARACTER(LEN=256)::prefix, step_char, dirname

    IF (idx_time /= 0) THEN
      prefix = prefix_
      prefix_ = TRIM(prefix)//'_td'//TRIM(step_char)
    END IF
    WRITE (step_char, '(I0)') idx_time
    dirname = restart_dir()
    IF (idx_time /= 0) THEN
      prefix_ = prefix
    END IF
    DO iks = 1, nks
      CALL read_collected_wfc(dirname, iks, e_evc(:, :, iks))
    END DO
  END SUBROUTINE e_read_wfcs
END MODULE e_wvfct

