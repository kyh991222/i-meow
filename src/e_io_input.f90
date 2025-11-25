MODULE e_io_input
  USE input_parameters, ONLY: prefix, outdir
  IMPLICIT NONE
CONTAINS
  SUBROUTINE e_io_bcast(e_mpi_comm)
    USE mp, ONLY: mp_bcast
    USE io_global, ONLY: ionode_id
    USE io_files, ONLY: tmp_dir, prefix_ => prefix
    INTEGER, INTENT(IN)::e_mpi_comm
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    CALL mp_bcast(prefix, ionode_id, e_mpi_comm)
    CALL mp_bcast(outdir, ionode_id, e_mpi_comm)
    tmp_dir = trimcheck(outdir)
    prefix_ = TRIM(prefix)
  END SUBROUTINE e_io_bcast
  ! ================================================== !
  SUBROUTINE e_open_input()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode, ionode_id
    USE open_close_input_file, ONLY: open_input_file
    IMPLICIT NONE
    INTEGER::ierr
    IF (ionode) ierr = open_input_file()
    CALL mp_bcast(ierr, ionode_id, intra_image_comm)
    IF (ierr > 0) CALL errore('e_open_input', 'Error opening input file', ierr)
  END SUBROUTINE e_open_input
!
  SUBROUTINE e_close_input()
    USE io_global, ONLY: ionode
    USE open_close_input_file, ONLY: close_input_file
    IMPLICIT NONE
    INTEGER::ierr
    IF (ionode) ierr = close_input_file()
  END SUBROUTINE e_close_input
  ! ================================================== !
  SUBROUTINE e_set_prefix(idx_time)
    USE io_files, ONLY: prefix_ => prefix
    INTEGER, INTENT(IN)::idx_time
    CHARACTER(LEN=256)::step_char
    IF (idx_time == 0) THEN
      prefix_ = prefix
    ELSE
      WRITE (step_char, '(I0)') idx_time
      prefix_ = TRIM(prefix)//'_td'//TRIM(step_char)
    END IF
  END SUBROUTINE e_set_prefix
  SUBROUTINE e_read_qe(idx_time)
    ! read pw xml file at idx_time
    USE io_files, ONLY: nwordwfc
    USE wvfct, ONLY: nbnd, npwx
    USE noncollin_module, ONLY: npol
    IMPLICIT NONE
    LOGICAL::needwf = .TRUE.
    INTEGER, INTENT(IN)::idx_time
    !
    CALL e_set_prefix(idx_time)
    CALL read_file_new(needwf)
    CALL i_para_check()
    nwordwfc = nbnd*npwx*npol
  END SUBROUTINE e_read_qe
END MODULE e_io_input
