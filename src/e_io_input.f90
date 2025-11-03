MODULE e_io_input
  USE input_parameters, ONLY: prefix, outdir
  IMPLICIT NONE
CONTAINS
  SUBROUTINE e_io_bcast(e_mpi_comm)
    USE mp, ONLY: mp_bcast
    USE io_global, ONLY: ionode_id
    INTEGER, INTENT(IN)::e_mpi_comm
    CALL mp_bcast(prefix, ionode_id, e_mpi_comm)
    CALL mp_bcast(outdir, ionode_id, e_mpi_comm)
  END SUBROUTINE e_io_bcast
  !
  SUBROUTINE e_read_qe()
    ! read pw xml file
    USE io_files, ONLY: tmp_dir, prefix_ => prefix, nwordwfc
    USE wvfct, ONLY: nbnd, npwx
    USE noncollin_module, ONLY: npol
    IMPLICIT NONE
    LOGICAL::needwf = .TRUE.
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    tmp_dir = trimcheck(outdir)
    prefix_ = TRIM(prefix)
    CALL read_file_new(needwf)
    nwordwfc = nbnd*npwx*npol
  END SUBROUTINE e_read_qe
END MODULE e_io_input
