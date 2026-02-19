MODULE i_var
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  !... small values (epsilons) for various comparisons
  REAL(DP)::eps_wg = 1.0D-6
  !< occupation number smaller than this is considered zero
  REAL(DP)::eps_et = 1.0D-3
  !< consider eigenvalues degenerate if their difference is smaller than this
  REAL(DP)::eps_drho = 1.0D-8
  !< consider charge density converged if drho < eps_drho
CONTAINS
  SUBROUTINE i_var_bcast(e_mpi_comm)
    USE mp, ONLY: mp_bcast
    USE io_global, ONLY: ionode_id
    INTEGER, INTENT(IN)::e_mpi_comm
    CALL mp_bcast(eps_wg, ionode_id, e_mpi_comm)
    CALL mp_bcast(eps_et, ionode_id, e_mpi_comm)
    CALL mp_bcast(eps_drho, ionode_id, e_mpi_comm)
  END SUBROUTINE i_var_bcast
  SUBROUTINE i_var_setup()
    USE constants, ONLY: RYTOEV
    USE io_files, ONLY: stdout
    WRITE (stdout, 3051) "Small Values (Some values may not be used.)"
    WRITE (stdout, 3051) "- eps_wg: ", eps_wg
    WRITE (stdout, 3051) "- eps_et: ", eps_et
    WRITE (stdout, 3051) "- eps_drho: ", eps_drho
    eps_et = eps_et/RYTOEV
3051 FORMAT(5X, A, ES13.5E3)
  END SUBROUTINE i_var_setup
END MODULE i_var
