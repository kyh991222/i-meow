SUBROUTINE i_write_klist(iounit, fname)
  USE io_files, ONLY: ionode
  USE klist, ONLY: xk, nkstot
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: iounit
  CHARACTER(LEN=*), INTENT(IN) :: fname
  INTEGER::iks
  !
  IF (.NOT. ionode) RETURN
  OPEN (iounit, file=fname)
  WRITE (iounit, 1998) "iks", "kx", "ky", "kz"
  DO iks = 1, nkstot
    WRITE (iounit, 1999) iks, xk(1:3, iks)
  END DO
  CLOSE (iounit)
1998 FORMAT("#", 9999(A13, ","))
1999 FORMAT(1X, I13, 6(1X, F13.8))
END SUBROUTINE i_write_klist
SUBROUTINE i_write_eigen(iounit, fname)
  USE kinds, ONLY: DP
  USE constants, ONLY: RYtoEV
  USE io_files, ONLY: ionode
  USE wvfct, ONLY: eigen => et, nbnd
  USE klist, ONLY: nkstot, nks
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: iounit
  CHARACTER(LEN=*), INTENT(IN) :: fname
  INTEGER::iks, ibnd
  REAL(DP)::eigen_tot(nbnd, nkstot)
  CALL poolcollect(nbnd, nks, eigen, nkstot, eigen_tot)
  IF (.NOT. ionode) RETURN
  OPEN (iounit, file=fname)
  WRITE (iounit, 1998) "iks", "eigenvalues... (eV)"
  DO iks = 1, nkstot
    WRITE (iounit, 2003) iks, eigen(1:nbnd, iks)*RYtoEV
  END DO
  CLOSE (iounit)
1998 FORMAT("#", 9999(A13, ","))
2003 FORMAT(1X, I13, 9999(1X, F13.8))
END SUBROUTINE i_write_eigen
