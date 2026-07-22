MODULE e_mag
  USE lsda_mod, ONLY: nspin
  USE noncollin_module, ONLY: report_mag => report, &
                              pointlist, factlist, r_m
  IMPLICIT NONE
  INTEGER::iun_mag
  CHARACTER(LEN=*), PARAMETER::fn_mag = 'mag_loc.dat'
CONTAINS
  SUBROUTINE e_mag_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode_id
    CALL mp_bcast(report_mag, ionode_id, intra_image_comm)
  END SUBROUTINE e_mag_bcast
  !
  SUBROUTINE e_mag_setup()
    USE constants, ONLY: BOHR_RADIUS_ANGS
    USE fft_base, ONLY: dfftp
    USE cell_base, ONLY: alat
    USE ions_base, ONLY: nsp
    INTEGER::isp
    INTEGER, EXTERNAL::find_free_unit

    IF (report_mag == 0) RETURN
    IF (nspin == 1) &
      CALL errore('e_mag_setup', 'nspin=1 is not supported for magnetization.', 1)

    CALL make_pointlists()

    iun_mag = find_free_unit()
    OPEN (UNIT=iun_mag, FILE=fn_mag)
    WRITE (iun_mag, '("# ", A)') 'type, radius (r_m) [Angstrom]'
    DO isp = 1, nsp
      WRITE (iun_mag, '("# ", I0, 1X, F8.4)') isp, r_m(isp)*alat*BOHR_RADIUS_ANGS
    END DO
    WRITE (iun_mag, '("# ", A)') 'idx, iatom, charge, mag (x, y, z)'
  END SUBROUTINE e_mag_setup
  !
  SUBROUTINE e_write_mag(idx, rho)
    USE kinds, ONLY: DP
    USE ions_base, ONLY: nat
    USE scf, ONLY: scf_type
    USE lsda_mod, ONLY: nspin
    INTEGER, INTENT(IN):: idx
    TYPE(scf_type), INTENT(IN):: rho
    INTEGER::iat
    REAL(DP)::r1_loc(nat), m1_loc(nspin - 1, nat)
    IF (report_mag == 0) RETURN
    IF (MOD(idx, report_mag) /= 0) RETURN

    CALL get_locals(r1_loc, m1_loc, rho%of_r)
    ! Write magnetization data to file
    DO iat = 1, nat
      WRITE (iun_mag, '(I0, 1X, I0, *(1X, ES14.6E3))') idx, iat, r1_loc(iat), m1_loc(:, iat)
    END DO
  END SUBROUTINE e_write_mag
!
  SUBROUTINE e_mag_end()
    IF (report_mag == 0) RETURN
    IF (ALLOCATED(pointlist)) DEALLOCATE (pointlist)
    IF (ALLOCATED(factlist)) DEALLOCATE (factlist)
    CLOSE (iun_mag)
  END SUBROUTINE e_mag_end
END MODULE e_mag
