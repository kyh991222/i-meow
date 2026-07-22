SUBROUTINE e_env(code, m_ver, i_ver)
  USE mp_global, ONLY: mp_startup
  USE environment, ONLY: environment_start
  USE input_parameters, ONLY: outdir
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  CHARACTER(LEN=*), INTENT(IN) :: m_ver, i_ver
  CHARACTER(LEN=*), PARAMETER::VERSION = 'v1.1.1.2.1'
  CALL mp_startup()
  CALL environment_start(code)

  ! Version check
  WRITE (stdout, '(5X,A)') TRIM(code)//" "//TRIM(i_ver)
  WRITE (stdout, '(5X,A)') "I-MEOW "//TRIM(VERSION)
  IF (m_ver /= VERSION) THEN
    CALL errore('e_env', 'Module version mismatch: '//TRIM(VERSION)// &
                " (expected: "//TRIM(m_ver)//")", 1)
  END IF

  CALL start_clock('init')
  IF (TRIM(outdir) == ' ') outdir = './'
END SUBROUTINE e_env
! ================================================== !
SUBROUTINE e_init(code)
  USE check_stop, ONLY: check_stop_init
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  CALL check_stop_init()
  CALL e_setup_pw()
  ! FIXME: no reason to call setup.
  ! CALL setup()
  ! print QE & PW informations
  CALL e_summary()
  CALL memory_report()
  CALL print_ks_ef_homolumo(.FALSE., 0, 0, 0)
  !
  WRITE (stdout, *)
  WRITE (stdout, '("=========================")')
  WRITE (stdout, '("===== ", (A), " OUTPUT")') code
  WRITE (stdout, '("=========================")')
  !
  CALL stop_clock('init')
  CALL start_clock('calculation')
CONTAINS
  !> setup before calling setup
  SUBROUTINE e_setup_pw()
    USE fft_base, ONLY: dfftp
    USE control_flags, ONLY: noinv, gamma_only
    USE scf, ONLY: v, vrs, vltot, kedtau
    USE wvfct, ONLY: wg, nbnd
    USE gvecs, ONLY: doublegrid
    USE fixed_occ, ONLY: tfixed_occ, f_inp
    USE ions_base, ONLY: if_pos, nat
    USE lsda_mod, ONLY: nspin
    USE noncollin_module, ONLY: noncolin
    !
    IF (gamma_only) CALL errore('p_setup_pw', 'gamma_only not implemented', 1)
    ! compute total local potential (external+scf)
    CALL set_vrs(vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, &
                 nspin, doublegrid)
    ! Occupations
    IF (tfixed_occ) THEN
      IF (noncolin) THEN
        ALLOCATE (f_inp(nbnd, 1))
      ELSE
        ALLOCATE (f_inp(nbnd, nspin))
      END IF
      f_inp = wg
    END IF
    ALLOCATE (if_pos(3, nat))
    if_pos = 1
  END SUBROUTINE e_setup_pw
  ! ================================================== !
  SUBROUTINE e_summary()
    USE klist, ONLY: nkstot, lgauss, smearing, degauss, ltetra
    USE cell_base, ONLY: celldm, at, bg
    USE lsda_mod, ONLY: lsda
    INTEGER::nks_, i, ipol, apol
    ! ... and here more detailed information. Description of the unit cell
    !
    WRITE (stdout, '(/2(3X,3(2X,"celldm(",I1,")=",F11.6),/))') &
      (i, celldm(i), i=1, 6)
    !
    WRITE (stdout, '(5X, &
         &     "crystal axes: (cart. coord. in units of alat)",/, &
         &       3(15x,"a(",i1,") = (",3f11.6," )  ",/ ) )') (apol, &
         (at(ipol, apol), ipol=1, 3), apol=1, 3)
    !
    WRITE (stdout, '(5x, &
         &   "reciprocal axes: (cart. coord. in units 2 pi/alat)",/, &
         &            3(15x,"b(",i1,") = (",3f10.6," )  ",/ ) )') (apol,&
         &  (bg(ipol, apol), ipol=1, 3), apol=1, 3)
    IF (lsda) THEN
      !
      ! ... LSDA case: do not print replicated k-points
      !
      nks_ = nkstot/2
    ELSE
      nks_ = nkstot
    END IF
    !
    IF (lgauss) THEN
      WRITE (stdout, '(/5x,"number of k points=", i6, 2x, &
           &             a," smearing, width (Ry)=",f8.4)') &
           &             nks_, TRIM(smearing), degauss
    ELSE IF (ltetra) THEN
      WRITE (stdout, '(/5x,"number of k points=",i6, &
           &        " (tetrahedron method)")') nks_
    ELSE
      WRITE (stdout, '(/5x,"number of k points=",i6)') nks_
    END IF
  END SUBROUTINE e_summary
END SUBROUTINE e_init
! ================================================== !
SUBROUTINE e_fin()
  USE io_files, ONLY: stdout
  USE i_utils, ONLY: i_mem_kb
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
