!> Ref. PW/src/dynamics_module.f90
!> Totally replace the feature of dynamics_module.f90
!> It performs the atomic motion.
MODULE e_motion
  USE kinds, ONLY: DP
  USE force_mod, ONLY: force_new => force
  IMPLICIT NONE
  SAVE
  PRIVATE
  ! Inputs
  LOGICAL, PUBLIC::lmotion = .TRUE.
  CHARACTER(LEN=2), PUBLIC::calc = '  '
  LOGICAL, PUBLIC::tionvel = .FALSE.
  REAL(DP), ALLOCATABLE, PUBLIC::rd_vel(:, :)

  ! Velocity
  INTEGER::ndof !< number of degrees of freedom
  REAL(DP), ALLOCATABLE, PUBLIC::mass(:) !< atomic masses in ry
  REAL(DP)::total_mass !< total atomic mass in ry
  REAL(DP), ALLOCATABLE, PUBLIC::e_velo(:, :) !< velocities of ions

  ! Force
  REAL(DP), ALLOCATABLE, PUBLIC::force_old(:, :) !< forces on atoms
  PUBLIC::force_new

  ! Functions
  PUBLIC::e_motion_bcast, e_motion_checkin, e_motion_setup
  PUBLIC::dealloc_e_motion_vars, e_move_ions, e_calc_force
CONTAINS
  SUBROUTINE e_motion_bcast(e_mpi_comm)
    USE mp, ONLY: mp_bcast
    USE io_global, ONLY: ionode_id
    INTEGER, INTENT(IN)::e_mpi_comm
    CALL mp_bcast(lmotion, ionode_id, e_mpi_comm)
  END SUBROUTINE e_motion_bcast
  !
  SUBROUTINE e_motion_checkin()
    USE input_parameters, ONLY: tprnfor, ion_dynamics
    USE control_flags, ONLY: lforce => tprnfor
    lforce = tprnfor
    IF (.NOT. lmotion) RETURN
    lforce = .TRUE.
    SELECT CASE (TRIM(ion_dynamics))
    CASE ('simple')
      calc = 'sp'
    CASE ('verlet')
      calc = 'vd'
      CALL errore('p_iosys', 'ion_dynamics verlet is not implmented', 1)
    CASE ('velocity-verlet')
      calc = 'wd'
      CALL errore('p_iosys', 'ion_dynamics velocity-verlet is not implmented', 1)
    CASE ('langevin')
      calc = 'ld'
      CALL errore('p_iosys', 'ion_dynamics langevin is not implmented', 1)
    CASE ('langevin-smc', 'langevin+smc')
      calc = 'ls'
      CALL errore('p_iosys', 'ion_dynamics langevin-smc is not implmented', 1)
    CASE DEFAULT
      CALL errore('p_iosys', 'ion_dynamics not supported:'//TRIM(ion_dynamics), 1)
    END SELECT
  END SUBROUTINE
  ! ================================================== !
  SUBROUTINE e_motion_setup()
    USE constants, ONLY: amu_ry
    USE io_files, ONLY: stdout
    USE cell_base, ONLY: alat
    USE ions_base, ONLY: amass, ityp, nat, if_pos
    INTEGER::iat, ipol
    REAL(DP)::factor
    !
    IF (.NOT. lmotion) RETURN
    !
    CALL allocate_e_motion_vars()
    IF (.NOT. tionvel) THEN
      WRITE (stdout, '(5X,A)') "Atomic Motion Calculation Enabled"
      WRITE (stdout, '(5X,A)') '- No initial velocities provided.'
      WRITE (stdout, '(5X,A)') '- Setting to zero.'
      e_velo = 0.0_DP
    ELSE
      WRITE (stdout, '(5X,A)') "Atomic Motion Calculation Enabled"
      WRITE (stdout, '(5X,A)') '- Initial velocities provided.'
      DO iat = 1, nat
        factor = DSQRT(2.0D0/amass(ityp(iat))/amu_ry)/alat
        DO ipol = 1, 3
          IF (rd_vel(ipol, iat) >= 0.0_DP) THEN
            e_velo(ipol, iat) = factor*DSQRT(rd_vel(ipol, iat))
          ELSE
            e_velo(ipol, iat) = factor*-DSQRT(-rd_vel(ipol, iat))
          END IF
        END DO
      END DO
    END IF
    IF (ALLOCATED(rd_vel)) DEALLOCATE (rd_vel)
    ALLOCATE (force_old(3, nat))

    ! ... masses in rydberg atomic units
    mass(1:nat) = amass(ityp(1:nat))*amu_ry
    total_mass = SUM(mass)
    !... the number of degrees of freedom
    IF (ANY(if_pos(:, :) == 0)) THEN
      ndof = 3*nat - COUNT(if_pos(:, :) == 0)
    ELSE
      ndof = 3*nat - 3
    END IF
  END SUBROUTINE e_motion_setup
  ! ================================================== !
  SUBROUTINE allocate_e_motion_vars()
    USE ions_base, ONLY: nat
    IF (.NOT. ALLOCATED(mass)) ALLOCATE (mass(nat))
    IF (.NOT. ALLOCATED(e_velo)) ALLOCATE (e_velo(3, nat))
  END SUBROUTINE allocate_e_motion_vars
  !
  SUBROUTINE dealloc_e_motion_vars()
    IF (ALLOCATED(mass)) DEALLOCATE (mass)
    IF (ALLOCATED(e_velo)) DEALLOCATE (e_velo)
  END SUBROUTINE dealloc_e_motion_vars
  ! ================================================== !
  SUBROUTINE e_move_ions(dt_ry)
    USE mp, ONLY: mp_bcast
    USE mp_bands, ONLY: intra_bgrp_comm
    USE io_global, ONLY: ionode, ionode_id
    USE cell_base, ONLY: alat
    USE ions_base, ONLY: tau, nat
    INTEGER::iat
    REAL(DP), INTENT(IN)::dt_ry
    IF (.NOT. lmotion) RETURN
    IF (ionode) THEN
      FORALL (iat=1:nat) &
        tau(:, iat) = tau(:, iat) &
                      + e_velo(:, iat)*dt_ry & ! v dt
                      + 0.5_DP*(force_old(:, iat)/mass(iat)/alat)*dt_ry**2 ! 0.5 a dt^2
    END IF
    CALL mp_bcast(tau, ionode_id, intra_bgrp_comm)
  END SUBROUTINE e_move_ions
  ! ================================================== !
  SUBROUTINE e_calc_force(dt_ry)
    USE ions_base, ONLY: nat
    USE cell_base, ONLY: alat
    INTEGER::iat
    REAL(DP), INTENT(IN)::dt_ry
    IF (.NOT. lmotion) RETURN
    CALL e_forces()
    FORALL (iat=1:nat) &
      e_velo(:, iat) = e_velo(:, iat) &
                       + 0.5_DP*(force_old(:, iat) + force_new(:, iat)) &
                       *dt_ry/mass(iat)/alat ! v += a dt
    force_old(:, :) = force_new(:, :)
  END SUBROUTINE e_calc_force
END MODULE e_motion
