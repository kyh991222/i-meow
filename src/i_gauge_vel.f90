!> velocity gauge to consider E-field effects
!> using vector potential A(t)
MODULE i_gauge_vel
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  LOGICAL::use_tot_fint = .FALSE.
  !< use total internal forces
  !< not impose: total internal forces = 0
  LOGICAL::lEext = .FALSE.
  !< flag to use external E-field
  INTEGER::field_type = 0
  !< Field type
  ! E = -(1/c)(∂A/∂t)
  REAL(DP)::E_amp(3) = 0  !< electric field amplitude
  REAL(DP)::E_current(3)  !< electric field current at current time step
  !
  REAL(DP)::vec_pot(3) !< vector potential
  REAL(DP)::AC_freq = 0.0_DP !< frequency for AC field (eV unit)
  REAL(DP)::AC_phase(3) = 0.0_DP
  !< phase for AC field (degree) \
  !< Center Envelop Phase (CEP)

  REAL(DP)::t_on = -inf_real !< turn-on time (fs)
  REAL(DP)::t_fwhm = -inf_real !< width of pulse (fs)
  !
CONTAINS
  SUBROUTINE i_Eext_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    CALL mp_bcast(field_type, ionode_id, intra_image_comm)
    CALL mp_bcast(E_amp, ionode_id, intra_image_comm)
    CALL mp_bcast(AC_freq, ionode_id, intra_image_comm)
    CALL mp_bcast(AC_phase, ionode_id, intra_image_comm)
    CALL mp_bcast(t_on, ionode_id, intra_image_comm)
    CALL mp_bcast(t_fwhm, ionode_id, intra_image_comm)
    !
    SELECT CASE (field_type)
    CASE (0)
      RETURN
    CASE (:-1, 8:)
      CALL errore('i_Eext_checkin', 'field_type must be between 0 and 7', 1)
    CASE (4, 5)
      IF (t_on == -inf_real) THEN
        CALL errore('i_Eext_checkin', &
                    't_on must be given for field_type > 3', 1)
      END IF
    CASE (3)
      CALL errore('i_Eext_checkin', 'field_type not implemented yet.', 1)
    CASE (6, 7)
      IF (t_on == -inf_real) THEN
        CALL errore('i_Eext_checkin', &
                    't_on must be given for field_type 6', 1)
      END IF
      IF (t_fwhm == -inf_real) THEN
        CALL errore('i_Eext_checkin', &
                    't_fwhm must be given for field_type 6', 1)
      END IF
    END SELECT
    !
    IF (ALL(E_amp == 0)) &
      CALL errore('i_Eext_checkin', 'No E_amp with but field_type given.', 1)
  END SUBROUTINE i_Eext_bcast
  ! ==================================================
  SUBROUTINE i_Eext_setup()
    USE io_files, ONLY: stdout, ionode
    USE constants, ONLY: RYTOEV
    USE i_const, ONLY: E_ry2si, FS_RY, DEG2RAD
    !
    IF (field_type == 0) THEN
      lEext = .FALSE.
      vec_pot = 0.0_DP
      E_current = 0.0_DP
    END IF
    !
    lEext = .TRUE.
    WRITE (stdout, "(5X,A)") "External Fields"
    !
    SELECT CASE (field_type)
    CASE (1)
      WRITE (stdout, 5924) "1. Vector Potential Gauge"
    CASE (2)
      WRITE (stdout, 5924) "2. DC field (constant DC)"
    CASE (3)
      WRITE (stdout, 5924) "3. AC field (constant AC)"
      WRITE (stdout, 5926) AC_phase
      WRITE (stdout, 5928) AC_freq
      CALL i_check_AC_freq()
    CASE (4)
      WRITE (stdout, 5924) "4. DC field (turn-on with erf)"
      WRITE (stdout, 5925) t_on
    CASE (5)
      WRITE (stdout, 5924) "5. AC field (turn-on with linear)"
      WRITE (stdout, 5925) t_on
      WRITE (stdout, 5926) AC_phase
      WRITE (stdout, 5928) AC_freq
      CALL i_check_AC_freq()
    CASE (6)
      WRITE (stdout, 5924) "6. AC pulse (sin^2 envelope)"
      WRITE (stdout, 5925) t_on
      WRITE (stdout, 5929) t_fwhm
      WRITE (stdout, 5926) AC_phase
      WRITE (stdout, 5928) AC_freq
      CALL i_check_AC_freq()
    CASE (7)
      WRITE (stdout, 5924) "7. DC pulse (Gaussian envelope)"
      WRITE (stdout, 5925) t_on
      WRITE (stdout, 5929) t_fwhm
    END SELECT
    !
    WRITE (stdout, 5927) E_amp
    !
    ! V/Angstrom to Rydberg unit
    E_amp = E_amp/E_ry2si
    ! E = hf = hbar omega -> E = omega in Rydberg unit
    AC_freq = AC_freq/RYTOEV
    ! FS to Rydberg unit
    t_on = t_on*FS_RY
    t_fwhm = t_fwhm*FS_RY
    ! DEG to RAD
    AC_phase = AC_phase*DEG2RAD
    !
5924 FORMAT(5X, '- E-field type     : ', A)
5925 FORMAT(5X, '- Turn-on time (fs): ', F8.3)
5929 FORMAT(5X, '- FWHM         (fs): ', F8.3)
5926 FORMAT(5X, '- AC phase (degree): ', 3(1X, F8.3))
5928 FORMAT(5X, '- AC freq      (eV):', 1X, F8.3)
5927 FORMAT(5X, '- E_amp(V/Angstrom):', 3(1X, ES13.5E3))
    !
  CONTAINS
    SUBROUTINE i_check_AC_freq()
      IF (AC_freq == 0) THEN
        CALL errore('i_Eext_setup', 'AC_freq must be given for AC field types', 1)
      END IF
    END SUBROUTINE i_check_AC_freq
  END SUBROUTINE i_Eext_setup
  ! ==================================================
  !> Ref) PW/src/g2_kin.f90
  !> Call i_Eext_calc before calling this subroutine
  SUBROUTINE i_Eext_g2kin()
    USE cell_base, ONLY: tpiba2, tpiba
    USE gvecw, ONLY: ecfixed, qcutz, q2sigma
    USE klist, ONLY: xk, ngk, igk_k
    USE gvect, ONLY: g
    USE wvfct, ONLY: g2kin, iks => current_k
    USE i_const, ONLY: C_RY, e1
    INTEGER::ig, npw, i
    REAL(DP)::xk1, xk2, xk3, A_factor
    !
    npw = ngk(iks)
    xk1 = xk(1, iks)
    xk2 = xk(2, iks)
    xk3 = xk(3, iks)
    A_factor = e1/C_RY/tpiba
    !
    !$acc parallel loop present(g2kin, g, igk_k)
    DO i = 1, npw
      ! I-MEOW CHANGED
      g2kin(i) = ((xk1 + g(1, igk_k(i, iks)) + vec_pot(1)*A_factor)**2 + &
                  (xk2 + g(2, igk_k(i, iks)) + vec_pot(2)*A_factor)**2 + &
                  (xk3 + g(3, igk_k(i, iks)) + vec_pot(3)*A_factor)**2)*tpiba2
    END DO
    !
    IF (qcutz > 0.D0) THEN
      !$acc parallel loop present(g2kin)
      DO ig = 1, npw
        g2kin(ig) = g2kin(ig) + qcutz* &
                    (1.D0 + ERF((g2kin(ig) - ecfixed)/q2sigma))
      END DO
    END IF
    !$acc update self(g2kin)
    RETURN
    !
  END SUBROUTINE i_Eext_g2kin
  ! ==================================================
  SUBROUTINE i_Eext_gauge(psi_b)
    USE fft_interfaces, ONLY: fft_interpolate
    USE fft_base, ONLY: dffts, dfftp
    USE fft_wave, ONLY: wave_g2r, wave_r2g
    USE cell_base, ONLY: alat
    USE wvfct, ONLY: npw, npwx, iks => current_k
    USE klist, ONLY: igk_k
    USE uspp, ONLY: nkb
    USE i_const, ONLY: C_RY, e1
    USE e_posi, ONLY: posi_d
    COMPLEX(DP), INTENT(INOUT) :: psi_b(npwx, nkb)
    INTEGER::ikb, iir
    REAL(DP)::A_factor, phase
    COMPLEX(DP) :: grids(dffts%nnr), gridd(dfftp%nnr)
    !
    IF (.NOT. lEext) RETURN
    A_factor = e1/C_RY
    DO ikb = 1, nkb
      CALL wave_g2r(psi_b(1:npw, ikb:ikb), grids, dffts, igk=igk_k(:, iks))
      CALL fft_interpolate(dffts, grids, dfftp, gridd)

      !... psi(r,t) <- psi(r) * exp(i alpha A(r))
      DO iir = 1, dfftp%nnr
        phase = SUM(A_factor*vec_pot(1:3)*posi_d(1:3, iir)*alat)
        gridd(iir) = gridd(iir)*DCMPLX(DCOS(phase), -DSIN(phase))
      END DO

      CALL fft_interpolate(dfftp, gridd, dffts, grids)
      CALL wave_r2g(grids, psi_b(1:npw, ikb:ikb), dffts, igk=igk_k(:, iks))
    END DO
  END SUBROUTINE i_Eext_gauge
  ! ==================================================
  SUBROUTINE i_Eext_calc(t)
    USE constants, ONLY: pi, tpi
    USE i_const, ONLY: C_RY, FS_RY
    REAL(DP), INTENT(IN)::t ! time (Ryd. unit)
    REAL(DP):: a, b, t_w, t_c, N
    REAL(DP)::rad1(3), rad2(3)
    !
    SELECT CASE (field_type)
    CASE (1)
      ! E(t) = 0
      ! A(t) = A_0 = -c(E_0)
      E_current = 0
      vec_pot = -C_RY*E_amp
    CASE (2)
      ! E(t) = E_0
      ! A(t) = A*t = -c(E_0)*t
      E_current = E_amp
      vec_pot = -C_RY*E_amp*t
    CASE (3)
      CALL errore('i_Eext_calc', 'field_type 3 not implemented yet.', 1)
    CASE (4)
      ! E(t) = E_0 [1+erf(at-b)]/2
      ! A(t) = A_0 [t + (t-b/a)*erf(at-b)+b/a*erf(-b) &
      !    + [1/a/sqrt(pi)]{exp[-(at-b)^2]-exp[-b^2]}]/2
      t_on = 10*FS_RY
      a = 4/t_on
      b = 2.5
      E_current = E_amp*(1 + ERF(a*t - b))/2
      vec_pot = -C_RY*E_amp/2 &
                *(t &
                  + (t - b/a)*ERF(a*t - b) + b/a*ERF(-b) &
                  + (1/a/SQRT(pi))*(EXP(-(a*t - b)**2) - EXP(-b**2)))
    CASE (5)
      ! E(t) = E_0 cos(wt)
      ! A(t) = A_0 sin(wt)/w
      ! turn-on with t
      IF (t <= t_on) THEN
        E_current = E_amp*(t/t_on)*DCOS(AC_freq*t + AC_phase)
        vec_pot = -(C_RY*E_amp)/(AC_freq*t_on) &
                  *(t*DSIN(AC_freq*t + AC_phase) &
                    + (DCOS(AC_freq*t + AC_phase) - COS(AC_phase))/AC_freq)
      ELSE
        E_current = E_amp*DCOS(AC_freq*t + AC_phase)
        vec_pot = -(C_RY*E_amp)/AC_freq &
                  *(DSIN(AC_freq*t + AC_phase) &
                    + (DCOS(AC_freq*t_on + AC_phase) - COS(AC_phase))/(AC_freq*t_on))
      END IF
    CASE (6)
      ! E(t) = E_0 cos(wt) sin^2(pi t/t_w)
      ! t_w = 2*t_fwhm
      ! N = w*t_w/2pi
      ! A(t) = A_0 [sin(wt+phi) (2*N^2 sin^2(wt/N) - 1) + Ncos(wt+phi)sin(2wt/N) + sin(phi)]/[2w(N^2-1)]
      IF (t <= t_on - t_fwhm) THEN
        E_current = 0
        vec_pot = 0
      ELSE IF (t <= t_on + t_fwhm) THEN
        t_w = 2*t_fwhm
        t_c = t - t_on + t_fwhm
        N = (AC_freq*t_w)/tpi
        a = t_c/t_w*pi
        b = -pi*N ! center reference phase instead of t_on reference phase
        rad2 = AC_phase + b
        rad1 = AC_freq*t_c + rad2
        E_current = E_amp*DCOS(rad1)*DSIN(a)**2
        vec_pot = -(C_RY*E_amp) &
                  *( &
                  DSIN(rad1)*(2*(N**2)*(DSIN(a)**2) - 1) &
                  + N*DCOS(rad1)*DSIN(2*a) &
                  + DSIN(rad2) &
                  )/(2*AC_freq*(N**2 - 1))
      ELSE
        t_w = 2*t_fwhm
        N = (AC_freq*t_w)/tpi
        b = -pi*N ! center reference phase instead of t_on reference phase
        rad2 = AC_phase + b
        rad1 = AC_freq*t_w + rad2
        E_current = 0
        vec_pot = -(C_RY*E_amp)*(-DSIN(rad1) + DSIN(rad2))/(2*AC_freq*(N**2 - 1))
      END IF
    CASE (7)
      ! E(t) = E_0 exp[-(t-t_on)^2/(2*sigma^2)]
      ! t_on as center of the pulse
      ! A(t) = A_0 sigma sqrt(pi/2) [erf((t-t_on)/sqrt(2)/sigma) - erf(-t_on/sqrt(2)/sigma)]
      a = t_fwhm/SQRT(8*LOG(2.0_DP)) ! sigma
      E_current = E_amp*EXP(-(((t - t_on)/a)**2)/2)
      vec_pot = -(C_RY*E_amp)*a*SQRT(pi/2) &
                *(ERF((t - t_on)/SQRT(2.0_DP)/a) - ERF(-t_on/SQRT(2.0_DP)/a))
    END SELECT
  END SUBROUTINE i_Eext_calc
  ! ==================================================
  SUBROUTINE i_Eext_force(force)
    !> External Forces.
    !> Ref) PW/src/add_efield.f90
    USE kinds, ONLY: DP
    USE i_const, ONLY: e1
    USE ions_base, ONLY: nat, ityp, zv
    REAL(DP), INTENT(INOUT) :: force(3, nat)
    INTEGER::iat
    !
    IF (.NOT. lEext) RETURN !< early return
    CALL i_Eext_calc(0.0_DP)
    DO iat = 1, nat
      force(:, iat) = force(:, iat) + e1*E_current(:) &
                      *zv(ityp(iat))
    END DO
  END SUBROUTINE i_Eext_force
END MODULE i_gauge_vel
