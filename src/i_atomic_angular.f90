! ==================================================
! Calculate orbital and spin angular momenta from
! projections in the complex |l,m_l>|sigma_z> basis.
!
! nspin = 1:
!   Only OAM is calculated.
! nspin = 2:
!   Both OAM and SAM are calculated.
! ==================================================
SUBROUTINE i_atomic_angular_mlms(l_in, nbnd, nspin, proj0_mlms, OAM, SAM)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l_in
  INTEGER, INTENT(IN) :: nbnd
  INTEGER, INTENT(IN) :: nspin
  COMPLEX(DP), INTENT(IN) :: proj0_mlms(nspin*(2*l_in + 1), nbnd)
  REAL(DP), INTENT(INOUT) :: OAM(3, nbnd)
  REAL(DP), INTENT(INOUT) :: SAM(3, nbnd)
  INTEGER :: norb, ibnd, ispin, is0, im, m_l
  REAL(DP) :: ladder
  COMPLEX(DP) :: p_m, p_mp1, z_ladder
  COMPLEX(DP) :: p_up, p_dw, spin_offdiag
  CALL start_clock('i_atomic_angular')
  IF (l_in < 0) THEN
    CALL errore("i_atomic_angular_mlms", &
                "Invalid l value", 1)
  END IF

  norb = 2*l_in + 1
  DO ibnd = 1, nbnd
    ! OAM:
    !   L acts only in orbital space and does not mix spin.
    !   Therefore each spin channel is handled independently.
    DO ispin = 1, nspin
      is0 = (ispin - 1)*norb
      DO im = 1, norb - 1
        m_l = im - l_in - 1

        ! <l,m+1|L_+|l,m> = sqrt[l(l+1)-m(m+1)] P_{m+1}^* P_m
        ! <l,m|L_-|l,m+1> = <l,m+1|L_+|l,m>*
        p_m = proj0_mlms(is0 + im, ibnd)
        p_mp1 = proj0_mlms(is0 + im + 1, ibnd)
        ladder = SQRT(REAL(l_in*(l_in + 1) - m_l*(m_l + 1), DP))
        z_ladder = ladder*CONJG(p_mp1)*p_m

        ! <L_x> = (z_ladder + z_ladder*)/2
        OAM(1, ibnd) = OAM(1, ibnd) + REAL(z_ladder, DP)
        ! <L_y> = (z_ladder - z_ladder*)/(2i)
        OAM(2, ibnd) = OAM(2, ibnd) + AIMAG(z_ladder)
        ! <L_z> = sum_m m |P_m|^2
        OAM(3, ibnd) = OAM(3, ibnd) + &
                       REAL(m_l, DP)*ABS(p_m)**2

      END DO
      im = norb
      m_l = im - l_in - 1
      p_m = proj0_mlms(is0 + im, ibnd)
      OAM(3, ibnd) = OAM(3, ibnd) + &
                     REAL(m_l, DP)*ABS(p_m)**2
    END DO

    ! SAM:
    !   Spin operators mix spin-up and spin-down states.
    !   For nspin=1, the spin degree of freedom is not represented,
    IF (nspin == 2) THEN
      DO im = 1, norb
        p_up = proj0_mlms(im, ibnd)
        p_dw = proj0_mlms(im + norb, ibnd)
        spin_offdiag = CONJG(p_up)*p_dw

        ! S_x
        SAM(1, ibnd) = SAM(1, ibnd) + REAL(spin_offdiag, DP)
        ! S_y
        SAM(2, ibnd) = SAM(2, ibnd) + AIMAG(spin_offdiag)
        ! S_z
        SAM(3, ibnd) = SAM(3, ibnd) + &
                       0.5_DP*(ABS(p_up)**2 - ABS(p_dw)**2)
      END DO
    END IF
  END DO
  CALL stop_clock('i_atomic_angular')
END SUBROUTINE i_atomic_angular_mlms

SUBROUTINE i_atomic_angular_cart(l_in, nbnd, nspin, proj0_cart, OAM, SAM)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l_in
  INTEGER, INTENT(IN) :: nbnd
  INTEGER, INTENT(IN) :: nspin
  COMPLEX(DP), INTENT(IN) :: proj0_cart(nspin*(2*l_in + 1), nbnd)
  REAL(DP), INTENT(INOUT) :: OAM(3, nbnd)
  REAL(DP), INTENT(INOUT) :: SAM(3, nbnd)
  !
  COMPLEX(DP), SAVE::Lp(3, 3, 3)
  COMPLEX(DP), SAVE::Ld(5, 5, 3)
  LOGICAL, SAVE::binit = .FALSE.
  !
  INTEGER :: norb, ibnd, ispin, is0, iorb
  COMPLEX(DP)::p_up, p_dw, spin_offdiag
  CALL start_clock('i_atomic_angular')
  IF (l_in < 0 .OR. l_in > 2) THEN
    CALL errore("i_atomic_angular_cart", &
                "Invalid l value", 1)
  END IF

  IF (.NOT. binit) THEN
    CALL init_L_matrices()
    binit = .TRUE.
  END IF

  norb = 2*l_in + 1
  DO ibnd = 1, nbnd
    DO ispin = 1, nspin
      is0 = (ispin - 1)*norb
      SELECT CASE (l_in)
      CASE (0)
        ! L=0
      CASE (1)
        CALL compute_angular(Lp, proj0_cart(is0 + 1:is0 + 3, ibnd), OAM(:, ibnd))
      CASE (2)
        CALL compute_angular(Ld, proj0_cart(is0 + 1:is0 + 5, ibnd), OAM(:, ibnd))
      END SELECT
    END DO

    IF (nspin == 2) THEN
      DO iorb = 1, norb
        p_up = proj0_cart(iorb, ibnd)
        p_dw = proj0_cart(iorb + norb, ibnd)

        spin_offdiag = CONJG(p_up)*p_dw

        SAM(1, ibnd) = SAM(1, ibnd) + REAL(spin_offdiag, DP)
        SAM(2, ibnd) = SAM(2, ibnd) + AIMAG(spin_offdiag)
        SAM(3, ibnd) = SAM(3, ibnd) + 0.5_DP* &
                       (ABS(p_up)**2 - ABS(p_dw)**2)
      END DO
    END IF
  END DO
  CALL stop_clock('i_atomic_angular')
CONTAINS
  SUBROUTINE init_L_matrices()
    USE i_const, ONLY: zi
    REAL(DP), PARAMETER::sqrt3 = SQRT(3.0_DP)
    !... p basis: (pz, px, py)
    Lp = 0.0_DP
    ! Lx
    Lp(1, 3, 1) = zi
    Lp(3, 1, 1) = -zi
    ! Ly
    Lp(1, 2, 2) = -zi
    Lp(2, 1, 2) = zi
    ! Lz
    Lp(2, 3, 3) = -zi
    Lp(3, 2, 3) = zi

    ! d basis:
    ! (dz2, dxz, dyz, dx2-y2, dxy)
    Ld = 0.0_DP
    ! Lx
    Ld(1, 3, 1) = sqrt3*zi; Ld(2, 5, 1) = zi; Ld(3, 4, 1) = -zi
    Ld(3, 1, 1) = -sqrt3*zi; Ld(5, 2, 1) = -zi; Ld(4, 3, 1) = zi
    ! Ly
    Ld(1, 2, 2) = -sqrt3*zi; Ld(2, 4, 2) = -zi; Ld(3, 5, 2) = -zi
    Ld(2, 1, 2) = sqrt3*zi; Ld(4, 2, 2) = zi; Ld(5, 3, 2) = zi
    ! Lz
    Ld(2, 3, 3) = -zi; Ld(4, 5, 3) = -2.0_DP*zi
    Ld(3, 2, 3) = zi; Ld(5, 4, 3) = 2.0_DP*zi
  END SUBROUTINE init_L_matrices

  SUBROUTINE compute_angular(Lmat, proj0, oam_band)
    COMPLEX(DP), INTENT(IN) :: Lmat(norb, norb, 3)
    COMPLEX(DP), INTENT(IN) :: proj0(norb)
    REAL(DP), INTENT(INOUT) :: oam_band(3)
    INTEGER::idir, iorb, jorb
    COMPLEX(DP)::tmp
    DO idir = 1, 3
      tmp = (0.0_DP, 0.0_DP)
      DO jorb = 1, norb
        DO iorb = 1, norb
          tmp = tmp + CONJG(proj0(iorb))* &
                Lmat(iorb, jorb, idir)* &
                proj0(jorb)
        END DO
      END DO

      oam_band(idir) = oam_band(idir) + REAL(tmp, DP)
    END DO
  END SUBROUTINE compute_angular
END SUBROUTINE i_atomic_angular_cart
