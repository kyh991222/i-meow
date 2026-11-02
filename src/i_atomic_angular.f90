! ==================================================
! Calculate orbital and spin angular momenta from
! projections in the complex |l,m_l>|sigma_z> basis.
!
! nspin = 1:
!   Only OAM is calculated.
! nspin = 2:
!   Both OAM and SAM are calculated.
! ==================================================
SUBROUTINE i_atomic_angular_mlms(l_in, nspin, proj0_mlms, OAM, SAM)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l_in
  INTEGER, INTENT(IN) :: nspin
  COMPLEX(DP), INTENT(IN) :: proj0_mlms(nspin*(2*l_in + 1))
  REAL(DP), INTENT(OUT) :: OAM(3)
  REAL(DP), INTENT(OUT) :: SAM(3)
  INTEGER :: norb, ispin, is0, im, m_l
  REAL(DP) :: ladder
  COMPLEX(DP) :: p_m, p_mp1, z_ladder
  COMPLEX(DP) :: p_up, p_dw, spin_offdiag
  IF (l_in < 0) THEN
    CALL errore("i_atomic_angular_mlms", &
                "Invalid l value", ABS(l_in))
  END IF

  norb = 2*l_in + 1
  OAM = 0.0_DP
  SAM = 0.0_DP

  ! OAM:
  !   L acts only in orbital space and does not mix spin.
  !   Therefore each spin channel is handled independently.
  DO ispin = 1, nspin
    is0 = (ispin - 1)*norb
    DO im = 1, norb - 1
      m_l = im - l_in - 1

      ! <l,m+1|L_+|l,m> = sqrt[l(l+1)-m(m+1)] P_{m+1}^* P_m
      ! <l,m|L_-|l,m+1> = <l,m+1|L_+|l,m>*
      p_m = proj0_mlms(is0 + im)
      p_mp1 = proj0_mlms(is0 + im + 1)
      ladder = SQRT(REAL(l_in*(l_in + 1) - m_l*(m_l + 1), DP))
      z_ladder = ladder*CONJG(p_mp1)*p_m

      ! <L_x> = (z_ladder + z_ladder*)/2
      OAM(1) = OAM(1) + REAL(z_ladder, DP)
      ! <L_y> = (z_ladder - z_ladder*)/(2i)
      OAM(2) = OAM(2) + AIMAG(z_ladder)
      ! <L_z> = sum_m m |P_m|^2
      OAM(3) = OAM(3) + &
               REAL(m_l, DP)*ABS(p_m)**2

    END DO
    im = norb
    m_l = im - l_in - 1
    p_m = proj0_mlms(is0 + im)
    OAM(3) = OAM(3) + &
             REAL(m_l, DP)*ABS(p_m)**2
  END DO

  ! SAM:
  !   Spin operators mix spin-up and spin-down states.
  !   For nspin=1, the spin degree of freedom is not represented,
  IF (nspin == 2) THEN
    DO im = 1, norb
      p_up = proj0_mlms(im)
      p_dw = proj0_mlms(im + norb)
      spin_offdiag = CONJG(p_up)*p_dw

      ! S_x
      SAM(1) = SAM(1) + REAL(spin_offdiag, DP)
      ! S_y
      SAM(2) = SAM(2) + AIMAG(spin_offdiag)
      ! S_z
      SAM(3) = SAM(3) + &
               0.5_DP*(ABS(p_up)**2 - ABS(p_dw)**2)
    END DO
  END IF
END SUBROUTINE i_atomic_angular_mlms

!> Calculate <psi_n|L|psi_m> in the complex |l,m_l>|sigma_z> basis.
!! Unlike i_atomic_angular_mlms, the bra and ket may belong to different bands.
SUBROUTINE i_atomic_angular_mlms_nmk(l_in, nspin, proj_bra, proj_ket, OAM)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l_in, nspin
  COMPLEX(DP), INTENT(IN) :: proj_bra(nspin*(2*l_in + 1))
  COMPLEX(DP), INTENT(IN) :: proj_ket(nspin*(2*l_in + 1))
  COMPLEX(DP), INTENT(OUT) :: OAM(3)
  INTEGER :: norb, ispin, is0, im, m_l
  REAL(DP) :: ladder
  COMPLEX(DP) :: bra_m, bra_mp1, ket_m, ket_mp1

  IF (l_in < 0) THEN
    CALL errore("i_atomic_angular_mlms_nmk", &
                "Invalid l value", ABS(l_in))
  END IF

  norb = 2*l_in + 1
  OAM = (0.0_DP, 0.0_DP)
  DO ispin = 1, nspin
    is0 = (ispin - 1)*norb
    DO im = 1, norb - 1
      m_l = im - l_in - 1
      bra_m = proj_bra(is0 + im)
      bra_mp1 = proj_bra(is0 + im + 1)
      ket_m = proj_ket(is0 + im)
      ket_mp1 = proj_ket(is0 + im + 1)
      ladder = SQRT(REAL(l_in*(l_in + 1) - m_l*(m_l + 1), DP))

      OAM(1) = OAM(1) + 0.5_DP*ladder* &
               (CONJG(bra_mp1)*ket_m + CONJG(bra_m)*ket_mp1)
      OAM(2) = OAM(2) + 0.5_DP*CMPLX(0.0_DP, 1.0_DP, DP)*ladder* &
               (CONJG(bra_m)*ket_mp1 - CONJG(bra_mp1)*ket_m)
      OAM(3) = OAM(3) + REAL(m_l, DP)*CONJG(bra_m)*ket_m
    END DO
    im = norb
    m_l = im - l_in - 1
    OAM(3) = OAM(3) + REAL(m_l, DP)* &
             CONJG(proj_bra(is0 + im))*proj_ket(is0 + im)
  END DO
END SUBROUTINE i_atomic_angular_mlms_nmk

SUBROUTINE i_atomic_angular_cart(l_in, nspin, proj0_cart, OAM, SAM)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l_in
  INTEGER, INTENT(IN) :: nspin
  COMPLEX(DP), INTENT(IN) :: proj0_cart(nspin*(2*l_in + 1))
  REAL(DP), INTENT(OUT) :: OAM(3)
  REAL(DP), INTENT(OUT) :: SAM(3)
  !
  COMPLEX(DP), SAVE::Lp(3, 3, 3)
  COMPLEX(DP), SAVE::Ld(5, 5, 3)
  LOGICAL, SAVE::binit = .FALSE.
  !
  INTEGER :: norb, ispin, is0, iorb
  COMPLEX(DP)::p_up, p_dw, spin_offdiag
  IF (l_in < 0 .OR. l_in > 2) THEN
    CALL errore("i_atomic_angular_cart", &
                "Invalid l value", ABS(l_in))
  END IF

  IF (.NOT. binit) THEN
    CALL init_L_matrices()
    binit = .TRUE.
  END IF

  norb = 2*l_in + 1
  OAM = 0.0_DP
  SAM = 0.0_DP

  DO ispin = 1, nspin
    is0 = (ispin - 1)*norb
    SELECT CASE (l_in)
    CASE (0)
      ! L=0
    CASE (1)
      CALL compute_angular(Lp, proj0_cart(is0 + 1:is0 + 3), OAM)
    CASE (2)
      CALL compute_angular(Ld, proj0_cart(is0 + 1:is0 + 5), OAM)
    END SELECT
  END DO

  IF (nspin == 2) THEN
    DO iorb = 1, norb
      p_up = proj0_cart(iorb)
      p_dw = proj0_cart(iorb + norb)

      spin_offdiag = CONJG(p_up)*p_dw

      SAM(1) = SAM(1) + REAL(spin_offdiag, DP)
      SAM(2) = SAM(2) + AIMAG(spin_offdiag)
      SAM(3) = SAM(3) + 0.5_DP* &
               (ABS(p_up)**2 - ABS(p_dw)**2)
    END DO
  END IF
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

!> Calculate <psi_n|L|psi_m> in the real Cartesian orbital basis.
SUBROUTINE i_atomic_angular_cart_nmk(l_in, nspin, proj_bra, proj_ket, OAM)
  USE kinds, ONLY: DP
  USE i_const, ONLY: zi
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l_in, nspin
  COMPLEX(DP), INTENT(IN) :: proj_bra(nspin*(2*l_in + 1))
  COMPLEX(DP), INTENT(IN) :: proj_ket(nspin*(2*l_in + 1))
  COMPLEX(DP), INTENT(OUT) :: OAM(3)
  COMPLEX(DP), SAVE :: Lp(3, 3, 3), Ld(5, 5, 3)
  LOGICAL, SAVE :: binit = .FALSE.
  INTEGER :: norb, ispin, is0, idir, iorb, jorb
  REAL(DP), PARAMETER :: sqrt3 = SQRT(3.0_DP)

  IF (l_in < 0 .OR. l_in > 2) THEN
    CALL errore("i_atomic_angular_cart_nmk", &
                "Invalid l value", ABS(l_in))
  END IF

  IF (.NOT. binit) THEN
    Lp = (0.0_DP, 0.0_DP)
    Lp(1, 3, 1) = zi; Lp(3, 1, 1) = -zi
    Lp(1, 2, 2) = -zi; Lp(2, 1, 2) = zi
    Lp(2, 3, 3) = -zi; Lp(3, 2, 3) = zi

    Ld = (0.0_DP, 0.0_DP)
    Ld(1, 3, 1) = sqrt3*zi; Ld(2, 5, 1) = zi; Ld(3, 4, 1) = -zi
    Ld(3, 1, 1) = -sqrt3*zi; Ld(5, 2, 1) = -zi; Ld(4, 3, 1) = zi
    Ld(1, 2, 2) = -sqrt3*zi; Ld(2, 4, 2) = -zi; Ld(3, 5, 2) = -zi
    Ld(2, 1, 2) = sqrt3*zi; Ld(4, 2, 2) = zi; Ld(5, 3, 2) = zi
    Ld(2, 3, 3) = -zi; Ld(4, 5, 3) = -2.0_DP*zi
    Ld(3, 2, 3) = zi; Ld(5, 4, 3) = 2.0_DP*zi
    binit = .TRUE.
  END IF

  norb = 2*l_in + 1
  OAM = (0.0_DP, 0.0_DP)
  DO ispin = 1, nspin
    is0 = (ispin - 1)*norb
    DO idir = 1, 3
      DO jorb = 1, norb
        DO iorb = 1, norb
          SELECT CASE (l_in)
          CASE (1)
            OAM(idir) = OAM(idir) + CONJG(proj_bra(is0 + iorb))* &
                        Lp(iorb, jorb, idir)*proj_ket(is0 + jorb)
          CASE (2)
            OAM(idir) = OAM(idir) + CONJG(proj_bra(is0 + iorb))* &
                        Ld(iorb, jorb, idir)*proj_ket(is0 + jorb)
          END SELECT
        END DO
      END DO
    END DO
  END DO
END SUBROUTINE i_atomic_angular_cart_nmk

SUBROUTINE i_atomic_angular_j(two_j, proj0_jmj, JAM)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: two_j
  COMPLEX(DP), INTENT(IN) :: proj0_jmj(two_j + 1)
  REAL(DP), INTENT(OUT) :: JAM(3)
  INTEGER :: norb, ispin, is0, im
  REAL(DP) :: j_in, m_j, ladder
  COMPLEX(DP) :: p_m, p_mp1, z_ladder
  IF (two_j < 0 .OR. MOD(two_j, 2) == 0) THEN
    CALL errore("i_atomic_angular_j", &
                "Invalid j value", ABS(two_j))
  END IF

  norb = two_j + 1
  JAM = 0.0_DP
  j_in = two_j/2.0_DP

  DO im = 1, norb - 1
    m_j = im - j_in - 1
    p_m = proj0_jmj(im)
    p_mp1 = proj0_jmj(im + 1)
    ladder = SQRT(j_in*(j_in + 1) - m_j*(m_j + 1))
    z_ladder = ladder*CONJG(p_mp1)*p_m

    ! <J_x> = (z_ladder + z_ladder*)/2
    JAM(1) = JAM(1) + REAL(z_ladder, DP)
    ! <J_y> = (z_ladder - z_ladder*)/(2i
    JAM(2) = JAM(2) + AIMAG(z_ladder)
    ! <J_z> = sum_m m |P_m|^2
    JAM(3) = JAM(3) + REAL(m_j, DP)*ABS(p_m)**2
  END DO
  im = norb
  m_j = im - j_in - 1
  p_m = proj0_jmj(im)
  JAM(3) = JAM(3) + REAL(m_j, DP)*ABS(p_m)**2
END SUBROUTINE i_atomic_angular_j
