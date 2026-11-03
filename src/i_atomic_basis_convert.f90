! ==================================================
! Convert |j,m_j> projections to the complex |l,m_l>|sigma_z> basis.
!
! Input ordering:
!   j = l+1/2:
!     m_j = -(l+1/2), ..., +(l+1/2)
!   followed by j = l-1/2:
!     m_j = -(l-1/2), ..., +(l-1/2)
!
! Output ordering:
!   m_l=-l,...,+l, spin up
!   m_l=-l,...,+l, spin down
!
! Condon-Shortley Clebsch-Gordan convention:
! <m_l, up| = sqrt((l+m_l+1)/(2l+1)) <l+1/2, m_l+1/2|
!          + sqrt((l-m_l  )/(2l+1)) <l-1/2, m_l+1/2|
! <m_l, dn| = sqrt((l-m_l+1)/(2l+1)) <l+1/2, m_l-1/2|
!          - sqrt((l+m_l  )/(2l+1)) <l-1/2, m_l-1/2|
! ==================================================
SUBROUTINE i_atomic_jmj_to_mlms(l_in, nbnd, proj0_jmj, proj0_mlms)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l_in
  INTEGER, INTENT(IN) :: nbnd
  COMPLEX(DP), INTENT(IN)  :: proj0_jmj(4*l_in + 2, nbnd)
  COMPLEX(DP), INTENT(OUT) :: proj0_mlms(4*l_in + 2, nbnd)
  INTEGER:: norb, iorb, jorb, m_l
  REAL(DP), EXTERNAL:: spinor
  CALL start_clock('i_atomic_basis_convert')
  IF (l_in < 0) THEN
    CALL errore("i_atomic_jmj_to_mlms", "l_in < 0", 1)
  END IF
  norb = 2*l_in + 1

  DO iorb = 1, norb
    m_l = iorb - l_in - 1

    !... Spin-up
    jorb = iorb + 1
    ! j=l+1/2
    proj0_mlms(iorb, :) = &
      spinor(l_in, l_in + 0.5_DP, m_l, 1)* &
      proj0_jmj(jorb, :)
    ! j=l-1/2
    IF (m_l < l_in) THEN
      jorb = 2*l_in + 2 + iorb
      proj0_mlms(iorb, :) = proj0_mlms(iorb, :) + &
                            spinor(l_in, l_in - 0.5_DP, m_l + 1, 1)* &
                            proj0_jmj(jorb, :)
    END IF

    !... Spin-down
    jorb = iorb
    ! j=l+1/2
    proj0_mlms(norb + iorb, :) = &
      spinor(l_in, l_in + 0.5_DP, m_l - 1, 2)* &
      proj0_jmj(jorb, :)
    ! j=l-1/2
    IF (m_l > -l_in) THEN
      jorb = 2*l_in + 1 + iorb
      proj0_mlms(norb + iorb, :) = proj0_mlms(norb + iorb, :) + &
                                   spinor(l_in, l_in - 0.5_DP, m_l, 2)* &
                                   proj0_jmj(jorb, :)
    END IF
  END DO
  CALL stop_clock('i_atomic_basis_convert')
END SUBROUTINE i_atomic_jmj_to_mlms

! ==================================================
! Convert projections from the complex |l,m_l>|sigma_z> basis
! to real Cartesian orbitals times the sigma_z spin basis.
!
! IMPORTANT: proj0 is <phi|psi>, where |phi> is the atomic orbital basis.
!            Therefore, the transformation coefficients acting on proj0
!            are the complex conjugates of those acting on the orbital kets.
!            Hence, '-i' is used instead of '+i'.
!
! Input ordering:
!   m_l = -l, ..., 0, ..., +l
!
! Output ordering:
!   m = 0, c_1, s_1, c_2, s_2, ...
!
! Orbital ordering:
!   m = 0, c_1, s_1, c_2, s_2, ...
!   l=0 : s
!   l=1 : pz, px, py
!   l=2 : dz2, dxz, dyz, dx2-y2, dxy
! ==================================================
SUBROUTINE i_atomic_mlms_to_cart(l_in, nbnd, nspin, proj0_mlms, proj0_cart)
  USE kinds, ONLY: DP
  USE i_const, ONLY: inv_sqrt2, zi
  IMPLICIT NONE
  INTEGER, INTENT(IN)::l_in
  INTEGER, INTENT(IN)::nbnd
  INTEGER, INTENT(IN)::nspin
  COMPLEX(DP), INTENT(IN)::proj0_mlms(nspin*(2*l_in + 1), nbnd)
  COMPLEX(DP), INTENT(OUT)::proj0_cart(nspin*(2*l_in + 1), nbnd)
  INTEGER::ispin, idx, norb, is0, icart, im0
  REAL(DP)::phase
  CALL start_clock('i_atomic_basis_convert')
  IF (l_in < 0) THEN
    CALL errore("i_atomic_mlms_to_cart", "Invalid l value", ABS(l_in))
  END IF

  norb = 2*l_in + 1
  DO ispin = 1, nspin
    is0 = (ispin - 1)*norb
    im0 = is0 + l_in + 1

    ! m = 0:
    !   <0|  = Y^0
    proj0_cart(is0 + 1, :) = proj0_mlms(im0, :)

    ! m > 0:
    DO idx = 1, l_in
      icart = is0 + 2*idx
      IF (MOD(idx, 2) == 0) THEN
        phase = 1.0_DP
      ELSE
        phase = -1.0_DP
      END IF
      ! cosine-like
      !   <c_m| = ( <-m| + (-1)^m <+m| ) / sqrt(2)
      proj0_cart(icart, :) = inv_sqrt2* &
                             (proj0_mlms(im0 - idx, :) + &
                              phase*proj0_mlms(im0 + idx, :))

      ! sine-like
      !   <s_m| = -i ( <-m| - (-1)^m <+m| ) / sqrt(2)
      proj0_cart(icart + 1, :) = -zi*inv_sqrt2* &
                                 (proj0_mlms(im0 - idx, :) - &
                                  phase*proj0_mlms(im0 + idx, :))
    END DO
  END DO
  CALL stop_clock('i_atomic_basis_convert')
END SUBROUTINE i_atomic_mlms_to_cart

SUBROUTINE i_atomic_jmj_to_cart(l_in, nbnd, proj0_jmj, proj0_cart)
  USE kinds, ONLY: dp
  IMPLICIT NONE
  INTEGER, INTENT(in)::l_in
  INTEGER, INTENT(in)::nbnd
  INTEGER, PARAMETER::nspin = 2
  COMPLEX(dp), INTENT(in)::proj0_jmj(nspin*(2*l_in + 1), nbnd)
  COMPLEX(dp), INTENT(out)::proj0_cart(nspin*(2*l_in + 1), nbnd)
  COMPLEX(dp), ALLOCATABLE::proj0_mlms(:, :)
  INTEGER::norb
  IF (l_in < 0) THEN
    CALL errore("i_atomic_jmj_to_cart", "Invalid l value", ABS(l_in))
  END IF
  norb = 2*l_in + 1
  ALLOCATE (proj0_mlms(nspin*norb, nbnd))
  CALL i_atomic_jmj_to_mlms(l_in, nbnd, proj0_jmj, proj0_mlms)
  CALL i_atomic_mlms_to_cart(l_in, nbnd, nspin, proj0_mlms, proj0_cart)
  DEALLOCATE (proj0_mlms)
END SUBROUTINE i_atomic_jmj_to_cart

! Convert QE real-harmonic projections to standard Cartesian projections.
!
! QE ylmr2 includes the Condon-Shortley phase (-1)^m.
! The transformation is
!
!   c_cart(l,m) = (-1)^m * c_QE(l,m)
SUBROUTINE i_atomic_qe_real_to_cart(l_in, nbnd, nspin, proj0_qe, proj0_cart)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN)::l_in, nbnd, nspin
  COMPLEX(DP), INTENT(IN)::proj0_qe(nspin*(2*l_in + 1), nbnd)
  COMPLEX(DP), INTENT(OUT)::proj0_cart(nspin*(2*l_in + 1), nbnd)
  INTEGER::ispin, is0, m, icart, norb
  CALL start_clock('i_atomic_basis_convert')
  IF (l_in < 0) THEN
    CALL errore('i_atomic_qe_real_to_cart', 'Invalid l value', ABS(l_in))
  END IF

  norb = 2*l_in + 1
  proj0_cart = proj0_qe
  DO ispin = 1, nspin
    is0 = (ispin - 1)*norb
    ! Since (-1)^m = +1 for even m, only odd-m components need a sign change.
    DO m = 1, l_in, 2
      icart = is0 + 2*m
      proj0_cart(icart:icart + 1, :) = -proj0_qe(icart:icart + 1, :)
    END DO
  END DO
  CALL stop_clock('i_atomic_basis_convert')
END SUBROUTINE i_atomic_qe_real_to_cart

SUBROUTINE i_atomic_cart_to_mlms(l_in, nbnd, nspin, &
                                 proj0_cart, proj0_mlms)
  USE kinds, ONLY: DP
  USE i_const, ONLY: inv_sqrt2, zi
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l_in
  INTEGER, INTENT(IN) :: nbnd
  INTEGER, INTENT(IN) :: nspin
  COMPLEX(DP), INTENT(IN) :: proj0_cart(nspin*(2*l_in + 1), nbnd)
  COMPLEX(DP), INTENT(OUT) :: proj0_mlms(nspin*(2*l_in + 1), nbnd)

  INTEGER :: ispin, idx, norb
  INTEGER :: is0, im0, icart
  REAL(DP) :: phase
  CALL start_clock('i_atomic_basis_convert')
  IF (l_in < 0) THEN
    CALL errore("i_atomic_cart_to_mlms", &
                "Invalid l value", 1)
  END IF

  norb = 2*l_in + 1
  DO ispin = 1, nspin
    is0 = (ispin - 1)*norb
    im0 = is0 + l_in + 1

    ! m_l = 0:
    !   <0| = <c_0|
    proj0_mlms(im0, :) = proj0_cart(is0 + 1, :)

    ! |m_l| > 0
    DO idx = 1, l_in
      icart = is0 + 2*idx
      IF (MOD(idx, 2) == 0) THEN
        phase = 1.0_DP
      ELSE
        phase = -1.0_DP
      END IF

      ! -m :
      !   <-m| = ( <c_m| + i <s_m| ) / sqrt(2)
      proj0_mlms(im0 - idx, :) = inv_sqrt2* &
                                 (proj0_cart(icart, :) + &
                                  zi*proj0_cart(icart + 1, :))

      ! +m :
      !   <+m| = (-1)^m ( <c_m| - i <s_m| ) / sqrt(2)
      proj0_mlms(im0 + idx, :) = phase*inv_sqrt2* &
                                 (proj0_cart(icart, :) - &
                                  zi*proj0_cart(icart + 1, :))
    END DO
  END DO
  CALL stop_clock('i_atomic_basis_convert')
END SUBROUTINE i_atomic_cart_to_mlms
