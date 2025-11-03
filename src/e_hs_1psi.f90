!> Apply h_psi and s_psi for current band psi. \
!> NOTE: spsi = psi if okvan = .false.
SUBROUTINE e_hs_1psi(psi, hpsi, spsi)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npw, npwx
  USE noncollin_module, ONLY: npol
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi(npwx*npol)
  COMPLEX(DP), INTENT(OUT)::hpsi(npwx*npol)
  COMPLEX(DP), INTENT(OUT)::spsi(npwx*npol)
  CALL hs_1psi(npwx, npw, psi, hpsi, spsi)
END SUBROUTINE e_hs_1psi
