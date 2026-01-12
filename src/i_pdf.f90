! Probability density function
FUNCTION i_pdf(dE, degauss)
  USE kinds, ONLY: DP
  USE i_const, ONLY: sqrt2pi
  IMPLICIT NONE
  REAL(DP), INTENT(IN)::dE
  REAL(DP), INTENT(IN)::degauss
  REAL(DP)::i_pdf

  i_pdf = (1.0_DP/(degauss*sqrt2pi))*EXP(-0.5_DP*(dE/degauss)**2)
END FUNCTION i_pdf
