! Call  i_Eext_calc before calling this subroutine
SUBROUTINE i_g2kin(vkb)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npwx, iks => current_k
  USE uspp, ONLY: nkb
  USE i_gauge_vel, ONLY: lEext, i_Eext_g2kin, i_Eext_gauge
  IMPLICIT NONE
  COMPLEX(DP), INTENT(INOUT)::vkb(npwx, nkb)
  REAL(DP)::cur_time_ry

  IF (lEext) THEN
    CALL i_Eext_g2kin()
    ! TODO: code changes not coresponding to move to imeow.
    CALL i_Eext_gauge(vkb)
  ELSE
    CALL g2_kin(iks)
  END IF
END SUBROUTINE i_g2kin
