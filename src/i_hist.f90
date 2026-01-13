!> Histograms
MODULE i_hist
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  PRIVATE

  TYPE, PUBLIC::i_hist_type
    !... from input
    REAL(DP)::d_val = 0.0_DP
    REAL(DP)::val_min = inf_real
    REAL(DP)::val_max = -inf_real
    REAL(DP)::degauss = 0.0_DP

    !... internal variables
    INTEGER::n_bins = 0
    REAL(DP)::fac
    REAL(DP), ALLOCATABLE::hist_data(:)
  CONTAINS
    PROCEDURE :: bcast, val_bin, add
  END TYPE i_hist_type

CONTAINS
  SUBROUTINE bcast(this, calling_routine, comm)
    USE mp, ONLY: mp_bcast
    USE constants, ONLY: sqrt2
    USE io_global, ONLY: ionode_id
    CLASS(i_hist_type), INTENT(INOUT)::this
    CHARACTER(LEN=*), INTENT(IN)::calling_routine
    INTEGER, INTENT(IN)::comm
    INTEGER::i_bin
    !
    CALL mp_bcast(this%d_val, ionode_id, comm)
    CALL mp_bcast(this%val_min, ionode_id, comm)
    CALL mp_bcast(this%val_max, ionode_id, comm)
    CALL mp_bcast(this%degauss, ionode_id, comm)
    !
    IF (this%d_val <= 0) THEN
      CALL errore(calling_routine, 'd_val must be greater than 0', 1)
    END IF
    !
    IF (this%val_max <= this%val_min) THEN
      CALL errore(calling_routine, 'val_max must be greater than val_min', 1)
    END IF
    this%d_val = this%d_val
    this%val_max = this%val_max
    this%val_min = this%val_min
    this%n_bins = CEILING((this%val_max - this%val_min)/this%d_val) + 1
    !
    IF (this%degauss < 0.0_DP) THEN
      CALL errore(calling_routine, 'degauss must be non-negative', 1)
    ELSE IF (this%degauss == 0.0_DP) THEN
      this%degauss = 1.0D-12 !< small value to avoid zero division
    END IF
    this%fac = 1/(this%degauss*sqrt2)
    !
    IF (.NOT. ALLOCATED(this%hist_data)) &
      ALLOCATE (this%hist_data(this%n_bins))
    this%hist_data = 0.0_DP
  END SUBROUTINE bcast
  !
  FUNCTION val_bin(this, i_bin)
    CLASS(i_hist_type), INTENT(IN)::this
    INTEGER, INTENT(IN) :: i_bin
    REAL(DP)::val_bin
    val_bin = this%val_min + this%d_val*REAL(i_bin - 1, DP)
  END FUNCTION val_bin
  SUBROUTINE add(this, weight, val_cur)
    !< add w*pdf(val_cur) to histogram
    USE i_const, ONLY: sqrt2pi
    USE e_wvfct, ONLY: iks
    CLASS(i_hist_type), INTENT(INOUT)::this
    REAL(DP), INTENT(IN)::weight
    REAL(DP), INTENT(IN)::val_cur
    INTEGER::i_bin
    REAL(DP), EXTERNAL::w0gauss
    !
    DO i_bin = 1, this%n_bins
      this%hist_data(i_bin) = this%hist_data(i_bin) + weight*this%fac &
                              *w0gauss((this%val_bin(i_bin) - val_cur)*this%fac, 0)
    END DO
  END SUBROUTINE add
END MODULE i_hist
