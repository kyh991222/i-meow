!> Histograms
MODULE i_hist
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  PRIVATE

  TYPE, PUBLIC::i_hist_type
    !... from input
    INTEGER::n_bins = 0
    REAL(DP)::val_min = inf_real
    REAL(DP)::val_max = -inf_real

    !... internal variables
    REAL(DP)::degauss = 0.0_DP
    REAL(DP)::d_val = 0.0_DP
    REAL(DP), ALLOCATABLE::hist_data(:)
  CONTAINS
    PROCEDURE :: bcast
    PROCEDURE :: add
  END TYPE i_hist_type

CONTAINS
  SUBROUTINE bcast(this, comm)
    USE mp, ONLY: mp_bcast
    USE io_global, ONLY: ionode_id
    USE constants, ONLY: K_BOLTZMANN_RY, RYTOEV
    CLASS(i_hist_type), INTENT(INOUT)::this
    INTEGER, INTENT(IN)::comm
    INTEGER::i_bin
    !
    CALL mp_bcast(this%n_bins, ionode_id, comm)
    CALL mp_bcast(this%val_min, ionode_id, comm)
    CALL mp_bcast(this%val_max, ionode_id, comm)
    CALL mp_bcast(this%degauss, ionode_id, comm)
    !
    IF (this%n_bins <= 0) THEN
      CALL errore('i_hist::init', 'n_bins must be greater than 0', 1)
    END IF
    !
    IF (this%val_max <= this%val_min) THEN
      CALL errore('i_hist::init', 'val_max must be greater than val_min', 1)
    END IF
    this%val_max = this%val_max/RYTOEV
    this%val_min = this%val_min/RYTOEV
    this%d_val = (this%val_max - this%val_min)/REAL(this%n_bins, DP)
    !
    IF (this%degauss < 0.0_DP) THEN
      CALL errore('i_hist::init', 'degauss must be non-negative', 1)
    ELSE IF (this%degauss == 0.0_DP) THEN
      this%degauss = 1.0D-12 !< small value to avoid zero division
    END IF
    !
    IF (.NOT. ALLOCATED(this%hist_data)) &
      ALLOCATE (this%hist_data(this%n_bins + 1))
    this%hist_data = 0.0_DP
  END SUBROUTINE bcast
  !
  SUBROUTINE add(this, weight, val_cur)
    !< add w*pdf(val_cur) to histogram
    USE i_const, ONLY: sqrt2pi
    USE e_wvfct, ONLY: iks
    CLASS(i_hist_type), INTENT(INOUT)::this
    INTEGER, INTENT(IN)::weight
    REAL(DP), INTENT(IN)::val_cur
    REAL(DP)::val_bin
    INTEGER::i_bin
    REAL(DP), EXTERNAL::i_pdf
    !
    DO i_bin = 1, this%n_bins + 1
      val_bin = this%val_min + this%d_val*REAL(i_bin - 1, DP)
      this%hist_data(i_bin) = this%hist_data(i_bin) + weight* &
                              i_pdf(val_bin - val_cur, this%degauss)
    END DO
  END SUBROUTINE add
END MODULE i_hist
