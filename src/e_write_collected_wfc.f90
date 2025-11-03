SUBROUTINE e_write_collected_wfc()
  !------------------------------------------------------------------------
  !
  USE mp, ONLY: mp_sum, mp_max
  USE io_base, ONLY: write_wfc
  USE io_files, ONLY: restart_dir, iunwfc, nwordwfc
  USE cell_base, ONLY: tpiba, alat, bg
  USE control_flags, ONLY: gamma_only, smallmem
  USE gvect, ONLY: ig_l2g
  USE noncollin_module, ONLY: noncolin, npol
  USE buffers, ONLY: get_buffer
  USE wavefunctions, ONLY: evc
  USE exx, ONLY: xi, nbndproj
  USE xc_lib, ONLY: exx_is_active
  USE klist, ONLY: nks, nkstot, xk, ngk, igk_k
  USE gvect, ONLY: ngm, g, mill
  USE fft_base, ONLY: dfftp
  USE wvfct, ONLY: npwx, et, wg, nbnd
  USE lsda_mod, ONLY: nspin, isk, lsda
  USE mp_pools, ONLY: intra_pool_comm, inter_pool_comm
  USE mp_bands, ONLY: me_bgrp, root_bgrp, intra_bgrp_comm, &
                      root_bgrp_id, my_bgrp_id
  USE clib_wrappers, ONLY: f_mkdir_safe
  !
  USE wavefunctions_gpum, ONLY: using_evc
  USE wvfct_gpum, ONLY: using_et
  !
  !... I-MEOW CHANGED
  USE e_wvfct, ONLY: e_evc
  USE io_files, ONLY: iunpun
  IMPLICIT NONE
  CHARACTER(LEN=6), EXTERNAL :: int_to_char
  !
  INTEGER               :: ios, ig, ngg, ipol, ispin
  INTEGER               :: ik, ik_g, ike, iks, npw_g
  INTEGER, EXTERNAL     :: global_kpoint_index
  INTEGER, ALLOCATABLE :: ngk_g(:), mill_k(:, :)
  INTEGER, ALLOCATABLE :: igk_l2g(:), igk_l2g_kdip(:)
  CHARACTER(LEN=2), DIMENSION(2) :: updw = (/'up', 'dw'/)
  CHARACTER(LEN=256)    :: dirname
  CHARACTER(LEN=320)    :: filename, filenameace
  !
  CALL using_evc(0); CALL using_et(0) !? Is this needed? et never used!
  dirname = restart_dir()
  !
  ! ... check that restart_dir exists on all processors that write
  ! ... wavefunctions; create one if restart_dir is not found. This
  ! ... is needed for k-point parallelization, in the case of non-parallel
  ! ... scratch file systems, that are not visible to all processors
  !
  IF (my_bgrp_id == root_bgrp_id .AND. me_bgrp == root_bgrp) THEN
    ios = f_mkdir_safe(TRIM(dirname))
  END IF
  !
  ! ... write wavefunctions and k+G vectors
  !
  iks = global_kpoint_index(nkstot, 1)
  ike = iks + nks - 1
  !
  ! ... ngk_g: global number of k+G vectors
  !
  ALLOCATE (ngk_g(nks))
  ngk_g(1:nks) = ngk(1:nks)
  CALL mp_sum(ngk_g, intra_bgrp_comm)
  !
  ! ... The igk_l2g array yields the correspondence between the
  ! ... local k+G index and the global G index
  !
  ALLOCATE (igk_l2g(npwx))
  !
  ! ... the igk_l2g_kdip local-to-global map yields the correspondence
  ! ... between the global order of k+G and the local index for k+G.
  !
  ALLOCATE (igk_l2g_kdip(npwx))
  !
  ALLOCATE (mill_k(3, npwx))
  !
  k_points_loop: DO ik = 1, nks
    !
    ! ik_g is the index of k-point ik in the global list
    !
    ik_g = ik + iks - 1
    !
    ! ... Compute the igk_l2g array from previously computed arrays
    ! ... igk_k (k+G indices) and ig_l2g (local to global G index map)
    !
    igk_l2g = 0
    DO ig = 1, ngk(ik)
      igk_l2g(ig) = ig_l2g(igk_k(ig, ik))
    END DO
    !
    ! ... npw_g is the maximum G vector index among all processors
    !
    npw_g = MAXVAL(igk_l2g(1:ngk(ik)))
    CALL mp_max(npw_g, intra_pool_comm)
    !
    igk_l2g_kdip = 0
    CALL gk_l2gmap_kdip(npw_g, ngk_g(ik), ngk(ik), igk_l2g, &
                        igk_l2g_kdip)
    !
    ! ... mill_k(:,i) contains Miller indices for (k+G)_i
    !
    DO ig = 1, ngk(ik)
      mill_k(:, ig) = mill(:, igk_k(ig, ik))
    END DO
    !
    ! ... read wavefunctions - do not read if already in memory (nsk==1)
    !
    IF (nks > 1) CALL using_evc(2)
    !> I-MEOW CHANGED
    ! IF (nks > 1) CALL get_buffer(evc, nwordwfc, iunwfc, ik)
    !
    IF (nspin == 2) THEN
      !
      ! ... LSDA: spin mapped to k-points, isk(ik) tracks up and down spin
      !
      ik_g = MOD(ik_g - 1, nkstot/2) + 1
      ispin = isk(ik)
      filename = TRIM(dirname)//'wfc'//updw(ispin)// &
            & TRIM(int_to_char(ik_g))
      !
      IF (exx_is_active()) filenameace = TRIM(dirname)//'ace'//updw(ispin)// &
            & TRIM(int_to_char(ik_g))
      !
    ELSE
      !
      ispin = 1
      filename = TRIM(dirname)//'wfc'//TRIM(int_to_char(ik_g))
      !
      IF (exx_is_active()) filenameace = TRIM(dirname)//'ace'//TRIM(int_to_char(ik_g))
      !
    END IF
    !
    ! ... Only the first band group of each pool writes
    ! ... No warranty it works for more than one band group
    !
    IF (my_bgrp_id == root_bgrp_id) CALL using_evc(0)
    !> I-MEOW CHANGED: evc -> e_evc
    IF (my_bgrp_id == root_bgrp_id) CALL write_wfc(iunpun, &
                                                   filename, root_bgrp, intra_bgrp_comm, ik_g, tpiba*xk(:, ik), &
                                                   ispin, nspin, e_evc(:, :, ik), npw_g, gamma_only, nbnd, &
                                                   igk_l2g_kdip(:), ngk(ik), tpiba*bg(:, 1), tpiba*bg(:, 2), &
                                                   tpiba*bg(:, 3), mill_k, 1.D0)
    !
    IF ((my_bgrp_id == root_bgrp_id) .AND. exx_is_active() .AND. ALLOCATED(xi)) THEN
      CALL write_wfc(iunpun, &
                     filenameace, root_bgrp, intra_bgrp_comm, ik_g, tpiba*xk(:, ik), &
                     ispin, nspin, xi(:, :, ik), npw_g, gamma_only, nbnd, &
                     igk_l2g_kdip(:), ngk(ik), tpiba*bg(:, 1), tpiba*bg(:, 2), &
                     tpiba*bg(:, 3), mill_k, 1.D0)
    END IF
    !
  END DO k_points_loop
  !
  DEALLOCATE (mill_k)
  DEALLOCATE (igk_l2g_kdip)
  DEALLOCATE (igk_l2g)
  DEALLOCATE (ngk_g)
  !
  RETURN
  !
CONTAINS
!> I-MEOW not changed. just to call private subroutine.
  SUBROUTINE gk_l2gmap_kdip(npw_g, ngk_g, ngk, igk_l2g, igk_l2g_kdip, igwk)
    !-----------------------------------------------------------------------
    !
    ! ... This subroutine maps local G+k index to the global G vector index
    ! ... the mapping is used to collect wavefunctions subsets distributed
    ! ... across processors.
    ! ... This map is used to obtained the G+k grids related to each kpt
    !
    USE mp_bands, ONLY: intra_bgrp_comm
    USE mp, ONLY: mp_sum
    !
    IMPLICIT NONE
    !
    ! ... Here the dummy variables
    !
    INTEGER, INTENT(IN)  :: npw_g, ngk_g, ngk
    INTEGER, INTENT(IN)  :: igk_l2g(ngk)
    INTEGER, INTENT(OUT) :: igk_l2g_kdip(ngk)
    INTEGER, OPTIONAL, INTENT(OUT) :: igwk(ngk_g)
    !
    INTEGER, ALLOCATABLE :: igwk_(:), itmp(:), igwk_lup(:)
    INTEGER              :: ig, ig_, ngg
    !
    !
    ALLOCATE (itmp(npw_g))
    ALLOCATE (igwk_(ngk_g))
    !
    itmp(:) = 0
    igwk_(:) = 0
    !
    DO ig = 1, ngk
      itmp(igk_l2g(ig)) = igk_l2g(ig)
    END DO
    !
    CALL mp_sum(itmp, intra_bgrp_comm)
    !
    ngg = 0
    DO ig = 1, npw_g
      !
      IF (itmp(ig) == ig) THEN
        !
        ngg = ngg + 1
        igwk_(ngg) = ig
        !
      END IF
      !
    END DO
    !
    IF (ngg /= ngk_g) &
      CALL errore('gk_l2gmap_kdip', 'unexpected dimension in ngg', 1)
    !
    IF (PRESENT(igwk)) THEN
      !
      igwk(1:ngk_g) = igwk_(1:ngk_g)
      !
    END IF
    !
    ALLOCATE (igwk_lup(npw_g))
    !
!$omp parallel private(ig_, ig)
!$omp workshare
    igwk_lup = 0
!$omp end workshare
!$omp do
    DO ig_ = 1, ngk_g
      igwk_lup(igwk_(ig_)) = ig_
    END DO
!$omp end do
!$omp do
    DO ig = 1, ngk
      igk_l2g_kdip(ig) = igwk_lup(igk_l2g(ig))
    END DO
!$omp end do
!$omp end parallel
    !
    DEALLOCATE (igwk_lup)
    !
    DEALLOCATE (itmp, igwk_)
    !
    RETURN
    !
  END SUBROUTINE gk_l2gmap_kdip
END SUBROUTINE e_write_collected_wfc
