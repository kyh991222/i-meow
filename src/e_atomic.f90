!... Ref. PP/src/projwfc.f90
MODULE e_atomic
  USE kinds, ONLY: DP
  USE io_global, ONLY: stdout, ionode
  USE ions_base, ONLY: nat
  USE basis, ONLY: natomwfc, swfcatom
  USE klist, ONLY: xk, nks, nkstot, nelec, ngk, igk_k
  USE lsda_mod, ONLY: nspin
  USE noncollin_module, ONLY: noncolin, domag, npol, lspinorb, lforcet
  USE wvfct, ONLY: npwx, nbnd, et
  USE uspp, ONLY: nkb, vkb
  USE becmod, ONLY: bec_type, becp, calbec, allocate_bec_type, deallocate_bec_type
  USE io_files, ONLY: prefix, restart_dir, tmp_dir
  USE control_flags, ONLY: gamma_only, use_para_diag, io_level
  USE pw_restart_new, ONLY: read_collected_wfc
  USE wavefunctions, ONLY: evc
  !
  USE projections, ONLY: nlmchi, fill_nlmchi, proj, proj_aux, ovps_aux, &
                         sym_proj_g, sym_proj_k, sym_proj_nc, sym_proj_so, &
                         compute_zdistmat, compute_ddistmat, &
                         wf_times_overlap, wf_times_roverlap
  !
  USE io_files, ONLY: nd_nmbr, nwordatwfc
  USE mp, ONLY: mp_bcast
  USE mp_pools, ONLY: me_pool, root_pool, intra_pool_comm
  USE uspp_init, ONLY: init_us_2
  USE buffers, ONLY: open_buffer, save_buffer, get_buffer, close_buffer
  IMPLICIT NONE
  !
  INCLUDE 'laxlib.fh'
  !
  LOGICAL::freeswfcatom
  !
  REAL(DP), ALLOCATABLE :: e(:)
  INTEGER :: idesc(LAX_DESC_SIZE)
  INTEGER, ALLOCATABLE :: idesc_ip(:, :, :)
  INTEGER, ALLOCATABLE :: rank_ip(:, :)
  ! matrix distribution descriptors
  INTEGER :: nx, nrl, nrlx
  ! maximum local block dimension
  LOGICAL :: la_proc
  ! flag to distinguish procs involved in linear algebra
  INTEGER, ALLOCATABLE :: notcnv_ip(:)
  INTEGER, ALLOCATABLE :: ic_notcnv(:)
  LOGICAL :: do_distr_diag_inside_bgrp
  INTEGER :: nproc_ortho
  ! distinguishes active procs in parallel linear algebra
CONTAINS
  SUBROUTINE e_atomic_init()
    IMPLICIT NONE
    INTEGER::lmax_wfc
    !
    IF (natomwfc <= 0) CALL errore &
      ('projwave', 'Cannot project on zero atomic wavefunctions!', 1)
    WRITE (stdout, '(/5x,"Calling projwave .... ")')
    IF (gamma_only) &
      WRITE (stdout, '(5x,"gamma-point specific algorithms are used")')
    !
    ! fill structure nlmchi
    !
    CALL fill_nlmchi(natomwfc, lmax_wfc)
    !
    ALLOCATE (proj(natomwfc, nbnd, nkstot))
    IF (.NOT. ALLOCATED(swfcatom)) THEN
      ALLOCATE (swfcatom(npwx*npol, natomwfc))
      freeswfcatom = .TRUE.
    ELSE
      freeswfcatom = .FALSE.
    END IF
    ALLOCATE (e(natomwfc))
    !
    !   Initialize parallelism for linear algebra
    !
    CALL set_para_diag(natomwfc, use_para_diag)
    !
    CALL desc_init(natomwfc, nx, la_proc, idesc, rank_ip, idesc_ip)
    CALL laxlib_getval(nproc_ortho=nproc_ortho)
    use_para_diag = (nproc_ortho > 1)
  END SUBROUTINE e_atomic_init

  SUBROUTINE e_atomic_calc(ik, wfcatom)
    INTEGER, INTENT(IN)::ik
    COMPLEX(DP), INTENT(OUT) :: wfcatom(:, :)
    LOGICAL :: lsym = .FALSE.
    INTEGER :: npw, npw_, ibnd, i, j, k, na, nb, nt, isym, n, m, l, nwfc, &
               lmax_wfc, is
    COMPLEX(DP), ALLOCATABLE :: e_work_d(:, :)
    COMPLEX(DP), ALLOCATABLE :: overlap_d(:, :), work_d(:, :), diag(:, :), vv(:, :)
    !
    ! LOGICAL :: freeswfcatom
    !
    !
    !    loop on k points
    !
    npw = ngk(ik)
    wfcatom(:, :) = (0.0_DP, 0.0_DP)
    IF (lforcet) THEN
      !    AlexS - To project on real harmonics, not on spinors.
      CALL atomic_wfc_nc_updown(ik, wfcatom)
    ELSE IF (noncolin) THEN
      CALL atomic_wfc_nc_proj(ik, wfcatom)
    ELSE
      CALL atomic_wfc(ik, wfcatom)
    END IF
    !
    CALL allocate_bec_type(nkb, natomwfc, becp)
    !
    CALL init_us_2(npw, igk_k(1, ik), xk(1, ik), vkb)
    CALL calbec(npw, vkb, wfcatom, becp)
    CALL s_psi(npwx, npw, natomwfc, wfcatom, swfcatom)
    !
    CALL deallocate_bec_type(becp)
    !
    ! wfcatom = |phi_i> , swfcatom = \hat S |phi_i>
    ! calculate overlap matrix O_ij = <phi_i|\hat S|\phi_j>
    !
    IF (la_proc) THEN
      ALLOCATE (overlap_d(nx, nx))
    ELSE
      ALLOCATE (overlap_d(1, 1))
    END IF
    overlap_d = (0.D0, 0.D0)
    npw_ = npw
    IF (noncolin) npw_ = npol*npwx
    CALL compute_zdistmat(npw_, natomwfc, nx, wfcatom, swfcatom, overlap_d, &
                          idesc, rank_ip, idesc_ip)
    !
    ! diagonalize the overlap matrix
    !
    IF (la_proc) THEN
      !
      ALLOCATE (work_d(nx, nx))

      nrl = idesc(LAX_DESC_NRL)
      nrlx = idesc(LAX_DESC_NRLX)

      ALLOCATE (diag(nrlx, natomwfc))
      ALLOCATE (vv(nrlx, natomwfc))
      !
      !  re-distribute the overlap matrix for parallel diagonalization
      !
      CALL blk2cyc_redist(natomwfc, diag, nrlx, natomwfc, overlap_d, nx, nx, idesc)
      !
      ! parallel diagonalization
      !
      CALL zhpev_drv('V', diag, nrlx, e, vv, nrlx, nrl, natomwfc, &
                     idesc(LAX_DESC_NPC)*idesc(LAX_DESC_NPR), idesc(LAX_DESC_MYPE), idesc(LAX_DESC_COMM))
      !
      !  bring distributed eigenvectors back to original distribution
      !
      CALL cyc2blk_redist(natomwfc, vv, nrlx, natomwfc, work_d, nx, nx, idesc)
      !
      DEALLOCATE (vv)
      DEALLOCATE (diag)
      !
    ELSE
      ALLOCATE (work_d(1, 1))
    END IF

    CALL mp_bcast(e, root_pool, intra_pool_comm)

    ! calculate O^{-1/2} (actually, its transpose)

    DO i = 1, natomwfc
      e(i) = 1.D0/dsqrt(e(i))
    END DO

    IF (la_proc) THEN
      ALLOCATE (e_work_d(nx, nx))
      DO j = 1, idesc(LAX_DESC_NC)
        DO i = 1, idesc(LAX_DESC_NR)
          e_work_d(i, j) = e(j + idesc(LAX_DESC_IC) - 1)*work_d(i, j)
        END DO
      END DO
      CALL sqr_mm_cannon('N', 'C', natomwfc, (1.0_DP, 0.0_DP), e_work_d, &
                         nx, work_d, nx, (0.0_DP, 0.0_DP), overlap_d, nx, idesc)
      CALL laxlib_zsqmher(natomwfc, overlap_d, nx, idesc)
      DEALLOCATE (e_work_d)
    END IF
    !
    DEALLOCATE (work_d)
    !
    ! calculate wfcatom = O^{-1/2} \hat S | phi>
    !
    CALL wf_times_overlap(nx, npw_, swfcatom, overlap_d, wfcatom, &
                          idesc, rank_ip, idesc_ip, la_proc)
    DEALLOCATE (overlap_d)
  END SUBROUTINE e_atomic_calc

  SUBROUTINE e_atomic_fin()
    IF (freeswfcatom) DEALLOCATE (swfcatom)
    DEALLOCATE (idesc_ip)
    DEALLOCATE (rank_ip)
    !
    !   vectors et and proj are distributed across the pools
    !   collect data for all k-points to the first pool
    !   (I think it is not actually needed for et)
    !
    ! CALL poolrecover(et, nbnd, nkstot, nks)
    ! CALL poolrecover(proj, nbnd*natomwfc, nkstot, nks)
    CALL laxlib_end()
  END SUBROUTINE e_atomic_fin
END MODULE e_atomic
