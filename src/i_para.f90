SUBROUTINE i_para_check()
  USE mp_world, ONLY: nnode, nproc
  USE mp_pools, ONLY: npool, nproc_pool
  USE mp_bands, ONLY: nbgrp
  USE klist, ONLY: nkstot
  IMPLICIT NONE
  INTEGER::ppn !< proceessor per node
  ! IF (npool > nkstot) CALL errore('i_para_check', '"-nk" > k points', 1)
  IF (nbgrp > 1) CALL errore('i_para_check', 'band parallelization not implemented', 1)

  !> remove this if you use hybrid parallelization with nodes having different ppn
  IF (MOD(nproc, nnode) == 0) THEN
    ppn = nproc/nnode
    IF (MOD(ppn, nproc_pool) /= 0) THEN
      CALL errore('i_para_check', 'The intra_pool is distributed across nodes.', 1)
    END IF
  END IF
END SUBROUTINE i_para_check
