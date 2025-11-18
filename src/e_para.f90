SUBROUTINE e_para_check()
  USE mp_pools, ONLY: npool
  USE mp_bands, ONLY: nbgrp
  USE klist, ONLY: nkstot
  IMPLICIT NONE
  INTEGER::ppn !< proceessor per node
  IF (npool > nkstot) CALL errore('e_para_check', '"-nk" > k points', 1)
  IF (nbgrp > 1) CALL errore('e_para_check', 'band parallelization not implemented', 1)
END SUBROUTINE e_para_check
