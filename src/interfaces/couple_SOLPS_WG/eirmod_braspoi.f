cdr  dec. 15:  added species index ipls for energy source arrays for bulk ions
cdr            eapls, empls, eipls, eppls

cdr            not concluded yet: e.g. eplpls,  photon tallies
cdr            nomenclature: eppl_cops --> eppls  ???

      MODULE EIRMOD_BRASPOI
cdr  purpose: Lists and pointers for stratum-selective short cycle

      USE EIRMOD_PRECISION
      USE EIRMOD_PARMMOD
      USE EIRMOD_CESTIM, ONLY: scoredCells, numScoredCells

      IMPLICIT NONE

      PRIVATE
      PUBLIC :: EIRENE_ALLOC_BRASPOI, EIRENE_DEALLOC_BRASPOI,
     .          EIRENE_NEW_SIMARR, EIRENE_NEW_MULARR,
     .          EIRENE_FREE_RECARR,
     .          EIRENE_STORE_SIMARR, EIRENE_STORE_MULARR,
     .          EIRENE_RESTORE_SIMARR, EIRENE_RESTORE_MULARR
      PUBLIC :: CELLSIM, CELLMUL, SIMARR, MULARR,
cdr  June 23: short cycle is incomplete (at least). Missing terms indicated.
     .          EAELS, EMELS, EIELS, EPELS,  !dr ephels ?
     .          EAPLS, EMPLS, EIPLS,         !dr eppls, ephpls ?
     .          PAPLS, PMPLS, PIPLS,         !dr pphpls, pppls ?
     .          PDENAS, PDENMS, PDENIS,      !dr pphpls ?
     .          EDENAS, COPVS,
     .          MAPLS, MMPLS, MIPLS, MPHPLS, !dr mppls ?
cdr  Primary source rates, vol. rec., analytic.
     .          PPPL_COPS, MPPL_COPS, EPPL_COPS !dr epel_cops ?
cdr  Their sampled (scored) counterparts would be:
cdr  .          PPPL, MPPL_VEC, EPPL, EPEL, in module CESTIM.

      TYPE :: CELLSIM
        REAL(DP) :: VALUES
        INTEGER :: ICS
        TYPE(CELLSIM), POINTER :: NXTSIM
      END TYPE CELLSIM

      TYPE :: CELLMUL
        REAL(DP) :: VALUEM
        REAL(DP), ALLOCATABLE :: VALUAM(:)
        REAL(DP), ALLOCATABLE :: VALUMM(:)
        REAL(DP), ALLOCATABLE :: VALUIM(:)
        INTEGER :: IART,ICM
        TYPE(CELLMUL), POINTER :: NXTMUL
      END TYPE CELLMUL

      TYPE :: SIMARR
        TYPE(CELLSIM), POINTER :: PSIM
      END TYPE SIMARR

      TYPE :: MULARR
        TYPE(CELLMUL), POINTER :: PMUL
      END TYPE MULARR

      TYPE(SIMARR), ALLOCATABLE, SAVE :: EAELS(:), EMELS(:), EIELS(:),
     .                                   EPELS(:)
      TYPE(MULARR), ALLOCATABLE, SAVE :: PAPLS(:), PMPLS(:), PIPLS(:),
     .                                   EAPLS(:), EMPLS(:), EIPLS(:),
cdr  The ..._cops tallies below have no noise.
cdr  They are analytically derived from B2.5 data.
     .                                   EPPL_COPS(:),
     .                                   PDENAS(:),PDENMS(:),PDENIS(:),
     .                                   EDENAS(:),COPVS(:),
     .                                   PPPL_COPS(:), MPPL_COPS(:),
     .                                   MAPLS(:), MMPLS(:), MIPLS(:),
     .                                   MPHPLS(:)

      TYPE(CELLSIM), POINTER, SAVE :: COLLECT_SIMARR
      TYPE(CELLMUL), POINTER, SAVE :: COLLECT_MULARR

      CONTAINS


      SUBROUTINE EIRENE_ALLOC_BRASPOI

      INTEGER :: ISTRAI

      IF (ALLOCATED(EAELS)) RETURN

      ALLOCATE (EAELS(NSTRA))
      ALLOCATE (EMELS(NSTRA))
      ALLOCATE (EIELS(NSTRA))
      ALLOCATE (EAPLS(NSTRA))
      ALLOCATE (EMPLS(NSTRA))
      ALLOCATE (EIPLS(NSTRA))
      ALLOCATE (EPPL_COPS(NSTRA))
      ALLOCATE (EPELS(NSTRA))
      ALLOCATE (PAPLS(NSTRA))
      ALLOCATE (PMPLS(NSTRA))
      ALLOCATE (PIPLS(NSTRA))
      ALLOCATE (PDENAS(NSTRA))
      ALLOCATE (PDENMS(NSTRA))
      ALLOCATE (PDENIS(NSTRA))
      ALLOCATE (EDENAS(NSTRA))
      ALLOCATE (COPVS(NSTRA))
      ALLOCATE (PPPL_COPS(NSTRA))
      ALLOCATE (MPPL_COPS(NSTRA))
      ALLOCATE (MAPLS(NSTRA))
      ALLOCATE (MMPLS(NSTRA))
      ALLOCATE (MIPLS(NSTRA))
      ALLOCATE (MPHPLS(NSTRA))

      DO ISTRAI=1,NSTRA

      NULLIFY(PAPLS(ISTRAI)%PMUL)
      NULLIFY(PMPLS(ISTRAI)%PMUL)
      NULLIFY(PIPLS(ISTRAI)%PMUL)

      NULLIFY(EAPLS(ISTRAI)%PMUL)
      NULLIFY(EMPLS(ISTRAI)%PMUL)
      NULLIFY(EIPLS(ISTRAI)%PMUL)

      NULLIFY(EAELS(ISTRAI)%PSIM)
      NULLIFY(EMELS(ISTRAI)%PSIM)
      NULLIFY(EIELS(ISTRAI)%PSIM)
      NULLIFY(EPELS(ISTRAI)%PSIM)

      NULLIFY(PDENAS(ISTRAI)%PMUL)
      NULLIFY(PDENMS(ISTRAI)%PMUL)
      NULLIFY(PDENIS(ISTRAI)%PMUL)
      NULLIFY(EDENAS(ISTRAI)%PMUL)

      NULLIFY(COPVS(ISTRAI)%PMUL)
      NULLIFY(PPPL_COPS(ISTRAI)%PMUL)
      NULLIFY(EPPL_COPS(ISTRAI)%PMUL)
      NULLIFY(MPPL_COPS(ISTRAI)%PMUL)
cdr   missing: epel_cops ?

      NULLIFY(MAPLS(ISTRAI)%PMUL)
      NULLIFY(MMPLS(ISTRAI)%PMUL)
      NULLIFY(MIPLS(ISTRAI)%PMUL)
      NULLIFY(MPHPLS(ISTRAI)%PMUL)
cdr   missing: mppls ?

      END DO

      NULLIFY(COLLECT_SIMARR)
      NULLIFY(COLLECT_MULARR)

      WRITE (IUNMEM,'(A,T25,I15)')
     .      ' BRASPOI ',(18+4)*NSTRA*8

      RETURN
      END SUBROUTINE EIRENE_ALLOC_BRASPOI


      SUBROUTINE EIRENE_DEALLOC_BRASPOI

      INTEGER :: ISTRAI

      IF (.NOT.ALLOCATED(EAELS)) RETURN

      DO ISTRAI = 1, NSTRA
        DEALLOCATE(PAPLS(ISTRAI)%PMUL%VALUAM)
        DEALLOCATE(PMPLS(ISTRAI)%PMUL%VALUMM)
        DEALLOCATE(PIPLS(ISTRAI)%PMUL%VALUIM)
      END DO

      DEALLOCATE (EAELS)
      DEALLOCATE (EMELS)
      DEALLOCATE (EIELS)
      DEALLOCATE (EAPLS)
      DEALLOCATE (EMPLS)
      DEALLOCATE (EIPLS)
      DEALLOCATE (EPPL_COPS)
      DEALLOCATE (EPELS)
      DEALLOCATE (PAPLS)
      DEALLOCATE (PMPLS)
      DEALLOCATE (PIPLS)
      DEALLOCATE (PDENAS)
      DEALLOCATE (PDENMS)
      DEALLOCATE (PDENIS)
      DEALLOCATE (EDENAS)
      DEALLOCATE (COPVS)
      DEALLOCATE (PPPL_COPS)
      DEALLOCATE (MPPL_COPS)
      DEALLOCATE (MAPLS)
      DEALLOCATE (MMPLS)
      DEALLOCATE (MIPLS)
      DEALLOCATE (MPHPLS)

      RETURN
      END SUBROUTINE EIRENE_DEALLOC_BRASPOI


      FUNCTION EIRENE_NEW_SIMARR() RESULT(NODE)

      TYPE(CELLSIM), POINTER :: NODE

      IF (ASSOCIATED(COLLECT_SIMARR)) THEN
        NODE => COLLECT_SIMARR
        COLLECT_SIMARR => COLLECT_SIMARR%NXTSIM
      ELSE
        ALLOCATE (NODE)
        NULLIFY (NODE%NXTSIM)
      END IF

      RETURN
      END FUNCTION EIRENE_NEW_SIMARR


      FUNCTION EIRENE_NEW_MULARR() RESULT(NODE)

      TYPE(CELLMUL), POINTER :: NODE

      IF (ASSOCIATED(COLLECT_MULARR)) THEN
        NODE => COLLECT_MULARR
        COLLECT_MULARR => COLLECT_MULARR%NXTMUL
      ELSE
        ALLOCATE (NODE)
        ALLOCATE (NODE%VALUAM(NATM))
        ALLOCATE (NODE%VALUMM(NMOL))
        ALLOCATE (NODE%VALUIM(NION))
        NULLIFY (NODE%NXTMUL)
      END IF

      RETURN
      END FUNCTION EIRENE_NEW_MULARR


C  Lists of the nonzero elements of one tally. The routines STORE and
C  RESTORE of different lists may run at the same time (OpenMP tasks).

      SUBROUTINE EIRENE_STORE_SIMARR(T,FAC,LIST)
C  store the nonzero elements of T, times FAC, in LIST
C  the nodes that LIST had before are used again
C  only the cells in which the stratum has scored (EIRMOD_CESTIM)

      REAL(DP), INTENT(IN) :: T(:), FAC
      TYPE(SIMARR), INTENT(INOUT) :: LIST
      TYPE(CELLSIM), POINTER :: POOL, NODE
      INTEGER :: IN, K

      POOL => LIST%PSIM
      NULLIFY(LIST%PSIM)
      DO K=1,numScoredCells
        IN = scoredCells(K)
        IF (T(IN) == 0._DP) CYCLE
        IF (ASSOCIATED(POOL)) THEN
          NODE => POOL
          POOL => POOL%NXTSIM
        ELSE
!$OMP CRITICAL (EIRENE_COLLECT_SIM)
          NODE => EIRENE_NEW_SIMARR()
!$OMP END CRITICAL (EIRENE_COLLECT_SIM)
        END IF
        NODE%ICS = IN
        NODE%VALUES = T(IN)*FAC
        NODE%NXTSIM => LIST%PSIM
        LIST%PSIM => NODE
      END DO
      CALL EIRENE_FREE_SIMLIST(POOL)

      RETURN
      END SUBROUTINE EIRENE_STORE_SIMARR


      SUBROUTINE EIRENE_STORE_MULARR(T,N1,FAC,LIST,partType,NSP,NDIM)
C  store the nonzero elements of T(1:N1,:), times FAC, in LIST
C  partType=1,2,3: also the parts T(I+K*NDIM,:), K=1,NSP, that come from
C               atoms, molecules, test ions; partType=0: no such parts
C  the nodes that LIST had before are used again
C  only the cells in which the stratum has scored (EIRMOD_CESTIM)

      REAL(DP), INTENT(IN) :: T(:,:), FAC
      INTEGER, INTENT(IN) :: N1, partType, NSP, NDIM
      TYPE(MULARR), INTENT(INOUT) :: LIST
      TYPE(CELLMUL), POINTER :: POOL, NODE
      INTEGER :: IN, I, K, JC

      POOL => LIST%PMUL
      NULLIFY(LIST%PMUL)
      DO JC=1,numScoredCells
        IN = scoredCells(JC)
        DO I=1,N1
          IF (T(I,IN) == 0._DP) CYCLE
          IF (ASSOCIATED(POOL)) THEN
            NODE => POOL
            POOL => POOL%NXTMUL
          ELSE
!$OMP CRITICAL (EIRENE_COLLECT_MUL)
            NODE => EIRENE_NEW_MULARR()
!$OMP END CRITICAL (EIRENE_COLLECT_MUL)
          END IF
          NODE%IART = I
          NODE%ICM = IN
          NODE%VALUEM = T(I,IN)*FAC
          SELECT CASE (partType)
          CASE (1)
            DO K=1,NSP
              NODE%VALUAM(K) = T(I+K*NDIM,IN)*FAC
            END DO
          CASE (2)
            DO K=1,NSP
              NODE%VALUMM(K) = T(I+K*NDIM,IN)*FAC
            END DO
          CASE (3)
            DO K=1,NSP
              NODE%VALUIM(K) = T(I+K*NDIM,IN)*FAC
            END DO
          END SELECT
          NODE%NXTMUL => LIST%PMUL
          LIST%PMUL => NODE
        END DO
      END DO
      CALL EIRENE_FREE_MULLIST(POOL)

      RETURN
      END SUBROUTINE EIRENE_STORE_MULARR


      SUBROUTINE EIRENE_RESTORE_SIMARR(T,LFILL,LIST,
     .                                 NCELL,CELLS)
C  T = 0, then the elements stored in LIST, if LFILL
C  NCELL >= 0: T is not zero only in the cells CELLS(1:NCELL)

      REAL(DP), INTENT(INOUT) :: T(:)
      LOGICAL, INTENT(IN) :: LFILL
      INTEGER, INTENT(IN) :: NCELL, CELLS(:)
      TYPE(SIMARR), INTENT(IN) :: LIST
      TYPE(CELLSIM), POINTER :: NODE
      INTEGER :: K

      IF (NCELL < 0) THEN
        T = 0._DP
      ELSE
        DO K=1,NCELL
          T(CELLS(K)) = 0._DP
        END DO
      END IF
      IF (.NOT.LFILL) RETURN
      NODE => LIST%PSIM
      DO WHILE (ASSOCIATED(NODE))
        T(NODE%ICS) = NODE%VALUES
        NODE => NODE%NXTSIM
      END DO

      RETURN
      END SUBROUTINE EIRENE_RESTORE_SIMARR


      SUBROUTINE EIRENE_RESTORE_MULARR(T,LFILL,LIST,partType,NSP,NDIM,
     .                                 NCELL,CELLS)
C  T = 0, then the elements stored in LIST, if LFILL
C  NCELL >= 0: T is not zero only in the cells CELLS(1:NCELL)
C  partType, NSP, NDIM: see EIRENE_STORE_MULARR

      REAL(DP), INTENT(INOUT) :: T(:,:)
      LOGICAL, INTENT(IN) :: LFILL
      INTEGER, INTENT(IN) :: NCELL, CELLS(:)
      INTEGER, INTENT(IN) :: partType, NSP, NDIM
      TYPE(MULARR), INTENT(IN) :: LIST
      TYPE(CELLMUL), POINTER :: NODE
      INTEGER :: IN, I, K

      IF (NCELL < 0) THEN
        T = 0._DP
      ELSE
        DO K=1,NCELL
          T(:,CELLS(K)) = 0._DP
        END DO
      END IF
      IF (.NOT.LFILL) RETURN
      NODE => LIST%PMUL
      DO WHILE (ASSOCIATED(NODE))
        I = NODE%IART
        IN = NODE%ICM
        T(I,IN) = NODE%VALUEM
        SELECT CASE (partType)
        CASE (1)
          DO K=1,NSP
            T(I+K*NDIM,IN) = NODE%VALUAM(K)
          END DO
        CASE (2)
          DO K=1,NSP
            T(I+K*NDIM,IN) = NODE%VALUMM(K)
          END DO
        CASE (3)
          DO K=1,NSP
            T(I+K*NDIM,IN) = NODE%VALUIM(K)
          END DO
        END SELECT
        NODE => NODE%NXTMUL
      END DO

      RETURN
      END SUBROUTINE EIRENE_RESTORE_MULARR


      SUBROUTINE EIRENE_FREE_SIMLIST(LIST)
C  the nodes of LIST become available for EIRENE_NEW_SIMARR

      TYPE(CELLSIM), POINTER :: LIST
      TYPE(CELLSIM), POINTER :: P

      IF (.NOT.ASSOCIATED(LIST)) RETURN
      P => LIST
      DO WHILE (ASSOCIATED(P%NXTSIM))
        P => P%NXTSIM
      END DO
!$OMP CRITICAL (EIRENE_COLLECT_SIM)
      P%NXTSIM => COLLECT_SIMARR
      COLLECT_SIMARR => LIST
!$OMP END CRITICAL (EIRENE_COLLECT_SIM)
      NULLIFY(LIST)

      RETURN
      END SUBROUTINE EIRENE_FREE_SIMLIST


      SUBROUTINE EIRENE_FREE_MULLIST(LIST)
C  the nodes of LIST become available for EIRENE_NEW_MULARR

      TYPE(CELLMUL), POINTER :: LIST
      TYPE(CELLMUL), POINTER :: P

      IF (.NOT.ASSOCIATED(LIST)) RETURN
      P => LIST
      DO WHILE (ASSOCIATED(P%NXTMUL))
        P => P%NXTMUL
      END DO
!$OMP CRITICAL (EIRENE_COLLECT_MUL)
      P%NXTMUL => COLLECT_MULARR
      COLLECT_MULARR => LIST
!$OMP END CRITICAL (EIRENE_COLLECT_MUL)
      NULLIFY(LIST)

      RETURN
      END SUBROUTINE EIRENE_FREE_MULLIST


      SUBROUTINE EIRENE_FREE_RECARR(ISTRAI)
C  free the lists of the volume recombination sources of a stratum

      INTEGER, INTENT(IN) :: ISTRAI

      CALL EIRENE_FREE_SIMLIST(EPELS(ISTRAI)%PSIM)
      CALL EIRENE_FREE_MULLIST(PPPL_COPS(ISTRAI)%PMUL)
      CALL EIRENE_FREE_MULLIST(MPPL_COPS(ISTRAI)%PMUL)
      CALL EIRENE_FREE_MULLIST(EPPL_COPS(ISTRAI)%PMUL)

      RETURN
      END SUBROUTINE EIRENE_FREE_RECARR

      END MODULE EIRMOD_BRASPOI
