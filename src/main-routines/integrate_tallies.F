cdr dec 15:  added species resolution wrt. energy volume tallies for bulk ions
cdr          eapl, empl, eipl, ephpl, eppl

C
      SUBROUTINE EIRENE_INTEGRATE_TALLIES (ISTRA)
C
C  MONTE CARLO CALCULATION
C
      USE EIRMOD_PRECISION
      USE EIRMOD_PARMMOD
      USE EIRMOD_COMUSR
      USE EIRMOD_CESTIM
      USE EIRMOD_COUTAU
      USE EIRMOD_CGRID
      USE EIRMOD_CGEOM
      USE EIRMOD_CSPEZ
      USE EIRMOD_CLOGAU
      use eirmod_comprt, only : iunout
      use eirmod_ctrcei, only : trcscl
      IMPLICIT NONE

      INTEGER, INTENT(IN) :: ISTRA
      INTEGER :: IATM, IMOL, IION, IPHOT, IPLS, IADV, ICLV, ISNV,
     .           ICPV, IBGV,
     .           JATM, JMOL, JION, JPHOT,
     .           KK, ICO
      INTEGER :: IAD, EIRENE_INDIRECT_ADDRESS
C  integral (rowInt) of every row of ESTIMV, the part of it from the
C  standard mesh (rowIntMesh), and the rows asked for below (rowDone)
      REAL(DP), ALLOCATABLE :: rowInt(:), rowIntMesh(:)
      LOGICAL, ALLOCATABLE :: rowDone(:)
      LOGICAL :: useRowInt
      REAL(DP) :: volMesh
      INTEGER, PARAMETER :: NBLOCK = 32
      INTEGER :: I, J, K
      EXTERNAL :: EIRENE_INTTAL, EIRENE_INTVOL,
     .            EIRENE_INDIRECT_ADDRESS
C
C
C   INTEGRATE VOLUME-AVERAGED PROFILES   450 --- 459

cdr  electron source rates, particles. missing: photon contributions PPHEL
C
C  Integrals of all rows, in one go through the memory and only over the
C  cells in which the stratum has scored (scoredCells, a mesh with one
C  index); EIRENE_INTTAL_ROW takes them from there. The cell values are
C  averaged as in EIRENE_INTTAL at the end (EIRENE_AVERAGE_CELL).
      useRowInt = scoredCellsKnown
      IF (useRowInt) THEN
        ALLOCATE (rowInt(NVOLTL), rowIntMesh(NVOLTL), rowDone(NVOLTL))
        rowDone = .FALSE.
        volMesh = 1.D-60
        DO J=1,NR1TAL-1
          volMesh = volMesh+VOLTAL(J)
        END DO
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) NUM_TASKS(128)
#endif
        DO I=1,NVOLTL,NBLOCK
          CALL EIRENE_SUM_ROWS(I,MIN(I+NBLOCK-1,NVOLTL))
        END DO
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
      END IF
C
C  The rows are integrated by tasks (the electron rows together, then
C  each species), which the other threads may run: this routine runs
C  on the master thread after the reduction of a stratum, the other
C  threads take tasks while they wait at the end of the stratum. With
C  TRCSCL (trace output) all tasks run at once on this thread, in order.
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP TASK DEFAULT(SHARED) IF(.NOT.TRCSCL)
#endif
      IF (LPAEL) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(9)+1,PAELI(ISTRA))
      END IF

      IF (LPMEL) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(16),PMELI(ISTRA))
      END IF

      IF (LPIEL) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(22),PIELI(ISTRA))
      END IF

cdr  source rates, energy.
      IF (LEAEL) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(33)+1,EAELI(ISTRA))
      END IF

      IF (LEAAT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(35),EAATI(ISTRA))
      END IF

      IF (LEAML) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(36),EAMLI(ISTRA))
      END IF

      IF (LEAIO) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(37),EAIOI(ISTRA))
      END IF

      IF (LEAPHT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(38),EAPHTI(ISTRA))
      END IF

      IF (LEMEL) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(40),EMELI(ISTRA))
      END IF

      IF (LEMAT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(41),EMATI(ISTRA))
      END IF

      IF (LEMML) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(42),EMMLI(ISTRA))
      END IF

      IF (LEMIO) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(43),EMIOI(ISTRA))
      END IF

      IF (LEMPHT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(44),EMPHTI(ISTRA))
      END IF

      IF (LEIEL) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(46),EIELI(ISTRA))
      END IF

      IF (LEIAT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(47),EIATI(ISTRA))
      END IF

      IF (LEIML) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(48),EIMLI(ISTRA))
      END IF

      IF (LEIIO) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(49),EIIOI(ISTRA))
      END IF

      IF (LEIPHT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(50),EIPHTI(ISTRA))
      END IF

      IF (LEPHEL) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(52),EPHELI(ISTRA))
      END IF

      IF (LEPHAT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(53),EPHATI(ISTRA))
      END IF

      IF (LEPHML) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(54),EPHMLI(ISTRA))
      END IF

      IF (LEPHIO) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(55),EPHIOI(ISTRA))
      END IF

      IF (LEPHPHT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(56),EPHPHTI(ISTRA))
      END IF

      IF (LEPAT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(81),EPATI(ISTRA))
      END IF

      IF (LEPML) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(82),EPMLI(ISTRA))
      END IF

      IF (LEPIO) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(83),EPIOI(ISTRA))
      END IF

      IF (LEPPHT) THEN
        CALL EIRENE_INTTAL_ROW(NADDV(84),EPPHTI(ISTRA))
      END IF
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP END TASK
#endif

cdr atom particle tallies
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL) PRIVATE(IAD,KK)
#endif
      DO 450 IATM=1,NATMI
        IF (.NOT.LOGATM(IATM,ISTRA)) CYCLE
        IF (LPDENA) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(1)+IATM,PDENAI(IATM,ISTRA))
        END IF

        IF (LEDENA) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(5)+IATM,EDENAI(IATM,ISTRA))
        END IF

        IF (LPAAT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(10)+IATM,PAATI(IATM,ISTRA))
          IF (TRCSCL) THEN
            WRITE (IUNOUT,*) 'INTEGRATE_TALLIES'
            IF (.NOT.NLSPCSCL_ATM)
     .       WRITE (IUNOUT,*) ' PAATI ',IATM, PAATI(IATM,ISTRA)
          END IF
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAATI2(0:NATM,0:NATM) => PAATI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JATM,NATM)
              CALL EIRENE_INTTAL_ROW(NADDV(10)+IAD,PAATI2(IATM,JATM))
              IF (TRCSCL)
     .         WRITE (IUNOUT,*) ' PAATI ',JATM,PAATI2(IATM,JATM)
            END DO
            IF (TRCSCL)
     .       WRITE (IUNOUT,*) 'SUM(1:NATMI) ',IATM,
     .                         SUM(PAATI2(IATM,1:NATMI))
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JATM,NATM)
              CALL EIRENE_INTTAL_ROW(NADDV(10)+IAD,
     .          PAATI(IATM+JATM*(NATM+1),ISTRA))
              IF (TRCSCL)
     .         WRITE (IUNOUT,*) ' PAATI ',JATM,
     .                            PAATI(IATM+JATM*(NATM+1),ISTRA)
            END DO
#endif
          END IF
        END IF

        IF (LPMAT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(16)+IATM,PMATI(IATM,ISTRA))
          IF (TRCSCL) THEN
            WRITE (IUNOUT,*) 'INTEGRATE_TALLIES'
            IF (.NOT.NLSPCSCL_MOL)
     .       WRITE (IUNOUT,*) ' PMATI ',IATM, PMATI(IATM,ISTRA)
          END IF
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMATI2(0:NATM,0:NMOL) => PMATI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JMOL,NATM)
              CALL EIRENE_INTTAL_ROW(NADDV(16)+IAD,PMATI2(IATM,JMOL))
              IF (TRCSCL)
     .         WRITE (IUNOUT,*) ' PMATI ',JMOL,PMATI2(IATM,JMOL)
            END DO
            IF (TRCSCL)
     .       WRITE (IUNOUT,*) 'SUM(1:NMOLI) ',IATM,
     .                         SUM(PMATI2(IATM,1:NMOLI))
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JMOL,NATM)
              CALL EIRENE_INTTAL_ROW(NADDV(16)+IAD,
     .          PMATI(IATM+JMOL*(NATM+1),ISTRA))
              IF (TRCSCL)
     .         WRITE (IUNOUT,*) ' PMATI ',JMOL,
     .                            PMATI(IATM+JMOL*(NATM+1),ISTRA)
            END DO
#endif
          END IF
        END IF

        IF (LPIAT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(22)+IATM,PIATI(IATM,ISTRA))
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIATI2(0:NATM,0:NION) => PIATI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JION,NATM)
              CALL EIRENE_INTTAL_ROW(NADDV(22)+IAD,PIATI2(IATM,JION))
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JION,NATM)
              CALL EIRENE_INTTAL_ROW(NADDV(22)+IAD,
     .          PIATI(IATM+JION*(NATM+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPPHAT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(28)+IATM,PPHATI(IATM,ISTRA))
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHATI2(0:NATM,0:NPHOT) => PPHATI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JPHOT,NATM)
              CALL EIRENE_INTTAL_ROW(NADDV(28)+IAD,PPHATI2(IATM,JPHOT))
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JPHOT,NATM)
              CALL EIRENE_INTTAL_ROW(NADDV(28)+IAD,
     .          PPHATI(IATM+JPHOT*(NATM+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPGENA) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(63)+IATM,PGENAI(IATM,ISTRA))
        END IF

        IF (LEGENA) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(67)+IATM,EGENAI(IATM,ISTRA))
        END IF

        IF (LVGENA) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(71)+IATM,VGENAI(IATM,ISTRA))
        END IF

        IF (LPPAT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(75)+IATM,PPATI(IATM,ISTRA))
        END IF

        IF (LVXDENA) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(85)+IATM,VXDENAI(IATM,ISTRA))
        END IF

        IF (LVYDENA) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(89)+IATM,VYDENAI(IATM,ISTRA))
        END IF

        IF (LVZDENA) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(93)+IATM,VZDENAI(IATM,ISTRA))
        END IF

        IF (LRAEL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(101)+IATM,RAELI(IATM,ISTRA))
        END IF

  450 CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif

cdr molecule particle tallies
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL) PRIVATE(IAD,KK)
#endif
      DO 451 IMOL=1,NMOLI
        IF (.NOT.LOGMOL(IMOL,ISTRA)) CYCLE
        IF (LPDENM) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(2)+IMOL,PDENMI(IMOL,ISTRA))
        END IF

        IF (LEDENM) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(6)+IMOL,EDENMI(IMOL,ISTRA))
        END IF

        IF (LPAML) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(11)+IMOL,PAMLI(IMOL,ISTRA))
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAMLI2(0:NMOL,0:NATM) => PAMLI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JATM,NMOL)
              CALL EIRENE_INTTAL_ROW(NADDV(11)+IAD,PAMLI2(IMOL,JATM))
            END DO
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JATM,NMOL)
              CALL EIRENE_INTTAL_ROW(NADDV(11)+IAD,
     .          PAMLI(IMOL+JATM*(NMOL+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPMML) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(17)+IMOL,PMMLI(IMOL,ISTRA))
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMMLI2(0:NMOL,0:NMOL) => PMMLI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JMOL,NMOL)
              CALL EIRENE_INTTAL_ROW(NADDV(17)+IAD,PMMLI2(IMOL,JMOL))
            END DO
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JMOL,NMOL)
              CALL EIRENE_INTTAL_ROW(NADDV(17)+IAD,
     .          PMMLI(IMOL+JMOL*(NMOL+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPIML) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(23)+IMOL,PIMLI(IMOL,ISTRA))
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIMLI2(0:NMOL,0:NION) => PIMLI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JION,NMOL)
              CALL EIRENE_INTTAL_ROW(NADDV(23)+IAD,PIMLI2(IMOL,JION))
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JION,NMOL)
              CALL EIRENE_INTTAL_ROW(NADDV(23)+IAD,
     .          PIMLI(IMOL+JION*(NMOL+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPPHML) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(29)+IMOL,PPHMLI(IMOL,ISTRA))
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHMLI2(0:NMOL,0:NPHOT) => PPHMLI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JPHOT,NMOL)
              CALL EIRENE_INTTAL_ROW(NADDV(29)+IAD,PPHMLI2(IMOL,JPHOT))
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JPHOT,NMOL)
              CALL EIRENE_INTTAL_ROW(NADDV(29)+IAD,
     .          PPHMLI(IMOL+JPHOT*(NMOL+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPGENM) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(64)+IMOL,PGENMI(IMOL,ISTRA))
        END IF

        IF (LEGENM) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(68)+IMOL,EGENMI(IMOL,ISTRA))
        END IF

        IF (LVGENM) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(72)+IMOL,VGENMI(IMOL,ISTRA))
        END IF

        IF (LPPML) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(76)+IMOL,PPMLI(IMOL,ISTRA))
        END IF

        IF (LVXDENM) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(86)+IMOL,VXDENMI(IMOL,ISTRA))
        END IF

        IF (LVYDENM) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(90)+IMOL,VYDENMI(IMOL,ISTRA))
        END IF

        IF (LVZDENM) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(94)+IMOL,VZDENMI(IMOL,ISTRA))
        END IF

        IF (LRMEL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(102)+IMOL,RMELI(IMOL,ISTRA))
        END IF

  451 CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif

cdr test ion particle tallies
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL) PRIVATE(IAD,KK)
#endif
      DO 452 IION=1,NIONI
        IF (.NOT.LOGION(IION,ISTRA)) CYCLE
        IF (LPDENI) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(3)+IION,PDENII(IION,ISTRA))
        END IF

        IF (LEDENI) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(7)+IION,EDENII(IION,ISTRA))
        END IF

        IF (LPAIO) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(12)+IION,PAIOI(IION,ISTRA))
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAIOI2(0:NION,0:NATM) => PAIOI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JATM,NION)
              CALL EIRENE_INTTAL_ROW(NADDV(12)+IAD,PAIOI2(IION,JATM))
            END DO
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JATM,NION)
              CALL EIRENE_INTTAL_ROW(NADDV(12)+IAD,
     .          PAIOI(IION+JATM*(NION+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPMIO) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(18)+IION,PMIOI(IION,ISTRA))
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMIOI2(0:NION,0:NMOL) => PMIOI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JMOL,NION)
              CALL EIRENE_INTTAL_ROW(NADDV(18)+IAD,PMIOI2(IION,JMOL))
            END DO
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JMOL,NION)
              CALL EIRENE_INTTAL_ROW(NADDV(18)+IAD,
     .          PMIOI(IION+JMOL*(NION+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPIIO) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(24)+IION,PIIOI(IION,ISTRA))
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIIOI2(0:NION,0:NION) => PIIOI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JION,NION)
              CALL EIRENE_INTTAL_ROW(NADDV(24)+IAD,PIIOI2(IION,JION))
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JION,NION)
              CALL EIRENE_INTTAL_ROW(NADDV(24)+IAD,
     .          PIIOI(IION+JION*(NION+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPPHIO) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(30)+IION,PPHIOI(IION,ISTRA))
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHIOI2(0:NION,0:NPHOT) => PPHIOI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JPHOT,NION)
              CALL EIRENE_INTTAL_ROW(NADDV(30)+IAD,PPHIOI2(IION,JPHOT))
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JPHOT,NION)
              CALL EIRENE_INTTAL_ROW(NADDV(30)+IAD,
     .          PPHIOI(IION+JPHOT*(NION+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPGENI) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(65)+IION,PGENII(IION,ISTRA))
        END IF

        IF (LEGENI) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(69)+IION,EGENII(IION,ISTRA))
        END IF

        IF (LVGENI) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(73)+IION,VGENII(IION,ISTRA))
        END IF

        IF (LPPIO) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(77)+IION,PPIOI(IION,ISTRA))
        END IF

        IF (LVXDENI) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(87)+IION,VXDENII(IION,ISTRA))
        END IF

        IF (LVYDENI) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(91)+IION,VYDENII(IION,ISTRA))
        END IF

        IF (LVZDENI) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(95)+IION,VZDENII(IION,ISTRA))
        END IF

        IF (LRIEL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(103)+IION,RIELI(IION,ISTRA))
        END IF

  452 CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif

cdr  photon particle tallies
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL) PRIVATE(IAD,KK)
#endif
      DO 453 IPHOT=1,NPHOTI
        IF (.NOT.LOGPHOT(IPHOT,ISTRA)) CYCLE
        IF (LPDENPH) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(4)+IPHOT,PDENPHI(IPHOT,ISTRA))
        END IF

        IF (LEDENPH) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(8)+IPHOT,EDENPHI(IPHOT,ISTRA))
        END IF

        IF (LPAPHT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(13)+IPHOT,PAPHTI(IPHOT,ISTRA))
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAPHTI2(0:NPHOT,0:NATM) => PAPHTI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JATM,NPHOT)
              CALL EIRENE_INTTAL_ROW(NADDV(13)+IAD,PAPHTI2(IPHOT,JATM))
            END DO
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JATM,NPHOT)
              CALL EIRENE_INTTAL_ROW(NADDV(13)+IAD,
     .          PAPHTI(IPHOT+JATM*(NPHOT+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPMPHT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(19)+IPHOT,PMPHTI(IPHOT,ISTRA))
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMPHTI2(0:NPHOT,0:NMOL) => PMPHTI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JMOL,NPHOT)
              CALL EIRENE_INTTAL_ROW(NADDV(19)+IAD,PMPHTI2(IPHOT,JMOL))
            END DO
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JMOL,NPHOT)
              CALL EIRENE_INTTAL_ROW(NADDV(19)+IAD,
     .          PMPHTI(IPHOT+JMOL*(NPHOT+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPIPHT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(25)+IPHOT,PIPHTI(IPHOT,ISTRA))
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIPHTI2(0:NPHOT,0:NION) => PIPHTI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JION,NPHOT)
              CALL EIRENE_INTTAL_ROW(NADDV(25)+IAD,PIPHTI2(IPHOT,JION))
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JION,NPHOT)
              CALL EIRENE_INTTAL_ROW(NADDV(25)+IAD,
     .          PIPHTI(IPHOT+JION*(NPHOT+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPPHPHT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(31)+IPHOT,PPHPHTI(IPHOT,ISTRA))
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHPHTI2(0:NPHOT,0:NPHOT) => PPHPHTI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JPHOT,NPHOT)
              CALL EIRENE_INTTAL_ROW(NADDV(31)+IAD,
     .          PPHPHTI2(IPHOT,JPHOT))
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JPHOT,NPHOT)
              CALL EIRENE_INTTAL_ROW(NADDV(31)+IAD,
     .          PPHPHTI(IPHOT+JPHOT*(NPHOT+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LPGENPH) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(66)+IPHOT,PGENPHI(IPHOT,ISTRA))
        END IF

        IF (LEGENPH) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(70)+IPHOT,EGENPHI(IPHOT,ISTRA))
        END IF

        IF (LVGENPH) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(74)+IPHOT,VGENPHI(IPHOT,ISTRA))
        END IF

        IF (LPPPHT) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(78)+IPHOT,PPPHTI(IPHOT,ISTRA))
        END IF

        IF (LVXDENPH) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(88)+IPHOT,VXDENPHI(IPHOT,ISTRA))
        END IF

        IF (LVYDENPH) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(92)+IPHOT,VYDENPHI(IPHOT,ISTRA))
        END IF

        IF (LVZDENPH) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(96)+IPHOT,VZDENPHI(IPHOT,ISTRA))
        END IF

  453 CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif

cdr bulk (field) particle tallies,
cdr plus EAPL, EMPL, EIPL, EPHPL, EPPL energy sources
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL) PRIVATE(IAD,KK)
#endif
      DO 454 IPLS=1,NPLSI
        IF (.NOT.LOGPLS(IPLS,ISTRA)) CYCLE
        IF (LPAPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(14)+IPLS,PAPLI(IPLS,ISTRA))
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAPLI2(0:NPLS,0:NATM) => PAPLI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JATM,NPLS)
              CALL EIRENE_INTTAL_ROW(NADDV(14)+IAD,PAPLI2(IPLS,JATM))
            END DO
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JATM,NPLS)
              CALL EIRENE_INTTAL_ROW(NADDV(14)+IAD,
     .          PAPLI(IPLS+JATM*(NPLS+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LEAPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(38)+IPLS,EAPLI(IPLS,ISTRA))
        END IF

        IF (LPMPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(20)+IPLS,PMPLI(IPLS,ISTRA))
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMPLI2(0:NPLS,0:NMOL) => PMPLI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JMOL,NPLS)
              CALL EIRENE_INTTAL_ROW(NADDV(20)+IAD,PMPLI2(IPLS,JMOL))
            END DO
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JMOL,NPLS)
              CALL EIRENE_INTTAL_ROW(NADDV(20)+IAD,
     .          PMPLI(IPLS+JMOL*(NPLS+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LEMPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(44)+IPLS,EMPLI(IPLS,ISTRA))
        END IF

        IF (LPIPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(26)+IPLS,PIPLI(IPLS,ISTRA))
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIPLI2(0:NPLS,0:NION) => PIPLI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JION,NPLS)
              CALL EIRENE_INTTAL_ROW(NADDV(26)+IAD,PIPLI2(IPLS,JION))
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JION,NPLS)
              CALL EIRENE_INTTAL_ROW(NADDV(26)+IAD,
     .          PIPLI(IPLS+JION*(NPLS+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LEIPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(50)+IPLS,EIPLI(IPLS,ISTRA))
        END IF

        IF (LPPHPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(32)+IPLS,PPHPLI(IPLS,ISTRA))
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHPLI2(0:NPLS,0:NPHOT) => PPHPLI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JPHOT,NPLS)
              CALL EIRENE_INTTAL_ROW(NADDV(32)+IAD,PPHPLI2(IPLS,JPHOT))
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JPHOT,NPLS)
              CALL EIRENE_INTTAL_ROW(NADDV(32)+IAD,
     .          PPHPLI(IPLS+JPHOT*(NPLS+1),ISTRA))
            END DO
#endif
          END IF
        END IF

        IF (LEPHPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(56)+IPLS,EPHPLI(IPLS,ISTRA))
        END IF

        IF (LPPPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(79)+IPLS,PPPLI(IPLS,ISTRA))
        END IF

        IF (LEPPL) THEN
          CALL EIRENE_INTTAL_ROW(NADDV(84)+IPLS,EPPLI(IPLS,ISTRA))
        END IF

cdr  next: vectorial tallies
        do ico=0,2
          kk=ico*npls
          IF (LMAPL_VEC) THEN
            CALL EIRENE_INTTAL_ROW(NADDV(97)+KK+IPLS,
     .        MAPLI_VEC(KK+IPLS,ISTRA))
          END IF

          IF (LMMPL_VEC) THEN
            CALL EIRENE_INTTAL_ROW(NADDV(98)+KK+IPLS,
     .        MMPLI_VEC(KK+IPLS,ISTRA))
          END IF

          IF (LMIPL_VEC) THEN
            CALL EIRENE_INTTAL_ROW(NADDV(99)+KK+IPLS,
     .        MIPLI_VEC(KK+IPLS,ISTRA))
          END IF

          IF (LMPHPL_VEC) THEN
            CALL EIRENE_INTTAL_ROW(NADDV(100)+KK+IPLS,
     .        MPHPLI_VEC(KK+IPLS,ISTRA))
          END IF
        enddo

  454 CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif

      IF (LADDV) THEN
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL)
#endif
        DO 455 IADV=1,NADVI
          IF (IADVE(IADV).NE.2.AND.IADVE(IADV).NE.4) THEN
            CALL EIRENE_INTTAL_ROW(NADDV(NTALA)+IADV,ADDVI(IADV,ISTRA))
          END IF

          IF (IADVE(IADV).EQ.2.OR.IADVE(IADV).EQ.4) THEN
            CALL EIRENE_INTVOL_ROW(NADDV(NTALA)+IADV,ADDVI(IADV,ISTRA))
          END IF
  455   CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
      END IF

      IF (LCOLV) THEN
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL)
#endif
        DO 456 ICLV=1,NCLVI
          IF (ICLVE(ICLV).NE.2.AND.ICLVE(ICLV).NE.4) THEN
            CALL EIRENE_INTTAL_ROW(NADDV(NTALC)+ICLV,COLVI(ICLV,ISTRA))
          END IF

          IF (ICLVE(ICLV).EQ.2.OR.ICLVE(ICLV).EQ.4) THEN
            CALL EIRENE_INTVOL_ROW(NADDV(NTALC)+ICLV,COLVI(ICLV,ISTRA))
          END IF
  456   CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
      END IF

      IF (LSNAPV) THEN
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL)
#endif
        DO 457 ISNV=1,NSNVI
          IF (ISNVE(ISNV).NE.2.AND.ISNVE(ISNV).NE.4) THEN
            CALL EIRENE_INTTAL_ROW(NADDV(NTALT)+ISNV,SNAPVI(ISNV,ISTRA))
          END IF

          IF (ISNVE(ISNV).EQ.2.OR.ISNVE(ISNV).EQ.4) THEN
            CALL EIRENE_INTVOL_ROW(NADDV(NTALT)+ISNV,SNAPVI(ISNV,ISTRA))
          END IF
  457   CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
      END IF

      IF (LCOPV) THEN
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL)
#endif
        DO 458 ICPV=1,NCPVI
          CALL EIRENE_INTTAL_ROW(NADDV(NTALM)+ICPV,COPVI(ICPV,ISTRA))
  458   CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
      END IF

      IF (LBGKV) THEN
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) GRAINSIZE(1) NOGROUP
!$OMP& IF(.NOT.TRCSCL)
#endif
        DO 459 IBGV=1,NBGVI
          CALL EIRENE_INTTAL_ROW(NADDV(NTALB)+IBGV,BGKVI(IBGV,ISTRA))
  459   CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
      END IF

C  wait for the tasks above
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP TASKWAIT
#endif

      IF (useRowInt) THEN
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) NUM_TASKS(128)
#endif
        DO K=1,numScoredCells
          CALL EIRENE_AVERAGE_CELL(scoredCells(K))
        END DO
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
        DEALLOCATE (rowInt, rowIntMesh, rowDone)
      END IF

      RETURN

      CONTAINS


      SUBROUTINE EIRENE_SUM_ROWS(I1,I2)
C  integrals of the rows I1 to I2, cells in ascending order
      INTEGER, INTENT(IN) :: I1, I2
      REAL(DP) :: S(NBLOCK)
      INTEGER :: I, J, K, N
      N = I2-I1+1
      S(1:N) = 0._DP
      DO K=1,numScoredCells
        J = scoredCells(K)
        IF (J >= NR1TAL) EXIT
        DO I=1,N
          S(I) = S(I)+VOLTAL(J)*ESTIMV(I1-1+I,J)
        END DO
      END DO
      rowIntMesh(I1:I2) = S(1:N)
C  cell NR1TAL is not part of the mesh; additional cells
      DO K=K,numScoredCells
        J = scoredCells(K)
        IF (J == NR1TAL) CYCLE
        DO I=1,N
          S(I) = S(I)+VOLTAL(J)*ESTIMV(I1-1+I,J)
        END DO
      END DO
      rowInt(I1:I2) = S(1:N)
      RETURN
      END SUBROUTINE EIRENE_SUM_ROWS


      SUBROUTINE EIRENE_AVERAGE_CELL(J)
C  what EIRENE_INTTAL does to the cells of a mesh with one index, for
C  all rows asked for: poloidal and toroidal average of cell J, average
C  over the mesh in cell NR1TAL
      INTEGER, INTENT(IN) :: J
      REAL(DP) :: VOLJ
      INTEGER :: I
      IF (J > NR1TAL) RETURN
      IF (J == NR1TAL) THEN
        DO I=1,NVOLTL
          IF (rowDone(I)) ESTIMV(I,J) = rowIntMesh(I)/volMesh
        END DO
        RETURN
      END IF
      VOLJ = 1.D-60+VOLTAL(J)
      DO I=1,NVOLTL
        IF (.NOT.rowDone(I)) CYCLE
        IF (ESTIMV(I,J) == 0._DP) THEN
          ESTIMV(I,J) = 0._DP
          CYCLE
        END IF
        ESTIMV(I,J) = VOLTAL(J)*ESTIMV(I,J)/VOLJ
        ESTIMV(I,J) = VOLTAL(J)*ESTIMV(I,J)/VOLJ
      END DO
      RETURN
      END SUBROUTINE EIRENE_AVERAGE_CELL


      SUBROUTINE EIRENE_INTTAL_ROW(IROW,YINT)
C  EIRENE_INTTAL for row IROW of ESTIMV
      INTEGER, INTENT(IN) :: IROW
      REAL(DP), INTENT(OUT) :: YINT
      REAL(DP) :: DUMMY(NRTAL)
      IF (useRowInt) THEN
        YINT = rowInt(IROW)
        rowDone(IROW) = .TRUE.
      ELSE
        DUMMY(1:NSBOX_TAL) = ESTIMV(IROW,1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,YINT,
     .                      NR1TAL,NP2TAL,NT3TAL,NBMLT)
        ESTIMV(IROW,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF
      RETURN
      END SUBROUTINE EIRENE_INTTAL_ROW


      SUBROUTINE EIRENE_INTVOL_ROW(IROW,YINT)
C  EIRENE_INTVOL for row IROW of ESTIMV
      INTEGER, INTENT(IN) :: IROW
      REAL(DP), INTENT(OUT) :: YINT
      REAL(DP) :: DUMMY(NRTAL)
      DUMMY(1:NSBOX_TAL) = ESTIMV(IROW,1:NSBOX_TAL)
      CALL EIRENE_INTVOL (DUMMY,1,1,NSBOX_TAL,YINT,
     .                    NR1TAL,NP2TAL,NT3TAL,NBMLT)
      ESTIMV(IROW,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      RETURN
      END SUBROUTINE EIRENE_INTVOL_ROW

      END SUBROUTINE EIRENE_INTEGRATE_TALLIES
