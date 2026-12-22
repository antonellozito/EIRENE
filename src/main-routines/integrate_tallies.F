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
      REAL(DP), ALLOCATABLE, SAVE :: DUMMY(:)
      INTEGER :: IATM, IMOL, IION, IPHOT, IPLS, IADV, ICLV, ISNV,
     .           ICPV, IBGV,
     .           JATM, JMOL, JION, JPHOT,
     .           KK, ICO
      INTEGER :: IAD, EIRENE_INDIRECT_ADDRESS
C  work array of the tasks below: one per thread, allocated in each task
C  (ifort shares an ALLOCATABLE array that is PRIVATE in a task)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP THREADPRIVATE(DUMMY)
#endif
      EXTERNAL :: EIRENE_INTTAL, EIRENE_INTVOL,
     .            EIRENE_INDIRECT_ADDRESS
C
C
C   INTEGRATE VOLUME-AVERAGED PROFILES   450 --- 459

cdr  electron source rates, particles. missing: photon contributions PPHEL
C
C  The rows are integrated by tasks (the electron rows together, then
C  each species), which the other threads may run: this routine runs
C  on the master thread after the reduction of a stratum, the other
C  threads take tasks while they wait at the end of the stratum. With
C  TRCSCL (trace output) all tasks run at once on this thread, in order.
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP TASK DEFAULT(SHARED) IF(.NOT.TRCSCL)
#endif
      ALLOCATE(DUMMY(NRTAL))
      IF (LPAEL) THEN
        DUMMY(1:NSBOX_TAL) = PAEL(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,PAELI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        PAEL(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LPMEL) THEN
        DUMMY(1:NSBOX_TAL) = PMEL(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,PMELI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        PMEL(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LPIEL) THEN
        DUMMY(1:NSBOX_TAL) = PIEL(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,PIELI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        PIEL(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

cdr  source rates, energy.
      IF (LEAEL) THEN
        DUMMY(1:NSBOX_TAL) = EAEL(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EAELI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EAEL(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEAAT) THEN
        DUMMY(1:NSBOX_TAL) = EAAT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EAATI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EAAT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEAML) THEN
        DUMMY(1:NSBOX_TAL) = EAML(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EAMLI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EAML(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEAIO) THEN
        DUMMY(1:NSBOX_TAL) = EAIO(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EAIOI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EAIO(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEAPHT) THEN
        DUMMY(1:NSBOX_TAL) = EAPHT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EAPHTI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EAPHT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEMEL) THEN
        DUMMY(1:NSBOX_TAL) = EMEL(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EMELI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EMEL(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEMAT) THEN
        DUMMY(1:NSBOX_TAL) = EMAT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EMATI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EMAT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEMML) THEN
        DUMMY(1:NSBOX_TAL) = EMML(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EMMLI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EMML(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEMIO) THEN
        DUMMY(1:NSBOX_TAL) = EMIO(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EMIOI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EMIO(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEMPHT) THEN
        DUMMY(1:NSBOX_TAL) = EMPHT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EMPHTI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EMPHT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEIEL) THEN
        DUMMY(1:NSBOX_TAL) = EIEL(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EIELI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EIEL(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEIAT) THEN
        DUMMY(1:NSBOX_TAL) = EIAT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EIATI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EIAT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEIML) THEN
        DUMMY(1:NSBOX_TAL) = EIML(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EIMLI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EIML(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEIIO) THEN
        DUMMY(1:NSBOX_TAL) = EIIO(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EIIOI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EIIO(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEIPHT) THEN
        DUMMY(1:NSBOX_TAL) = EIPHT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EIPHTI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EIPHT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPHEL) THEN
        DUMMY(1:NSBOX_TAL) = EPHEL(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPHELI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPHEL(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPHAT) THEN
        DUMMY(1:NSBOX_TAL) = EPHAT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPHATI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPHAT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPHML) THEN
        DUMMY(1:NSBOX_TAL) = EPHML(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPHMLI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPHML(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPHIO) THEN
        DUMMY(1:NSBOX_TAL) = EPHIO(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPHIOI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPHIO(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPHPHT) THEN
        DUMMY(1:NSBOX_TAL) = EPHPHT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPHPHTI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPHPHT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPAT) THEN
        DUMMY(1:NSBOX_TAL) = EPAT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPATI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPAT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPML) THEN
        DUMMY(1:NSBOX_TAL) = EPML(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPMLI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPML(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPIO) THEN
        DUMMY(1:NSBOX_TAL) = EPIO(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPIOI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPIO(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF

      IF (LEPPHT) THEN
        DUMMY(1:NSBOX_TAL) = EPPHT(1:NSBOX_TAL)
        CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,EPPHTI(ISTRA),
     .               NR1TAL,NP2TAL,NT3TAL,NBMLT)
        EPPHT(1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      END IF
      DEALLOCATE(DUMMY)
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
        ALLOCATE(DUMMY(NRTAL))
        IF (LPDENA) THEN
          DUMMY(1:NSBOX_TAL) = PDENA(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PDENAI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PDENA(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEDENA) THEN
          DUMMY(1:NSBOX_TAL) = EDENA(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   EDENAI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EDENA(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPAAT) THEN
          DUMMY(1:NSBOX_TAL) = PAAT(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAATI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PAAT(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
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
              DUMMY(1:NSBOX_TAL) = PAAT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAATI2(IATM,JATM),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAAT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
              IF (TRCSCL)
     .         WRITE (IUNOUT,*) ' PAATI ',JATM,PAATI2(IATM,JATM)
            END DO
            IF (TRCSCL)
     .       WRITE (IUNOUT,*) 'SUM(1:NATMI) ',IATM,
     .                         SUM(PAATI2(IATM,1:NATMI))
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JATM,NATM)
              DUMMY(1:NSBOX_TAL) = PAAT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAATI(IATM+JATM*(NATM+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAAT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
              IF (TRCSCL)
     .         WRITE (IUNOUT,*) ' PAATI ',JATM,
     .                            PAATI(IATM+JATM*(NATM+1),ISTRA)
            END DO
#endif
          END IF
        END IF

        IF (LPMAT) THEN
          DUMMY(1:NSBOX_TAL) = PMAT(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMATI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PMAT(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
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
              DUMMY(1:NSBOX_TAL) = PMAT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMATI2(IATM,JMOL),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMAT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
              IF (TRCSCL)
     .         WRITE (IUNOUT,*) ' PMATI ',JMOL,PMATI2(IATM,JMOL)
            END DO
            IF (TRCSCL)
     .       WRITE (IUNOUT,*) 'SUM(1:NMOLI) ',IATM,
     .                         SUM(PMATI2(IATM,1:NMOLI))
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JMOL,NATM)
              DUMMY(1:NSBOX_TAL) = PMAT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMATI(IATM+JMOL*(NATM+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMAT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
              IF (TRCSCL)
     .         WRITE (IUNOUT,*) ' PMATI ',JMOL,
     .                            PMATI(IATM+JMOL*(NATM+1),ISTRA)
            END DO
#endif
          END IF
        END IF

        IF (LPIAT) THEN
          DUMMY(1:NSBOX_TAL) = PIAT(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIATI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PIAT(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIATI2(0:NATM,0:NION) => PIATI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JION,NATM)
              DUMMY(1:NSBOX_TAL) = PIAT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIATI2(IATM,JION),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIAT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JION,NATM)
              DUMMY(1:NSBOX_TAL) = PIAT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIATI(IATM+JION*(NATM+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIAT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPPHAT) THEN
          DUMMY(1:NSBOX_TAL) = PPHAT(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHATI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPHAT(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHATI2(0:NATM,0:NPHOT) => PPHATI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JPHOT,NATM)
              DUMMY(1:NSBOX_TAL) = PPHAT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHATI2(IATM,JPHOT),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHAT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IATM,JPHOT,NATM)
              DUMMY(1:NSBOX_TAL) = PPHAT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHATI(IATM+JPHOT*(NATM+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHAT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPGENA) THEN
          DUMMY(1:NSBOX_TAL) = PGENA(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PGENAI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PGENA(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEGENA) THEN
          DUMMY(1:NSBOX_TAL) = EGENA(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   EGENAI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EGENA(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVGENA) THEN
          DUMMY(1:NSBOX_TAL) = VGENA(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VGENAI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VGENA(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPPAT) THEN
          DUMMY(1:NSBOX_TAL) = PPAT(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPATI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPAT(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVXDENA) THEN
          DUMMY(1:NSBOX_TAL) = VXDENA(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VXDENAI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VXDENA(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVYDENA) THEN
          DUMMY(1:NSBOX_TAL) = VYDENA(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VYDENAI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VYDENA(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVZDENA) THEN
          DUMMY(1:NSBOX_TAL) = VZDENA(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VZDENAI(IATM,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VZDENA(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LRAEL) THEN
          DUMMY(1:NSBOX_TAL) = RAEL(IATM,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                  RAELI(IATM,ISTRA),
     .                  NR1TAL,NP2TAL,NT3TAL,NBMLT)
          RAEL(IATM,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        DEALLOCATE(DUMMY)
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
        ALLOCATE(DUMMY(NRTAL))
        IF (LPDENM) THEN
          DUMMY(1:NSBOX_TAL) = PDENM(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PDENMI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PDENM(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEDENM) THEN
          DUMMY(1:NSBOX_TAL) = EDENM(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   EDENMI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EDENM(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPAML) THEN
          DUMMY(1:NSBOX_TAL) = PAML(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAMLI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PAML(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAMLI2(0:NMOL,0:NATM) => PAMLI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JATM,NMOL)
              DUMMY(1:NSBOX_TAL) = PAML(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAMLI2(IMOL,JATM),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAML(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JATM,NMOL)
              DUMMY(1:NSBOX_TAL) = PAML(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAMLI(IMOL+JATM*(NMOL+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAML(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPMML) THEN
          DUMMY(1:NSBOX_TAL) = PMML(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMMLI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PMML(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMMLI2(0:NMOL,0:NMOL) => PMMLI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JMOL,NMOL)
              DUMMY(1:NSBOX_TAL) = PMML(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMMLI2(IMOL,JMOL),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMML(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JMOL,NMOL)
              DUMMY(1:NSBOX_TAL) = PMML(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMMLI(IMOL+JMOL*(NMOL+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMML(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPIML) THEN
          DUMMY(1:NSBOX_TAL) = PIML(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIMLI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PIML(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIMLI2(0:NMOL,0:NION) => PIMLI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JION,NMOL)
              DUMMY(1:NSBOX_TAL) = PIML(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIMLI2(IMOL,JION),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIML(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JION,NMOL)
              DUMMY(1:NSBOX_TAL) = PIML(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIMLI(IMOL+JION*(NMOL+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIML(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPPHML) THEN
          DUMMY(1:NSBOX_TAL) = PPHML(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHMLI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPHML(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHMLI2(0:NMOL,0:NPHOT) => PPHMLI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JPHOT,NMOL)
              DUMMY(1:NSBOX_TAL) = PPHML(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHMLI2(IMOL,JPHOT),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHML(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IMOL,JPHOT,NMOL)
              DUMMY(1:NSBOX_TAL) = PPHML(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHMLI(IMOL+JPHOT*(NMOL+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHML(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPGENM) THEN
          DUMMY(1:NSBOX_TAL) = PGENM(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PGENMI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PGENM(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEGENM) THEN
          DUMMY(1:NSBOX_TAL) = EGENM(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   EGENMI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EGENM(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVGENM) THEN
          DUMMY(1:NSBOX_TAL) = VGENM(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VGENMI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VGENM(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPPML) THEN
          DUMMY(1:NSBOX_TAL) = PPML(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPMLI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPML(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVXDENM) THEN
          DUMMY(1:NSBOX_TAL) = VXDENM(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VXDENMI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VXDENM(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVYDENM) THEN
          DUMMY(1:NSBOX_TAL) = VYDENM(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VYDENMI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VYDENM(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVZDENM) THEN
          DUMMY(1:NSBOX_TAL) = VZDENM(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VZDENMI(IMOL,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VZDENM(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LRMEL) THEN
          DUMMY(1:NSBOX_TAL) = RMEL(IMOL,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                  RMELI(IMOL,ISTRA),
     .                  NR1TAL,NP2TAL,NT3TAL,NBMLT)
          RMEL(IMOL,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        DEALLOCATE(DUMMY)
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
        ALLOCATE(DUMMY(NRTAL))
        IF (LPDENI) THEN
          DUMMY(1:NSBOX_TAL) = PDENI(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PDENII(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PDENI(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEDENI) THEN
          DUMMY(1:NSBOX_TAL) = EDENI(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   EDENII(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EDENI(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPAIO) THEN
          DUMMY(1:NSBOX_TAL) = PAIO(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAIOI(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PAIO(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAIOI2(0:NION,0:NATM) => PAIOI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JATM,NION)
              DUMMY(1:NSBOX_TAL) = PAIO(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAIOI2(IION,JATM),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAIO(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JATM,NION)
              DUMMY(1:NSBOX_TAL) = PAIO(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAIOI(IION+JATM*(NION+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAIO(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPMIO) THEN
          DUMMY(1:NSBOX_TAL) = PMIO(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMIOI(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PMIO(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMIOI2(0:NION,0:NMOL) => PMIOI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JMOL,NION)
              DUMMY(1:NSBOX_TAL) = PMIO(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMIOI2(IION,JMOL),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMIO(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JMOL,NION)
              DUMMY(1:NSBOX_TAL) = PMIO(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMIOI(IION+JMOL*(NION+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMIO(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPIIO) THEN
          DUMMY(1:NSBOX_TAL) = PIIO(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIIOI(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PIIO(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIIOI2(0:NION,0:NION) => PIIOI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JION,NION)
              DUMMY(1:NSBOX_TAL) = PIIO(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIIOI2(IION,JION),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIIO(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JION,NION)
              DUMMY(1:NSBOX_TAL) = PIIO(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIIOI(IION+JION*(NION+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIIO(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPPHIO) THEN
          DUMMY(1:NSBOX_TAL) = PPHIO(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHIOI(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPHIO(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHIOI2(0:NION,0:NPHOT) => PPHIOI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JPHOT,NION)
              DUMMY(1:NSBOX_TAL) = PPHIO(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHIOI2(IION,JPHOT),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHIO(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IION,JPHOT,NION)
              DUMMY(1:NSBOX_TAL) = PPHIO(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHIOI(IION+JPHOT*(NION+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHIO(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPGENI) THEN
          DUMMY(1:NSBOX_TAL) = PGENI(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PGENII(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PGENI(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEGENI) THEN
          DUMMY(1:NSBOX_TAL) = EGENI(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   EGENII(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EGENI(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVGENI) THEN
          DUMMY(1:NSBOX_TAL) = VGENI(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VGENII(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VGENI(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPPIO) THEN
          DUMMY(1:NSBOX_TAL) = PPIO(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPIOI(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPIO(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVXDENI) THEN
          DUMMY(1:NSBOX_TAL) = VXDENI(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VXDENII(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VXDENI(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVYDENI) THEN
          DUMMY(1:NSBOX_TAL) = VYDENI(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VYDENII(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VYDENI(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVZDENI) THEN
          DUMMY(1:NSBOX_TAL) = VZDENI(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VZDENII(IION,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VZDENI(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LRIEL) THEN
          DUMMY(1:NSBOX_TAL) = RIEL(IION,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                  RIELI(IION,ISTRA),
     .                  NR1TAL,NP2TAL,NT3TAL,NBMLT)
          RIEL(IION,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        DEALLOCATE(DUMMY)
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
        ALLOCATE(DUMMY(NRTAL))
        IF (LPDENPH) THEN
          DUMMY(1:NSBOX_TAL) = PDENPH(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PDENPHI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PDENPH(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEDENPH) THEN
          DUMMY(1:NSBOX_TAL) = EDENPH(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   EDENPHI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EDENPH(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPAPHT) THEN
          DUMMY(1:NSBOX_TAL) = PAPHT(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAPHTI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PAPHT(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAPHTI2(0:NPHOT,0:NATM) => PAPHTI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JATM,NPHOT)
              DUMMY(1:NSBOX_TAL) = PAPHT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAPHTI2(IPHOT,JATM),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAPHT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JATM,NPHOT)
              DUMMY(1:NSBOX_TAL) = PAPHT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAPHTI(IPHOT+JATM*(NPHOT+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAPHT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPMPHT) THEN
          DUMMY(1:NSBOX_TAL) = PMPHT(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMPHTI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PMPHT(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMPHTI2(0:NPHOT,0:NMOL) => PMPHTI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JMOL,NPHOT)
              DUMMY(1:NSBOX_TAL) = PMPHT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMPHTI2(IPHOT,JMOL),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMPHT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JMOL,NPHOT)
              DUMMY(1:NSBOX_TAL) = PMPHT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMPHTI(IPHOT+JMOL*(NPHOT+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMPHT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPIPHT) THEN
          DUMMY(1:NSBOX_TAL) = PIPHT(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIPHTI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PIPHT(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIPHTI2(0:NPHOT,0:NION) => PIPHTI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JION,NPHOT)
              DUMMY(1:NSBOX_TAL) = PIPHT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIPHTI2(IPHOT,JION),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIPHT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JION,NPHOT)
              DUMMY(1:NSBOX_TAL) = PIPHT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIPHTI(IPHOT+JION*(NPHOT+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIPHT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPPHPHT) THEN
          DUMMY(1:NSBOX_TAL) = PPHPHT(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHPHTI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPHPHT(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHPHTI2(0:NPHOT,0:NPHOT) => PPHPHTI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JPHOT,NPHOT)
              DUMMY(1:NSBOX_TAL) = PPHPHT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHPHTI2(IPHOT,JPHOT),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHPHT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IPHOT,JPHOT,NPHOT)
              DUMMY(1:NSBOX_TAL) = PPHPHT(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHPHTI(IPHOT+JPHOT*(NPHOT+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHPHT(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LPGENPH) THEN
          DUMMY(1:NSBOX_TAL) = PGENPH(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PGENPHI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PGENPH(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEGENPH) THEN
          DUMMY(1:NSBOX_TAL) = EGENPH(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   EGENPHI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EGENPH(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVGENPH) THEN
          DUMMY(1:NSBOX_TAL) = VGENPH(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VGENPHI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VGENPH(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPPPHT) THEN
          DUMMY(1:NSBOX_TAL) = PPPHT(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPPHTI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPPHT(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVXDENPH) THEN
          DUMMY(1:NSBOX_TAL) = VXDENPH(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VXDENPHI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VXDENPH(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVYDENPH) THEN
          DUMMY(1:NSBOX_TAL) = VYDENPH(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VYDENPHI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VYDENPH(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LVZDENPH) THEN
          DUMMY(1:NSBOX_TAL) = VZDENPH(IPHOT,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   VZDENPHI(IPHOT,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
          VZDENPH(IPHOT,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        DEALLOCATE(DUMMY)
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
        ALLOCATE(DUMMY(NRTAL))
        IF (LPAPL) THEN
          DUMMY(1:NSBOX_TAL) = PAPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 PAPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PAPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ATM) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PAPLI2(0:NPLS,0:NATM) => PAPLI(:,ISTRA)
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JATM,NPLS)
              DUMMY(1:NSBOX_TAL) = PAPL(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAPLI2(IPLS,JATM),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAPL(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JATM=1,NATMI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JATM,NPLS)
              DUMMY(1:NSBOX_TAL) = PAPL(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PAPLI(IPLS+JATM*(NPLS+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PAPL(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LEAPL) THEN
          DUMMY(1:NSBOX_TAL) = EAPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 EAPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EAPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPMPL) THEN
          DUMMY(1:NSBOX_TAL) = PMPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 PMPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PMPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_MOL) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PMPLI2(0:NPLS,0:NMOL) => PMPLI(:,ISTRA)
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JMOL,NPLS)
              DUMMY(1:NSBOX_TAL) = PMPL(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMPLI2(IPLS,JMOL),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMPL(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JMOL=1,NMOLI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JMOL,NPLS)
              DUMMY(1:NSBOX_TAL) = PMPL(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PMPLI(IPLS+JMOL*(NPLS+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PMPL(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LEMPL) THEN
          DUMMY(1:NSBOX_TAL) = EMPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 EMPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EMPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPIPL) THEN
          DUMMY(1:NSBOX_TAL) = PIPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 PIPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PIPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_ION) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PIPLI2(0:NPLS,0:NION) => PIPLI(:,ISTRA)
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JION,NPLS)
              DUMMY(1:NSBOX_TAL) = PIPL(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIPLI2(IPLS,JION),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIPL(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JION=1,NIONI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JION,NPLS)
              DUMMY(1:NSBOX_TAL) = PIPL(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PIPLI(IPLS+JION*(NPLS+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PIPL(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LEIPL) THEN
          DUMMY(1:NSBOX_TAL) = EIPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 EIPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EIPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPPHPL) THEN
          DUMMY(1:NSBOX_TAL) = PPHPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 PPHPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPHPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          IF (NLSPCSCL_PHOT) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PPHPLI2(0:NPLS,0:NPHOT) => PPHPLI(:,ISTRA)
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JPHOT,NPLS)
              DUMMY(1:NSBOX_TAL) = PPHPL(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHPLI2(IPLS,JPHOT),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHPL(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#else
            DO JPHOT=1,NPHOTI
              IAD=EIRENE_INDIRECT_ADDRESS(IPLS,JPHOT,NPLS)
              DUMMY(1:NSBOX_TAL) = PPHPL(IAD,1:NSBOX_TAL)
              CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   PPHPLI(IPLS+JPHOT*(NPLS+1),ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
              PPHPL(IAD,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
            END DO
#endif
          END IF
        END IF

        IF (LEPHPL) THEN
          DUMMY(1:NSBOX_TAL) = EPHPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 EPHPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EPHPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LPPPL) THEN
          DUMMY(1:NSBOX_TAL) = PPPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 PPPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          PPPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

        IF (LEPPL) THEN
          DUMMY(1:NSBOX_TAL) = EPPL(IPLS,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 EPPLI(IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          EPPL(IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        END IF

cdr  next: vectorial tallies
        do ico=0,2
          kk=ico*npls
          IF (LMAPL_VEC) THEN
            DUMMY(1:NSBOX_TAL) = MAPL_VEC(KK+IPLS,1:NSBOX_TAL)
            CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 MAPLI_VEC(KK+IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
            MAPL_VEC(KK+IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF

          IF (LMMPL_VEC) THEN
            DUMMY(1:NSBOX_TAL) = MMPL_VEC(KK+IPLS,1:NSBOX_TAL)
            CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 MMPLI_VEC(KK+IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
            MMPL_VEC(KK+IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF

          IF (LMIPL_VEC) THEN
            DUMMY(1:NSBOX_TAL) = MIPL_VEC(KK+IPLS,1:NSBOX_TAL)
            CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 MIPLI_VEC(KK+IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
            MIPL_VEC(KK+IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF

          IF (LMPHPL_VEC) THEN
            DUMMY(1:NSBOX_TAL) = MPHPL_VEC(KK+IPLS,1:NSBOX_TAL)
            CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 MPHPLI_VEC(KK+IPLS,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
            MPHPL_VEC(KK+IPLS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF
        enddo

        DEALLOCATE(DUMMY)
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
          ALLOCATE(DUMMY(NRTAL))
          IF (IADVE(IADV).NE.2.AND.IADVE(IADV).NE.4) THEN
            DUMMY(1:NSBOX_TAL) = ADDV(IADV,1:NSBOX_TAL)
            CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   ADDVI(IADV,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
            ADDV(IADV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF

          IF (IADVE(IADV).EQ.2.OR.IADVE(IADV).EQ.4) THEN
            DUMMY(1:NSBOX_TAL) = ADDV(IADV,1:NSBOX_TAL)
            CALL EIRENE_INTVOL (DUMMY,1,1,NSBOX_TAL,ADDVI(IADV,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
            ADDV(IADV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF
          DEALLOCATE(DUMMY)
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
          ALLOCATE(DUMMY(NRTAL))
          IF (ICLVE(ICLV).NE.2.AND.ICLVE(ICLV).NE.4) THEN
            DUMMY(1:NSBOX_TAL) = COLV(ICLV,1:NSBOX_TAL)
            CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   COLVI(ICLV,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
            COLV(ICLV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF

          IF (ICLVE(ICLV).EQ.2.OR.ICLVE(ICLV).EQ.4) THEN
            DUMMY(1:NSBOX_TAL) = COLV(ICLV,1:NSBOX_TAL)
            CALL EIRENE_INTVOL (DUMMY,1,1,NSBOX_TAL,COLVI(ICLV,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
            COLV(ICLV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF
          DEALLOCATE(DUMMY)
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
          ALLOCATE(DUMMY(NRTAL))
          IF (ISNVE(ISNV).NE.2.AND.ISNVE(ISNV).NE.4) THEN
            DUMMY(1:NSBOX_TAL) = SNAPV(ISNV,1:NSBOX_TAL)
            CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                   SNAPVI(ISNV,ISTRA),
     .                   NR1TAL,NP2TAL,NT3TAL,NBMLT)
            SNAPV(ISNV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF

          IF (ISNVE(ISNV).EQ.2.OR.ISNVE(ISNV).EQ.4) THEN
            DUMMY(1:NSBOX_TAL) = SNAPV(ISNV,1:NSBOX_TAL)
            CALL EIRENE_INTVOL (DUMMY,1,1,NSBOX_TAL,SNAPVI(ISNV,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
            SNAPV(ISNV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          END IF
          DEALLOCATE(DUMMY)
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
          ALLOCATE(DUMMY(NRTAL))
          DUMMY(1:NSBOX_TAL) = COPV(ICPV,1:NSBOX_TAL)
          CALL EIRENE_INTTAL (DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 COPVI(ICPV,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          COPV(ICPV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          DEALLOCATE(DUMMY)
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
          ALLOCATE(DUMMY(NRTAL))
          DUMMY(1:NSBOX_TAL) = BGKV(IBGV,1:NSBOX_TAL)
          CALL EIRENE_INTTAL(DUMMY,VOLTAL,1,1,NSBOX_TAL,
     .                 BGKVI(IBGV,ISTRA),
     .                 NR1TAL,NP2TAL,NT3TAL,NBMLT)
          BGKV(IBGV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          DEALLOCATE(DUMMY)
  459   CONTINUE
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
      END IF

C  wait for the tasks above
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP TASKWAIT
#endif

      RETURN
      END SUBROUTINE EIRENE_INTEGRATE_TALLIES
