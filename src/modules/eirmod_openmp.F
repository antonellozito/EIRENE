!     HJL Container for openmp persistent variables and openMP specific routines

      MODULE EIRMOD_OPENMP

      USE EIRMOD_COMXS
      USE EIRMOD_REFLEC
      USE EIRMOD_STATIS
      USE EIRMOD_CLAST
      USE EIRMOD_CFPLK, ONLY: FNUIAR
!HJL ADDED FOR ROUTINE MOVE FROM EIRMOD_MCARLO
      USE EIRMOD_COMSPL
      USE EIRMOD_COMSOU
      USE EIRMOD_COMPRT
      USE EIRMOD_CSDVI
      USE EIRMOD_CGRID
      USE EIRMOD_CGEOM, ONLY: VOLTAL
      USE EIRMOD_CUPD
      USE EIRMOD_PARMMOD
      USE EIRMOD_PRECISION
      USE EIRMOD_CESTIM, ONLY: threadScoredV, threadScoredS, NADDV,
     .                         NADDW,
     .                         threadEstimV, threadEstimS, ESTIMV,
     .  ESTIMS, scoredCells, scoredCell, numScoredCells,
     .  numScoredTotal, scoredCellsKnown,
     .  scoredSurfs, scoredSurf, numScoredSurfs,
     .                         EIRENE_ALLOC_CESTIM_THREAD
#ifdef USE_EXT_OPENMP
      USE EIRMOD_SPUTER, ONLY: ETH,Q,M2M1,ES,ETF
#endif

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
      USE OMP_LIB               !IGNORE
#endif

      IMPLICIT NONE

      PRIVATE

      PUBLIC :: EIRENE_INIT_OPENMP, EIRENE_PREPARE_OPENMP,
     .          EIRENE_DEALLOCATE_OPENMP,
     .          EIRENE_REDUCE_TALLIES_OPENMP,
     .          EIRENE_CLEAR_TALLIES_OPENMP, EIRENE_SET_SCORED_CELLS,
     .          EIRENE_SCALE_ESTIMS_OPENMP,
     .          EIRENE_ROW_SUMS_START, EIRENE_SUM_ROWS,
     .          EIRENE_AVERAGE_CELL, EIRENE_ROW_SUMS_END,
     .          EIRENE_INTTAL_ROW, EIRENE_INTVOL_ROW,
     .          EIRENE_OMP_TIMER_START, EIRENE_OMP_TIMER_COUNT,
     .          EIRENE_OMP_TIMER_STOP, EIRENE_OMP_TIMER_REPORT,
     .          EIRENE_OMP_TIMER_LAP,
     .          EIRENE_FIRST_TOUCH_BEGIN, EIRENE_FIRST_TOUCH_END

      INTEGER, PUBLIC, SAVE, TARGET :: EIRENE_ITHREAD, EIRENE_NTHREADS
C  private-tally memory message: first call only (shared)
      LOGICAL, SAVE :: tallyMsgFirst = .TRUE.
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
C  Ordered first touch. Without native thread-local storage (gfortran on
C  macOS) every THREADPRIVATE variable of a thread is a small heap
C  object, allocated when the thread first uses it. Threads that start
C  together get their objects mixed in the same cache lines, and their
C  writes then slow each other down. The per-thread setup and the first
C  history of each thread run one thread after the other (lock
C  touchLock), so that the objects of each thread are allocated next to
C  each other.
      INTEGER(KIND=OMP_LOCK_KIND), SAVE :: touchLock
      LOGICAL, SAVE :: touchLockInit = .FALSE.
      LOGICAL, SAVE :: firstTouch = .TRUE.
!$OMP THREADPRIVATE(firstTouch)
#endif
      LOGICAL, PUBLIC, SAVE :: LGEXIT

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP THREADPRIVATE(EIRENE_ITHREAD,EIRENE_NTHREADS)
!$OMP THREADPRIVATE(LGEXIT)
#endif

C  EIRENE_INTEGRATE_TALLIES: integral (rowInt) of every row of ESTIMV,
C  the part of it from the standard mesh (rowIntMesh), the rows asked for
C  (rowDone), volume of the mesh; rows summed together
      REAL(DP), ALLOCATABLE, SAVE :: rowInt(:), rowIntMesh(:)
      LOGICAL, ALLOCATABLE, SAVE :: rowDone(:)
      REAL(DP), SAVE :: volMesh = 0._DP
      INTEGER, PARAMETER, PUBLIC :: rowBlock = 32
C  cells or surfaces searched together (EIRENE_SET_SCORED_CELLS)
      INTEGER, PARAMETER :: findBlock = 64

C  Private-tally scheme: shared table of every thread's tally storage,
C  used to sum the thread copies after each stratum.
C  Entry 0 is the master's ESTIMV/ESTIMS (the arrays used for output).
      TYPE :: ei_tally_ref_t
        REAL(DP), POINTER :: V(:,:) => NULL()
        REAL(DP), POINTER :: S(:,:) => NULL()
C  cells / surfaces of this copy that hold anything but zero
        LOGICAL, POINTER :: scoredV(:) => NULL()
        LOGICAL, POINTER :: scoredS(:) => NULL()
      END TYPE ei_tally_ref_t
      TYPE(ei_tally_ref_t), ALLOCATABLE, SAVE :: tallyRef(:)

C  Per-thread timing of the particle loop (diagnostics, one line per
C  stratum). Second index = thread; first index pads to 64 bytes.
      REAL(DP), ALLOCATABLE, SAVE :: loopTime(:,:)
      INTEGER, ALLOCATABLE, SAVE :: loopCount(:,:)
      REAL(DP), SAVE :: reduceTime = 0._DP

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     ym shared variables used as buffer to initialize private pointer variables
c     ym copyin does not work for allocatable pointer arrrays

#ifdef USE_EXT_OPENMP
      INTEGER :: BISTRA
      INTEGER, TARGET, ALLOCATABLE :: BISDVI(:)
      INTEGER, TARGET, ALLOCATABLE :: BIPSTD(:),BICMSPL(:)
      REAL(DP), TARGET, ALLOCATABLE :: BRPST(:),BRCMSPL(:),
     ,                                 BXSTOR(:,:),BXSTORV(:)
      LOGICAL, TARGET, ALLOCATABLE :: BLCMSOU(:,:)
      REAL(DP), DIMENSION(28,0:11) :: BETH,BQ,BM2M1,BETF
      REAL(DP), DIMENSION(12,12) :: BZIDED,BZIDE
      REAL(DP), DIMENSION(0:12) :: BZENGY,BZRANGE,BZR,BE0AV
      REAL(DP), DIMENSION(0:11) :: BQUOTR,BQUOTE
      REAL(DP), DIMENSION(12) :: BZDE,BZDEL
      REAL(DP), DIMENSION(28) :: BES
#endif

      CONTAINS

!     Initialisation routine that calls allocate and array copy routines
!     The preprocessor directives differentiate between the parallel region
!     being created in eirmod_mcarlo and being created by an external coupled code.
!
!     There is also a parallel region in eirene_main that allows for compilation
!     of the standalone code while using the EXT_OPENMP flag, this is not seen
!     by a coupled code as it is before the coupling ENTRY point

      SUBROUTINE EIRENE_INIT_OPENMP

#if ( !defined(USE_EXT_OPENMP) && defined(USE_OPENMP) )
      IF (.NOT.touchLockInit) THEN
        CALL OMP_INIT_LOCK(touchLock)
        touchLockInit = .TRUE.
      END IF
!$OMP PARALLEL DEFAULT(SHARED)
#endif

#ifdef USE_OPENMP
      EIRENE_ITHREAD  = OMP_GET_THREAD_NUM()
      EIRENE_NTHREADS = OMP_GET_NUM_THREADS()
#else
      EIRENE_ITHREAD  = 0
      EIRENE_NTHREADS = 1
#endif
!HJL Needed to avoid circular dependency with comprt
      NTHREAD = EIRENE_NTHREADS
      LGEXIT = .FALSE.

#if ( !defined(USE_EXT_OPENMP) && defined(USE_OPENMP) )
!$OMP END PARALLEL
#endif

      RETURN
      END SUBROUTINE EIRENE_INIT_OPENMP

      SUBROUTINE EIRENE_PREPARE_OPENMP

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP BARRIER
#endif

#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP MASTER
      write(iunout,*)"Compiled with OpenMP - NTHREADS =",EIRENE_NTHREADS
!$OMP END MASTER
#elif ( !defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      write(iunout,*)"Compiled without OpenMP support"
#endif

      CALL EIRENE_CHECK_STDEV()

#if ( !defined(USE_EXT_OPENMP) && defined(USE_OPENMP) )
!$OMP PARALLEL DEFAULT(SHARED)
#endif

#if ( defined(USE_EXT_OPENMP) && !defined(USE_OPENMP) )
      IF(EIRENE_ITHREAD==0) THEN
        CALL EIRENE_INIT_BUFFERS_OPENMP()
      ELSE
#endif
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
        CALL EIRENE_CHECK_TEAM_OPENMP('EIRENE_PREPARE_OPENMP')
        CALL OMP_SET_LOCK(touchLock)
        CALL EIRENE_ALLOCATE_OPENMP()
        CALL OMP_UNSET_LOCK(touchLock)
#endif
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && !defined(EIRENE_SHARED_TALLIES) )
        CALL EIRENE_SETUP_PRIVATE_TALLIES()
#endif
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP SINGLE
        IF (ALLOCATED(loopTime)) DEALLOCATE(loopTime, loopCount)
        ALLOCATE(loopTime(8,0:EIRENE_NTHREADS-1))
        ALLOCATE(loopCount(16,0:EIRENE_NTHREADS-1))
        loopTime = 0._DP
        loopCount = 0
!$OMP END SINGLE
#endif
#if ( defined(USE_EXT_OPENMP) && !defined(USE_OPENMP) )
      ENDIF

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP BARRIER
#endif

      IF(EIRENE_ITHREAD>0) THEN
        CALL EIRENE_COPY_BUFFERS_OPENMP()
      ENDIF

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP BARRIER
#endif

      IF(EIRENE_ITHREAD==0) THEN
        CALL EIRENE_DEALLOCATE_BUFFERS_OPENMP()
      ENDIF
#elif ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP END PARALLEL
#endif

      RETURN
      END SUBROUTINE EIRENE_PREPARE_OPENMP

#ifdef USE_OPENMP
!!! Allocate THREAD_PRIVATE arrays for non master threads
      SUBROUTINE EIRENE_ALLOCATE_OPENMP

      IF(EIRENE_ITHREAD==0) RETURN

      IF(ALLOCATED(ISDVI)) RETURN

      ALLOCATE (ISDVI(MSDVI))
      ALLOCATE (LCMSOU(14,NSTRA))
      ALLOCATE (TIMINT(NRADS))
      ALLOCATE (TIMPOL(N1STS,N2NDPLGS))
      ALLOCATE (NTIM(NRADS))
      ALLOCATE (IIMPOL(N1STS,N2NDPLGS))
      ALLOCATE (IIMINT(NRADS))

      ALLOCATE (RPST(NPARTC))
      ALLOCATE (IPSTD(MPARTC+1))
      ALLOCATE (RCMSPL(NCMSPL))
      ALLOCATE (ICMSPL(MCMSPL))

      ALLOCATE (ALPD(N2ND))
      ALLOCATE (BLPD(N3RD))
      ALLOCATE (CLPD(N2ND+N3RD))

      ALLOCATE (JUPC(N2ND))
      ALLOCATE (KUPC(N3RD))
      ALLOCATE (NUPC(N2ND+N3RD))
      ALLOCATE (NCOUNP(N2ND+N3RD))
      ALLOCATE (NCOUNT(N2ND+N3RD))
      ALLOCATE (LUPC(N2ND))
      ALLOCATE (MUPC(N2ND))

!!      ALLOCATE (RCGRID(NCGRD))

      ALLOCATE (EREDUC(NSPZ,0:NLIMPS))
      ALLOCATE (FREDUC(NSPZ,0:NLIMPS))
      ALLOCATE (IREDUC(NSPZ,0:NLIMPS))
      ALLOCATE (ZIDED(12,12))
      ALLOCATE (ZRANGE(0:12))
      ALLOCATE (ZIDE(12,12))
      ALLOCATE (ZENGY(0:12))
      ALLOCATE (QUOTE(0:11))
      ALLOCATE (QUOTR(0:11))
      ALLOCATE (E0AV(0:12))
      ALLOCATE (ZR(0:12))
      ALLOCATE (ZDEL(12))
      ALLOCATE (ZDE(12))

      AllOCATE (IIND(NRTAL))
      ALLOCATE (XSTOR(MSTOR1,MSTOR2))
      ALLOCATE (XSTORV(NSTORV))

c     ym arrays from eirmod_clast - these are not pointers
      ALLOCATE (XCMEAN(NRCX))
      ALLOCATE (SGCVMX(NRCX))
      ALLOCATE (XEMEAN(NREL))
      ALLOCATE (SGEVMX(NREL))
      ALLOCATE (XPMEAN(NRPI))
      ALLOCATE (SGPVMX(NRPI))

      ALLOCATE (NCMEAN(NRCX))
      ALLOCATE (IFLRCX(NRCX))
      ALLOCATE (NEMEAN(NREL))
      ALLOCATE (IFLREL(NREL))
      ALLOCATE (NPMEAN(NRPI))
      ALLOCATE (IFLRPI(NRPI))

c     ym test iter
      ALLOCATE (RSPLST(NPARTC,MAXLEVEL))
      ALLOCATE (ISPLST(MPARTC,MAXLEVEL))

      RSPLST = 0._DP
      ISPLST = 0

c     ym make sure the clast variables do not take exotic values
      call eirene_init_clast

      ALLOCATE (FNUIAR(NPLS))
      FNUIAR = 0._DP

      NCLMT  => ISDVI(8)
      NCLMTS => ISDVI(9)
      NWLMT  => ISDVI(10)
      NWLMTS => ISDVI(11)
      ICLMT  => ISDVI(12+2*NSD+2*NSDW+NCV+NRTAL :
     .     11+2*NSD+2*NSDW+NCV+2*NRTAL)
      IMETCL => ISDVI(12+2*NSD+2*NSDW+NCV :
     .     11+2*NSD+2*NSDW+NCV+NRTAL)
      IMETWL => ISDVI(12+2*NSD+2*NSDW+NCV+2*NRTAL :
     .     11+2*NSD+2*NSDW+NCV+2*NRTAL+NLIMPS)
      IWLMT  => ISDVI(12+2*NSD+2*NSDW+NCV+2*NRTAL+NLIMPS : MSDVI)

!cym      ISPZ   => IPSTD( 9)
!HJL      NT3RD  => ICGRID( 8)

      NLRAY  => LCMSOU(14,:)

      RPSTT  => RPST

      X0     => RPST( 1)
      Y0     => RPST( 2)
      Z0     => RPST( 3)
      VEL    => RPST( 4)
      VELX   => RPST( 5)
      VELY   => RPST( 6)
      VELZ   => RPST( 7)
      E0     => RPST( 8)
      WEIGHT => RPST( 9)
      TIME   => RPST(10)
      PHI    => RPST(11)
      XGENER => RPST(12)

      IPST   => IPSTD(2:MPARTC+1)
      IPSTT  => IPSTD(1:MPARTT)

      NPANU  => IPSTD(1)
      IPOLG  => IPSTD(2)
      IPERID => IPSTD(3)
      NCELL  => IPSTD(4)
      ITIME  => IPSTD(5)
      IFPATH => IPSTD(6)
      IUPDTE => IPSTD(7)
      !HJL Put this back
      ISTRA  => IPSTD(8)
      ISPZ   => IPSTD(9)
      MRSURF => IPSTD(10)
      MPSURF => IPSTD(11)
      MTSURF => IPSTD(12)
      MASURF => IPSTD(13)
      MSURF  => IPSTD(14)

      MSURFG => IPSTD(15)
      WMINV  => RCMSPL(1)
      WMINS  => RCMSPL(2)
      WMINC  => RCMSPL(3)
      WMINL  => RCMSPL(4)
      SPLPAR => RCMSPL(5)
      RNUMB  => RCMSPL(6:5+ N1ST+N2ND+N3RD+NLIM)
      PRMSPL => RCMSPL(6+   N1ST+N2ND+N3RD+NLIM : NCMSPL)

      MAXLEV => ICMSPL(1)
      NLEVEL => ICMSPL(2)
      MAXRAD => ICMSPL(3)
      MAXPOL => ICMSPL(4)
      MAXTOR => ICMSPL(5)
      MAXADD => ICMSPL(6)

      NODES  => ICMSPL(7:6+ MAXLEVEL)
      NSSPL  => ICMSPL(7  + MAXLEVEL:MCMSPL)

      SIGVCX => XSTOR(:,1)
      SIGVPI => XSTOR(:,2)
      SIGVEI => XSTOR(:,3)
      SIGVEL => XSTOR(:,4)
      SIGVPH => XSTOR(:,22)

      ESIGCX => XSTOR(:,5:6)
      ESIGPI => XSTOR(:,7:11)
      ESIGEI => XSTOR(:,12:16)
      ESIGEL => XSTOR(:,17:18)
      ESIGPH => XSTOR(:,23:24)

      VSIGCX => XSTOR(:,19)
      VSIGPI => XSTOR(:,20)
      VSIGEL => XSTOR(:,21)

      SIGCXT  => XSTORV(1)
      SIGPIT  => XSTORV(2)
      SIGEIT  => XSTORV(3)
      SIGELT  => XSTORV(4)
      SIGPHT  => XSTORV(5)
      SIGTOT  => XSTORV(6)
      SIGBGK  => XSTORV(7)
      ZMFPI   => XSTORV(8)

      RETURN
      END SUBROUTINE EIRENE_ALLOCATE_OPENMP
#endif

!!! Deallocate THREADPRIVATE arrays
      SUBROUTINE EIRENE_DEALLOCATE_OPENMP

      IF(EIRENE_ITHREAD == 0 ) RETURN

      DEALLOCATE (ISDVI)
      DEALLOCATE (TIMINT)
      DEALLOCATE (TIMPOL)
      DEALLOCATE (NTIM)
      DEALLOCATE (IIMPOL)
      DEALLOCATE (IIMINT)

      DEALLOCATE (RPST)
      DEALLOCATE (IPSTD)
      DEALLOCATE (RCMSPL)
      DEALLOCATE (ICMSPL)

      DEALLOCATE (ALPD)
      DEALLOCATE (BLPD)
      DEALLOCATE (CLPD)

      DEALLOCATE (JUPC)
      DEALLOCATE (KUPC)
      DEALLOCATE (LUPC)
      DEALLOCATE (MUPC)
      DEALLOCATE (NUPC)
      DEALLOCATE (NCOUNP)
      DEALLOCATE (NCOUNT)

      DEALLOCATE (EREDUC)
      DEALLOCATE (FREDUC)
      DEALLOCATE (IREDUC)
      DEALLOCATE (ZRANGE)
      DEALLOCATE (ZIDED)
      DEALLOCATE (ZENGY)
      DEALLOCATE (QUOTE)
      DEALLOCATE (QUOTR)
      DEALLOCATE (ZIDE)
      DEALLOCATE (ZDEL)
      DEALLOCATE (E0AV)
      DEALLOCATE (ZDE)
      DEALLOCATE (ZR)

      DEALLOCATE (XSTOR)
      DEALLOCATE (XSTORV)
      DEALLOCATE (LCMSOU)

      DEALLOCATE (IIND)

      DEALLOCATE (XCMEAN)
      DEALLOCATE (SGCVMX)
      DEALLOCATE (XEMEAN)
      DEALLOCATE (SGEVMX)
      DEALLOCATE (XPMEAN)
      DEALLOCATE (SGPVMX)

      DEALLOCATE (NCMEAN)
      DEALLOCATE (IFLRCX)
      DEALLOCATE (NEMEAN)
      DEALLOCATE (IFLREL)
      DEALLOCATE (NPMEAN)
      DEALLOCATE (IFLRPI)

      DEALLOCATE (FNUIAR)

      DEALLOCATE (RSPLST)
      DEALLOCATE (ISPLST)

      RETURN
      END SUBROUTINE EIRENE_DEALLOCATE_OPENMP

#ifdef USE_EXT_OPENMP
!!! Allocate shared arrays and copy in the data from master
      SUBROUTINE EIRENE_INIT_BUFFERS_OPENMP
      IMPLICIT NONE

      ALLOCATE (BISDVI(MSDVI))
      BISDVI=ISDVI
      ALLOCATE (BIPSTD(MPARTC+1))
      BIPSTD=IPSTD
      ALLOCATE (BRPST(NPARTC))
      BRPST=RPST
      ALLOCATE (BRCMSPL(NCMSPL))
      BRCMSPL=RCMSPL
      ALLOCATE (BICMSPL(MCMSPL))
      BICMSPL=ICMSPL
      ALLOCATE (BLCMSOU(14,NSTRA))
      BLCMSOU=LCMSOU
      ALLOCATE (BXSTOR(MSTOR1,MSTOR2))
      BXSTOR=XSTOR
      ALLOCATE (BXSTORV(NSTORV))
      BXSTORV=XSTORV
      BZRANGE=ZRANGE
      BQUOTR=QUOTR
      BQUOTE=QUOTE
      BZIDED=ZIDED
      BZENGY=ZENGY
      BZIDE=ZIDE
      BZDEL=ZDEL
      BE0AV=E0AV
      BZDE=ZDE
      BZR=ZR
      ! New for complete threading
      BISTRA=ISTRA
      BETH=ETH
      BQ=Q
      BM2M1=M2M1
      BETF=ETF
      BES=ES

      RETURN
      END SUBROUTINE EIRENE_INIT_BUFFERS_OPENMP


!!! Copy the shared buffers into the thread private arrays
      SUBROUTINE EIRENE_COPY_BUFFERS_OPENMP
      IMPLICIT NONE

      ISDVI=BISDVI
      IPSTD=BIPSTD
      RPST=BRPST
      RCMSPL=BRCMSPL
      ICMSPL=BICMSPL
      LCMSOU=BLCMSOU
      XSTOR=BXSTOR
      XSTORV=BXSTORV
      ZRANGE=BZRANGE
      QUOTR=BQUOTR
      QUOTE=BQUOTE
      ZIDED=BZIDED
      ZENGY=BZENGY
      ZIDE=BZIDE
      ZDEL=BZDEL
      E0AV=BE0AV
      ZDE=BZDE
      ZR=BZR
!      RCGRID=BRCGRID
!     New for complete threading
      ISTRA=BISTRA
      ETH=BETH
      Q=BQ
      M2M1=BM2M1
      ETF=BETF
      ES=BES

      RETURN
      END SUBROUTINE EIRENE_COPY_BUFFERS_OPENMP


!!! Allocate shared arrays and copy in the data from master
      SUBROUTINE EIRENE_DEALLOCATE_BUFFERS_OPENMP
      IMPLICIT NONE

      DEALLOCATE(BISDVI)
      DEALLOCATE(BIPSTD)
      DEALLOCATE(BRPST)
      DEALLOCATE(BRCMSPL)
      DEALLOCATE(BICMSPL)
      DEALLOCATE(BLCMSOU)
      DEALLOCATE(BXSTOR)
      DEALLOCATE(BXSTORV)

      RETURN
      END SUBROUTINE EIRENE_DEALLOCATE_BUFFERS_OPENMP
#endif


!!! The tally copies are indexed 0:EIRENE_NTHREADS-1
!!! (EIRENE_INIT_OPENMP) and the thread-private tally pointers are kept
!!! from one parallel region to the next: every region that scores or
!!! reduces must have exactly EIRENE_NTHREADS threads.
      SUBROUTINE EIRENE_CHECK_TEAM_OPENMP(CALLER)
      CHARACTER(LEN=*), INTENT(IN) :: CALLER
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      EXTERNAL :: EIRENE_EXIT_OWN
      IF (OMP_GET_NUM_THREADS() /= EIRENE_NTHREADS) THEN
        WRITE (IUNOUT,*) CALLER,': team of ',OMP_GET_NUM_THREADS(),
     .    ' threads, EIRENE_NTHREADS = ',EIRENE_NTHREADS
        CALL EIRENE_EXIT_OWN(1)
      END IF
#endif
      RETURN
      END SUBROUTINE EIRENE_CHECK_TEAM_OPENMP

!!! Private-tally scheme (internal parallel region only).
!!! Every thread other than the master gets its own copy of the volume
!!! and surface tally arrays; all tally pointers of that thread point
!!! there.
!!! Must be called by all threads of the parallel region.
      SUBROUTINE EIRENE_SETUP_PRIVATE_TALLIES
      INTEGER :: IT
      EXTERNAL :: EIRENE_EXIT_OWN

!$OMP SINGLE
      IF (ALLOCATED(tallyRef)) THEN
        IF (SIZE(tallyRef) /= EIRENE_NTHREADS) DEALLOCATE(tallyRef)
      END IF
      IF (.NOT.ALLOCATED(tallyRef))
     .  ALLOCATE(tallyRef(0:EIRENE_NTHREADS-1))
      DO IT=0,EIRENE_NTHREADS-1
        NULLIFY(tallyRef(IT)%V, tallyRef(IT)%S)
        IF (ASSOCIATED(tallyRef(IT)%scoredV))
     .    DEALLOCATE(tallyRef(IT)%scoredV)
        IF (ASSOCIATED(tallyRef(IT)%scoredS))
     .    DEALLOCATE(tallyRef(IT)%scoredS)
      END DO
!$OMP END SINGLE

#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      CALL OMP_SET_LOCK(touchLock)
#endif
      IF (EIRENE_ITHREAD > 0) THEN
        CALL EIRENE_ALLOC_CESTIM_THREAD()
C  safety net: a worker must never score into the master's arrays
        IF (ASSOCIATED(threadEstimV, ESTIMV)
     .    .OR. ASSOCIATED(threadEstimS, ESTIMS)) THEN
          WRITE (IUNOUT,*) 'EIRENE_SETUP_PRIVATE_TALLIES: thread ',
     .                EIRENE_ITHREAD,' shares master tally storage'
          CALL EIRENE_EXIT_OWN(1)
        END IF
        tallyRef(EIRENE_ITHREAD)%V => threadEstimV
        tallyRef(EIRENE_ITHREAD)%S => threadEstimS
        ALLOCATE(tallyRef(EIRENE_ITHREAD)%scoredV(SIZE(threadEstimV,2)))
        ALLOCATE(tallyRef(EIRENE_ITHREAD)%scoredS(SIZE(threadEstimS,2)))
        tallyRef(EIRENE_ITHREAD)%scoredV = .TRUE.
        threadScoredV => tallyRef(EIRENE_ITHREAD)%scoredV
        tallyRef(EIRENE_ITHREAD)%scoredS = .TRUE.
        threadScoredS => tallyRef(EIRENE_ITHREAD)%scoredS
C  per-history species markers (thread-private)
        IF (ALLOCATED(LMETSP)) THEN
          IF (SIZE(LMETSP) /= NSPZTOT) DEALLOCATE(LMETSP)
        END IF
        IF (ALLOCATED(LMETSPW)) THEN
          IF (SIZE(LMETSPW) /= NSPZTOTW) DEALLOCATE(LMETSPW)
        END IF
        IF (.NOT.ALLOCATED(LMETSP)) ALLOCATE(LMETSP(NSPZTOT))
        IF (.NOT.ALLOCATED(LMETSPW)) ALLOCATE(LMETSPW(NSPZTOTW))
        LMETSP  = .FALSE.
        LMETSPW = .FALSE.
      ELSE
        tallyRef(0)%V => ESTIMV
        tallyRef(0)%S => ESTIMS
C  the master marks as well: list of scored cells (scoredCells)
        ALLOCATE(tallyRef(0)%scoredV(SIZE(ESTIMV,2)))
        tallyRef(0)%scoredV = .TRUE.
        threadScoredV => tallyRef(0)%scoredV
        ALLOCATE(tallyRef(0)%scoredS(SIZE(ESTIMS,2)))
        tallyRef(0)%scoredS = .TRUE.
        threadScoredS => tallyRef(0)%scoredS
      END IF
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      CALL OMP_UNSET_LOCK(touchLock)
#endif

!$OMP BARRIER
!$OMP MASTER
      IF (tallyMsgFirst) THEN
        WRITE(iunout,'(A,I4,A,F10.1,A,F10.1,A)')
     .    ' OpenMP: private tallies, ',EIRENE_NTHREADS-1,
     .    ' extra copies of ',
     .    REAL(SIZE(ESTIMV)+SIZE(ESTIMS),DP)*8._DP/1.D6,
     .    ' MB each, ',REAL(EIRENE_NTHREADS-1,DP)*
     .    REAL(SIZE(ESTIMV)+SIZE(ESTIMS),DP)*8._DP/1.D6,' MB in all'
        tallyMsgFirst = .FALSE.
      END IF
!$OMP END MASTER

      RETURN
      END SUBROUTINE EIRENE_SETUP_PRIVATE_TALLIES

!!! Sum the per-thread tally copies into the master's ESTIMV/ESTIMS.
!!! Must be called by all threads, inside the parallel region, after the
!!! particle loop of a stratum and before the master post-processes it.
!!! Thread copies are not zeroed here: EIRENE_CLEAR_STRATUM does that
!!! at the start of the next stratum.
      SUBROUTINE EIRENE_REDUCE_TALLIES_OPENMP
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && !defined(EIRENE_SHARED_TALLIES) )
      INTEGER :: I, J, IT, N1, N2
      REAL(DP), POINTER :: P0(:,:), PT(:,:)

      REAL(DP) :: reduceStart

      CALL EIRENE_CHECK_TEAM_OPENMP('EIRENE_REDUCE_TALLIES_OPENMP')
      IF (EIRENE_NTHREADS <= 1) RETURN

C  Only the cells and surfaces in which a thread has scored are summed
C  below, and cleared before the next stratum. They are marked by the
C  scoring routines (threadScoredV, EIRENE_MARK_SURFACE); the tallies
C  that the user routines score (ADDV, COLV, SNAPV, ADDS, ALGS) are
C  searched.
      IF (EIRENE_ITHREAD > 0) THEN
        PT => tallyRef(EIRENE_ITHREAD)%V
        N1 = NADDV(NTALA)+1
        N2 = NADDV(NTALM)
        CALL EIRENE_FIND_SCORED(PT(N1:N2,:),
     .                          tallyRef(EIRENE_ITHREAD)%scoredV)
        PT => tallyRef(EIRENE_ITHREAD)%S
        N1 = NADDW(82)+1
        N2 = NADDW(84)
        CALL EIRENE_FIND_SCORED(PT(N1:N2,:),
     .                          tallyRef(EIRENE_ITHREAD)%scoredS)
      ELSE
        N1 = NADDV(NTALA)+1
        N2 = NADDV(NTALM)
        CALL EIRENE_FIND_SCORED(ESTIMV(N1:N2,:),tallyRef(0)%scoredV)
        N1 = NADDW(82)+1
        N2 = NADDW(84)
        CALL EIRENE_FIND_SCORED(ESTIMS(N1:N2,:),tallyRef(0)%scoredS)
      END IF

!$OMP BARRIER
!$OMP MASTER
      reduceStart = OMP_GET_WTIME()
!$OMP END MASTER
C  volume tallies, split over cells
      P0 => tallyRef(0)%V
      N1 = SIZE(P0,1)
      N2 = SIZE(P0,2)
!$OMP DO SCHEDULE(STATIC,32)
      DO J=1,N2
        scoredCell(J) = tallyRef(0)%scoredV(J)
        DO IT=1,EIRENE_NTHREADS-1
          IF (.NOT.tallyRef(IT)%scoredV(J)) CYCLE
          scoredCell(J) = .TRUE.
          PT => tallyRef(IT)%V
          DO I=1,N1
            P0(I,J)=P0(I,J)+PT(I,J)
          END DO
        END DO
      END DO
!$OMP END DO NOWAIT
C  surface tallies, split over surfaces
      P0 => tallyRef(0)%S
      N1 = SIZE(P0,1)
      N2 = SIZE(P0,2)
!$OMP DO SCHEDULE(STATIC,32)
      DO J=1,N2
        scoredSurf(J) = tallyRef(0)%scoredS(J)
        DO IT=1,EIRENE_NTHREADS-1
          IF (.NOT.tallyRef(IT)%scoredS(J)) CYCLE
          scoredSurf(J) = .TRUE.
          PT => tallyRef(IT)%S
          DO I=1,N1
            P0(I,J)=P0(I,J)+PT(I,J)
          END DO
        END DO
      END DO
!$OMP END DO
!$OMP MASTER
      reduceTime = OMP_GET_WTIME() - reduceStart
!$OMP END MASTER
#endif
      RETURN
      END SUBROUTINE EIRENE_REDUCE_TALLIES_OPENMP

      SUBROUTINE EIRENE_FIND_SCORED(P,L)
C  L(J) set to .TRUE. if any element of P(:,J) is not zero
      REAL(DP), INTENT(IN) :: P(:,:)
      LOGICAL, INTENT(INOUT) :: L(:)
      INTEGER, PARAMETER :: NBLOCK = 256
      INTEGER :: I, J, K, N, N1
      N1 = SIZE(P,1)
      DO J=1,SIZE(P,2)
        IF (L(J)) CYCLE
        DO K=1,N1,NBLOCK
          N = 0
          DO I=K,MIN(K+NBLOCK-1,N1)
            IF (P(I,J) /= 0._DP) N = N+1
          END DO
          IF (N > 0) THEN
            L(J) = .TRUE.
            EXIT
          END IF
        END DO
      END DO
      RETURN
      END SUBROUTINE EIRENE_FIND_SCORED

      SUBROUTINE EIRENE_CLEAR_TALLIES_OPENMP
C  clear the tallies before a stratum (called by every thread): each
C  thread its own copy where it has scored, all threads together the
C  global tallies (distributed as in EIRENE_REDUCE_TALLIES_OPENMP)
C  (only the scored cells, where they are known: scoredCells)
      INTEGER :: J, N1, N2
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && !defined(EIRENE_SHARED_TALLIES) )
      INTEGER :: K
      REAL(DP), POINTER :: PT(:,:)
      LOGICAL, POINTER :: L(:)
#endif

      N1 = NADDV(NTALA)+1
      N2 = NADDV(NTALR+1)
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && !defined(EIRENE_SHARED_TALLIES) )
      IF (EIRENE_NTHREADS > 1) THEN
        IF (EIRENE_ITHREAD > 0) THEN
          PT => tallyRef(EIRENE_ITHREAD)%V
          L => tallyRef(EIRENE_ITHREAD)%scoredV
          DO J=1,SIZE(PT,2)
            IF (L(J)) PT(:,J) = 0._DP
          END DO
          L = .FALSE.
          PT => tallyRef(EIRENE_ITHREAD)%S
          L => tallyRef(EIRENE_ITHREAD)%scoredS
          DO J=1,SIZE(PT,2)
            IF (L(J)) PT(:,J) = 0._DP
          END DO
          L = .FALSE.
        ELSE
          tallyRef(0)%scoredV = .FALSE.
          tallyRef(0)%scoredS = .FALSE.
        END IF
        IF (scoredCellsKnown) THEN
!$OMP DO SCHEDULE(STATIC)
          DO K=1,numScoredTotal
            ESTIMV(:,scoredCells(K)) = 0._DP
          END DO
!$OMP END DO NOWAIT
!$OMP DO SCHEDULE(STATIC,32)
          DO J=1,SIZE(ESTIMV,2)
            IF (.NOT.scoredCell(J)) ESTIMV(N1:N2,J) = 0._DP
          END DO
!$OMP END DO NOWAIT
        ELSE
!$OMP DO SCHEDULE(STATIC,32)
          DO J=1,SIZE(ESTIMV,2)
            ESTIMV(:,J) = 0._DP
          END DO
!$OMP END DO NOWAIT
        END IF
!$OMP DO SCHEDULE(STATIC,32)
        DO J=1,SIZE(ESTIMS,2)
          CALL EIRENE_CLEAR_SURFACE(J)
        END DO
!$OMP END DO
!$OMP MASTER
        scoredCellsKnown = .FALSE.
!$OMP END MASTER
        RETURN
      END IF
#endif
      IF (scoredCellsKnown) THEN
        DO J=1,SIZE(ESTIMV,2)
          IF (scoredCell(J)) THEN
            ESTIMV(:,J) = 0._DP
          ELSE
            ESTIMV(N1:N2,J) = 0._DP
          END IF
        END DO
        DO J=1,SIZE(ESTIMS,2)
          CALL EIRENE_CLEAR_SURFACE(J)
        END DO
        scoredCellsKnown = .FALSE.
        RETURN
      END IF
      threadEstimV = 0._DP
      threadEstimS = 0._DP
      RETURN
      END SUBROUTINE EIRENE_CLEAR_TALLIES_OPENMP

      SUBROUTINE EIRENE_CLEAR_SURFACE(J)
C  clear the surface tallies of surface J, see
C  EIRENE_CLEAR_TALLIES_OPENMP
      INTEGER, INTENT(IN) :: J
      IF (scoredSurf(J) .OR. .NOT.scoredCellsKnown) THEN
        ESTIMS(:,J) = 0._DP
      ELSE
        ESTIMS(NADDW(82)+1:NADDW(84),J) = 0._DP
      END IF
      RETURN
      END SUBROUTINE EIRENE_CLEAR_SURFACE

      SUBROUTINE EIRENE_FIND_SCORED_CELLS(J1)
C  sets scoredCell for the cells J1 to J1+findBlock-1. The array
C  sections are formed here: in the body of a task ifort shares them
C  among the threads
      INTEGER, INTENT(IN) :: J1
      INTEGER :: J2
      J2 = MIN(J1+findBlock-1,NRTAL)
      CALL EIRENE_FIND_SCORED(ESTIMV(:,J1:J2),scoredCell(J1:J2))
      RETURN
      END SUBROUTINE EIRENE_FIND_SCORED_CELLS

      SUBROUTINE EIRENE_FIND_SCORED_SURFS(J1)
C  the same for scoredSurf
      INTEGER, INTENT(IN) :: J1
      INTEGER :: J2
      J2 = MIN(J1+findBlock-1,NLMPGS)
      CALL EIRENE_FIND_SCORED(ESTIMS(:,J1:J2),scoredSurf(J1:J2))
      RETURN
      END SUBROUTINE EIRENE_FIND_SCORED_SURFS

      SUBROUTINE EIRENE_SET_SCORED_CELLS(useMarks,allCells)
C  lists of the cells and surfaces in which the present stratum has
C  scored, see EIRMOD_CESTIM. Called by the master, after the scores of all threads
C  (and of all processes) have been summed on ESTIMV
C  useMarks: the marks of the threads are complete (not if the scores of
C            other processes have been added)
C  allCells: take all cells
      LOGICAL, INTENT(IN) :: useMarks, allCells
      INTEGER :: J
      LOGICAL :: takeAll

C  EIRENE_INTTAL fills cell NR1TAL of a one-dimensional mesh, but many
C  further cells of other meshes: all cells then
      takeAll = allCells .OR. NR1TAL < 2 .OR. NP2TAL > 1 .OR.
     .          NT3TAL > 1 .OR. NBMLT > 1
#if ( defined(USE_EXT_OPENMP) || defined(EIRENE_SHARED_TALLIES) )
      takeAll = .TRUE.
#endif
      IF (takeAll) THEN
        scoredCell = .TRUE.
        scoredSurf = .TRUE.
      ELSE
        IF (.NOT.useMarks .OR. EIRENE_NTHREADS == 1) THEN
          scoredCell = .FALSE.
          scoredSurf = .FALSE.
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) NUM_TASKS(128)
#endif
          DO J=1,NRTAL,findBlock
            CALL EIRENE_FIND_SCORED_CELLS(J)
          END DO
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) NUM_TASKS(128)
#endif
          DO J=1,NLMPGS,findBlock
            CALL EIRENE_FIND_SCORED_SURFS(J)
          END DO
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
        END IF
        scoredCell(NR1TAL) = .TRUE.
      END IF

      numScoredCells = 0
      numScoredTotal = 0
      DO J=1,NRTAL
        IF (.NOT.scoredCell(J)) CYCLE
        numScoredTotal = numScoredTotal+1
        scoredCells(numScoredTotal) = J
        IF (J <= NSBOX_TAL) numScoredCells = numScoredTotal
      END DO
      numScoredSurfs = 0
      DO J=1,NLMPGS
        IF (.NOT.scoredSurf(J)) CYCLE
        numScoredSurfs = numScoredSurfs+1
        scoredSurfs(numScoredSurfs) = J
      END DO
      scoredCellsKnown = .NOT.takeAll
      RETURN
      END SUBROUTINE EIRENE_SET_SCORED_CELLS


      SUBROUTINE EIRENE_ROW_SUMS_START
C  prepares the integrals of the rows (EIRENE_INTEGRATE_TALLIES)
      INTEGER :: J
      ALLOCATE (rowInt(NVOLTL), rowIntMesh(NVOLTL), rowDone(NVOLTL))
      rowDone = .FALSE.
      volMesh = 1.D-60
      DO J=1,NR1TAL-1
        volMesh = volMesh+VOLTAL(J)
      END DO
      RETURN
      END SUBROUTINE EIRENE_ROW_SUMS_START


      SUBROUTINE EIRENE_ROW_SUMS_END
      DEALLOCATE (rowInt, rowIntMesh, rowDone)
      RETURN
      END SUBROUTINE EIRENE_ROW_SUMS_END


      SUBROUTINE EIRENE_SUM_ROWS(I1)
C  integrals of the rows I1 to I1+rowBlock-1, cells in ascending order
      INTEGER, INTENT(IN) :: I1
      REAL(DP) :: S(rowBlock)
      INTEGER :: I, I2, J, K, N
      I2 = MIN(I1+rowBlock-1,NVOLTL)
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


      SUBROUTINE EIRENE_AVERAGE_CELL(K)
C  what EIRENE_INTTAL does to the cells of a mesh with one index, for
C  all rows asked for: poloidal and toroidal average of the scored cell K,
C  average over the mesh in cell NR1TAL
      INTEGER, INTENT(IN) :: K
      REAL(DP) :: VOLJ
      INTEGER :: I, J
      J = scoredCells(K)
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
      EXTERNAL :: EIRENE_INTTAL
      IF (scoredCellsKnown) THEN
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
      EXTERNAL :: EIRENE_INTVOL
      DUMMY(1:NSBOX_TAL) = ESTIMV(IROW,1:NSBOX_TAL)
      CALL EIRENE_INTVOL (DUMMY,1,1,NSBOX_TAL,YINT,
     .                    NR1TAL,NP2TAL,NT3TAL,NBMLT)
      ESTIMV(IROW,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
      RETURN
      END SUBROUTINE EIRENE_INTVOL_ROW

      SUBROUTINE EIRENE_SCALE_ESTIMS_OPENMP(FAC)
C  ESTIMS times FAC (only the scored surfaces: scoredSurfs); tasks,
C  which the other threads may run
      REAL(DP), INTENT(IN) :: FAC
      INTEGER :: J, JS
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKLOOP DEFAULT(SHARED) NUM_TASKS(128) PRIVATE(J)
#endif
      DO JS=1,numScoredSurfs
        J = scoredSurfs(JS)
        ESTIMS(:,J) = ESTIMS(:,J)*FAC
      END DO
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif
      RETURN
      END SUBROUTINE EIRENE_SCALE_ESTIMS_OPENMP


!!! Ordered first touch (see touchLock): the first history of each
!!! thread runs while no other thread runs its first history.
      SUBROUTINE EIRENE_FIRST_TOUCH_BEGIN
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      IF (firstTouch) CALL OMP_SET_LOCK(touchLock)
#endif
      RETURN
      END SUBROUTINE EIRENE_FIRST_TOUCH_BEGIN

      SUBROUTINE EIRENE_FIRST_TOUCH_END
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      IF (firstTouch) THEN
        firstTouch = .FALSE.
        CALL OMP_UNSET_LOCK(touchLock)
      END IF
#endif
      RETURN
      END SUBROUTINE EIRENE_FIRST_TOUCH_END

!!! Particle-loop timing per thread (diagnostics).
!!! START: all threads, just before the particle loop.
      SUBROUTINE EIRENE_OMP_TIMER_START
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      loopTime(1,EIRENE_ITHREAD) = OMP_GET_WTIME()
      loopTime(2,EIRENE_ITHREAD) = 0._DP
      loopCount(1,EIRENE_ITHREAD) = 0
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_START

!!! COUNT: once per history, inside the particle loop.
      SUBROUTINE EIRENE_OMP_TIMER_COUNT
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      loopCount(1,EIRENE_ITHREAD) = loopCount(1,EIRENE_ITHREAD) + 1
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_COUNT

!!! LAP: end of every history (terminal statement of the particle loop).
      SUBROUTINE EIRENE_OMP_TIMER_LAP
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      loopTime(3,EIRENE_ITHREAD) = OMP_GET_WTIME()
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_LAP

!!! STOP: all threads, after the worksharing loop.
!!! Busy time = end of the thread's last history - loop start; this
!!! excludes any synchronisation inside the OpenMP runtime at loop end.
      SUBROUTINE EIRENE_OMP_TIMER_STOP
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      IF (loopCount(1,EIRENE_ITHREAD) > 0) THEN
        loopTime(2,EIRENE_ITHREAD) = loopTime(3,EIRENE_ITHREAD)
     .                           - loopTime(1,EIRENE_ITHREAD)
      ELSE
        loopTime(2,EIRENE_ITHREAD) = 0._DP
      END IF
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_STOP

!!! REPORT: master only, after the loop and the tally reduction.
      SUBROUTINE EIRENE_OMP_TIMER_REPORT(ISTRA,perThread)
      USE EIRMOD_NETCDF_OUTPUT, ONLY: ncAsk, NCT_THREAD,
     .                                EIRENE_NCOUT_ROW
      INTEGER, INTENT(IN) :: ISTRA
      LOGICAL, INTENT(IN) :: perThread
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      INTEGER :: IT
      REAL(DP) :: minTime, maxTime, avgTime
      minTime = MINVAL(loopTime(2,:))
      maxTime = MAXVAL(loopTime(2,:))
      avgTime = SUM(loopTime(2,:))/REAL(EIRENE_NTHREADS,DP)
      WRITE (iunout,'(A,I4,A,3F10.3,A,F8.3,A,F8.4)')
     .  ' OMPTIME stratum',ISTRA,' busy min/avg/max [s]',
     .  minTime,avgTime,maxTime,
     .  '  imbalance max/avg',maxTime/MAX(avgTime,1.D-30),
     .  '  reduce [s]',reduceTime
      IF (perThread) THEN
        WRITE (iunout,'(A,I4,A,64(1X,F8.3))')
     .    ' OMPTIME stratum',ISTRA,' busy per thread [s]',
     .    (loopTime(2,IT),IT=0,EIRENE_NTHREADS-1)
        WRITE (iunout,'(A,I4,A,64(1X,I8))')
     .    ' OMPTIME stratum',ISTRA,' particles/thread   ',
     .    (loopCount(1,IT),IT=0,EIRENE_NTHREADS-1)
      END IF
      IF (ncAsk%TRCTIM) THEN
        DO IT = 0, EIRENE_NTHREADS-1
          CALL EIRENE_NCOUT_ROW(NCT_THREAD,
     .      [REAL([ISTRA,IT],DP),loopTime(2,IT),
     .       REAL(loopCount(1,IT),DP),reduceTime])
        END DO
      END IF
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_REPORT

      SUBROUTINE EIRENE_CHECK_STDEV
      IMPLICIT NONE

CHJL At present the standard deviation calculations are incorrect when using
CHJL OpenMP threads and anyway result in the code crashing, this routine turns
CHJL off standard deviation calculations
C  (with the private tallies they would need per-thread variance arrays
C  and STATS1 applied to each thread's threadEstimV/threadEstimS before
C  the reduction)

      IF(EIRENE_NTHREADS>1) THEN
        IF(NSIGI>0) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP MASTER
#endif
          write(iunout,*)"***************WARNING*******************"
          write(iunout,*)"The standard deviation calculations have"
          write(iunout,*)"not been implemented for OpenMP threads."
          write(iunout,*)"Standard deviation calculations have been"
          write(iunout,*)"turned off."
          write(iunout,*)"INPUT FILE:",NSIGI,NSIGVI,NSIGSI,NSIGCI
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END MASTER
!$OMP BARRIER
#endif
          NSIGVI=0
          NSIGSI=0
          NSIGCI=0
          NSIGI_SPC=0
          NSIGI=0
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP MASTER
#endif
          write(iunout,*)"NOW:",NSIGI,NSIGVI,NSIGSI,NSIGCI
          write(iunout,*)"***************WARNING*******************"
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END MASTER
#endif
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE EIRENE_CHECK_STDEV

      END MODULE EIRMOD_OPENMP
