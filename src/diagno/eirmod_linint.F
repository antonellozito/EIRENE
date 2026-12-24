      MODULE EIRMOD_LININT
cdr  Nov. 21:
cdr  remove helium line specific routines, because line emissivities are
cdr  now generalized to any element, which has been assigned an emission profile in block 4
      USE EIRMOD_PRECISION
      USE EIRMOD_LEARC1, ONLY: EIRENE_LEARC1
      USE EIRMOD_SIGLINE, ONLY: EIRENE_SIGLINE
      USE EIRMOD_TIMEA, ONLY: EIRENE_TIMEA1
      USE EIRMOD_ADDCOL, ONLY: EIRENE_ADDCOL
      USE EIRMOD_STDCOL, ONLY: EIRENE_STDCOL
      USE EIRMOD_PLT2D, ONLY: EIRENE_CHCTRC
      use eirmod_timer
      use eirmod_timep

      IMPLICIT NONE
      PRIVATE

      PUBLIC :: EIRENE_LININT, EIRENE_LININT2, EIRENE_LININT_REINIT

      REAL(DP), SAVE, ALLOCATABLE :: AA(:),XNTG(:),VPLOT(:,:)
      REAL(DP), SAVE, ALLOCATABLE :: ARGST(:,:)

      CONTAINS

cmg Sep 21  :  added SIGEIR option (NCHTAL(ICHORI)=13) to write out line-
C              integrated neutral parameters to output file, plasma parameter
C              set by NSPSPZ(ICHORI)
cmg Sep 21  :  added SIGPLA option (NCHTAL(ICHORI)=12) to write out line-
C              integrated plasma parameters to output file, plasma parameter
C              set by NSPSPZ(ICHORI)
cmg Aug 21  :  added SIGLOS option (NCHTAL(ICHORI)=11) to write out
cmg            segments and total line integral into output file
cdr  Jan 18  :  additional parameter ICHORI in calls to SIHGA
cdr             added: MX_compo
cdr  Oct 17  :
cdr  from W.Zholobenko: add         He emission lines, new options NCHTAL=5
cdr                     analogous to H emission lines,             NCHTAL=2
cdr  Oct 17  :  W.Z. : periodicity: iliin ge 4: added for LOS
cdr  July 17 :  separate TRCSIG (read in block 11, dignostic output for debugging)
cdr             from PRSPEC,PLSPEC (read in block 12, print plot results from diagno module)
c
c    July 17 :  distinguish flags for output with spectral resolution from
c               output with spatial resolution along LOS.
c               Made ARGST allocatable, conditional on PRARGL,PLARGL
cdr             plargl only, if prargl. To be done in input.f
CDR             ditto: made allocatable AA, XNTG, VPLOT
CDR  DE-ALLOCATE added: subroutine linint2, also: linint_reinit (still empty)
!pb  22.03.07:  LEVGEO=6 --> LEVGEO=10
C
C
C*DK LININT
      SUBROUTINE EIRENE_LININT
     .  (IFIRST,ICHORI,C1,C2,ICHRD,IPVOT,NBC2,NAC2,PEN,
     .                   PSIG,TIMAX,ISP,NSPI,JEN,NCHNI)
C
C  THE LINE INTEGRATION IS CARRIED OUT ALONG A STRAIGHT LINE, STARTING
C  FROM P1 AND ENDING AT P2.
C
C  P1 IS FOUND AS FOLLOWS: CONSIDER THE STRAIGHT LINE C2+T*(C1-C2).
C  THE POINTS C1 ("PIVOT") AND C2 ("CHORD") ARE INPUT (INPUT BLOCK 12).
C  THE NEAREST INTERSECTION OF THIS LINE  WITH A NON-TRANSPARENT SURFACE
C  IS P1. IN ORDER TO FIND THIS P1, C2 MUST BE INSIDE THE COMPUTATIONAL
C  VOLUME (STANDARD OR ADDITIONAL MESH REGION)
C
C  P2 IS FOUND BY INTEGRATING THE TALLY FROM P1, IN THE DIRECTION
C  (C2-C1), IE. OPPOSITE TO THE DIRECTION USED ABOVE,
C  UNTIL THE NEXT INTERSECTION WITH ANY NON-TRANSPARENT
C  SURFACE (P2) IS FOUND.
c
c  ifirst=0: first call for one particular LOS
c  ifirst=1: same LOS as previous LOS, but different (energy, wavelength) parameter PEN
cdr
c  ifirst<0: unclear ?? something related to nltrj, storing trajectories/chords ??
c
C
      USE EIRMOD_PRECISION
      USE EIRMOD_PARMMOD
      USE EIRMOD_COMUSR
      USE EIRMOD_CESTIM
      USE EIRMOD_CADGEO
      USE EIRMOD_CCONA
      USE EIRMOD_CLOGAU
      USE EIRMOD_CPLOT
      USE EIRMOD_CUPD
      USE EIRMOD_COMSIG
      USE EIRMOD_CGRID
      USE EIRMOD_CGEOM
      USE EIRMOD_CZT1
      USE EIRMOD_NETCDF_OUTPUT, ONLY: ncAsk, EIRENE_NCOUT_CHORD
      USE EIRMOD_CTRCEI
      USE EIRMOD_CTETRA
      USE EIRMOD_COMPRT
      USE EIRMOD_CLGIN
      USE EIRMOD_COMXS
      USE EIRMOD_CSPEI
      USE EIRMOD_CTRIG
      USE EIRMOD_CTEXT
      USE EIRMOD_CPLMSK

      USE EIRMOD_TPTAB, ONLY: EIRENE_TPTAB_SET
      IMPLICIT NONE

      INTEGER, INTENT(IN) :: IFIRST,ICHORI, ICHRD,IPVOT,NBC2,NAC2,ISP,
     .                       NSPI, JEN, NCHNI
      REAL(DP), INTENT(IN) :: C1(3),C2(3),PEN
      REAL(DP), INTENT(IN OUT) :: PSIG(0:)
      REAL(DP), INTENT(IN OUT) :: TIMAX
      INTEGER :: IPLOTS, IERR
      REAL(DP) :: XMI,XMA
      REAL(DP) :: X0S, PHIS, Y0S, VELXS, VELYS, VELZS, Z0S, ZD1, YD1,
     .          TRACKS, ZDS, XD0, YD0, ZD0, X22, PHI22, XLI, YLI, ZLI,
     .          ZTST, SG, XPIV, X11, PHI11, ZPIV, YPIV, WINK, XD1,
     .          PPMA
      INTEGER :: NBCKAS, NBOCKS, MRSRFS, MPSRFS, MTSRFS, NPCLLS, NACLLS,
     .           MSURFS, NTCLLS, J, JJJ, IPOLGS, IPERID_2,
     .           EIRENE_LEARCA, NLE, NLI, ISTS, NRCLLS, EIRENE_LEARC2,
     .           IPERID_1,
     .           I, IM, NCELC, NCH, ND, IRET
      EXTERNAL :: EIRENE_LEARCA, EIRENE_LEARC2
      TYPE(CELL_INFO), POINTER :: NEW_CELL
C   ARRAYS FOR PLOTTING, AND RESOLUTION ALONG LINE OF SIGHT

      REAL(DP), ALLOCATABLE :: YPLOT(:,:),
     .                         YMN2(:), YMX2(:),
     .                         YMNLG2(:), YMXLG2(:)
      INTEGER, ALLOCATABLE :: IR1(:), IR2(:), IRS(:)
      LOGICAL, ALLOCATABLE :: LPLOT2(:), LSDVI(:)

      LOGICAL :: TRCSAV, LCNDEXP, L_SAME, LARGST
      CHARACTER(72) :: TXHEAD, TXTALL(NCHENI)
      CHARACTER(24) :: TXUNIT(NCHENI), TXSPEC(NCHENI)

      INTERFACE
        SUBROUTINE EIRENE_SIGCX(IFIRST,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
          USE EIRMOD_PRECISION
          INTEGER, INTENT(IN) :: IFIRST, JJJ
          REAL(DP), INTENT(IN) :: ZDS, PEN
          REAL(DP), INTENT(IN OUT) :: TIMAX
          REAL(DP), INTENT(IN OUT) :: PSIG(0:)
          REAL(DP), INTENT(IN OUT) :: ARGST(0:,:)
        END SUBROUTINE EIRENE_SIGCX
        SUBROUTINE EIRENE_SIGRAD(IFIRST,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
          USE EIRMOD_PRECISION
          INTEGER, INTENT(IN) :: IFIRST, JJJ
          REAL(DP), INTENT(IN) :: ZDS, PEN
          REAL(DP), INTENT(IN OUT) :: TIMAX
          REAL(DP), INTENT(IN OUT) :: PSIG(0:)
          REAL(DP), INTENT(IN OUT) :: ARGST(0:,:)
        END SUBROUTINE EIRENE_SIGRAD
        SUBROUTINE EIRENE_SIGTST(IFIRST,JJJ,ZDS,DUMMY1,PSIG,
     .                           DUMMY2,ARGST)
          USE EIRMOD_PRECISION
          INTEGER, INTENT(IN) :: IFIRST, JJJ
          REAL(DP), INTENT(IN) :: ZDS, DUMMY1, DUMMY2
          REAL(DP), INTENT(IN OUT) :: PSIG(0:), ARGST(0:,:)
        END SUBROUTINE EIRENE_SIGTST
        SUBROUTINE EIRENE_SIGUSR(IFIRST,JJJ,ZDS,DUMMY1,PSIG,
     .             DUMMY2,ARGST,XD0,YD0,ZD0,XD1,YD1,ZD1)
          USE EIRMOD_PRECISION
          USE EIRMOD_PARMMOD
          INTEGER, INTENT(IN) :: IFIRST, JJJ
          REAL(DP), INTENT(INOUT) ::
     .              PSIG(0:NSPZ+10),ARGST(0:NSPZ+10,NRAD)
          REAL(DP), INTENT(IN) ::
     .              ZDS,DUMMY1,DUMMY2,XD0,YD0,ZD0,XD1,YD1,ZD1
        END SUBROUTINE EIRENE_SIGUSR

CMG 27Aug21 Adapt sigtst.f to write out line integrals for ICHORI
C           sight lines for an assumed flat-field domain,
C           output via linit.f as for sigha.f
        SUBROUTINE EIRENE_SIGLOS(INIT,JJJ,ZDS,DUM1,PSIG,DUM2,ARGST)
          USE EIRMOD_PRECISION
          USE EIRMOD_PARMMOD
          INTEGER, INTENT(IN) :: INIT, JJJ
          REAL(DP), INTENT(IN) :: ZDS,DUM1,DUM2
          REAL(DP), INTENT(IN OUT) :: PSIG(0:)
          REAL(DP), INTENT(IN OUT) :: ARGST(0:,:)
        END SUBROUTINE EIRENE_SIGLOS

CMG 27Aug21 Adapt siglos.f to write out line integrals for ICHORI
C           sight lines for background, output as in sigha.f
        SUBROUTINE EIRENE_SIGPLA(INIT,JJJ,ZDS,DUM1,PSIG,DUM2,ARGST)
          USE EIRMOD_PRECISION
          USE EIRMOD_PARMMOD
          INTEGER, INTENT(IN) :: INIT, JJJ
          REAL(DP), INTENT(IN) :: ZDS,DUM1,DUM2
          REAL(DP), INTENT(IN OUT) :: PSIG(0:)
          REAL(DP), INTENT(IN OUT) :: ARGST(0:,:)
        END SUBROUTINE EIRENE_SIGPLA

CMG 3Sep21 Adapt sigpla.f to write out line integrals for ICHORI
C          sight lines for EIRENE, output as in sigha.f
        SUBROUTINE EIRENE_SIGEIR(INIT,JJJ,ZDS,DUM1,PSIG,DUM2,ARGST)
          USE EIRMOD_PRECISION
          USE EIRMOD_PARMMOD
          INTEGER, INTENT(IN) :: INIT, JJJ
          REAL(DP), INTENT(IN) :: ZDS,DUM1,DUM2
          REAL(DP), INTENT(IN OUT) :: PSIG(0:)
          REAL(DP), INTENT(IN OUT) :: ARGST(0:,:)
        END SUBROUTINE EIRENE_SIGEIR

      END INTERFACE

      EXTERNAL :: EIRENE_FZRTRI, EIRENE_PLTTLY,
     .            EIRENE_TIMET, EIRENE_TORCOL,
     .            EIRENE_LEER, EIRENE_MASAGE, EIRENE_MASJ1,
     .            EIRENE_MASR3, EIRENE_EXIT_OWN

      SAVE

C  pointer table of the thread-private variables (EIRMOD_TPTAB): the
C  line integration runs track routines that use it, also outside the
C  strata loop
      CALL EIRENE_TPTAB_SET()
      NLTRC=(TRCSIG.OR.ncAsk%TRCSIG).AND.IFIRST.EQ.0.AND.TRCHST
      NPANU=0
      SCOS=1.
      IPOLG=1
C
C  COMPUTE LINE-INTEGRATED SIGNAL FOR A GIVEN LOS
C
      IF (IFIRST.GT.0) GOTO 100

!  ALLOCATE ARGST
      IF (.NOT.ALLOCATED(ARGST)) THEN
        IF (PRARGL.OR.PLARGL) THEN
cdr  PRARGL/PLARGL: ENABLE STORING, PRINTING AND/OR PLOTTING OF PROFILES ALONG LINES-OF-SIGHT
cdr
          ND = SIZE(PSIG)-1
          ALLOCATE (ARGST(0:ND,NRAD))
          ALLOCATE (AA(NRAD))
          ALLOCATE (VPLOT(NRAD,1))
          ALLOCATE (XNTG(NRAD))
        ELSE
          ALLOCATE (ARGST(0:1,1))
          ALLOCATE (AA(1))
          ALLOCATE (VPLOT(1,1))
          ALLOCATE (XNTG(1))
        END IF
      END IF
      LARGST = SIZE(ARGST,2) >= NSBOX

c.......................................................................
cdr  some plot stuff for spatially resolved LOS,
cdr  ...still to be moved to separate routine
cdr  into folders: plotting, plot_dummy...

      IF (PLARGL) THEN
        IF (.NOT.ALLOCATED(YPLOT)) THEN
          NCH = 1
          IF (ANY(NCHTAL(1:NCHORI) == 1)) NCH=IABS(NCHENI)
          ALLOCATE (YPLOT(NRAD,NCH))
          ALLOCATE (YMN2(NCH))
          ALLOCATE (YMX2(NCH))
          ALLOCATE (YMNLG2(NCH))
          ALLOCATE (YMXLG2(NCH))
          ALLOCATE (IR1(NCH))
          ALLOCATE (IR2(NCH))
          ALLOCATE (IRS(NCH))
          ALLOCATE (LPLOT2(NCH))
          ALLOCATE (LSDVI(NCH))
        END IF
        YPLOT = 0._DP
        YMN2 = 1.E30_DP
        YMX2 = -1.E30_DP
        YMNLG2 = 1.E30_DP
        YMXLG2 = -1.E30_DP
        LPLOT2 = .FALSE.
        LSDVI = .FALSE.
        IR1 = 0
        IR2 = 0
        IRS = 0
        IPLOTS = 0
        L_SAME = .FALSE.
        XMA = 0._DP
C
C  NULLPUNKT AUF DEM PAPIER

        X0PL=10.
        Y0PL=3.
C  ACHSENLAENGEN
        LENX=25.
        LENY=20.
C  ACHSENUNTERTEILUNG VORGEGEBEN?
C  NEIN!
        STPSZX=0.
        STPSZY=0.
        INTNRX=0
        INTNRY=0
C  ACHSE LOGARITHMISCH?
        LOGX=.FALSE.
C     LOGY VIA INPUT
C  LOG. ACHSE MIN
        MINLY=0
C  LOG. ACHSE MAX
C     MAXLY WERDEN BERECHNET IN ANPSGL
C  ZEICHNE NETZLINIEN EIN
        GRIDX=.TRUE.
        GRIDY=.TRUE.
C  MACHE GRADE GRENZEN, X-ACHSE (Y ACHSE, NUR WENN TALZMI=TALZMA=666.)
        FITX=.TRUE.
      END IF

cdr  preparatory plot stuff done
c..................................................................
C
C  FIND STARTING POINT FOR LINE INTEGRATION:
C
C  INTERSECTION POINT OF LINE OF SIGHT WITH
C  NEAREST NON-TRANSPARENT STANDARD MESH SURFACE OR NON-TRANSPARENT
C  ADDITIONAL SURFACE,
C  STARTING FROM C2, SEARCHING IN THE DIRECTION C1-C2
C
      IF (NLTRA) THEN   ! NLTRA=.TRUE.
                        ! => discrete toroidal approximation is used.
C  IF ICHRD=0:
C  C2(1) R COORDINATES IN THE TORUS SYSTEM (INCL. R0A!)
C  C2(2) Z COORDINATES (REFERRED TO AS Y-COORDINATE IN EIRENE)
C  C2(3) ARE TOROIDAL ANGLES IN DEGREES
C  ELSE
C  C2 IS A VECTOR GIVEN IN THE LOCAL TOROIDAL CELL IPERID=ICHRD
C
C  IPVOT, C1 SAME AS FOR ICHRD AND C2
C
C  STARTING POINT C2:
C
        IF (ICHRD.EQ.0) THEN
          X22  =C2(1)
          PHI22=C2(3)*PIA/180.D0
          IF (PHI22.LT.ZSURF(1).OR.PHI22.GT.ZSURF(NTTRA)) THEN
            CALL EIRENE_MASAGE
     .           ('ERROR IN LININT, WRONG INPUT FOR CHORDS')
            CALL EIRENE_EXIT_OWN(1)
          ENDIF
C  FIND TOROIDAL BLOCK NUMBER OF P2
          IPERID_2=EIRENE_LEARCA(PHI22,ZSURF,1,NTTRA,1,'LININT 1 ')
C  FIND LOCAL COORDINATES IN IPERID_2 FOR C2: X0,Z0
          CALL EIRENE_FZRTRI(X0,Z0,IPERID_2,X22,PHI22,IPERID_2)
          Y0=C2(2)
        ELSE
          WRITE (iunout,*) 'ERROR IN LININT, nltra'
          CALL EIRENE_EXIT_OWN(1)
        ENDIF
C
C  PIVOT POINT C1:
        IF (IPVOT.EQ.0) THEN
          X11=C1(1)
          PHI11=C1(3)*PIA/180.D0
          IF (PHI11.LT.ZSURF(1).OR.PHI11.GT.ZSURF(NTTRA)) THEN
            CALL EIRENE_MASAGE
     .          ('ERROR IN LININT, WRONG INPUT FOR CHORDS')
            CALL EIRENE_EXIT_OWN(1)
          ENDIF
C  FIND TOROIDAL BLOCK NUMBER OF P1
          IPERID_1=EIRENE_LEARCA(PHI11,ZSURF,1,NTTRA,1,'LININT 2 ')
C  FIND LOCAL COORDINATES IN IPERID_2 FOR C1: X0_2,Z0_2
          CALL EIRENE_FZRTRI(XPIV,ZPIV,IPERID_2,X11,PHI11,IPERID_1)
          YPIV=C1(2)
C
C  DIRECTION COSINUS OF CHORD, IN IPERID_2
          VELX=X0-XPIV
          VELY=Y0-YPIV
          VELZ=Z0-ZPIV
        ELSE
          WRITE (iunout,*) 'ERROR IN LININT, nltrz'
          CALL EIRENE_EXIT_OWN(1)
        ENDIF
C
      ELSEIF (NLTRZ) THEN   ! Default: NLTRZ = TRUE (cylindrical).
                            ! z-coordinate is straight (cm)
C
C  C1(1) AND C2(1) X COORDINATES (CM)
C  C1(2) AND C2(2) Y COORDINATES (CM)
C  C1(3) AND C2(3) Z COORDINATES (CM)
        X0=C2(1)
        Y0=C2(2)
        Z0=C2(3)
        VELX=C2(1)-C1(1)
        VELY=C2(2)-C1(2)
        VELZ=C2(3)-C1(3)
C
      ELSEIF (NLTRT) THEN   ! NLTRT=.TRUE.
                            ! => torus coordinates R,PHI,THETA.
                            ! Option not ready.
C
C  C1(1) AND C2(1) R COORDINATES IN CYLINDRICAL COORDINATES
C  C1(2) AND C2(2) Z COORDINATES IN CYLINDRICAL COORDINATES
C  C1(3) AND C2(3) ARE TOROIDAL ANGLES IN DEGREES
C
C  TO BE WRITTEN
        WRITE (iunout,*) 'ERROR IN LININT, nltrt'
        CALL EIRENE_EXIT_OWN(1)
      ENDIF
C
      VEL=SQRT(VELX*VELX+VELY*VELY+VELZ*VELZ)
      VELX=-VELX/VEL
      VELY=-VELY/VEL
      VELZ=-VELZ/VEL
      VEL=1.
C
      TIME=0.
C
      ITYP=0
      IPHOT=0
      ISPZ=0
      NPANU=0
C
C NEXT: FIND STARTING POINT FOR INTEGRATION, CELL NUMBERS
C       START SEARCH AT C2. CELL NUMBERS OF C2:
C
      NBLOCK=NBC2
      NACELL=NAC2
      NBLCKA=NSTRD*(NBLOCK-1)+NACELL
C
      NLSRFX=.FALSE.
      NLSRFY=.FALSE.
      NLSRFZ=.FALSE.
      MRSURF=0
      MPSURF=0
      MTSURF=0
      MASURF=0
      MSURF=0
      IPOLG=1
      ITIME=1
      IFPATH=1
      IUPDTE=1
      ICOL=0
C
      IF (NLTRA) THEN
        X01=X0+RMTOR
        PHI=PHI22
        IPERID=IPERID_2
      ELSEIF (NLTRZ) THEN
C  NOTHING TO BE DONE
      ELSEIF (NLTRT) THEN
C  to be written
      ENDIF
C
      NRCELL=0
      IF (NLRAD.AND.NACELL.EQ.0) THEN
          NRCELL=EIRENE_LEARC1 (X0,Y0,Z0,IPOLG,1,NR1STM,.FALSE.,
     .                          .FALSE.,0,'LININT      ')
      ENDIF
C
      NTCELL=1
      IF (NLTOR.AND.NACELL.EQ.0) THEN
        IF (NLTRZ) NTCELL=EIRENE_LEARCA(Z0,ZSURF,1,NT3RD,1,
     .                                  'LININT      ')
        IF (NLTRA) NTCELL=IPERID
      ENDIF
C
      NPCELL=1
      IF (NLPOL.AND.NACELL.EQ.0) THEN
        select case (LEVGEO)
        case (1)
          NPCELL=EIRENE_LEARCA(Y0,PSURF,1,NP2ND,1,'LININT')
        case (2)
          IF (NLCRC) THEN
            WINK=MOD(ATAN2(Y0,X0)+PI2A,PI2A)
            NPCELL=EIRENE_LEARCA(WINK,PSURF,1,NP2ND,1,'LININT')
          ELSE
            NPCELL=EIRENE_LEARC2(X0,Y0,NRCELL,NPANU,'LININT  ')
          ENDIF
        case (3)
          NPCELL=IPOLG
        case default
          WRITE (iunout,*) 'ERROR EXIT FROM DIAGNO. NLPOL ',LEVGEO
        end select
      ENDIF
C
      IF (ncAsk%TRCSIG.AND.IFIRST.EQ.0)
     .  CALL EIRENE_NCOUT_CHORD(ICHORI,1)
      IF (TRCSIG.AND.IFIRST.EQ.0) THEN
        TRCSAV=TRCHST
        TRCHST=.TRUE.
        NPANU=ICHORI
        ISPZ=0
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
        CALL EIRENE_LEER(2)
        WRITE (iunout,*) 'INIT. POINT C2 IN LININT: '
        CALL EIRENE_CHCTRC(X0,Y0,Z0,0,1)
        CALL EIRENE_LEER(1)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
        TRCHST=TRCSAV
      ENDIF
C
      IF (NLTRA) X01=X0+RMTOR
      X00=X0
      Y00=Y0
      Z00=Z0
      Z01=Z0
C  CLEAR WORK VARIABLES AND: CONTINUE FLIGHTS THROUGH TRANSPARENT
C                            SURFACES FROM THIS POINT
   14 CONTINUE
      NCELL=NRCELL+((NPCELL-1)+(NTCELL-1)*NP2T3)*NR1P2+NBLCKA
      NJUMP=0
      DO I=1,NIMINT
        IM=IIMINT(I)
        TIMINT(IM)=0._DP
        IIMINT(I)=0
      END DO
      NIMINT = 0
      TT=1.D30
      TL=1.D30
      TS=1.D30
      ZTST=1.D30
      ZT=0.0
C
      NCOU=1
      NUPC(1)=0
      NCOUNT(1)=1
      NCOUNP(1)=1
      ISRFCL=-1
C
C TL: DISTANCE TO NEXT ADDITIONAL SURFACE
      IF (NCELL.GT.0.AND.NCELL.LE.NOPTIM) THEN
        NLI=NLIMII(NCELL)
        NLE=NLIMIE(NCELL)
      ELSE
        NLI=1
        NLE=NLIMI
      ENDIF
      IF (NLI.LE.NLE) THEN
        CALL EIRENE_TIMEA1
     .  (MSURF,NCELL,NLI,NLE,NTCELL,IPERID,X0,Y0,Z0,TIME,
     .               VELX,VELY,VELZ,VEL,
     .               MASURF,XLI,YLI,ZLI,SG,TL,NLTRC,LCNDEXP)
C       NLPR.....
        ZDT1=TL
        ZTST=TL
        CLPD(1)=ZDT1
        IF (MASURF.NE.0) ISRFCL=1
      ENDIF
C
C  SCAN OVER SEGMENT
C
   21 CONTINUE
C
C  TS:   DISTANCE TO NEXT SURFACE OF STANDARD MESH
C  ZDT1: DISTANCE TRAVELLED IN CURRENT RADIAL CELL
C
      IF (ITIME.EQ.1) THEN
        IF (NLRAD) THEN
          CALL EIRENE_TIMER(TS)
C
          IF (TL.LT.TS.OR.TT.LT.TS) THEN
            MRSURF=0
            IPOLGN=0
C  COLLISION WITH ADDITIONAL SURFACE
            IF (TL.LE.TT) THEN
              ZDT1=TL-ZT
              TL=ZT+ZDT1
              ZTST=TL
              ISRFCL=1
C  COLLISION WITH TIME SURFACE
C           ELSEIF (TT.LT.TL) THEN
C             ZDT1=TT-ZT
C             TT=ZT+ZDT1
C             ZTST=TT
C             ISRFCL=2
            ENDIF
          ELSE
C  COLLISION WITH RADIAL SURFACE
            ISRFCL=0
            ZDT1=TS-ZT
            ZTST=TS
          ENDIF
        ENDIF
C
        NCOU=1
        NUPC(1)=0
        CLPD(1)=ZDT1
        NCOUNT(1)=1
        NCOUNP(1)=1
C
        IF (NLTOR.OR.NLTRA) THEN
          CALL EIRENE_TIMET (ZDT1)
          TS=ZT+ZDT1
          ZTST=TS
        ENDIF
C
        IF (NLPOL) THEN
          CALL EIRENE_TIMEP(ZDT1)
          TS=ZT+ZDT1
          ZTST=TS
        ENDIF
C
        IF (ZDT1.LE.0.) GOTO 990
      ENDIF
      IF (ZTST.GE.1.D30) GOTO 990
C
      IF (NLPOL) NPCELL=NCOUNP(NCOU)
      IF (NLTOR) NTCELL=NCOUNT(NCOU)
      ZT=ZTST
C
C  STOP TRACK ?
C
      IF (ISRFCL.EQ.1) then
         CALL EIRENE_ADDCOL (XLI,YLI,ZLI,SG,IRET)
         if (IRET .eq. 1) GOTO 14
         IF (IRET .EQ. 2) GOTO 38
      endif
C     IF (ISRFCL.EQ.2) CALL TIMCOL (...                          )
C     IF (ISRFCL.EQ.3) CALL EIRENE_TORCOL (               *14 )
      IF (ISRFCL.EQ.3) THEN
        CALL EIRENE_TORCOL (IRET)
        IF (IRET .eq. 1) GOTO 14
      END IF
C
C  NO, CONTINUE TRACK
C
C  NEXT CELL - CHECK FOR ESCAPE OR NON-DEFAULT ACTING STANDARD SURFACE
C
      select case (LEVGEO)
      case (:3)
C
        ISTS=INMP1I(MRSURF,IPCELL,ITCELL)
        IF (NLRAD.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCX)
          NLSRFX=.TRUE.
          MSURFG=NPCELL+(NTCELL-1)*NP2T3
          CALL EIRENE_STDCOL (ISTS,1,SG,IRET)
          if (IRET .eq. 1) GOTO 14
          IF (IRET .EQ. 2) GOTO 38
        ENDIF
        ISTS=INMP2I(IRCELL,MPSURF,ITCELL)
        IF (NLPOL.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCY)
          NLSRFY=.TRUE.
          MSURFG=NRCELL+(NTCELL-1)*NR1P2
          CALL EIRENE_STDCOL (ISTS,2,SG,IRET)
          if (IRET .eq. 1) GOTO 14
          IF (IRET .EQ. 2) GOTO 38
        ENDIF
        ISTS=INMP3I(IRCELL,IPCELL,MTSURF)
        IF (NLTOR.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCZ)
          NLSRFZ=.TRUE.
          MSURFG=NRCELL+(NPCELL-1)*NR1P2
          CALL EIRENE_STDCOL (ISTS,3,SG,IRET)
          if (IRET .eq. 1) GOTO 14
          IF (IRET .EQ. 2) GOTO 38
        ENDIF
C
      case (4)
        ISTS=ABS(INMTI(IPOLGN,MRSURF))
        IF (NLRAD.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCX)
          NLSRFX=.TRUE.
          MSURFG=INSPAT(IPOLGN,MRSURF)
          CALL EIRENE_STDCOL (ISTS,1,SG,IRET)
          if (IRET .eq. 1) GOTO 14
          IF (IRET .EQ. 2) GOTO 38
        ENDIF
C
      case (5)
        ISTS=ABS(INMTIT(IPOLGN,MRSURF))
        IF (NLRAD.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCX)
          IF (NRCELL == 0) SG = -1.D0
          NLSRFX=.TRUE.
C         MSURFG= ??
          CALL EIRENE_STDCOL (ISTS,1,SG,IRET)
          if (IRET .eq. 1) GOTO 14
          IF (IRET .EQ. 2) GOTO 38
        ENDIF
C
      case (10)
        ISTS=INMP1I(MRSURF,IPCELL,ITCELL)
        IF (NLRAD.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCX)
          NLSRFX=.TRUE.
          CALL EIRENE_STDCOL (ISTS,1,SG,IRET)
          if (IRET .eq. 1) GOTO 14
          IF (IRET .EQ. 2) GOTO 38
        ENDIF
      end select
C
      NRCELL=NRCELL+NINCX
      IF (NRCELL.GT.NR1STM.OR.NRCELL.LT.1) GOTO 991
      GOTO 21
C
   38 CONTINUE
      IF (ILIIN(MSURF).LE.0) GOTO 14
C     PERIODICITY (inspired by escape.f):
      IF (ILIIN(MSURF).GE.4) THEN
        IF (ncAsk%TRCSIG.AND.IFIRST.EQ.0)
     .    CALL EIRENE_NCOUT_CHORD(ICHORI,4)
        IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
          CALL EIRENE_CHCTRC(X0,Y0,Z0,0,11)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
        ENDIF
        GOTO 14
      ENDIF
C
C  STARTING POINT FOR INTEGRATION FOUND:  SURFACE MSURF
C
      VELX=-VELX
      VELY=-VELY
      VELZ=-VELZ
C
C  SAVE STARTING POINT FOR FURTHER LINE INTEGRALS ALONG SAME CHORD
C
      NRCLLS=NRCELL
      IPOLGS=IPOLG
      MRSRFS=MRSURF
      MPSRFS=MPSURF
      MTSRFS=MTSURF
      NPCLLS=NPCELL
      NTCLLS=NTCELL
      MSURFS=MSURF
      NACLLS=NACELL
      NBOCKS=NBLOCK
      NBCKAS=NBLCKA
      IF (NLTRA) PHIS=MOD(PHI-ATAN2(Z01,X01)+ATAN2(Z0,X0+RMTOR),PI2A)
      X0S=X0
      Y0S=Y0
      Z0S=Z0
      VELXS=VELX
      VELYS=VELY
      VELZS=VELZ
C
C  INTERSECTION POINT WITH NEAREST NON-TRANSPARENT SURFACE
C  HAS NOW BEEN CALCULATED
C  TAKE THIS AS STARTING POINT FOR LINE INTEGRATION
C  THE END POINT FOR LINE INTEGRATION WILL BE FOUND DURING INTEGRATION
C  LOOP, SEE STATEMENT 380 FF, BELOW
C
  100 CONTINUE
C
C  INITIALIZE *TIMER*,*TIMEP*,*TIMET*,*TIMEA* AND SIGNAL DATA
C
      MSURF=MSURFS
      IPOLG=IPOLGS
      MRSURF=MRSRFS
      MPSURF=MPSRFS
      MTSURF=MTSRFS
      NLSRFX=MRSURF.GT.0
      NLSRFY=MPSURF.GT.0
      NLSRFZ=MTSURF.GT.0
      NRCELL=NRCLLS
      NPCELL=NPCLLS
      NTCELL=NTCLLS
      NACELL=NACLLS
      NBLOCK=NBOCKS
      NBLCKA=NBCKAS
      X0=X0S
      Y0=Y0S
      Z0=Z0S
      VELX=VELXS
      VELY=VELYS
      VELZ=VELZS
      VEL=1.
      TIME=0.
      IF (NLTRA) PHI=PHIS
C
      IF (ncAsk%TRCSIG.AND.IFIRST.EQ.0)
     .  CALL EIRENE_NCOUT_CHORD(ICHORI,2)
      IF (TRCSIG.AND.IFIRST.EQ.0) THEN
        TRCSAV=TRCHST
        TRCHST=.TRUE.
        NPANU=ICHORI
        ISPZ=0
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
        CALL EIRENE_LEER(2)
        WRITE (iunout,*) 'SIGNAL: STARTING POINT ON CHORD'
        CALL EIRENE_CHCTRC(X0,Y0,Z0,16,8)
        CALL EIRENE_LEER(1)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
        TRCHST=TRCSAV
      ENDIF
C
C  INITIALISE LINE INTEGRATION
C
      JJJ=1
      XNTG(1)=0.
      TRACKS=0.
      IF (IFIRST >= 0) THEN
        IF (NCHTAL(ICHORI).EQ.1) THEN
          CALL EIRENE_SIGCX (0,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
        ELSEIF (NCHTAL(ICHORI).EQ.2) THEN !dr now valid for all species,
                                          !   for which we have
                                          !   an emissivity
          CALL EIRENE_SIGLINE (0,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST,ICHORI)
        ELSEIF (NCHTAL(ICHORI).EQ.3) THEN
          CALL EIRENE_SIGRAD(0,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
cdr     ELSEIF (NCHTAL(ICHORI).EQ.5) THEN  !dr  removed, was a Helium specific line emis. option.
        ELSEIF (NCHTAL(ICHORI).EQ.10) THEN
          CALL EIRENE_SIGUSR(0,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST,
     .                XD0,YD0,ZD0,XD1,YD1,ZD1)
        ELSEIF (NCHTAL(ICHORI).EQ.11) THEN
          CALL EIRENE_SIGLOS(0,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
        ELSEIF (NCHTAL(ICHORI).EQ.12) THEN
          CALL EIRENE_SIGPLA(0,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
        ELSEIF (NCHTAL(ICHORI).EQ.13) THEN
          CALL EIRENE_SIGEIR(0,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
        ELSE
          CALL EIRENE_SIGTST(0,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
        ENDIF
      END IF

      IF (IFIRST < 0) THEN
        TRAJ(ICHORI)%TRJ%VX = VELX
        TRAJ(ICHORI)%TRJ%VY = VELY
        TRAJ(ICHORI)%TRJ%VZ = VELZ
      END IF
C
      IF (NLTRA) X01=X0+RMTOR
      X00=X0
      Y00=Y0
      Z00=Z0
      Z01=Z0
C  CLEAR WORK VARIABLES AND: CONTINUE FLIGHTS THROUGH TRANSPARENT
C                            SURFACES FROM THIS POINT
  104 CONTINUE
      NCELL=NRCELL+((NPCELL-1)+(NTCELL-1)*NP2T3)*NR1P2+NBLCKA
      NJUMP=0
      DO I=1,NIMINT
        IM=IIMINT(I)
        TIMINT(IM)=0._DP
        IIMINT(I)=0
      END DO
      NIMINT = 0
      TT=1.D30
      TL=1.D30
      TS=1.D30
      ZTST=1.D30
      ZT=0.0
C
      NCOU=1
      NUPC(1)=0
      NCOUNT(1)=1
      NCOUNP(1)=1
      ISRFCL=-1
C
C TL: DISTANCE TO NEXT ADDITIONAL SURFACE
      IF (NCELL.LE.NOPTIM) THEN
        NLI=NLIMII(NCELL)
        NLE=NLIMIE(NCELL)
      ELSE
        NLI=1
        NLE=NLIMI
      ENDIF
      IF (NLI.LE.NLE) THEN
        CALL EIRENE_TIMEA1
     .  (MSURF,NCELL,NLI,NLE,NTCELL,IPERID,X0,Y0,Z0,TIME,
     .               VELX,VELY,VELZ,VEL,
     .               MASURF,XLI,YLI,ZLI,SG,TL,NLTRC,LCNDEXP)
C       NLPR.....
        ZDT1=TL
        ZTST=TL
        CLPD(1)=ZDT1
        IF (MASURF.NE.0) ISRFCL=1
      ENDIF
C
C  SCAN OVER SEGMENT
C
  210 CONTINUE
C
C  TS:   DISTANCE TO NEXT SURFACE OF STANDARD MESH
C  ZDT1: DISTANCE TRAVELLED IN CURRENT RADIAL CELL
C
      IF (ITIME.EQ.1) THEN
        IF (NLRAD) THEN
          CALL EIRENE_TIMER(TS)
C
          IF (TL.LT.TS.OR.TT.LT.TS) THEN
            MRSURF=0
            IPOLGN=0
C  COLLISION WITH ADDITIONAL SURFACE
            IF (TL.LE.TT) THEN
              ZDT1=TL-ZT
              TL=ZT+ZDT1
              ZTST=TL
              ISRFCL=1
C  COLLISION WITH TIME SURFACE
C           ELSEIF (TT.LT.TL) THEN
C             ZDT1=TT-ZT
C             TT=ZT+ZDT1
C             ZTST=TT
C             ISRFCL=2
            ENDIF
          ELSE
C  COLLISION WITH RADIAL SURFACE
            ISRFCL=0
            ZDT1=TS-ZT
            ZTST=TS
          ENDIF
        ENDIF
C
        NCOU=1
        NUPC(1)=0
        CLPD(1)=ZDT1
        NCOUNT(1)=1
        NCOUNP(1)=1
        ZDS=ZDT1
C
        IF (NLTOR.OR.NLTRA) THEN
          CALL EIRENE_TIMET (ZDT1)
          TS=ZT+ZDT1
          ZTST=TS
        ENDIF
C
        IF (NLPOL) THEN
          CALL EIRENE_TIMEP(ZDT1)
          TS=ZT+ZDT1
          ZTST=TS
        ENDIF
C
        IF (ZDT1.LE.0.) GOTO 990
      ENDIF
      IF (ZTST.GE.1.D30) GOTO 990
C

      IF (IFIRST < 0) THEN
CDR what is the purpose of this?  Needed or dead option?
        TRAJ(ICHORI)%TRJ%NCOU_CELL = TRAJ(ICHORI)%TRJ%NCOU_CELL + NCOU
        DO J=1,NCOU
          NCELL=NRCELL+NUPC(J)*NR1P2+NBLCKA
          NCELC=NCLTAL(NCELL)
          ALLOCATE(NEW_CELL)
          NEW_CELL%NO_CELL = NCELL
          NEW_CELL%FLIGHT = CLPD(J)
          CALL EIRENE_CELL_INSERT(ICHORI,NEW_CELL)
        END DO
      END IF

      DO 250 J=1,NCOU
        NCELL=NRCELL+NUPC(J)*NR1ST+NBLCKA
        XD0 = X0 + ZT*VELX
        YD0 = Y0 + ZT*VELY
        ZD0 = Z0 + ZT*VELZ
        ZT=ZT+CLPD(J)
        ZDS=CLPD(J)
        XD1 = X0 + ZT*VELX
        YD1 = Y0 + ZT*VELY
        ZD1 = Z0 + ZT*VELZ
        IF (ZDS.LT.0.) GOTO 990

cdr
        JJJ=JJJ+1
        IF (JJJ.GT.NRAD) GOTO 995

        IF (LARGST) XNTG(JJJ)=TRACKS+ZDS*0.5

        TRACKS=TRACKS+ZDS

C  contribution to line-of-sight integral, segment no. jjj
        IF (IFIRST >= 0) THEN
          IF (NCHTAL(ICHORI).EQ.1) THEN
            CALL EIRENE_SIGCX (1,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
          ELSEIF (NCHTAL(ICHORI).EQ.2) THEN
            CALL EIRENE_SIGLINE (1,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST,ICHORI)
          ELSEIF (NCHTAL(ICHORI).EQ.3) THEN
            CALL EIRENE_SIGRAD (1,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
cdr       ELSEIF (NCHTAL(ICHORI).EQ.5) THEN  !dr  out, now combined with generalized nchtal=2 option
          ELSEIF (NCHTAL(ICHORI).EQ.10) THEN
            CALL EIRENE_SIGUSR(1,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST,
     .                  XD0,YD0,ZD0,XD1,YD1,ZD1)
          ELSEIF (NCHTAL(ICHORI).EQ.11) THEN
            CALL EIRENE_SIGLOS(1,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
          ELSEIF (NCHTAL(ICHORI).EQ.12) THEN
            CALL EIRENE_SIGPLA(1,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
          ELSEIF (NCHTAL(ICHORI).EQ.13) THEN
            CALL EIRENE_SIGEIR(1,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
          ELSE
            CALL EIRENE_SIGTST(1,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
          ENDIF
        ENDIF
C
  250 CONTINUE
C
C  STOP TRACK ?
C
      IF (ISRFCL.EQ.1) THEN
         CALL EIRENE_ADDCOL (XLI,YLI,ZLI,SG,IRET)
         IF (IRET .EQ. 1) GOTO 104
         IF (IRET .eq. 2) GOTO 380
      ENDIF
C     IF (ISRFCL.EQ.2) THEN
C       CALL TIMCOL (...,IRET)
C       IF (IRET .EQ. 1) GOTO 104
C       IF (IRET .EQ. 2) GOTO 800
C     ENDIF
c     IF (ISRFCL.EQ.3) CALL EIRENE_TORCOL (               *104)
      IF (ISRFCL.EQ.3) THEN
        CALL EIRENE_TORCOL (IRET)
        IF (IRET .EQ. 1) GOTO 104
      ENDIF
C
C  NO, CONTINUE TRACK
C
C  NEXT CELL - CHECK FOR ESCAPE OR NON-DEFAULT ACTING STANDARD SURFACE
C
      select case (LEVGEO)
      case (:3)
C
        ISTS=INMP1I(MRSURF,IPCELL,ITCELL)
        IF (NLRAD.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCX)
          NLSRFX=.TRUE.
          MSURFG=NPCELL+(NTCELL-1)*NP2T3
          CALL EIRENE_STDCOL (ISTS,1,SG,IRET)
          if (IRET .eq. 1) GOTO 104
          IF (IRET .EQ. 2) GOTO 380
        ENDIF
        ISTS=INMP2I(IRCELL,MPSURF,ITCELL)
        IF (NLPOL.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCY)
          NLSRFY=.TRUE.
          MSURFG=NRCELL+(NTCELL-1)*NR1P2
          CALL EIRENE_STDCOL (ISTS,2,SG,IRET)
          if (IRET .eq. 1) GOTO 104
          IF (IRET .EQ. 2) GOTO 380
        ENDIF
        ISTS=INMP3I(IRCELL,IPCELL,MTSURF)
        IF (NLTOR.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCZ)
          NLSRFZ=.TRUE.
          MSURFG=NRCELL+(NPCELL-1)*NR1P2
          CALL EIRENE_STDCOL (ISTS,3,SG,IRET)
          if (IRET .eq. 1) GOTO 104
          IF (IRET .EQ. 2) GOTO 380
        ENDIF
C
      case (4)
        ISTS=ABS(INMTI(IPOLGN,MRSURF))
        IF (NLRAD.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCX)
          NLSRFX=.TRUE.
          MSURFG=INSPAT(IPOLGN,MRSURF)
          CALL EIRENE_STDCOL (ISTS,1,SG,IRET)
          if (IRET .eq. 1) GOTO 104
          IF (IRET .EQ. 2) GOTO 380
        ENDIF
C
      case (5)
        ISTS=ABS(INMTIT(IPOLGN,MRSURF))
        IF (NLRAD.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCX)
          IF (NRCELL == 0) SG = -1.D0
          NLSRFX=.TRUE.
C         MSURFG= ??
          CALL EIRENE_STDCOL (ISTS,1,SG,IRET)
          if (IRET .eq. 1) GOTO 104
          IF (IRET .EQ. 2) GOTO 380
        ENDIF
C
      case (10)
        ISTS=INMP1I(MRSURF,IPCELL,ITCELL)
        IF (NLRAD.AND.ISTS.NE.0) THEN
          SG=ISIGN(1,NINCX)
          NLSRFX=.TRUE.
          CALL EIRENE_STDCOL (ISTS,1,SG,IRET)
          if (IRET .eq. 1) GOTO 104
          IF (IRET .EQ. 2) GOTO 380
        ENDIF
      end select
C
      NRCELL=NRCELL+NINCX
      IF (NRCELL.GT.NR1STM.OR.NRCELL.LT.1) GOTO 991
C
      GOTO 210
C
C   CELL LOOP FINISHED
C
  380 CONTINUE
      IF (ILIIN(MSURF).LE.0) GOTO 104
C     PERIODICITY (inspired by escape.f):
      IF (ILIIN(MSURF).GE.4) THEN
        IF (ncAsk%TRCSIG.AND.IFIRST.EQ.0)
     .    CALL EIRENE_NCOUT_CHORD(ICHORI,4)
        IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
          CALL EIRENE_CHCTRC(X0,Y0,Z0,0,11)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
        ENDIF
        GOTO 104
      ENDIF
C
      IF (ncAsk%TRCSIG.AND.IFIRST.EQ.0)
     .  CALL EIRENE_NCOUT_CHORD(ICHORI,3)
      IF (TRCSIG.AND.IFIRST.EQ.0) THEN
        TRCSAV=TRCHST
        TRCHST=.TRUE.
        NPANU=ICHORI
        ISPZ=0
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
        CALL EIRENE_LEER(2)
        WRITE (iunout,*) 'SIGNAL: END POINT ON CHORD'
        CALL EIRENE_CHCTRC(X0,Y0,Z0,16,8)
        CALL EIRENE_LEER(2)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
        TRCHST=TRCSAV
      ENDIF
C
C  LINE OF SIGHT INTEGRATION IS DONE NOW.
C  DEALLOCATE ARRAYS IN SIGCX, SIGRAD, ETC...
C

      IF (IFIRST < 0) RETURN

      IF (NCHTAL(ICHORI).EQ.1) THEN
        CALL EIRENE_SIGCX (2,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
      ELSEIF (NCHTAL(ICHORI).EQ.2) THEN
C       CALL SIGLINE (2,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST,ICHORI)
      ELSEIF (NCHTAL(ICHORI).EQ.3) THEN
        CALL EIRENE_SIGRAD (2,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
      ELSEIF (NCHTAL(ICHORI).EQ.10) THEN
C       CALL SIGUSR(2,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST,XD0,YD0,ZD0,
C    .              XD1,YD1,ZD1)
      ELSEIF (NCHTAL(ICHORI).EQ.11) THEN
C       CALL SIGLOS(2,JJJ,ZDS,DUM1,PSIG,DUM2,ARGST,XD0,YD0,ZD0)
      ELSEIF (NCHTAL(ICHORI).EQ.12) THEN
C        CALL SIGPLA(2,JJJ,ZDS,DUM1,PSIG,DUM2,ARGST,XD0,YD0,ZD0)
      ELSEIF (NCHTAL(ICHORI).EQ.13) THEN
C        CALL SIGEIR(2,JJJ,ZDS,DUM1,PSIG,DUM2,ARGST,XD0,YD0,ZD0)
      ELSE
C       CALL SIGTST(2,JJJ,ZDS,PEN,PSIG,TIMAX,ARGST)
      ENDIF
C
C  FINAL SEGMENT ALONG LINE-OF-SIGHT
      JJJ=JJJ+1
      IF (LARGST) XNTG(JJJ)=TRACKS
C
C  PLOT SPATIALLY RESOLVED CONTRIBUTIONS ALONG LINE OF SIGHT.
C  ACTIVATION OF THIS PLOT DISABLES FURTHER LINES OF SIGHT TO BE
C  PLOTTED INTO GEOMETRY PLOT (PLT2D, PLT3D) VIA CHCTRC CALLS.
C
      IF (PLARGL.OR.PRARGL) THEN
!pb     IF (ISP.GT.0.AND.ISP.LE.NSPI) THEN
        IF (ISP.GT.0.AND.ISP.LE.UBOUND(ARGST,1)) THEN
          AA(1:JJJ) = ARGST(ISP,1:JJJ)
        ELSEIF (ISP.EQ.0) THEN
!pb       AA(1:JJJ) = SUM(ARGST(1:NSPI,1:JJJ),1)
          AA(1:JJJ) = SUM(ARGST(1:,1:JJJ),1)
        ELSE
          WRITE (iunout,*) 'ERROR IN SUBR. LININT: ISP= ',ISP
          CALL EIRENE_EXIT_OWN(1)
        ENDIF
      ENDIF

      IF (PLARGL) THEN
        IF (PLHST) THEN
          WRITE (IUNOUT,*) 'FROM LININT: '
          WRITE (IUNOUT,*) 'PLOTTING OF FURTHER LINES OF SIGHT DISABLED'
          WRITE (IUNOUT,*) 'BECAUSE NEW FRAME FOR CONTRIBUTIONS ALONG  '
          WRITE (IUNOUT,*) 'LINE OF SIGHT                              '
          PLHST=.FALSE.
        ENDIF

        PPMA = MAXVAL(AA(1:JJJ))
        IF (NCHTAL(ICHORI).EQ.1) AA(1:JJJ) = MAX(1._DP,AA(1:JJJ))
        IF (PPMA.GT.0._DP) THEN
          IPLOTS = IPLOTS + 1
          write (iunout,*) 'iplots,jen,nchni,ppma ',
     .                      iplots,jen,nchni,ppma
          YPLOT(1:JJJ,IPLOTS) = AA(1:JJJ)
          YMN2(IPLOTS) = MINVAL(AA(1:JJJ))
          YMX2(IPLOTS) = MAXVAL(AA(1:JJJ))
          IF (ABS(YMX2(IPLOTS)-YMN2(IPLOTS)) < EPS30)
     .        YMX2(IPLOTS) = YMN2(IPLOTS) + 1._dp
          YMNLG2(IPLOTS)=YMN2(IPLOTS)
          YMXLG2(IPLOTS)=YMX2(IPLOTS)
          LSDVI(IPLOTS)=.FALSE.
          LPLOT2(IPLOTS)=.TRUE.
          IR1(IPLOTS)=1
          IR2(IPLOTS)=JJJ
          IRS(IPLOTS)=1
          TXTALL(IPLOTS) = TXTSIG(ICHORI)
          TXSPEC(IPLOTS)=REPEAT(' ',24)
          TXUNIT(IPLOTS)=REPEAT(' ',24)
          TXSPEC(IPLOTS)(1:8)='ENERGY ='
          WRITE (TXSPEC(IPLOTS)(9:),'(ES12.4)') PEN
        END IF

        IF (JEN == NCHNI) THEN    ! last energy for this present chord?
C  INITIALIZE NEW PICTURE FOR NEW CHORD
          IF (NSPSCL(ICHORI).EQ.0) THEN
            LOGX=.FALSE.
            LOGY=.FALSE.
          ELSEIF (NSPSCL(ICHORI).EQ.1) THEN
            LOGX=.FALSE.
            LOGY=.TRUE.
          ELSEIF (NSPSCL(ICHORI).EQ.2) THEN
            LOGX=.TRUE.
            LOGY=.FALSE.
          ELSEIF (NSPSCL(ICHORI).EQ.3) THEN
            LOGX=.TRUE.
            LOGY=.TRUE.
          ENDIF
          XMI = 0._DP
          XMA = XNTG(JJJ)
          FITY=.FALSE.
          TXHEAD=REPEAT(' ',72)
          IF (NCHTAL(ICHORI) == 1)
     .      TXHEAD(1:58) =
     .      'NET SOURCE DISTRIBUTION ALONG LINE OF SIGHT FOR CX SPECTRA'
          IF (NCHTAL(ICHORI) == 2)
     .      TXHEAD(1:58) =
     .      'EMISSIVITY DISTRIBUTION ALONG LINE OF SIGHT               '
          IF (NCHTAL(ICHORI) == 3)
     .      TXHEAD(1:58) =
     .      'SPECTRAL EMISSIVITY DISTRIBUTION ALONG LINE OF SIGHT      '

          CALL EIRENE_PLTTLY (XNTG,YPLOT,VPLOT,YMN2,YMX2,
     .         IR1,IR2,IRS,
     .         IPLOTS,TXTALL,TXSPEC,TXUNIT,TXTRUN,TXHEAD,
     .         LSDVI,XMI,XMA,YMNLG2,YMXLG2,LPLOT2,.FALSE.,IERR,
     .         NRAD,NRAD,L_SAME)
        END IF
      END IF
C
      IF (PRARGL) THEN
        IF (NCHTAL(ICHORI).EQ.1) THEN
          WRITE (iunout,*) 'ENERGY (EV): ',PEN
          WRITE (iunout,*)  'J,XNTG(J),ARGST(J), FOR IATM= ',ISP
          DO 530 J=1,JJJ
            WRITE (iunout,*) J,XNTG(J),AA(J)
  530     CONTINUE
        ELSEIF (NCHTAL(ICHORI).EQ.2) THEN
          WRITE (iunout,*)  'J,XNTG(J),ARGST(J), CONTRIBUTION ISP= ',ISP
          DO 540 J=1,JJJ
            WRITE (iunout,*) J,XNTG(J),AA(J)
  540     CONTINUE
        ELSEIF (NCHTAL(ICHORI).EQ.3) THEN
          WRITE (iunout,*) 'ENERGY (EV): ',PEN
          WRITE (iunout,*)  'J,XNTG(J),ARGST(J), FOR IPHOT = ',ISP
          DO 550 J=1,JJJ
            WRITE (iunout,*) J,XNTG(J),AA(J)
  550     CONTINUE
        ELSEIF (NCHTAL(ICHORI).EQ.11) THEN
          WRITE (iunout,*)  'J,XNTG(J),ARGST(J),CTRB ISP= ',ISP
          DO 560 J=1,JJJ
            WRITE (iunout,*) J,XNTG(J),AA(J)
  560     CONTINUE
        ELSEIF (NCHTAL(ICHORI).EQ.12) THEN
          WRITE (iunout,*)  'J,XNTG(J),ARGST(J),CTRB ISP= ',ISP
          DO 570 J=1,JJJ
            WRITE (iunout,*) J,XNTG(J),AA(J)
  570     CONTINUE
        ELSEIF (NCHTAL(ICHORI).EQ.13) THEN
          WRITE (iunout,*)  'J,XNTG(J),ARGST(J),CTRB ISP= ',ISP
          DO 580 J=1,JJJ
            WRITE (iunout,*) J,XNTG(J),AA(J)
  580     CONTINUE
        ENDIF
      ENDIF
C
      RETURN
C
  990 CONTINUE
      CALL EIRENE_MASAGE
     .  ('ERROR IN LININT, STEP SIZE.LE.0. OR UNDEFINED  ')
      CALL EIRENE_MASR3 ('ZDT1,ZTST,ZDS=          ',ZDT1,ZTST,ZDS)
      CALL EIRENE_MASAGE
     .  ('INTEGRATION IN LININT IS STOPPED               ')
      CALL EIRENE_MASJ1 ('CHORD   ',ICHORI)
      GOTO 380
  991 CONTINUE
      CALL EIRENE_MASAGE
     .  ('ERROR IN LININT, NRCELL OUT OF RANGE           ')
      CALL EIRENE_MASJ1 ('CHORD   ',ICHORI)
      CALL EIRENE_EXIT_OWN(1)
  995 CONTINUE
      CALL EIRENE_MASAGE
     .  ('ERROR IN LININT, NOT ENOUGH STORAGE FOR LINE   ')
      CALL EIRENE_MASAGE
     .  ('INTEGRATION. INCREASE ARRAYS XNTG,ARGST,       ')
      CALL EIRENE_MASAGE
     .  ('AA AND VPLOT. EXIT CALLED                      ')
      CALL EIRENE_EXIT_OWN(1)
      END SUBROUTINE EIRENE_LININT

      SUBROUTINE EIRENE_LININT2
      IMPLICIT NONE

      IF (ALLOCATED(ARGST)) THEN
c  these arrays have been allocated for PRSPEC option.
        DEALLOCATE (ARGST)
        DEALLOCATE (AA)
        DEALLOCATE (VPLOT)
        DEALLOCATE (XNTG)
      END IF

      RETURN
      END SUBROUTINE EIRENE_LININT2

      SUBROUTINE EIRENE_LININT_REINIT
c  clarify role of ifirst<0 first.
      RETURN
      END SUBROUTINE EIRENE_LININT_REINIT

      END MODULE EIRMOD_LININT
