cmg Sep 21: added SIGEIR option (NCHTAL(ICHORI)=13) to write out line-
C           integrated neutral parameters to output file, plasma parameter
C           set by NSPSPZ(ICHORI)
cmg Sep21:  added line integral and segments for LOS integrated plasma
c           parameters via NCHTAL(ICHORI)=12, plasma parameter
C           set by NSPSPZ(ICHORI)
cmg Aug21:  added line integral and segments for ICHORI LOS via
c april05:  *sqrt(ze) moved from here (for CX spectra) into sigcx
c april06:  restriction to iphot.eq.isp in case of los-radiances
c
cdr aug.16:  to be done: psig: allocatable, psig(0,nspi), NSPI depends on NCHTAL option
c            Option NCHTAL=4 is unfinished. print warning and return
cdr apr.24:  Now removed, code kept in folder "unfinished businesses"
cdr nov.16:  avoid reading strata, in case of single stratum runs (NSTRAI=1)
c            set default ncheni=1 for nchtal=2 already in calling routine,
c            to avoid that chords are erroneously turned off there.
cpb jul.17:  request from aug.16: psig and ARGST depends on NCHTAL done
cdr       :  commit PART 1: allocatable storage: ARGST, VPLOT, AA, XNTG
cdr       :  PART 2: automatic detection of 1st dimension ND: tb committed later
cdr Oct 17  :
cdr from W.Zholobenko: add         He emission lines, new options NCHTAL=5
cdr                    analogous to H emission lines,             NCHTAL=2
cdr       : added ITP (type of relevant component)
cdr Jan 18: added MX_COMPO, generalize storage allocation PSIG(ND) for NCHTAL=2 option
cdr         NCHTAL=5 option (He lines) is now redundant, due to generalization
cdr                  of NCHTAL=2 option to arbitrary atomic or molecular lines.
cdr Dec 20: code simplification: remove unfinished option NCHTAL=4 from here.
cdr         Version sgnal.ff with that part still in saved in  folder: Options_unfinished
C
C
      SUBROUTINE EIRENE_SGNAL(ICHORI,IISTR,ISP,ITP,LCHOR)
C
C  THIS SUBROUTINE CALCULATES LINE-INTEGRATED SIGNALS, USING THE EIRENE
C  VOLUME-AVERAGED TALLIES AND THE PLASMA BACKGROUND DATA.
C  THERE MAY BE A CONTRIBUTION DIRECTLY FROM A PRIMARY SOURCE,
C  DUE TO DIRECT EMISSION FROM THE SOURCE INTO THE LINE OF SIGHT,
C  AS WELL AS A SECONDARY SOURCE (POST-COLLISION) CONTRIBUTION, DUE TO
C  SCATTERING INTO THE LINE OF SIGHT

C  STEP 1: FETCH THE APPROPRIATE STRATUM DATA (OR: SUM OVER STRATA) IISTR
C  STEP 2: PREPARE DIRECT CONTRIBUTION FROM PRIMARY SOURCE (IF ANY)
C          (PROBABLY NOT READY)
C  STEP 3: INTEGRATE ALONG LINE OF SIGHT, CALL LININT, AND LOOP OVER ENERGY/WAVELENGTH
C  STEP 4: PROCESS LINE INTEGRALS: CURVE FITTING, SCALING, ETC..

C  isp:  species index (nchtal=1,3)
c        or component index (nchtal=2,5)
C
      USE EIRMOD_PRECISION
      USE EIRMOD_PARMMOD
      USE EIRMOD_COMUSR
      USE EIRMOD_CESTIM
      USE EIRMOD_CCONA
      USE EIRMOD_CLOGAU
      USE EIRMOD_CPLOT
      USE EIRMOD_COMSIG
      USE EIRMOD_CGRID
      USE EIRMOD_NETCDF_OUTPUT, ONLY: ncAsk, NCT_SLOPE, NCT_TILINE,
     .                                EIRENE_NCOUT_ROW
      USE EIRMOD_CTRCEI
      USE EIRMOD_CSDVI
      USE EIRMOD_COMPRT
      USE EIRMOD_COMSOU
      USE EIRMOD_COUTAU
      USE EIRMOD_COMXS
      USE EIRMOD_CSPEI
      USE EIRMOD_CGEOM
      USE EIRMOD_CTEXT
      USE EIRMOD_CUPD
      USE EIRMOD_LININT, ONLY: EIRENE_LININT, EIRENE_LININT2

      IMPLICIT NONE
C
      INTEGER, INTENT(IN) :: ICHORI, ISP, ITP
      INTEGER :: IISTR
      REAL(DP), ALLOCATABLE, SAVE :: PSIG(:)
      REAL(DP) :: C1(3),C2(3),
     .            BUFFER(NCHOR,NCHEN),ESTART(NCHOR),ENDFIT(NCHOR)
      REAL(DP) :: ZE1, ZE2, ZSCALE, ZZ, STEIG, PMI, PMA,
     .            XMI, XMAX, XMIN, ZSI, TIMAX, ZE, SUMM, ADD,
     .            SUMMT, ADDT, XMA
      REAL(DP) :: EIRENE_FTABRC1, EIRENE_SLOPE, BU0, RXYQ
      EXTERNAL :: EIRENE_FTABRC1, EIRENE_SLOPE
      EXTERNAL :: EIRENE_RSTRT, EIRENE_SYMET, EIRENE_MAXMN2,
     .            EIRENE_EXIT_OWN, EIRENE_MASAGE, EIRENE_MASJ1
      INTEGER :: I1, I2, IN, I, IS, NAC2, NBC2, ICHRD, IPVOT, NCHNI,
     .           IFIRST, JEN, NSPI, ISTR, ICOUNT, KK, IR,
     .           KREC, IRRC, MAXREC, IFLAG,
     .           ND_3, ND_5, ND_10
      INTEGER, SAVE :: MX_COMPO, ND
      LOGICAL :: NLVL(0:NSTRAI),LCHOR

C
      ISTRA=IISTR
      NCHNI=IABS(NCHENI)

cdr   IF ((NCHTAL(ICHORI).EQ.2).OR.(NCHTAL(ICHORI).EQ.5)) NCHNI=1
cdr   this is now already done in calling routine diagno.f

cdr:  aug. 2016
cdr:  to be written: use emin1, emax1 to identify upper and lower state of a transition,
cdr                  as already described in manual, but apparently not programmed.
C

C
      IF (NCHTAL(ICHORI) .NE. 3) THEN
c  no volumetric tallies at all are needed in case NCHTAL=3
c
c  in single stratum runs no dump files for strata are needed.
c  all tallies are still in active storage
      IF (NSTRAI.EQ.1) THEN
        IISTR=1
        ISTRA=1
        IESTR=1
      ENDIF

      IF (ISTRA.EQ.IESTR) THEN
C  NOTHING TO BE DONE

      ELSEIF (NFILEN.EQ.1.OR.NFILEN.EQ.2) THEN
        IESTR=ISTRA
        CALL EIRENE_RSTRT(ISTRA,NSTRAI,
     .             NESTM1,NESTM2,NADSPC,
     .             ESTIMV,ESTIMS,ESTIML,
     .             NSDVI1,SDVI1,NSDVI2,SDVI2,
     .             NSDVC1,SIGMAC,NSDVC2,SGMCS,NSIGI_SPC,
     .             TRCFLE)
        IF (NLSYMP(ISTRA).OR.NLSYMT(ISTRA)) THEN
          CALL EIRENE_SYMET(ESTIMV,NVOLTL,NRAD,NR1ST,NP2ND,NT3RD,
     .               NLSYMP(ISTRA),NLSYMT(ISTRA))
        ENDIF
      ELSEIF ((NFILEN.EQ.6.OR.NFILEN.EQ.7).AND.ISTRA.EQ.0) THEN
        IESTR=ISTRA
        CALL EIRENE_RSTRT(ISTRA,NSTRAI,
     .             NESTM1,NESTM2,NADSPC,
     .             ESTIMV,ESTIMS,ESTIML,
     .             NSDVI1,SDVI1,NSDVI2,SDVI2,
     .             NSDVC1,SIGMAC,NSDVC2,SGMCS,NSIGI_SPC,
     .             TRCFLE)
        IF (NLSYMP(ISTRA).OR.NLSYMT(ISTRA)) THEN
          CALL EIRENE_SYMET(ESTIMV,NVOLTL,NRAD,NR1ST,NP2ND,NT3RD,
     .               NLSYMP(ISTRA),NLSYMT(ISTRA))
        ENDIF
      ELSE
        WRITE (iunout,*) 'ERROR IN DIAGNO: DATA FOR STRATUM ISTRA= ',
     .                   ISTRA
        WRITE (iunout,*)
     .    'ARE NOT AVAILABLE. LINE INTEGRATION ABANDONED'
        RETURN
      ENDIF

      END IF

C  STEP 1 DONE



C  STEP 2
C
C  PREPARE DIRECT (PRIMARY) EMISSION FROM SOURCE, INTO LINE OF SIGHT
C  THE SCATTERED (SECONDARY) CONTRIBUTION WILL BE DONE
C  IN SUBR. SIGCX, SIGRAD, SIGLINE, SIGUSR, ETC.
cdr: N.b.: "scattered" here means: scattered (or emitted) by volumetric processes.
cdr        directly scattered (reflected) from surfaces into
cdr        beamline would be a counted as a "primary",
cdr        i.e. not volume-scattered, contribution.

      NLVL=.FALSE.
      DO 10 ISTR=1,NSTRAI
C  PRIMARY SOURCE CONTRIBUTION, REFER TO INPUT BLOCK 7
C  (PRIMARY) VOLUME RECOMBINATION SOURCE:
C  HOWEVER, THIS STRATUM MIGHT NOT NECESSARILY HAVE BEEN ACTIVE?
        NLVL(ISTR)=NLVOL(ISTR).AND.NLPLS(ISTR)
   10 CONTINUE
      NLVL(0)=ANY(NLVL(1:NSTRAI))
C.................................................................
      IF (NCHTAL(ICHORI).EQ.1) THEN
C.................................................................
C  FOR CX SIGNAL: TO BE WRITTEN
C     CALL ZEROA2(RECADD,NATM,NRAD)
C     IF (NLVL) THEN
C       WRITE (iunout,*) 'WARNING:'
C       WRITE (iunout,*) 'VOLUME RECOMBINATION CONTRIBUTION TO SIGNAL:'
C       WRITE (iunout,*) 'FIRST GENERATION CONTRIBUTION: TO BE WRITTEN'
C  RECADD: #/S/CM**3
C  RECADD*ELCHA*VOL: AMP/CELL
C       DO 100 IPLS=1,NPLSI
C         DO 100 KREC=1,NPRCI(IPLS)
C           IATM=NATPRC(KREC)
C           IF (IATM.LE.0.OR.IATM.GT.NATMI) GOTO 100
C           DO 101 IR=1,NSBOX
C             RECADD(IATM,IR)=RECADD(IATM,IR)+
C    .                        TABRC1(KREC,IR)*DIIN(IPLS,IR)*ELCHA
C 101     CONTINUE
C 100   CONTINUE
        write (iunout,*) 'sgnal, cx: ichord,istra,sum ',
     .                      ichori,istra
        write (iunout,*) 'volumetric emission to be written'
C.................................................................
C  FOR RADIANCE OF LINE ISP=IPHOT, IN STRATUM ISTR
      ELSEIF (NCHTAL(ICHORI).EQ.3) THEN
C.................................................................
        MAXREC=SUM(NPRCI(1:NPLSI))
        ALLOCATE(RECADD(MAXREC,NRAD))
        ALLOCATE(INTADD(3,MAXREC))
        RECADD=0._DP
        INTADD=0
        ICOUNT=0
        NCTSIG=0
        IF (NLVL(ISTRA)) THEN
C  RECADD: #/S/CM**3
C  RECADD*ELCHA*VOL: AMP/CELL
          IF (ISTRA.EQ.0) THEN
            WRITE (iunout,*) 'ISTRA=0 NOT READY IN SUBR. SGNAL '
            DEALLOCATE(RECADD)
            DEALLOCATE(INTADD)
            LCHOR=.FALSE.
            RETURN
          ENDIF
          IF (NSPEZ(ISTRA).LE.0.OR.NSPEZ(ISTRA).GT.NPLSI) THEN
            WRITE (iunout,*) 'NSPEZ(ISTRA) OUT OF RANGE IN SUBR. SGNAL '
            WRITE (iunout,*) 'ISTRA, NSPEZ ', ISTRA, NSPEZ(ISTRA)
            DEALLOCATE(RECADD)
            DEALLOCATE(INTADD)
            LCHOR=.FALSE.
            RETURN
          ENDIF
          IPLS=NSPEZ(ISTRA)
          IFLAG=0
          DO 130 KREC=1,NPRCI(IPLS)
            IRRC=LGPRC(IPLS,KREC)
            IPHOT=NPHPRC(IRRC)
            IF (IPHOT.EQ.0) IPHOT=NPHPRC_2(IRRC)
            IF (IPHOT.LE.0.OR.IPHOT.GT.NPHOTI) GOTO 130
            IF (IPHOT.NE.ISP) THEN
              IF (NPRCI(IPLS).EQ.1) THEN
                WRITE (IUNOUT,*) 'IN SGNAL: IPHOT.NE.ISP '
                WRITE (IUNOUT,*) 'ICHORD, IRRC, IPHOT, ISP ',
     .                            ICHORI, IRRC,IPHOT,ISP
                WRITE (IUNOUT,*) 'EMISSION FROM THIS LINE IS SKIPPED'
              ELSE
C  THIS PARTICULAR IRRC DOES NOT FIT TO SPECIES ISP FOR PRESENT CHORD
C  SEARCH FOR NEXT IRRC FOR THIS SAME SOURCE PARTICLE IPLS=NSPEZ(ISTRA)
              ENDIF
              GOTO 130
            ENDIF
            KK=NREARC(IRRC)
            ICOUNT=ICOUNT+1
            INTADD(1,ICOUNT)=KK
            INTADD(2,ICOUNT)=IPLS
            INTADD(3,ICOUNT)=IPHOT
            SUMM=0._DP
            summt=0.
            DO 131 IR=1,NSBOX
              ADD=0._DP
              ADDt=0._DP
              IF (NSTGRD(IR).EQ.0.AND..NOT.LGVAC(IR,IPLS)) THEN
                IF (NSTORDR >= NRAD) THEN
                  ADD=TABRC1(IRRC,IR)*DIIN(IPLS,IR)
                ELSE
                  ADD=EIRENE_FTABRC1(IRRC,IR)*DIIN(IPLS,IR)
                END IF
              else
                IF (NSTORDR >= NRAD) THEN
                  ADDt=TABRC1(IRRC,IR)*DIIN(IPLS,IR)
                ELSE
                  ADDt=EIRENE_FTABRC1(IRRC,IR)*DIIN(IPLS,IR)
                END IF
              END IF
              RECADD(ICOUNT,IR)=ADD
              SUMM=SUMM+ADD*VOL(IR)*ELCHA
              SUMMt=SUMMt+ADDt*VOL(IR)*ELCHA
  131       CONTINUE
            IFLAG=1
            write (iunout,*) 'sgnal, rad: ichord,istra,icount,',
     .                                                     'vol-source',
     .                            ichori,istra,icount,summ,summt
            write (iunout,*) 'ipls, irrc ',texts(nspami+ipls),' ',irrc
            write (iunout,*) 'iphot, isp ',texts(iphot),' ',texts(isp)
  130     CONTINUE
          IF (IFLAG.EQ.0) THEN
C  NO EMISSION FOUND FOR THIS STRATUM, turn off this chord
            LCHOR=.FALSE.
            write (iunout,*) 'sgnal, rad: ichord, istra, is turned off',
     .                               ichori, istra
            write (iunout,*) 'no photon emission rate found '
            DEALLOCATE(RECADD)
            DEALLOCATE(INTADD)
            return
          ENDIF
          NCTSIG=ICOUNT
        ELSE
c  nlvl is not true:
          LCHOR=.FALSE.
          write (iunout,*) 'sgnal, rad: ichord, istra, is turned off',
     .                               ichori, istra
          write (iunout,*) 'specified stratum is not a volume source '
          DEALLOCATE(RECADD)
          DEALLOCATE(INTADD)
          return
        ENDIF
C.................................................................
      ELSEIF ((NCHTAL(ICHORI).EQ.2).OR.(NCHTAL(ICHORI).EQ.5)) THEN
C.................................................................
        write (iunout,*) 'sgnal, emis: ichord,istra ',
     .                            ichori,istra
        write (iunout,*) 'volumetric line emission '
        if (isp > 0) then
          write (iunout,*) 'component no. isp ',isp
        else
          write (iunout,*) 'sum over components'
        endif

      ENDIF

C   STEP 2 DONE

C
C     CALCULATE SIGNAL STRENGTHS, LOOP OVER ENERGY/WAVELENGTH, IF ANY
C
      IPVOT=IPIVOT(ICHORI)
      C1(1)=XPIVOT(ICHORI)
      C1(2)=YPIVOT(ICHORI)
      C1(3)=ZPIVOT(ICHORI)
C
      ICHRD=ICHORD(ICHORI)
      C2(1)=XCHORD(ICHORI)
      C2(2)=YCHORD(ICHORI)
      C2(3)=ZCHORD(ICHORI)
C
      NBC2=NSPBLC(ICHORI)
      NAC2=NSPADD(ICHORI)
C
C  ENERGY LOOP (IF ANY)
C
      PMA=-1.E30
      PMI=1.E30
      XMA=-1.E30
      XMI=1.E30

      IF (.NOT.ALLOCATED(PSIG)) THEN
        ND = 0

        IF (ANY(NCHTAL == 1)) ND = MAX(ND, NATMI)

        IF (ANY(NCHTAL == 2)) THEN
c  how many components are requested (max) for line "ichori"?
c  previous default: 6 hydrogenic lines, but only one per run.
c                    6 components each, (H, H+, H2, H2+ H-, H3+)
c  summation over contributions (different isotopes but same emission reactions, etc..)
          MX_COMPO = 0
          IF (ALLOCATED(EMIS_LINES)) THEN
            DO I=1, NUM_LINES
              MX_COMPO = MAX(MX_COMPO, EMIS_LINES(I)%NUM_COMPO)
            END DO
          ELSE
            write (iunout,*) 'error in diagno/sgnal: '
            write (iunout,*) 'no emission data storage allocated'
            CALL EIRENE_EXIT_OWN(1)
          END IF
          ND = MAX(ND, MX_COMPO)
        END IF
cdr  Nov. 20:
        ND_3=0
        ND_5=0
        ND_10=0
        IF (ANY(NCHTAL == 3)) ND_3 = MAX(ND, NPHOTI)
        IF (ANY(NCHTAL == 5)) ND_5 = MAX(ND, 10)
        IF (ANY(NCHTAL == 10)) ND_10 = MAX(ND, NSPZ)
        IF (ANY(NCHTAL == 11)) ND = MAX(ND,1)
        IF (ANY(NCHTAL == 12)) ND = MAX(ND,10)
        IF (ANY(NCHTAL == 13)) ND = MAX(ND,10)
        ND=MAX(ND,ND_3,ND_5,ND_10)

        ALLOCATE (PSIG(0:ND))
        PSIG = 0._DP
      END IF

      IF (NCHTAL(ICHORI).EQ.1)  NSPI=NATMI  ! post-collision CX atomic
                                            ! species, energy resolved.
cdr   IF (NCHTAL(ICHORI).EQ.2)  NSPI=10     ! THIS OPTION WAS FOR H EMISSION LINES. Now superseded.
      IF (NCHTAL(ICHORI).EQ.2)  NSPI=MX_COMPO ! use maximum number of
                                            ! components to spectral
                                            ! line emissivities
                                            ! (transitions) in one
                                            ! single LOS evaluation
      IF (NCHTAL(ICHORI).EQ.3)  NSPI=NPHOTI ! one spectrally resolved
                                        ! radiance per LOS and per
                                        ! photon species ("transition")
      IF (NCHTAL(ICHORI).EQ.5)  NSPI=10    ! THIS OPTION WAS FOR HE
                                           ! EMISSION LINES.
                                           ! Now superseded.
      IF (NCHTAL(ICHORI).EQ.10) NSPI=NSPZ  ! 3rd party specified
                                           ! LOS integrals.
      IF (NCHTAL(ICHORI).EQ.11) NSPI=1     ! one integral value per LOS
      IF (NCHTAL(ICHORI).EQ.12) NSPI=10    ! 4 plasma parameter per LOS
      IF (NCHTAL(ICHORI).EQ.13) NSPI=10    ! 4 neutral parameter per LOS
      PSIG = 0._DP
      IFIRST=0
      DO 231 JEN=1,NCHNI
        ZE=ENERGY(JEN)  !dr: only needed in case NCHTAL(ICHORI).EQ.1
        CALL EIRENE_LININT
     .  (IFIRST,ICHORI,C1,C2,ICHRD,IPVOT,NBC2,NAC2,ZE,
     .               PSIG,TIMAX,ISP,NSPI,JEN,NCHNI)
        IFIRST=1
        IF (ISP.GT.0.AND.ISP.LE.NSPI) THEN
C  SINGLE SPECIES/COMPONENT INDEX ISP
          BUFFER(ICHORI,JEN)=PSIG(ISP)
        ELSEIF (ISP.EQ.0) THEN
C  SUM OVER SPECIES INDEX
C  FIND THE INDEX OF THE LAST USED ELEMENT IN PSIG
          NSPI = ND
          DO IS = ND, 1,-1
            IF (ABS(PSIG(IS)) > EPS30) THEN
              NSPI = IS
              EXIT
            END IF
          END DO
          ZSI = SUM(PSIG(1:NSPI))
          BUFFER(ICHORI,JEN)=ZSI
          WRITE (80,'(I6,3ES12.4)') ICHORI,C2
          WRITE (80,'(6ES12.4)') PSIG(0:NSPI)
        ELSE
          WRITE (iunout,*) 'ERROR IN SUBR. SGNAL: ISP= ',ISP
          CALL EIRENE_EXIT_OWN(1)
        ENDIF
C
C  PROCESS DATA FROM LINE OF SIGHT INTEGRAL ROUTINES INTO REQUESTED DATA & UNITS
C
        IF (NCHTAL(ICHORI).EQ.1) THEN
C  LINE INTEGRAL: CX ATOMS/SEC/CM**2/EV/STERAD
C  THE NUMERICAL FACTOR 1./11.137 ARISES FROM A TRANSFORMATION
C  OF A MAXWELLIAN VELOCITY DISTRIBUTION TO A MAXW. ENERGY DISTR.
C  1./11.137=0.5*(1./PI)**1.5, IN SIGCX
          FUFFER(ICHORI,JEN)=BUFFER(ICHORI,JEN)/11.137
        ELSEIF ((NCHTAL(ICHORI).EQ.2).OR.(NCHTAL(ICHORI).EQ.5)) THEN
C  LINE INTEGRAL: PHOTONS/SEC/CM**2/STERAD (EMISSIVITY), JEN=1 HERE.
          FUFFER(ICHORI,JEN)=BUFFER(ICHORI,JEN)/(4.*PIA)
        ELSEIF (NCHTAL(ICHORI).EQ.3) THEN
C  LINE INTEGRAL: PHOTONS/SEC/CM**2/EV/STERAD (SPECTRAL RADIANCE)
          FUFFER(ICHORI,JEN)=BUFFER(ICHORI,JEN)/(4.*PIA)
        ELSEIF (NCHTAL(ICHORI).EQ.10) THEN
C  LINE INTEGRAL: USER-SUPPLIED INTEGRAND ALONG LINE OF SIGHT
          FUFFER(ICHORI,JEN)=BUFFER(ICHORI,JEN)
        ELSEIF (NCHTAL(ICHORI).EQ.11) THEN
C  LINE INTEGRAL: CM (LENGTH of LOS)
          FUFFER(ICHORI,JEN)=BUFFER(ICHORI,JEN)
        ELSEIF (NCHTAL(ICHORI).EQ.12) THEN
C  LINE INTEGRAL: PLASMA PARAMETER x CM
          FUFFER(ICHORI,JEN)=BUFFER(ICHORI,JEN)
        ELSEIF (NCHTAL(ICHORI).EQ.13) THEN
C  LINE INTEGRAL: NEUTRAL PARAMETER x CM
          FUFFER(ICHORI,JEN)=BUFFER(ICHORI,JEN)
        ENDIF
  231 CONTINUE
C
C  ENERGY LOOP FINISHED
C
C
C  FIT A STRAIGHT LINE TO SPECTRUM, BETWEEN ESTART AND ENDFIT
C  TO BE DONE ONLY FOR NCHTAL=1
C
      IF ((NCHTAL(ICHORI).NE.1) .OR. (NCHENI == 1)) GOTO 300

      ESTART(ICHORI)=NSPINI(ICHORI)*TIMAX
      ENDFIT(ICHORI)=NSPEND(ICHORI)*TIMAX
      TINP(ICHORI)=TIMAX
      IF (ncAsk%TRCSIG) CALL EIRENE_NCOUT_ROW(NCT_SLOPE,
     .  [REAL(ICHORI,DP),ESTART(ICHORI),ENDFIT(ICHORI),TIMAX])
      IF (TRCSIG) THEN
        WRITE (iunout,*) 'SLOPE FITTING RANGE: E1--E2, TIMAX'
        WRITE (iunout,*) ESTART(ICHORI),'--',ENDFIT(ICHORI),'  ',TIMAX
      ENDIF
C
C  FIND MAX. VALUE OF SIGNAL
      CALL EIRENE_MAXMN2(BUFFER,NCHOR,ICHORI,ICHORI,1,NCHNI,XMIN,XMAX)
C  SCALE RESULT
      IF (XMAX.GT.0.) GOTO 235
      CALL EIRENE_MASAGE
     .  ('NO SLOPE IN SIGNAL, BECAUSE MAX(BUFFER).LE.0   ')
      PLSPEC=.FALSE.
      GOTO 300
  235 ZSCALE=1./XMAX
      DO 233 I=1,NCHNI
        BUFFER(ICHORI,I)=BUFFER(ICHORI,I)*ZSCALE
        ZZ=MAX(1.E-10_DP,BUFFER(ICHORI,I))
        BUFFER(ICHORI,I)=LOG(ZZ)
  233 CONTINUE
C
C  CURVE FITTING
C
C  MIN. ENERGY FOR FIT
      ZE1=ESTART(ICHORI)
C  MAX. ENERGY
      ZE2=ENDFIT(ICHORI)
C
C  FIND ELEMENTS
      DO 241 JEN=2,NCHNI
        I1=JEN
        IF (ENERGY(I1).GE.ZE1) GO TO 242
  241 CONTINUE
  242 CONTINUE
C
      DO 243 JEN=I1,NCHNI
        I2=JEN
        IF (ENERGY(I2).GE.ZE2) GO TO 244
  243 CONTINUE
  244 CONTINUE
C
C   NUMBER OF POINTS FOR FITTING
      IN=I2-I1+1
      IF (IN.LT.2) THEN
        CALL EIRENE_MASAGE
     .  ('WRONG ENERGY RANGE FOR CURVE FITTING IN SIGNAL ')
        CALL EIRENE_MASJ1 ('CHORD.NO. I=           ',ICHORI)
        WRITE (iunout,*) 'I1,I2,IN ',I1,I2,IN
        TILINE(ICHORI)=0.
      ELSE
C  FITTED RESULT
        STEIG=EIRENE_SLOPE(IN,ICHORI,I1,ENERGY,BUFFER,NCHOR,NCHNI,
     .                     BU0,RXYQ)
        IF (STEIG.GE.0.) THEN
          TILINE(ICHORI)=0.
        ELSE
          TILINE(ICHORI)=-1./STEIG
        ENDIF
      ENDIF
C
      IF (ncAsk%TRCSIG) CALL EIRENE_NCOUT_ROW(NCT_TILINE,
     .  [REAL(ICHORI,DP),TILINE(ICHORI)])
      IF (TRCSIG) THEN
        WRITE (iunout,*) 'ICHORI,TILINE(ICHORI) ',ICHORI,TILINE(ICHORI)
      ENDIF

  300 CONTINUE
C
      IF (NCHTAL(ICHORI).EQ.3) THEN
        DEALLOCATE(RECADD)
        DEALLOCATE(INTADD)
      ENDIF

      IF (ALLOCATED(PSIG)) DEALLOCATE(PSIG)
      CALL EIRENE_LININT2

      RETURN
      END SUBROUTINE EIRENE_SGNAL
