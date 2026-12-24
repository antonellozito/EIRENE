cdr  comments

cdr  may 18: some comments tried......NOT FINISHED


      subroutine eirene_emissivity(istr, lstart, lend, icall)

cdr  This routine is a generalization of old routines Ba_alpha,....,Ly-Beta.

cdr  Fill ADDV tallies with emissivities, stratum ISTR
cdr  for a set of lines ILINE = LSTART, LEND.
c
c    ADDV must have been allocated properly for (not checked here):
c    ADDV(iads),  iads = emis_lines(iline)%iadv_total,
c                        summed over lines iline=lstart,lend
c    ADDV(iadv),  iadv = emis_lines(iline)%compo(j)%iadv
c                        for iline=lstart,lend                     ! lines
c                           for j=1,emis_lines(iline)%num_compo    ! components per line
c
cdr: icall option: (perhaps not ready)
c    icall=0:  called from MCARLO, after each stratum, if NLEMIS
cdr                                and once again: for sum over strata.
cdr
c    icall=1:  called from SIGLINE in storage saving mode (MOD_ADDV=0)
c              and also if line of sight integral is defined in input block 12.
c
c
cdr  Line emissivity rates are defined in input block 4,
cdr  via ordinary "reaction decks".
c
cdr  Population coefficient for upper states (components)
cdr  must be defined via a reaction deck in block 4
cdr  either from databases (e.g.: AMJUEL, H.11 or H.12),
cdr  or via internal CR codes (H-colrad, He-colrad).
cdr  These population coefficients are transfered into here via call to OTHER_RATE_COEFF.f
cdr
cdr  NFILEN flag:
cdr  Write the newly defined tallies ADDV onto stream fort.10, fort.11, stratum ISTR



      use eirmod_precision
      use eirmod_parmmod
      use eirmod_comsig
      use eirmod_ccona
      use eirmod_comusr, only : lgvac, tein, dein, diin, vol, nfilen
      use eirmod_comsou
      use eirmod_cgeom
      use eirmod_cgrid
      use eirmod_ctext
      use eirmod_coutau
      use eirmod_cspei
      USE EIRMOD_NETCDF_OUTPUT, ONLY: ncAsk
      use eirmod_ctrcei
      USE EIRMOD_CESTIM
      USE EIRMOD_CSDVI
      USE EIRMOD_COMPRT
      USE EIRMOD_COMXS
      implicit none

      integer, intent(in) :: istr, lstart, lend, icall
      integer :: i, j, irc, lastLine(NADV)
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
      INTEGER :: K, IRATIO, IRC_RAT(2)
      LOGICAL :: lineTasks
#endif
      REAL(DP), ALLOCATABLE :: OUTAU(:)
      CHARACTER(6) :: CISTRA
      EXTERNAL :: EIRENE_FTCRI, EIRENE_WRSTRT,
     .            EIRENE_LEER, EIRENE_MASBOX,
     .            EIRENE_EMISSIVITY_LINE

      IF (TRCSIG .AND. ICALL.EQ.0) THEN
        CALL EIRENE_LEER(2)
        CALL EIRENE_FTCRI(ISTR,CISTRA)
        IF (ISTR.GT.0) CALL EIRENE_MASBOX
     .   ('SUBR. EMISSIVITY CALLED, FOR STRATUM NO. '//CISTRA)
        IF (ISTR.EQ.0) CALL EIRENE_MASBOX
     .   ('SUBR. EMISSIVITY CALLED, FOR SUM OVER STRATA')
        CALL EIRENE_LEER(1)

        WRITE (iunout,*) 'AFTER INTEGRATION OVER COMPUTATIONAL DOMAIN'
      ENDIF

C  lines may share rows of ADDV (MOD_ADDV=0): the last one is kept
      do i = lstart, lend
        do j = 1, emis_lines(i)%num_compo
          lastLine(emis_lines(i)%compo(j)%iadv) = i
        end do
        lastLine(emis_lines(i)%iadv_total) = i
      end do
C  one task per line: each writes only the rows for which it is the last.
C  Not with printout, and not if the rates come from an internal CR code
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
      lineTasks = .NOT.(TRCSIG.OR.TRCAMD)
      IF (ncAsk%TRCSIG) lineTasks = .FALSE.
      do i = lstart, lend
        do j = 1, emis_lines(i)%num_compo
          irc = emis_lines(i)%compo(j)%irc
          lineTasks = lineTasks .AND. reacdat(irc)%oth%ifit /= 5
          do k = 1, emis_lines(i)%compo(j)%num_contrib
            irc_rat = emis_lines(i)%compo(j)%contrib(k)%irc_rat
            iratio = emis_lines(i)%compo(j)%contrib(k)%iratio
            IF (iratio > 0) lineTasks = lineTasks .AND.
     .        reacdat(irc_rat(1))%oth%ifit /= 5
            IF (iratio == 2) lineTasks = lineTasks .AND.
     .        reacdat(irc_rat(2))%oth%ifit /= 5
          end do
        end do
      end do
#endif
      do i = lstart, lend
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASK IF(lineTasks) DEFAULT(SHARED) FIRSTPRIVATE(i)
#endif
        CALL EIRENE_EMISSIVITY_LINE(ISTR,I,ICALL,lastLine)
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASK
#endif
      end do ! line no. I
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP TASKWAIT
#endif

C
C  WRITE ON STREAM 10 DATA FOR STRATUM NO. ISTR
      IF (NFILEN.EQ.1.OR.NFILEN.EQ.2) THEN
        IESTR=ISTR
        CALL EIRENE_WRSTRT(ISTR,NSTRAI,
     .              NESTM1,NESTM2,NADSPC,
     .              ESTIMV,ESTIMS,ESTIML,
     .              NSDVI1,SDVI1,NSDVI2,SDVI2,
     .              NSDVC1,SIGMAC,NSDVC2,SGMCS,NSIGI_SPC,
     .              TRCFLE)
C
C  WRITE ON STREAM 11 (TOTALS, SUMMED OVER GRID) FOR STRATUM NO. ISTR
        IRC=2
        ALLOCATE (OUTAU(NOUTAU))
        CALL EIRENE_WRITE_COUTAU (OUTAU, IUNOUT)
        WRITE (11+ifoff,REC=IRC) OUTAU
        DEALLOCATE (OUTAU)
        IF (TRCFLE) WRITE (iunout,*) 'WRITE 11  IRC= ',IRC

C  WRITE ON STREAM 10 ONLY DATA FOR SUM OVER STRATA
      ELSEIF ((NFILEN.EQ.6.OR.NFILEN.EQ.7).AND.ISTR.EQ.0) THEN
        IESTR=ISTR
        CALL EIRENE_WRSTRT(ISTR,NSTRAI,
     .              NESTM1,NESTM2,NADSPC,
     .              ESTIMV,ESTIMS,ESTIML,
     .              NSDVI1,SDVI1,NSDVI2,SDVI2,
     .              NSDVC1,SIGMAC,NSDVC2,SGMCS,NSIGI_SPC,
     .              TRCFLE)
C
C  WRITE ON STREAM 11 (TOTALS, SUMMED OVER GRID) ONLY DATA FOR SUM OVER STRATA
        IRC=2
        ALLOCATE (OUTAU(NOUTAU))
        CALL EIRENE_WRITE_COUTAU (OUTAU, IUNOUT)
        WRITE (11+ifoff,REC=IRC) OUTAU
        DEALLOCATE (OUTAU)
        IF (TRCFLE) WRITE (iunout,*) 'WRITE 11  IRC= ',IRC
      ENDIF
C
      RETURN

      end subroutine eirene_emissivity


      subroutine eirene_emissivity_line(istr, i, icall, lastLine)

C  emissivity of line no. I, stratum ISTR
C  (called by EIRENE_EMISSIVITY, one OpenMP task per line)

      use eirmod_precision
      use eirmod_parmmod
      use eirmod_comsig
      use eirmod_ccona
      use eirmod_comusr, only : lgvac, tein, dein, diin, vol, nfilen
      use eirmod_comsou
      use eirmod_cgeom
      use eirmod_cgrid
      use eirmod_ctext
      use eirmod_coutau
      use eirmod_cspei
      USE EIRMOD_NETCDF_OUTPUT, ONLY: ncAsk, NCT_LINE, EIRENE_NCOUT_ROW
      use eirmod_ctrcei
      USE EIRMOD_CESTIM
      USE EIRMOD_CSDVI
      USE EIRMOD_COMPRT
      USE EIRMOD_COMXS
      implicit none

      integer, intent(in) :: istr, i, icall, lastLine(NADV)
      integer :: j, k, iline,
     .           iads, iadv, isp(3), itp(3), iratio, irc,
     .           irc_rat(2), icell, ncelc, ndens, idens
      real(dp) :: density(3), sigadd, add, powalf, powalfs,
     .            einstein, trans_en, DE, TE, TEF, DEF, popcf,
     .            EIRENE_OTHER_RATE_COEFF,
     .            ratio1, ratio2, fpop_esc
      REAL(DP) :: DUMMY(NRTAL)
      REAL(DP), ALLOCATABLE :: SIGC(:)
C  rows IADV and IADS of ADDV, summed in contiguous arrays
      REAL(DP) :: rowComp(NRTAL), rowSum(NRTAL)
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
      LOGICAL :: useTasks
#endif
      logical :: lwrite, skipEmpty
      character(len=80) :: ctest2
      EXTERNAL :: EIRENE_INTTAL, EIRENE_LEER, EIRENE_OTHER_RATE_COEFF

      ALLOCATE (SIGC(NSBOX))

      ILINE=I
      IF (TRCSIG .AND. ICALL.EQ.0) THEN
        ctest2 = emis_lines(iline)%line_name
        WRITE (iunout,'(1X,A,I2,3A)') 'LINE no. ',
     .                                   ILINE,', ',TRIM(CTEST2),':'
        write (iunout,'(1X,A,ES12.4)') 'EINSTEIN COEFFICIENT',
     .                                    emis_lines(i)%einstein
        write (iunout,'(1X,A,ES12.4/1x)') 'TRANSITION ENERGY   ',
     .                                    emis_lines(i)%trans_en

        WRITE (iunout,*) 'FLUX (AMP) AND POWER (WATT) BY '
      ENDIF

      einstein = emis_lines(i)%einstein
C  ENERGY FACTOR FOR POWER LOSS (W)
      trans_en = emis_lines(i)%trans_en * elcha

cdr initialize sum over components
      iads = emis_lines(i)%iadv_total
      rowSum = 0._dp
      powalfs = 0._dp

cdr run over components
      do j = 1, emis_lines(i)%num_compo
cdr  iadv: tally number on ADDV
        iadv = emis_lines(i)%compo(j)%iadv
cdr  irc:  emissivity line reaction label, as read from block 4
cdr        or set from default_emissivity.f
        irc  = emis_lines(i)%compo(j)%irc
c
        rowComp = 0._dp
        sigadd = 0._dp
        powalf = 0._dp

cdr run over contributions: density models, isotopes, QSS states
        do k = 1, emis_lines(i)%compo(j)%num_contrib
          isp(1) = emis_lines(i)%compo(j)%contrib(k)%isp
          itp(1) = emis_lines(i)%compo(j)%contrib(k)%itp
          isp(2:3) = emis_lines(i)%compo(j)%contrib(k)%isp_rat
          itp(2:3) = emis_lines(i)%compo(j)%contrib(k)%itp_rat
          iratio = emis_lines(i)%compo(j)%contrib(k)%iratio

          irc_rat = emis_lines(i)%compo(j)%contrib(k)%irc_rat

          ndens = count(itp >= 0)
          lwrite = .true.

!  account for pop_esc
          fpop_esc = 1._dp
cdr  Option for internal CR code models only (ifit=5)
cdr  Each transition (line) can be
cdr  assigned a population escape factor.
cdr  This is then used for all calls to this CR code during the run,
cdr  e.g. for both effective rate coefficients and line emission densities
          if (reacdat(irc)%oth%ifit == 5) then
            fpop_esc = reacdat(irc)%oth%crm%pop_esc
          end if

          DO idens = 1, ndens
            IF ((itp(idens) < 0 .OR. itp(idens) > 5) .AND.
     .            lwrite) THEN
              WRITE (iunout,*) ' ERROR IN EMISSIVITY'
              WRITE (iunout,*)
     .            ' WRONG PARTICLE TYPE SPECIFIED FOR'
              WRITE (iunout,*) ' line ',i,
     .             emis_lines(i)%line_name
              WRITE (iunout,*) ' component ',j,
     .             emis_lines(i)%compo(j)%compo_name
              WRITE (iunout,*) ' contribution ',k
              lwrite = .FALSE.
            END IF
          END DO

C  The values of the cells are computed by tasks, which the other
C  threads of the team may run (their tally pointers address the global
C  tallies during the post-processing of a stratum, EIRENE_CESTIM_VIEW),
C  and are summed afterwards in the order of the cells: the result does
C  not depend on the number of threads. The CR model (IFIT=5) keeps a
C  shared cache per cell: no tasks then; nor with TRCAMD (the trace
C  output of the rate coefficients then stays in one file, in the order
C  of the cells).
C  Cells without particles of the first species: no emission, the rate
C  coefficients are not needed (with TRCAMD, CR model: as before).
          skipEmpty = reacdat(irc)%oth%ifit /= 5 .AND. .NOT.TRCAMD
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
          useTasks = reacdat(irc)%oth%ifit /= 5 .AND. .NOT.TRCAMD
          IF (iratio > 0) useTasks = useTasks .AND.
     .        reacdat(irc_rat(1))%oth%ifit /= 5
          IF (iratio == 2) useTasks = useTasks .AND.
     .        reacdat(irc_rat(2))%oth%ifit /= 5
!$OMP TASKLOOP IF(useTasks) DEFAULT(SHARED) NUM_TASKS(128)
!$OMP& PRIVATE(NCELC,TE,DE,DEF,TEF,IDENS,DENSITY,POPCF,ADD,
!$OMP&         RATIO1,RATIO2)
#endif
          DO ICELL=1,NSBOX
            SIGC(ICELL) = 0._DP
C
C  LOCAL BACKGROUND DATA ARE IN CELL ICELL
C  LOCAL TEST PARTICLE DATA ARE IN (PERHAPS COARSER) SCORING CELL NCELC
C  ACCUMULATE THE EMISSIVITIES ALSO ON THE COARSER "SCORING" GRID.
C
            NCELC=NCLTAL(ICELL)
C
            IF (NSTGRD(ICELL) > 0) CYCLE
            IF (LGVAC(ICELL,NPLS+1)) CYCLE

            TE=TEIN(ICELL)
            DE=DEIN(ICELL)

            DEF=LOG(DE)
            TEF=max(-2.30_DP,LOG(TE)) ! cut-off at 0.1 eV

            do idens = 1, ndens
              select case (itp(idens))
                case (0)
                  density(idens) = pdenph(isp(idens),ncelc)
                case (1)
                  density(idens) = pdena(isp(idens),ncelc)
                case (2)
                  density(idens) = pdenm(isp(idens),ncelc)
                case (3)
                  density(idens) = pdeni(isp(idens),ncelc)
                case (4)
                  density(idens) = diin(isp(idens),icell)
                case (5)
                  density(idens) = dein(icell)
                case default
                  density(idens) = 0._dp
              end select
            end do

            if (skipEmpty .AND. density(1) == 0._dp) then
              if (iratio /= 2) cycle
              if (density(3) /= 0._dp) cycle
            end if

c  population coefficient, relative to density(1)
            popcf= EIRENE_OTHER_RATE_COEFF(IRC,ICELL,TEF,DEF,.TRUE.,1)
            add = popcf*density(1)

c  density ratio, if true parent density is not available (or in QSS mode)
c  then: ratio1 converts from density(1) to density
c  density is the "true" parent density for this component.
c  density(1) is taken as "intermediate" parent density. Fetch reduced population coefficent
c  and density ratio  ratio1="density"/"density(1)" will be applied,
c  to turn density(1) into "density"
c  e.g. density    = H2+
c       density(1) = H2
c       ratio1     = [H2+]/[H2]
c  this works when the second species involved in loss and gain rates
c  for species H2+ from H2 is the same, here: electron density, and hence cancels.
            if (iratio > 0) then

              ratio1 = EIRENE_OTHER_RATE_COEFF(IRC_RAT(1),ICELL,
     .                                          TEF,DEF,.TRUE.,1)
              add = add*ratio1
c
c  second conversion to yet another parent density
c  e.g: density    = H3+.   = [H2+] * [H2/ne] *ratio2 = [H2] * ratio1 * [H2/ne] *ratio2
c       density(1) = H2
c       ratio1     = H2+/H2(Te,ne) (CR equilibrium)
c       ratio2     = prod[H3+] from H2 impact/loss[H3+] from elec. impact (DR)
c  this works when the second species involved in loss and gain rate
c  for species H3+ from H2+ is not the same,
c  here: electron density, and H2 density, hence: does not cancel.
              if (iratio == 2) then
                ratio2 = EIRENE_OTHER_RATE_COEFF(IRC_RAT(2),ICELL,
     .                                             TEF,DEF,.TRUE.,1)
                add = add * density(2) / density(3) *ratio2
              end if
            end if

cdr so far: add is scored on the fine grid cell "icell".
cdr         add volume-weighted contribution to coarse cell "ncelc"
            SIGC(ICELL) = add * einstein * fpop_esc
          END DO               ! icell
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && ( !defined(_OPENMP) || _OPENMP >= 201511 ) )
!$OMP END TASKLOOP
#endif

          DO ICELL=1,NSBOX
            IF (NSTGRD(ICELL) > 0) CYCLE
            IF (LGVAC(ICELL,NPLS+1)) CYCLE
            NCELC=NCLTAL(ICELL)

            sigadd = SIGC(ICELL) * vol(icell)

            rowComp(ncelc) = rowComp(ncelc) + sigadd
            rowSum(ncelc) = rowSum(ncelc) + sigadd

            powalf = powalf + sigadd
          end do               ! icell

        end do ! k contributions (summed) of component j of line iline

cdr ADDV was volume-weighted (extensive) sum. Now divide by coarse cell volume
cdr      to turn it into an intensive score: [...] per cm**3
        rowComp(1:nsbox_tal) = rowComp(1:nsbox_tal)
     .                             / voltal(1:nsbox_tal)

        powalf = powalf * trans_en
        powalfs = powalfs + powalf

        IF (ncAsk%TRCSIG .AND. ICALL.EQ.0)
     .    CALL EIRENE_NCOUT_ROW(NCT_LINE,[REAL([ISTR,I,J,IADV],DP),
     .      emis_lines(i)%einstein,emis_lines(i)%trans_en,
     .      POWALF/TRANS_EN*ELCHA,POWALF],
     .      emis_lines(i)%compo(j)%compo_name)
        if (TRCSIG .AND. ICALL.EQ.0)
     .      WRITE (iunout,'(A50,2ES16.7)') ' COUPL. TO ' //
     .                     TRIM(EMIS_LINES(I)%COMPO(J)%COMPO_NAME)
     .                    ,POWALF/TRANS_EN*ELCHA,POWALF

        IF (lastLine(IADV) == I) THEN
          DUMMY(1:NSBOX_TAL) = rowComp(1:NSBOX_TAL)
          CALL EIRENE_INTTAL
     .           (DUMMY,VOLTAL,1,1,NSBOX_TAL,ADDVI(IADV,ISTR),
     .            NR1TAL,NP2TAL,NT3TAL,NBMLT)
          ADDV(IADV,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
          ADDV(IADV,NSBOX_TAL+1:NRTAL) = 0._DP

          TXTTAL(IADV,NTALA) =REPEAT(' ',72)
          TXTTAL(IADV,NTALA) =TRIM(EMIS_LINES(I)%LINE_NAME) // ', ' //
     .                      ' SOURCE RATE '
          TXTSPC(IADV,NTALA) =TRIM(EMIS_LINES(I)%COMPO(J)%COMPO_NAME)
          TXTUNT(IADV,NTALA) ='PHOTONS/S/CM**3         '
        END IF
        IF (TRCSIG) THEN
          WRITE (iunout,*) ' TALLY ADDV(IADV) prepared. IADV=',IADV
          CALL EIRENE_LEER(1)
        END IF

      end do ! j components of line ILINE are done

cdr  now sum over components: on tally ADDV(IADS)

      rowSum(1:nsbox_tal) = rowSum(1:nsbox_tal)
     .                             / voltal(1:nsbox_tal)
      IF (ncAsk%TRCSIG .AND. ICALL.EQ.0)
     .  CALL EIRENE_NCOUT_ROW(NCT_LINE,[REAL([ISTR,I,0,IADS],DP),
     .    emis_lines(i)%einstein,emis_lines(i)%trans_en,
     .    POWALFS/TRANS_EN*ELCHA,POWALFS],emis_lines(i)%line_name)
      IF (TRCSIG .AND. ICALL.EQ.0)
     .   WRITE (iunout,'(A50,2ES16.7)')
     .                  ' TOTAL FLUX (AMP) AND POWER (WATT) '
     .                  ,POWALFS/TRANS_EN*ELCHA,POWALFS

      IF (lastLine(IADS) == I) THEN
        DUMMY(1:NSBOX_TAL) = rowSum(1:NSBOX_TAL)
        CALL EIRENE_INTTAL
     .         (DUMMY,VOLTAL,1,1,NSBOX_TAL,ADDVI(IADS,ISTR),
     .          NR1TAL,NP2TAL,NT3TAL,NBMLT)
        ADDV(IADS,1:NSBOX_TAL) = DUMMY(1:NSBOX_TAL)
        ADDV(IADS,NSBOX_TAL+1:NRTAL) = 0._DP

        TXTTAL(IADS,NTALA) =REPEAT(' ',72)
        TXTTAL(IADS,NTALA) ='SUM OVER COMPONENTS  '
        TXTSPC(IADS,NTALA) ='ALL COMPONENTS'
        TXTUNT(IADS,NTALA) ='PHOTONS/S/CM**3         '
      END IF
      IF (TRCSIG) THEN
        WRITE (iunout,*) ' TALLY ADDV(IADV) prepared. IADV=',IADS
        CALL EIRENE_LEER(2)
      END IF


      DEALLOCATE (SIGC)
      return
      end subroutine eirene_emissivity_line
