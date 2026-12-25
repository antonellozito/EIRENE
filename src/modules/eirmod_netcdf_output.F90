!> @file eirmod_netcdf_output.F90
!! @brief Output requested in input block 11, written to netCDF files.

!> Writes everything that can be requested in input block 11 (numerical output)
!! to netCDF files, next to or instead of the text output.
!!
!! Input: two optional lines at the end of block 11 (JSON: keys in OUTPUT)
!!   NETCDF_OUTPUT  0: text only (default), 1: netCDF only, 2: text and netCDF
!!   NETCDF_APPEND  0: every time step overwrites the files (default),
!!                  1: time-dependent mode: every time step is added to them
!! What is written is selected by the other data of block 11, as for the text.
!!
!! Files (run directory, written by process 0, only made if requested):
!!   eirene_summary.nc       run summary per stratum and pumped fluxes
!!   eirene_balances.nc      global particle and energy balances
!!   eirene_volume.nc        volume tallies and background tallies
!!   eirene_surfaces.nc      surface tallies
!!   eirene_spectra.nc       energy spectra
!!   eirene_trajectories.nc  events along the test particle histories (TRCHST)
!!   eirene_setup.nc         fixed data of the run (TRCGRD, TRCSUR, TRCREF, ...)
!!   eirene_diagnostics.nc   diagnostics of a run (TRCSOU, TRCTIM, TRCSCL, ...)
!!
!! Conventions: index 0 of stratum and species is the sum, so that an index is
!! the EIRENE number; what was not requested holds the fill value; a netCDF
!! error gives a warning and never stops the run.
!!
!! The files are described in the EIRENE manual, section on input block 11.
MODULE EIRMOD_NETCDF_OUTPUT

  USE EIRMOD_PRECISION, ONLY: DP

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: EIRENE_NCOUT_LINE, EIRENE_NCOUT_SET, EIRENE_NCOUT_EARLY, &
            EIRENE_NCOUT_TAKE, EIRENE_NCOUT_INTERFACE, EIRENE_NCOUT_SHOW, EIRENE_NCOUT_HIDE, &
            EIRENE_NCOUT_BEGIN, EIRENE_NCOUT_STRATUM, &
            EIRENE_NCOUT_BACKGROUND, EIRENE_NCOUT_END, &
            EIRENE_NCOUT_ROW, EIRENE_NCOUT_ROWI, EIRENE_NCOUT_PHASE, &
            EIRENE_NCOUT_FLAGS, EIRENE_NCOUT_PAIRS, EIRENE_NCOUT_SPUTTER, &
            EIRENE_NCOUT_TRACK, EIRENE_NCOUT_CHORD, &
            EIRENE_NCOUT_CENSUS, EIRENE_NCOUT_LAST, EIRENE_NCOUT_PARTTIME, &
            EIRENE_NCOUT_INTEGRALS, EIRENE_NCOUT_MATRIX, EIRENE_NCOUT_RECOMB, &
            EIRENE_NCOUT_STEPFUN, EIRENE_NCOUT_ADVICE, EIRENE_NCOUT_TARGET, &
            EIRENE_NCOUT_BACKAVE

  !> Data requested for netCDF: one switch per switch of input block 11
  TYPE, PUBLIC :: ei_nc_ask_t
    LOGICAL :: TRCNAL = .FALSE., TRCMOD = .FALSE., TRCSIG = .FALSE., &
               TRCGRD = .FALSE., TRCSUR = .FALSE., TRCREF = .FALSE., &
               TRCAMD = .FALSE., TRCINT = .FALSE., TRCLST = .FALSE., &
               TRCSOU = .FALSE., TRCREC = .FALSE., TRCTIM = .FALSE., &
               TRCBLA = .FALSE., TRCBLM = .FALSE., TRCBLI = .FALSE., &
               TRCBLPH = .FALSE., TRCBLP = .FALSE., TRCBLE = .FALSE., &
               TRCTAL = .FALSE., TRCCEN = .FALSE., TRCRNF = .FALSE., &
               TRCHKTIM = .FALSE., TRCSCL = .FALSE., TRCHST = .FALSE.
  END TYPE ei_nc_ask_t

  !> Requests for netCDF output, all .FALSE. if NETCDF_OUTPUT is 0
  TYPE(ei_nc_ask_t), PUBLIC, SAVE :: ncAsk

  !> Input NETCDF_OUTPUT: 0 text, 1 netCDF, 2 both
  INTEGER, PUBLIC, SAVE :: netcdfOutput = 0
  !> Input NETCDF_APPEND: 0 overwrite, 1 add every time step
  INTEGER, PUBLIC, SAVE :: netcdfAppend = 0
  !> .TRUE. if the requested text output is replaced by netCDF files
  LOGICAL, PUBLIC, SAVE :: ncQuiet = .FALSE.

  ! Tables of the files eirene_trajectories.nc and eirene_diagnostics.nc
  INTEGER, PUBLIC, PARAMETER :: &
    NCT_TRACK = 1,    NCT_CHORD = 2,    NCT_PHASE = 3,    NCT_HISTORY = 4, &
    NCT_THREAD = 5,   NCT_CHKTIM = 6,   NCT_SEED = 7,     NCT_FIRST = 8, &
    NCT_REJECT = 9,   NCT_CENSUS = 10,  NCT_CENFLX = 11,  NCT_ADVICE = 12, &
    NCT_INTEG = 13,   NCT_SCALE4 = 14,  NCT_SCALES = 15,  NCT_BGK = 16, &
    NCT_CROSS = 17,   NCT_SOURCE = 18,  NCT_RANGE = 19,   NCT_RECOMB = 20, &
    NCT_BREMS = 21,   NCT_VOLSRC = 22,  NCT_STEP = 23,    NCT_STEPTOT = 24, &
    NCT_STEPSUB = 25, NCT_STEPMOD = 26, NCT_LINE = 27,    NCT_SLOPE = 28, &
    NCT_TILINE = 29,  NCT_FLXSUM = 30,  NCT_FLXOLD = 31,  NCT_BACK = 32, &
    NCT_TARGET = 33,  NCT_TARTOT = 34,  NCT_MACH = 35
  ! Tables of the file eirene_setup.nc
  INTEGER, PUBLIC, PARAMETER :: &
    NCT_REFDAT = 36,  NCT_REFBEH = 37,  NCT_REFREP = 38,  NCT_SPTSPZ = 39, &
    NCT_SPTSRF = 40,  NCT_AMMONIA = 41, NCT_SURLIM = 42,  NCT_CONTOUR = 43, &
    NCT_TRISURF = 44, NCT_PROCESS = 45, NCT_PRODUCT = 46, NCT_FIT = 47, &
    NCT_COEF = 48,    NCT_PHOTON = 49,  NCT_INPUT14 = 50
  INTEGER, PARAMETER :: N_TABLE = 50

  !> Value of a number that is not available, in the calls of EIRENE_NCOUT_ROW
  REAL(DP), PUBLIC, PARAMETER :: ncNone = 9.9692099683868690E+36_DP

  !> Number of the files
  INTEGER, PARAMETER :: F_SUM = 1, F_BAL = 2, F_VOL = 3, F_SRF = 4, F_SPC = 5, &
                        F_TRJ = 6, F_SET = 7, F_DIA = 8, N_FILE = 8

  !> Copies of the requests of block 11, used if the text is switched off
  INTEGER, SAVE :: nVolReq = 0, nSrfReq = 0, nSpcReq = 0, nStrSave = -1
  LOGICAL, ALLOCATABLE, SAVE :: strReq(:)
  !> Values of the text switches before they were switched off
  LOGICAL, ALLOCATABLE, SAVE :: trcSave(:)
  LOGICAL, SAVE :: isTaken = .FALSE., isHidden = .FALSE., hasIntHooks = .FALSE.

#ifndef NO_CDF

#include <netcdf.inc>

  CHARACTER(LEN=24), PARAMETER :: fileName(N_FILE) = [ CHARACTER(LEN=24) :: &
    'eirene_summary.nc', 'eirene_balances.nc', 'eirene_volume.nc', &
    'eirene_surfaces.nc', 'eirene_spectra.nc', 'eirene_trajectories.nc', &
    'eirene_setup.nc', 'eirene_diagnostics.nc' ]

  CHARACTER(LEN=88), PARAMETER :: fileText(N_FILE) = [ CHARACTER(LEN=88) :: &
    'EIRENE run summary per stratum and pumped fluxes', &
    'EIRENE global particle and energy balances per stratum', &
    'EIRENE volume tallies and background tallies', &
    'EIRENE surface tallies', &
    'EIRENE energy spectra at surfaces and in cells', &
    'EIRENE events along the test particle histories', &
    'EIRENE fixed data of the run, written at the first call', &
    'EIRENE diagnostics of the run, tables with one row per entry' ]

  !> Lists of the requested tallies: number, flag, first and last species
  INTEGER, ALLOCATABLE, SAVE :: volAsk(:), volFlag(:), volSpz(:,:)
  INTEGER, ALLOCATABLE, SAVE :: srfNum(:), srfTal(:), srfFlag(:), srfSpz(:,:)

  !> State of one file
  TYPE :: ei_nc_file_t
    INTEGER :: ncid = -1            !< netCDF number while open, -1 if closed
    LOGICAL :: isMade = .FALSE.     !< made by this run of the program
    LOGICAL :: isBegun = .FALSE.    !< begun in this time step
    LOGICAL :: isBad = .FALSE.      !< an error occurred, not used any more
    LOGICAL :: hasTime = .FALSE.    !< has the dimension time
  END TYPE ei_nc_file_t

  TYPE(ei_nc_file_t), SAVE :: ncFile(N_FILE)

  INTEGER, SAVE :: iCallRun = 0      !< number of the EIRENE call in this run
  INTEGER, SAVE :: iStepRun = 0      !< number of the time step in this run
  INTEGER, SAVE :: iStepEir = 0      !< time cycle number of EIRENE
  INTEGER, SAVE :: iIterEir = 0      !< internal iteration
  REAL(DP), SAVE :: timeStart = 0._DP, timeEnd = 0._DP
  LOGICAL, SAVE :: isNewStep = .TRUE., isTimeDep = .FALSE., isAppend = .FALSE.
  LOGICAL, SAVE :: isNewCall = .TRUE., hasShared = .FALSE., isInUse = .FALSE.
  LOGICAL, SAVE :: hasToldAppend = .FALSE.

  INTEGER, PARAMETER :: M_COL = 40       !< largest number of columns of a table
  INTEGER, PARAMETER :: N_BLOCK = 50000  !< rows kept in memory before writing
  INTEGER, PARAMETER :: L_TXT = 80       !< length of a text column
  INTEGER, PARAMETER :: L_DEF = 128      !< length of the definition of a column

  !> One table: rows collected in memory, written at the end of a time step
  TYPE :: ei_nc_table_t
    INTEGER :: nRow = 0              !< rows in memory
    INTEGER :: nDone = 0             !< rows already in the file
    REAL(DP), ALLOCATABLE :: val(:,:)
    CHARACTER(LEN=L_TXT), ALLOCATABLE :: txt(:)
  END TYPE ei_nc_table_t

  TYPE(ei_nc_table_t), SAVE :: ncTable(N_TABLE)

  !> Definition of the tables
  TYPE :: ei_nc_tabdef_t
    CHARACTER(LEN=24) :: name = ' '  !< start of the variable names
    CHARACTER(LEN=112) :: title = ' '
    INTEGER :: iFile = F_DIA         !< file
    INTEGER :: nCol = 0              !< number of columns with numbers
    LOGICAL :: isAll = .FALSE.       !< filled by all processes and threads
    CHARACTER(LEN=L_DEF) :: col(M_COL) = ' '   !< columns: kind|name|unit|meaning
    CHARACTER(LEN=L_DEF) :: textCol = ' '      !< text column, blank: none
  END TYPE ei_nc_tabdef_t

  TYPE(ei_nc_tabdef_t), SAVE :: tabDef(N_TABLE)
  LOGICAL, SAVE :: hasTabDef = .FALSE.
  LOGICAL, SAVE :: isSetupDone = .FALSE.  !< eirene_setup.nc is complete
  REAL(DP), SAVE :: chordPoint(3) = 0._DP  !< last point written of a line of sight

  !> Sums of the balance that is being written
  REAL(DP), ALLOCATABLE, SAVE :: balDif(:), balTot(:)
  REAL(DP), SAVE :: balErrP = 0._DP, balSumP = 0._DP, balErrE = 0._DP, balSumE = 0._DP

  !> Names of the events along the histories: 1 to 21 as printed by
  !! EIRENE_CHCTRC, then those printed in EIRENE_LOCATE
  INTEGER, PARAMETER :: N_EVENT = 26
  CHARACTER(LEN=24), PARAMETER :: eventName(N_EVENT) = [ CHARACTER(LEN=24) :: &
    'LOCATE', 'ELECTR. IMPACT', 'HEAVY PAR. IMPACT', 'PHOTON IMPACT', 'ELASTIC COLL.', &
    'CHARGE EXCHANGE', 'FOKKER-PLANCK', 'SURFACE', 'SPLITTING', 'RUSSIAN ROULETTE', &
    'PERIODICITY', 'RESTART:A. SPLT.', 'SAVE:COND. EXP.', 'RESTART:COND EXP', 'TIME LIMIT', &
    'GENERATION LIMIT', 'FLUID LIMIT', 'ERROR DETECTED', 'INT.GRID SURFACE', 'DIFFUSION STEP', &
    'STATIC LOOP', 'SOURCE: REFLECTED', 'SOURCE: ABSORBED', 'SOURCE: PHYS. SPUTTER.', &
    'SOURCE: CHEM. SPUTTER.', 'SOURCE: RECOMBINATION' ]

  INTEGER, PARAMETER :: L_NAME = 24, L_TITLE = 72
  INTEGER, PARAMETER :: M_DIM = 6        !< largest number of dimensions
  INTEGER, PARAMETER :: M_OTHER = 40     !< dimensions set while writing
  INTEGER, SAVE :: nOther = 0, otherLen(M_OTHER) = 0
  CHARACTER(LEN=L_NAME), SAVE :: otherName(M_OTHER) = ' '

  CHARACTER(LEN=16), PARAMETER :: typeName(5) = [ CHARACTER(LEN=16) :: &
    'photon', 'atom', 'molecule', 'test ion', 'bulk ion' ]
  CHARACTER(LEN=16), PARAMETER :: dirName(3) = [ CHARACTER(LEN=16) :: &
    'parallel', 'perpendicular', 'diamagnetic' ]

  !> Names of the volume tallies 1 to 103
  INTEGER, PARAMETER :: N_VOL = 103
  CHARACTER(LEN=10), PARAMETER :: volName(N_VOL) = [ CHARACTER(LEN=10) :: &
    'PDENA', 'PDENM', 'PDENI', 'PDENPH', 'EDENA', 'EDENM', 'EDENI', 'EDENPH', &
    'PAEL', 'PAAT', 'PAML', 'PAIO', 'PAPHT', 'PAPL', &
    'PMEL', 'PMAT', 'PMML', 'PMIO', 'PMPHT', 'PMPL', &
    'PIEL', 'PIAT', 'PIML', 'PIIO', 'PIPHT', 'PIPL', &
    'PPHEL', 'PPHAT', 'PPHML', 'PPHIO', 'PPHPHT', 'PPHPL', &
    'EAEL', 'EAAT', 'EAML', 'EAIO', 'EAPHT', 'EAPL', &
    'EMEL', 'EMAT', 'EMML', 'EMIO', 'EMPHT', 'EMPL', &
    'EIEL', 'EIAT', 'EIML', 'EIIO', 'EIPHT', 'EIPL', &
    'EPHEL', 'EPHAT', 'EPHML', 'EPHIO', 'EPHPHT', 'EPHPL', &
    'ADDV', 'COLV', 'SNAPV', 'COPV', 'BGKV', 'ALGV', &
    'PGENA', 'PGENM', 'PGENI', 'PGENPH', 'EGENA', 'EGENM', 'EGENI', 'EGENPH', &
    'VGENA', 'VGENM', 'VGENI', 'VGENPH', &
    'PPAT', 'PPML', 'PPIO', 'PPPHT', 'PPPL', 'EPAT', 'EPML', 'EPIO', 'EPPHT', 'EPPL', &
    'VXDENA', 'VXDENM', 'VXDENI', 'VXDENPH', 'VYDENA', 'VYDENM', 'VYDENI', 'VYDENPH', &
    'VZDENA', 'VZDENM', 'VZDENI', 'VZDENPH', &
    'MAPL_VEC', 'MMPL_VEC', 'MIPL_VEC', 'MPHPL_VEC', 'RAEL', 'RMEL', 'RIEL' ]

  !> Species type of the volume tallies: A atom, M molecule, I test ion,
  !! H photon, P bulk ion, V bulk ion times 3 components, 0 none, 1-6 own lists
  CHARACTER(LEN=1), PARAMETER :: volKind(N_VOL) = [ &
    'A', 'M', 'I', 'H', 'A', 'M', 'I', 'H', &
    '0', 'A', 'M', 'I', 'H', 'P', '0', 'A', 'M', 'I', 'H', 'P', &
    '0', 'A', 'M', 'I', 'H', 'P', '0', 'A', 'M', 'I', 'H', 'P', &
    '0', '0', '0', '0', '0', 'P', '0', '0', '0', '0', '0', 'P', &
    '0', '0', '0', '0', '0', 'P', '0', '0', '0', '0', '0', 'P', &
    '1', '2', '3', '4', '5', '6', &
    'A', 'M', 'I', 'H', 'A', 'M', 'I', 'H', 'A', 'M', 'I', 'H', &
    'A', 'M', 'I', 'H', 'P', '0', '0', '0', '0', 'P', &
    'A', 'M', 'I', 'H', 'A', 'M', 'I', 'H', 'A', 'M', 'I', 'H', &
    'V', 'V', 'V', 'V', 'A', 'M', 'I' ]

  !> The factors FASCL, FMSCL, ... act on the sum of the sputter tallies, not on their parts by source
  CHARACTER(LEN=40), PARAMETER :: NOT_SCALED = ', the parts by source are not rescaled'

  !> Names of the surface tallies 1 to 84
  INTEGER, PARAMETER :: N_SRF = 84
  CHARACTER(LEN=10), PARAMETER :: srfName(N_SRF) = [ CHARACTER(LEN=10) :: &
    'POTAT', 'PRFAAT', 'PRFMAT', 'PRFIAT', 'PRFPHAT', 'PRFPAT', &
    'POTML', 'PRFAML', 'PRFMML', 'PRFIML', 'PRFPHML', 'PRFPML', &
    'POTIO', 'PRFAIO', 'PRFMIO', 'PRFIIO', 'PRFPHIO', 'PRFPIO', &
    'POTPHT', 'PRFAPHT', 'PRFMPHT', 'PRFIPHT', 'PRFPHPHT', 'PRFPPHT', 'POTPL', &
    'EOTAT', 'ERFAAT', 'ERFMAT', 'ERFIAT', 'ERFPHAT', 'ERFPAT', &
    'EOTML', 'ERFAML', 'ERFMML', 'ERFIML', 'ERFPHML', 'ERFPML', &
    'EOTIO', 'ERFAIO', 'ERFMIO', 'ERFIIO', 'ERFPHIO', 'ERFPIO', &
    'EOTPHT', 'ERFAPHT', 'ERFMPHT', 'ERFIPHT', 'ERFPHPHT', 'ERFPPHT', 'EOTPL', &
    'SPTAAT', 'SPTMAT', 'SPTIAT', 'SPTPHAT', 'SPTPAT', &
    'SPTAML', 'SPTMML', 'SPTIML', 'SPTPHML', 'SPTPML', &
    'SPTAIO', 'SPTMIO', 'SPTIIO', 'SPTPHIO', 'SPTPIO', &
    'SPTAPHT', 'SPTMPHT', 'SPTIPHT', 'SPTPHPHT', 'SPTPPHT', &
    'SPTAPL', 'SPTMPL', 'SPTIPL', 'SPTPHPL', 'SPTPPL', &
    'SPTATOT', 'SPTMTOT', 'SPTITOT', 'SPTPHTOT', 'SPTPLTOT', 'SPTTOT', &
    'ADDS', 'ALGS', 'SPUMP' ]

  !> Species type of the surface tallies, 7 and 8: own lists, S: all species
  CHARACTER(LEN=1), PARAMETER :: srfKind(N_SRF) = [ &
    'A', 'A', 'A', 'A', 'A', 'A', 'M', 'M', 'M', 'M', 'M', 'M', &
    'I', 'I', 'I', 'I', 'I', 'I', 'H', 'H', 'H', 'H', 'H', 'H', 'P', &
    'A', 'A', 'A', 'A', 'A', 'A', 'M', 'M', 'M', 'M', 'M', 'M', &
    'I', 'I', 'I', 'I', 'I', 'I', 'H', 'H', 'H', 'H', 'H', 'H', 'P', &
    'A', 'A', 'A', 'A', 'A', 'M', 'M', 'M', 'M', 'M', &
    'I', 'I', 'I', 'I', 'I', 'H', 'H', 'H', 'H', 'H', 'P', 'P', 'P', 'P', 'P', &
    '0', '0', '0', '0', '0', '0', '7', '8', 'S' ]

  !> Species type of the particle a species-resolved surface tally comes from
  CHARACTER(LEN=1), PARAMETER :: srfFrom(N_SRF) = [ &
    '0', 'A', 'M', 'I', 'H', 'P', '0', 'A', 'M', 'I', 'H', 'P', &
    '0', 'A', 'M', 'I', 'H', 'P', '0', 'A', 'M', 'I', 'H', 'P', '0', &
    '0', 'A', 'M', 'I', 'H', 'P', '0', 'A', 'M', 'I', 'H', 'P', &
    '0', 'A', 'M', 'I', 'H', 'P', '0', 'A', 'M', 'I', 'H', 'P', '0', &
    'A', 'M', 'I', 'H', 'P', 'A', 'M', 'I', 'H', 'P', &
    'A', 'M', 'I', 'H', 'P', 'A', 'M', 'I', 'H', 'P', 'A', 'M', 'I', 'H', 'P', &
    '0', '0', '0', '0', '0', '0', '0', '0', '0' ]

  !> Names of the background tallies 1 to 30
  INTEGER, PARAMETER :: N_BGR = 30
  CHARACTER(LEN=10), PARAMETER :: bgrName(N_BGR) = [ CHARACTER(LEN=10) :: &
    'TEIN', 'TIIN', 'DEIN', 'DIIN', 'VXIN', 'VYIN', 'VZIN', &
    'BXIN', 'BYIN', 'BZIN', 'BFIN', 'ADIN', 'EDRIFT', 'VOL', 'WGHT', &
    'BXPERP', 'BYPERP', 'EXIN', 'EYIN', 'EZIN', 'EFIN', 'POT', &
    'BV_VEC', 'PMOM_VEC', 'PSI', 'ZIIN', 'FREE27', 'FREE28', 'FREE29', 'FREE30' ]
  CHARACTER(LEN=1), PARAMETER :: bgrKind(N_BGR) = [ &
    '0', 'P', '0', 'P', 'P', 'P', 'P', '0', '0', '0', '0', '9', 'P', '0', 'S', &
    '0', '0', '0', '0', '0', '0', '0', 'V', 'V', '0', 'P', '0', '0', '0', '0' ]

#endif

CONTAINS

  !=============================================================================
  ! Input
  !=============================================================================

  !> Reads one line of input block 11 (fixed format), if it is one of the lines
  !! NETCDF_OUTPUT or NETCDF_APPEND; every other line is ignored.
  SUBROUTINE EIRENE_NCOUT_LINE (line)
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    CHARACTER(LEN=*), INTENT(IN) :: line

    EXTERNAL :: EIRENE_UPPERCASE
    CHARACTER(LEN=LEN(line)) :: text
    INTEGER :: iValue, iStat

    text = ADJUSTL(line)
    CALL EIRENE_UPPERCASE(text)
    IF (text(1:6) /= 'NETCDF') RETURN
    IF (text(1:13) /= 'NETCDF_OUTPUT' .AND. text(1:13) /= 'NETCDF_APPEND') THEN
      WRITE (IUNOUT,*) 'WARNING: UNKNOWN LINE IN INPUT BLOCK 11 IS IGNORED: ', TRIM(line)
      RETURN
    END IF
    iValue = -1
    READ (text(14:),*,IOSTAT=iStat) iValue
    IF (iStat /= 0) iValue = -1
    CALL EIRENE_NCOUT_SET(text(1:13), iValue)

  END SUBROUTINE EIRENE_NCOUT_LINE


  !> Sets one of the two inputs and stops the run if the value is not allowed.
  SUBROUTINE EIRENE_NCOUT_SET (name, iValue)
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    CHARACTER(LEN=*), INTENT(IN) :: name
    INTEGER, INTENT(IN) :: iValue
    EXTERNAL :: EIRENE_EXIT_OWN

    INTEGER :: maxValue

    maxValue = 1
    IF (name == 'NETCDF_OUTPUT') maxValue = 2
    IF (iValue < 0 .OR. iValue > maxValue) THEN
      WRITE (IUNOUT,*) 'ERROR IN INPUT BLOCK 11: ', name
      IF (maxValue == 2) THEN
        WRITE (IUNOUT,*) 'MUST BE 0 (TEXT), 1 (NETCDF FILES) OR 2 (BOTH), EXIT.'
      ELSE
        WRITE (IUNOUT,*) 'MUST BE 0 (EVERY TIME STEP OVERWRITES THE NETCDF FILES)'
        WRITE (IUNOUT,*) 'OR 1 (EVERY TIME STEP IS ADDED TO THEM), EXIT.'
      END IF
      CALL EIRENE_EXIT_OWN(1)
    END IF
    IF (maxValue == 2) THEN
      netcdfOutput = iValue
    ELSE
      netcdfAppend = iValue
    END IF

  END SUBROUTINE EIRENE_NCOUT_SET


  !> Called when the storage is set up, before the atomic data are read: these
  !! are printed while they are read, so that TRCAMD must be switched off before.
  SUBROUTINE EIRENE_NCOUT_EARLY
#ifndef NO_CDF
    USE EIRMOD_CTRCEI, ONLY: TRCAMD

    IF (netcdfOutput == 1) TRCAMD = .FALSE.
#endif

  END SUBROUTINE EIRENE_NCOUT_EARLY


  !> Takes over the requests of input block 11 after they have been read. If
  !! only netCDF output is wanted, the requests for the text are switched off.
  SUBROUTINE EIRENE_NCOUT_TAKE
    USE EIRMOD_CTRCEI
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    USE EIRMOD_CLOGAU, ONLY: NLERG

    IF (netcdfOutput == 0) RETURN
#ifdef NO_CDF
    WRITE (IUNOUT,*) 'WARNING: NETCDF_OUTPUT IS SET IN INPUT BLOCK 11, BUT THIS'
    WRITE (IUNOUT,*) 'PROGRAM WAS BUILT WITHOUT NETCDF. ALL OUTPUT IS WRITTEN AS TEXT.'
#else
    WRITE (IUNOUT,*) '       NETCDF_OUTPUT= ', netcdfOutput
    WRITE (IUNOUT,*) '       NETCDF_APPEND= ', netcdfAppend

    ncAsk%TRCNAL = TRCNAL
    ncAsk%TRCMOD = TRCMOD
    ncAsk%TRCSIG = TRCSIG
    ncAsk%TRCGRD = TRCGRD
    ncAsk%TRCSUR = TRCSUR
    ncAsk%TRCREF = TRCREF
    ncAsk%TRCAMD = TRCAMD
    ncAsk%TRCLST = TRCLST
    ncAsk%TRCSOU = TRCSOU
    ncAsk%TRCREC = TRCREC
    ncAsk%TRCTIM = TRCTIM
    ncAsk%TRCBLA = TRCBLA
    ncAsk%TRCBLM = TRCBLM
    ncAsk%TRCBLI = TRCBLI
    ncAsk%TRCBLPH = TRCBLPH
    ncAsk%TRCBLP = TRCBLP
    ncAsk%TRCBLE = TRCBLE
    ncAsk%TRCTAL = TRCTAL
    ncAsk%TRCCEN = TRCCEN
    ncAsk%TRCRNF = TRCRNF
    ncAsk%TRCHKTIM = TRCHKTIM
    ncAsk%TRCSCL = TRCSCL
    ncAsk%TRCHST = TRCHST

    nVolReq = NVOLPR
    ALLOCATE (volAsk(nVolReq), volFlag(nVolReq), volSpz(nVolReq,2))
    volAsk = NPRTLV(1:nVolReq)
    volFlag = NFLAGV(1:nVolReq)
    volSpz = NSPEZV(1:nVolReq,1:2)
    nSrfReq = NSURPR
    ALLOCATE (srfNum(nSrfReq), srfTal(nSrfReq), srfFlag(nSrfReq), srfSpz(nSrfReq,2))
    srfNum = NPRSRF(1:nSrfReq)
    srfTal = NPRTLS(1:nSrfReq)
    srfFlag = NFLAGS(1:nSrfReq)
    srfSpz = NSPEZS(1:nSrfReq,1:2)
    nSpcReq = NSPCPR
    nStrSave = UBOUND(TRCSRC,1)
    ALLOCATE (strReq(0:nStrSave))
    strReq = TRCSRC(0:nStrSave)
    isTaken = .TRUE.

    ncQuiet = netcdfOutput == 1 .AND. .NOT. NLERG
    IF (NLERG) WRITE (IUNOUT,*) 'NLERG: THE VOLUMES FOUND BY THE ERGODIC PRINCIPLE ARE ONLY PRINTED'
    CALL EIRENE_NCOUT_HIDE
#endif

  END SUBROUTINE EIRENE_NCOUT_TAKE


  !> Called by an interface to a plasma code that gives its diagnostics (TRCINT)
  !! to this module. The text of all other interfaces is not changed.
  SUBROUTINE EIRENE_NCOUT_INTERFACE
    USE EIRMOD_CTRCEI, ONLY: TRCINT

    IF (hasIntHooks .OR. .NOT.isTaken) RETURN
    hasIntHooks = .TRUE.
    ncAsk%TRCINT = TRCINT
    IF (ncQuiet) TRCINT = .FALSE.

  END SUBROUTINE EIRENE_NCOUT_INTERFACE


  !> Switches the requests for the text output off (only netCDF output).
  !!
  !! Not switched off: TRCPLT and TRCFLE, which only give messages, TRCHST,
  !! which is needed to follow the histories, and TRCHKTIM, which is needed to
  !! collect the times (their text is suppressed where it is printed).
  SUBROUTINE EIRENE_NCOUT_HIDE
    USE EIRMOD_CTRCEI

    IF (.NOT. (ncQuiet .AND. isTaken) .OR. isHidden) RETURN
    IF (.NOT. ALLOCATED(trcSave)) ALLOCATE (trcSave(SIZE(LTRCEI)))
    trcSave = LTRCEI
    TRCNAL = .FALSE.
    TRCMOD = .FALSE.
    TRCSIG = .FALSE.
    TRCGRD = .FALSE.
    TRCSUR = .FALSE.
    TRCREF = .FALSE.
    TRCAMD = .FALSE.
    IF (ncAsk%TRCINT) TRCINT = .FALSE.
    TRCLST = .FALSE.
    TRCSOU = .FALSE.
    TRCREC = .FALSE.
    TRCTIM = .FALSE.
    TRCBLA = .FALSE.
    TRCBLM = .FALSE.
    TRCBLI = .FALSE.
    TRCBLPH = .FALSE.
    TRCBLP = .FALSE.
    TRCBLE = .FALSE.
    TRCTAL = .FALSE.
    TRCCEN = .FALSE.
    TRCRNF = .FALSE.
    TRCSCL = .FALSE.
    TRCSRC = .FALSE.
    NVOLPR = 0
    NSURPR = 0
    NSPCPR = 0
    isHidden = .TRUE.

  END SUBROUTINE EIRENE_NCOUT_HIDE


  !> Shows the original requests again, for the copy of the input data that is
  !! written in JSON format.
  SUBROUTINE EIRENE_NCOUT_SHOW
    USE EIRMOD_CTRCEI

    IF (.NOT. isHidden) RETURN
    LTRCEI = trcSave
    TRCSRC(0:nStrSave) = strReq
    NVOLPR = nVolReq
    NSURPR = nSrfReq
    NSPCPR = nSpcReq
    isHidden = .FALSE.

  END SUBROUTINE EIRENE_NCOUT_SHOW


#ifndef NO_CDF

  !=============================================================================
  ! Files, dimensions and variables
  !=============================================================================

  !> Checks the status of a netCDF call. After an error the file is closed and
  !! not used any more in this time step; the run goes on.
  LOGICAL FUNCTION ncBad (iFile, iStat, what)
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    INTEGER, INTENT(IN) :: iFile, iStat
    CHARACTER(LEN=*), INTENT(IN) :: what

    INTEGER :: iDummy

    ncBad = iStat /= NF_NOERR
    IF (.NOT. ncBad) RETURN
    WRITE (IUNOUT,*) 'WARNING: NETCDF FILE ', TRIM(fileName(iFile)), ' IS NOT WRITTEN: '
    WRITE (IUNOUT,*) TRIM(NF_STRERROR(iStat)), ' (', TRIM(what), ')'
    IF (ncFile(iFile)%ncid >= 0) iDummy = NF_CLOSE(ncFile(iFile)%ncid)
    ncFile(iFile)%ncid = -1
    ncFile(iFile)%isBad = .TRUE.

  END FUNCTION ncBad


  !> Opens a file, if it is not open. It is made new by the first call in every
  !! time step (NETCDF_APPEND 0), or by the first call in this run of the
  !! program (NETCDF_APPEND 1, and eirene_setup.nc).
  RECURSIVE LOGICAL FUNCTION ncOpen (iFile) RESULT (isOpen)
    USE EIRMOD_PARMMOD, ONLY: EIRENE_VERSION_STRING
    USE EIRMOD_CTEXT, ONLY: TXTRUN
    INTEGER, INTENT(IN) :: iFile

    INTEGER :: iStat, idDim
    LOGICAL :: isNew
    CHARACTER(LEN=8) :: day
    CHARACTER(LEN=10) :: hour
    CHARACTER(LEN=19) :: date

    isOpen = .FALSE.
    IF (ncFile(iFile)%isBad) RETURN
    IF (ncFile(iFile)%ncid >= 0) THEN
      isOpen = .TRUE.
      RETURN
    END IF

    isNew = .NOT. ncFile(iFile)%isMade .OR. &
            (.NOT. ncFile(iFile)%isBegun .AND. .NOT. isAppend .AND. iFile /= F_SET)
    IF (isNew) THEN
      iStat = NF_CREATE(TRIM(fileName(iFile)), IOR(NF_CLOBBER,NF_NETCDF4), ncFile(iFile)%ncid)
      IF (iStat /= NF_NOERR) ncFile(iFile)%ncid = -1
      IF (ncBad(iFile, iStat, 'create')) RETURN
      ncFile(iFile)%hasTime = isAppend .AND. iFile /= F_SET
      WHERE (tabDef%iFile == iFile) ncTable%nDone = 0
      iStat = NF_PUT_ATT_TEXT(ncFile(iFile)%ncid, NF_GLOBAL, 'title', &
                              LEN_TRIM(fileText(iFile)), TRIM(fileText(iFile)))
      IF (ncBad(iFile, iStat, 'title')) RETURN
      CALL ncAtt(iFile, 'run_title', TXTRUN)
      CALL ncAtt(iFile, 'source', 'EIRENE version '//EIRENE_VERSION_STRING)
      CALL ncAtt(iFile, 'convention', 'index 0 of stratum and of a species is the sum; '// &
                 'fill value: not requested or not available')
      IF (ncFile(iFile)%hasTime) THEN
        iStat = NF_DEF_DIM(ncFile(iFile)%ncid, 'time', NF_UNLIMITED, idDim)
        IF (ncBad(iFile, iStat, 'time')) RETURN
      END IF
      ncFile(iFile)%isMade = .TRUE.
    ELSE
      iStat = NF_OPEN(TRIM(fileName(iFile)), NF_WRITE, ncFile(iFile)%ncid)
      IF (iStat /= NF_NOERR) ncFile(iFile)%ncid = -1
      IF (ncBad(iFile, iStat, 'open')) RETURN
    END IF
    isOpen = .TRUE.

    IF (.NOT. ncFile(iFile)%isBegun) THEN
      ncFile(iFile)%isBegun = .TRUE.
      CALL DATE_AND_TIME (day, hour)
      date = day(1:4)//'-'//day(5:6)//'-'//day(7:8)//' '//hour(1:2)//':'//hour(3:4)//':'//hour(5:6)
      CALL ncText(iFile, 'date', ' ', [date], 19, 'date and time of writing')
      CALL ncInt(iFile, 'eirene_call', ' ', [iCallRun], 'number of the EIRENE call in this run of the program')
      CALL ncInt(iFile, 'time_step', ' ', [iStepRun], &
                 'number of the time step (stationary: EIRENE call) in this run of the program')
      CALL ncInt(iFile, 'time_cycle', ' ', [iStepEir], 'number of the time cycle of EIRENE (ITIMV)')
      IF (isTimeDep) THEN
        IF (ncFile(iFile)%hasTime) &
          CALL ncPut(iFile, 'time', ' ', [timeEnd], 'time at the end of the time step', 's')
        CALL ncPut(iFile, 'time_start', ' ', [timeStart], 'time at the start of the time step', 's')
        CALL ncPut(iFile, 'time_end', ' ', [timeEnd], 'time at the end of the time step', 's')
      END IF
    END IF
    CALL ncInt(iFile, 'iteration', ' ', [iIterEir], 'number of the internal iteration of EIRENE')
    isOpen = ncFile(iFile)%ncid >= 0

  END FUNCTION ncOpen


  !> Closes all files that are open.
  SUBROUTINE ncCloseAll

    INTEGER :: iFile, iStat

    DO iFile = 1, N_FILE
      IF (ncFile(iFile)%ncid < 0) CYCLE
      iStat = NF_CLOSE(ncFile(iFile)%ncid)
      ncFile(iFile)%ncid = -1
      IF (ncBad(iFile, iStat, 'close')) CYCLE
    END DO

  END SUBROUTINE ncCloseAll


  !> Writes a global text attribute.
  SUBROUTINE ncAtt (iFile, name, text)
    INTEGER, INTENT(IN) :: iFile
    CHARACTER(LEN=*), INTENT(IN) :: name, text

    INTEGER :: iStat

    IF (ncFile(iFile)%ncid < 0) RETURN
    iStat = NF_PUT_ATT_TEXT(ncFile(iFile)%ncid, NF_GLOBAL, name, MAX(1,LEN_TRIM(text)), &
                            ncClean(text))
    IF (ncBad(iFile, iStat, name)) RETURN

  END SUBROUTINE ncAtt


  !> Replaces everything that is not a printable character by a blank.
  FUNCTION ncClean (text) RESULT (clean)
    CHARACTER(LEN=*), INTENT(IN) :: text
    CHARACTER(LEN=LEN(text)) :: clean

    INTEGER :: i

    clean = text
    DO i = 1, LEN(text)
      IF (IACHAR(text(i:i)) < 32 .OR. IACHAR(text(i:i)) > 126) clean(i:i) = ' '
    END DO

  END FUNCTION ncClean


  !> Length of a dimension of the files, -1 if the name is not known.
  INTEGER FUNCTION ncLength (name)
    USE EIRMOD_COMUSR, ONLY: NATMI, NMOLI, NIONI, NPHOTI, NPLSI, NSPTOT, NADSI, NALSI, NAIN => NAINI
    USE EIRMOD_COUTAU, ONLY: NFSTVI
    USE EIRMOD_COMSOU, ONLY: NSTRAI
    USE EIRMOD_CGRID, ONLY: NSBOX, NSBOX_TAL
    CHARACTER(LEN=*), INTENT(IN) :: name

    SELECT CASE (name)
      CASE ('stratum')
        ncLength = NSTRAI+1
      CASE ('atom', 'from_atom')
        ncLength = NATMI+1
      CASE ('molecule', 'from_molecule')
        ncLength = NMOLI+1
      CASE ('test_ion', 'from_test_ion')
        ncLength = NIONI+1
      CASE ('photon', 'from_photon')
        ncLength = NPHOTI+1
      CASE ('bulk_ion', 'from_bulk_ion')
        ncLength = NPLSI+1
      CASE ('species')
        ncLength = NSPTOT+1
      CASE ('particle_type')
        ncLength = 5
      CASE ('component')
        ncLength = 3
      CASE ('addv_index')
        ncLength = NFSTVI(57)
      CASE ('colv_index')
        ncLength = NFSTVI(58)
      CASE ('snapv_index')
        ncLength = NFSTVI(59)
      CASE ('copv_index')
        ncLength = NFSTVI(60)
      CASE ('bgkv_index')
        ncLength = NFSTVI(61)
      CASE ('algv_index')
        ncLength = NFSTVI(62)
      CASE ('adds_index')
        ncLength = NADSI
      CASE ('algs_index')
        ncLength = NALSI
      CASE ('adin_index')
        ncLength = NAIN
      CASE ('cell')
        ncLength = NSBOX
      CASE ('tally_cell')
        ncLength = NSBOX_TAL
      CASE ('surface')
        ncLength = ncSurfaces()
      CASE DEFAULT
        ncLength = ncOther(name)
    END SELECT

  END FUNCTION ncLength


  !> Sets the length of a dimension that is not in the list of ncLength.
  SUBROUTINE ncSetDim (name, nLen)
    CHARACTER(LEN=*), INTENT(IN) :: name
    INTEGER, INTENT(IN) :: nLen

    INTEGER :: i

    DO i = 1, nOther
      IF (otherName(i) == name) EXIT
    END DO
    IF (i > M_OTHER) RETURN
    nOther = MAX(nOther,i)
    otherName(i) = name
    otherLen(i) = nLen

  END SUBROUTINE ncSetDim


  !> Length of a dimension set by ncSetDim, or of a text dimension (text_NN).
  INTEGER FUNCTION ncOther (name)
    CHARACTER(LEN=*), INTENT(IN) :: name

    INTEGER :: i, iStat

    ncOther = -1
    IF (name(1:MIN(5,LEN(name))) == 'text_') THEN
      READ (name(6:),*,IOSTAT=iStat) ncOther
      IF (iStat /= 0) ncOther = -1
      RETURN
    END IF
    DO i = 1, nOther
      IF (otherName(i) == name) ncOther = otherLen(i)
    END DO

  END FUNCTION ncOther


  !> Number of surfaces: additional surfaces and non-default standard surfaces.
  !! In the time-dependent mode the last one is the time horizon.
  INTEGER FUNCTION ncSurfaces ()
    USE EIRMOD_PARMMOD, ONLY: NLIM
    USE EIRMOD_CLGIN, ONLY: NSTSI

    ncSurfaces = NLIM+NSTSI

  END FUNCTION ncSurfaces


  !> Number of surface no. i as in the input and in the text output: positive
  !! for an additional surface, negative for a non-default standard surface.
  INTEGER FUNCTION ncSurfaceNo (i)
    USE EIRMOD_PARMMOD, ONLY: NLIM
    INTEGER, INTENT(IN) :: i

    ncSurfaceNo = i
    IF (i > NLIM) ncSurfaceNo = NLIM-i

  END FUNCTION ncSurfaceNo


  !> Finds or makes the dimensions and the variable.
  !!
  !! dims: names of the dimensions, slowest first, as in the listing of ncdump.
  !! The time dimension is added by itself, except for data that are the same
  !! in all time steps (isFixed); these are written only once per file.
  !! On return iVar is the netCDF number of the variable, or -1 if nothing must
  !! be written.
  RECURSIVE SUBROUTINE ncDefine (iFile, name, dims, nType, about, unit, isFixed, nDim, nLen, iVar)
    INTEGER, INTENT(IN) :: iFile, nType
    CHARACTER(LEN=*), INTENT(IN) :: name, dims, about, unit
    LOGICAL, INTENT(IN) :: isFixed
    INTEGER, INTENT(OUT) :: nDim, nLen(M_DIM), iVar

    CHARACTER(LEN=L_NAME) :: dimName(M_DIM), newDim(M_DIM)
    INTEGER :: i, k, iStat, idDim(M_DIM), chunk(M_DIM), nNew, ncid, nAll
    LOGICAL :: isNew

    iVar = -1
    nDim = 0
    nLen = 0
    IF (.NOT. ncOpen(iFile)) RETURN
    ncid = ncFile(iFile)%ncid

    ! names of the dimensions
    i = 1
    DO WHILE (i <= LEN_TRIM(dims))
      IF (dims(i:i) == ' ') THEN
        i = i+1
        CYCLE
      END IF
      k = INDEX(dims(i:)//' ',' ')-1
      nDim = nDim+1
      dimName(nDim) = dims(i:i+k-1)
      nLen(nDim) = ncLength(TRIM(dimName(nDim)))
      IF (nLen(nDim) <= 0) RETURN
      i = i+k
    END DO

    iStat = NF_INQ_VARID(ncid, name, iVar)
    IF (iStat == NF_NOERR) THEN
      IF (isFixed) iVar = -1
      RETURN
    END IF
    iVar = -1

    ! dimensions, in the order of Fortran: fastest first
    nNew = 0
    DO i = 1, nDim
      iStat = NF_INQ_DIMID(ncid, TRIM(dimName(i)), idDim(nDim+1-i))
      isNew = iStat /= NF_NOERR
      IF (isNew) THEN
        iStat = NF_DEF_DIM(ncid, TRIM(dimName(i)), nLen(i), idDim(nDim+1-i))
        IF (ncBad(iFile, iStat, dimName(i))) RETURN
        nNew = nNew+1
        newDim(nNew) = dimName(i)
      END IF
    END DO
    nAll = nDim
    IF (ncFile(iFile)%hasTime .AND. .NOT. isFixed) THEN
      nAll = nDim+1
      iStat = NF_INQ_DIMID(ncid, 'time', idDim(nAll))
      IF (ncBad(iFile, iStat, 'time')) RETURN
    END IF

    ! variable
    iStat = NF_DEF_VAR(ncid, name, nType, nAll, idDim, iVar)
    IF (iStat /= NF_NOERR) iVar = -1
    IF (ncBad(iFile, iStat, name)) RETURN
    IF (LEN_TRIM(about) > 0) THEN
      iStat = NF_PUT_ATT_TEXT(ncid, iVar, 'long_name', LEN_TRIM(about), ncClean(TRIM(about)))
    END IF
    IF (LEN_TRIM(unit) > 0) THEN
      iStat = NF_PUT_ATT_TEXT(ncid, iVar, 'units', LEN_TRIM(ADJUSTL(unit)), ncClean(TRIM(ADJUSTL(unit))))
    END IF
    IF (nType == NF_DOUBLE) THEN
      iStat = NF_PUT_ATT_DOUBLE(ncid, iVar, '_FillValue', NF_DOUBLE, 1, [NF_FILL_DOUBLE])
      IF (ncBad(iFile, iStat, name)) RETURN
    ELSE IF (nType == NF_INT) THEN
      iStat = NF_PUT_ATT_INT(ncid, iVar, '_FillValue', NF_INT, 1, [NF_FILL_INT])
      IF (ncBad(iFile, iStat, name)) RETURN
    ELSE
      iStat = NF_PUT_ATT_TEXT(ncid, iVar, '_Encoding', 5, 'ascii')
    END IF
    ! profiles: one block of the file per profile, so that a profile which is
    ! not requested takes no space
    IF (nAll > 1 .AND. nType /= NF_CHAR) THEN
      IF (nLen(nDim) >= 200) THEN
        chunk = 1
        chunk(1) = nLen(nDim)
        iStat = NF_DEF_VAR_CHUNKING(ncid, iVar, NF_CHUNKED, chunk)
        IF (ncBad(iFile, iStat, name)) RETURN
      END IF
    END IF

    ! numbers and names that belong to the new dimensions
    DO i = 1, nNew
      CALL ncLabel(iFile, TRIM(newDim(i)))
    END DO
    IF (ncFile(iFile)%ncid < 0) iVar = -1

  END SUBROUTINE ncDefine


  !> Position in the file: at fixes the first dimensions (first position is 1),
  !! the others are written completely.
  SUBROUTINE ncPlace (iFile, isFixed, nDim, nLen, nVal, iStart, nCount, isGood, at)
    INTEGER, INTENT(IN) :: iFile, nDim, nLen(M_DIM), nVal
    LOGICAL, INTENT(IN) :: isFixed
    INTEGER, INTENT(OUT) :: iStart(M_DIM), nCount(M_DIM)
    LOGICAL, INTENT(OUT) :: isGood
    INTEGER, INTENT(IN), OPTIONAL :: at(:)

    INTEGER :: i, nAt

    nAt = 0
    IF (PRESENT(at)) nAt = SIZE(at)
    iStart = 1
    nCount = 1
    isGood = nAt <= nDim
    DO i = 1, nDim
      IF (i <= nAt) THEN
        iStart(nDim+1-i) = at(i)
        isGood = isGood .AND. at(i) >= 1 .AND. at(i) <= nLen(i)
      ELSE
        nCount(nDim+1-i) = nLen(i)
      END IF
    END DO
    IF (ncFile(iFile)%hasTime .AND. .NOT. isFixed) iStart(nDim+1) = iStepRun
    isGood = isGood .AND. PRODUCT(nCount) == nVal

  END SUBROUTINE ncPlace


  !> Writes real numbers. The variable is defined by the first call; val holds
  !! the values with the last dimension running fastest.
  RECURSIVE SUBROUTINE ncPut (iFile, name, dims, val, about, unit, at, isFixed)
    INTEGER, INTENT(IN) :: iFile
    CHARACTER(LEN=*), INTENT(IN) :: name, dims
    REAL(DP), INTENT(IN) :: val(:)
    CHARACTER(LEN=*), INTENT(IN) :: about
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: unit
    INTEGER, INTENT(IN), OPTIONAL :: at(:)
    LOGICAL, INTENT(IN), OPTIONAL :: isFixed

    INTEGER :: nDim, nLen(M_DIM), iVar, iStart(M_DIM), nCount(M_DIM), iStat
    LOGICAL :: isGood, isOnce
    CHARACTER(LEN=L_TITLE) :: theUnit

    isOnce = .FALSE.
    IF (PRESENT(isFixed)) isOnce = isFixed
    theUnit = ' '
    IF (PRESENT(unit)) theUnit = unit
    CALL ncDefine(iFile, name, dims, NF_DOUBLE, about, theUnit, isOnce, nDim, nLen, iVar)
    IF (iVar < 0) RETURN
    CALL ncPlace(iFile, isOnce, nDim, nLen, SIZE(val), iStart, nCount, isGood, at)
    IF (.NOT. isGood) THEN
      CALL ncWrong(iFile, name)
      RETURN
    END IF
    iStat = NF_PUT_VARA_DOUBLE(ncFile(iFile)%ncid, iVar, iStart, nCount, val)
    IF (ncBad(iFile, iStat, name)) RETURN

  END SUBROUTINE ncPut


  !> Writes integer numbers, as ncPut.
  RECURSIVE SUBROUTINE ncInt (iFile, name, dims, val, about, at, isFixed)
    INTEGER, INTENT(IN) :: iFile
    CHARACTER(LEN=*), INTENT(IN) :: name, dims
    INTEGER, INTENT(IN) :: val(:)
    CHARACTER(LEN=*), INTENT(IN) :: about
    INTEGER, INTENT(IN), OPTIONAL :: at(:)
    LOGICAL, INTENT(IN), OPTIONAL :: isFixed

    INTEGER :: nDim, nLen(M_DIM), iVar, iStart(M_DIM), nCount(M_DIM), iStat
    LOGICAL :: isGood, isOnce

    isOnce = .FALSE.
    IF (PRESENT(isFixed)) isOnce = isFixed
    CALL ncDefine(iFile, name, dims, NF_INT, about, ' ', isOnce, nDim, nLen, iVar)
    IF (iVar < 0) RETURN
    CALL ncPlace(iFile, isOnce, nDim, nLen, SIZE(val), iStart, nCount, isGood, at)
    IF (.NOT. isGood) THEN
      CALL ncWrong(iFile, name)
      RETURN
    END IF
    iStat = NF_PUT_VARA_INT(ncFile(iFile)%ncid, iVar, iStart, nCount, val)
    IF (ncBad(iFile, iStat, name)) RETURN

  END SUBROUTINE ncInt


  !> Writes texts of length nText, as ncPut. The length is one more dimension.
  RECURSIVE SUBROUTINE ncText (iFile, name, dims, val, nText, about, at, isFixed)
    INTEGER, INTENT(IN) :: iFile, nText
    CHARACTER(LEN=*), INTENT(IN) :: name, dims
    CHARACTER(LEN=*), INTENT(IN) :: val(:)
    CHARACTER(LEN=*), INTENT(IN) :: about
    INTEGER, INTENT(IN), OPTIONAL :: at(:)
    LOGICAL, INTENT(IN), OPTIONAL :: isFixed

    INTEGER :: nDim, nLen(M_DIM), iVar, iStart(M_DIM), nCount(M_DIM), iStat, i
    LOGICAL :: isGood, isOnce
    CHARACTER(LEN=8) :: number
    CHARACTER(LEN=:), ALLOCATABLE :: buffer
    CHARACTER(LEN=nText) :: one

    isOnce = .FALSE.
    IF (PRESENT(isFixed)) isOnce = isFixed
    WRITE (number,'(I0)') nText
    CALL ncDefine(iFile, name, TRIM(dims)//' text_'//TRIM(number), NF_CHAR, about, ' ', isOnce, &
                  nDim, nLen, iVar)
    IF (iVar < 0) RETURN
    CALL ncPlace(iFile, isOnce, nDim, nLen, nText*SIZE(val), iStart, nCount, isGood, at)
    IF (.NOT. isGood) THEN
      CALL ncWrong(iFile, name)
      RETURN
    END IF
    ALLOCATE (CHARACTER(LEN=nText*SIZE(val)) :: buffer)
    DO i = 1, SIZE(val)
      one = val(i)
      buffer((i-1)*nText+1:i*nText) = ncClean(one)
    END DO
    iStat = NF_PUT_VARA_TEXT(ncFile(iFile)%ncid, iVar, iStart, nCount, buffer)
    IF (ncBad(iFile, iStat, name)) RETURN

  END SUBROUTINE ncText


  !> Message for a variable whose size does not fit; it is left out.
  SUBROUTINE ncWrong (iFile, name)
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    INTEGER, INTENT(IN) :: iFile
    CHARACTER(LEN=*), INTENT(IN) :: name

    WRITE (IUNOUT,*) 'WARNING: ', TRIM(fileName(iFile)), ': WRONG SIZE, NOT WRITTEN: ', name

  END SUBROUTINE ncWrong


  !> Writes the numbers and names that belong to a dimension.
  RECURSIVE SUBROUTINE ncLabel (iFile, name)
    USE EIRMOD_COMUSR
    USE EIRMOD_COMSOU, ONLY: NSTRAI
    USE EIRMOD_CTEXT, ONLY: TXTSOU, TXTSFL
    USE EIRMOD_CGRID, ONLY: NSBOX
    USE EIRMOD_CGEOM, ONLY: NCLTAL
    INTEGER, INTENT(IN) :: iFile
    CHARACTER(LEN=*), INTENT(IN) :: name

    INTEGER :: i, n, iOff
    CHARACTER(LEN=72), ALLOCATABLE :: text(:)

    n = ncLength(name)
    SELECT CASE (name)
      CASE ('stratum')
        ALLOCATE (text(0:NSTRAI))
        text(0) = 'sum over strata'
        text(1:NSTRAI) = TXTSOU(1:NSTRAI)
        CALL ncInt(iFile, name, name, [(i,i=0,n-1)], 'number of the stratum, 0: sum over strata', &
                   isFixed=.TRUE.)
        CALL ncText(iFile, 'stratum_name', name, text, 72, 'name of the stratum', isFixed=.TRUE.)
      CASE ('atom', 'molecule', 'test_ion', 'photon', 'bulk_ion', 'species')
        ALLOCATE (text(0:n-1))
        iOff = 0
        IF (name == 'atom') iOff = NSPH
        IF (name == 'molecule') iOff = NSPA
        IF (name == 'test_ion') iOff = NSPAM
        IF (name == 'bulk_ion') iOff = NSPAMI
        text(0) = 'sum'
        DO i = 1, n-1
          text(i) = TEXTS(iOff+i)
        END DO
        CALL ncInt(iFile, name, name, [(i,i=0,n-1)], 'number of the species, 0: sum over species', &
                   isFixed=.TRUE.)
        CALL ncText(iFile, name//'_name', name, text, 8, 'name of the species', isFixed=.TRUE.)
        CALL ncInt(iFile, name//'_nuclei', name, [0,(NPRT(iOff+i),i=1,n-1)], &
                   'number of nuclei per particle', isFixed=.TRUE.)
      CASE ('from_atom', 'from_molecule', 'from_test_ion', 'from_photon', 'from_bulk_ion')
        CALL ncInt(iFile, name, name, [(i,i=0,n-1)], &
                   'number of the species of the incident or colliding particle, 0: sum over species', &
                   isFixed=.TRUE.)
      CASE ('particle_type')
        CALL ncText(iFile, 'particle_type_name', name, typeName, 16, 'type of particle', isFixed=.TRUE.)
      CASE ('component')
        CALL ncText(iFile, 'component_name', name, dirName, 16, 'direction with respect to the magnetic field', &
                    isFixed=.TRUE.)
      CASE ('surface')
        ALLOCATE (text(n))
        text = TXTSFL(1:n)
        CALL ncInt(iFile, name, name, [(ncSurfaceNo(i),i=1,n)], 'number of the surface as in the input: '// &
                   'positive: additional surface, negative: non-default standard surface', &
                   isFixed=.TRUE.)
        CALL ncText(iFile, 'surface_name', name, text, 72, 'name of the surface', isFixed=.TRUE.)
      CASE ('tally_cell')
        IF (ncLength('cell') /= n) &
          CALL ncInt(iFile, 'cell_tally_cell', 'cell', NCLTAL(1:NSBOX), &
                     'number of the cell of the coarse tally grid that holds the cell', isFixed=.TRUE.)
    END SELECT

  END SUBROUTINE ncLabel

  !=============================================================================
  ! Results: summary and global balances
  !=============================================================================

  !> Run summary of one stratum (iStr = 0: sum over strata). isLoaded is .TRUE.
  !! if the surface data of this stratum are in the storage.
  SUBROUTINE putSummary (iStr, isLoaded)
    USE EIRMOD_PARMMOD, ONLY: NLIMPS
    USE EIRMOD_COMSOU
    USE EIRMOD_COMUSR, ONLY: NSPTOT, NPRT
    USE EIRMOD_COUTAU, ONLY: XMCP, FLUXT, PTRASH, ETRASH
    USE EIRMOD_CESTIM, ONLY: SPUMP, LIVTALS
    INTEGER, INTENT(IN) :: iStr
    LOGICAL, INTENT(IN) :: isLoaded

    INTEGER :: is, j, n
    REAL(DP), ALLOCATABLE :: pumped(:,:), allSurf(:)

    IF (iStr > 0) THEN
      CALL ncInt(F_SUM, 'NLPNT', 'stratum', [ncBit(NLPNT(iStr))], '1: point source', [iStr+1])
      CALL ncInt(F_SUM, 'NLLNE', 'stratum', [ncBit(NLLNE(iStr))], '1: line source', [iStr+1])
      CALL ncInt(F_SUM, 'NLSRF', 'stratum', [ncBit(NLSRF(iStr))], '1: surface source', [iStr+1])
      CALL ncInt(F_SUM, 'NLVOL', 'stratum', [ncBit(NLVOL(iStr))], '1: volume source', [iStr+1])
      CALL ncInt(F_SUM, 'NLPHOT', 'stratum', [ncBit(NLPHOT(iStr))], '1: source of photons', [iStr+1])
      CALL ncInt(F_SUM, 'NLATM', 'stratum', [ncBit(NLATM(iStr))], '1: source of atoms', [iStr+1])
      CALL ncInt(F_SUM, 'NLMOL', 'stratum', [ncBit(NLMOL(iStr))], '1: source of molecules', [iStr+1])
      CALL ncInt(F_SUM, 'NLION', 'stratum', [ncBit(NLION(iStr))], '1: source of test ions', [iStr+1])
      CALL ncInt(F_SUM, 'NLPLS', 'stratum', [ncBit(NLPLS(iStr))], '1: source of bulk ions', [iStr+1])
      CALL ncInt(F_SUM, 'NSPEZ', 'stratum', [NSPEZ(iStr)], 'species index of the source particles', [iStr+1])
    END IF
    CALL ncPut(F_SUM, 'XMCP', 'stratum', [XMCP(iStr)], 'number of Monte Carlo histories', '1', [iStr+1])
    IF (XMCP(iStr) < 1._DP) RETURN
    CALL ncPut(F_SUM, 'FLUXT', 'stratum', [FLUXT(iStr)], &
               'influx of test particles from the source, divided by 1.602E-19: atomic flux per second', &
               'AMP', [iStr+1])
    CALL ncPut(F_SUM, 'PTRASH', 'stratum', [PTRASH(iStr)], 'particles absorbed due to errors', 'AMP', [iStr+1])
    CALL ncPut(F_SUM, 'ETRASH', 'stratum', [ETRASH(iStr)], 'energy absorbed due to errors', 'WATT', [iStr+1])

    IF (.NOT. (isLoaded .AND. LIVTALS(84))) RETURN
    n = ncSurfaces()
    ALLOCATE (pumped(n,0:NSPTOT), allSurf(0:NSPTOT))
    pumped = 0._DP
    allSurf = 0._DP
    DO j = 1, NLIMPS
      DO is = 1, NSPTOT
        IF (j <= n) pumped(j,is) = SPUMP(is,j)
        IF (SPUMP(is,j) > 0._DP) allSurf(is) = allSurf(is)+SPUMP(is,j)*NPRT(is)
      END DO
    END DO
    allSurf(0) = SUM(allSurf(1:NSPTOT))
    DO is = 1, NSPTOT
      CALL ncPut(F_SUM, 'SPUMP', 'stratum species surface', pumped(:,is), &
                 'pumped flux: flux of test particles removed at the surface', 'AMP', [iStr+1,is+1])
    END DO
    CALL ncPut(F_SUM, 'pumped_flux', 'stratum species', allSurf, &
               'pumped flux of all surfaces, counted in nuclei', 'AMP', [iStr+1])

  END SUBROUTINE putSummary


  !> 1 for .TRUE., 0 for .FALSE.
  ELEMENTAL INTEGER FUNCTION ncBit (isOn)
    LOGICAL, INTENT(IN) :: isOn

    ncBit = MERGE(1, 0, isOn)

  END FUNCTION ncBit


  !> Sets the sums of a balance to zero.
  SUBROUTINE balStart

    balDif = 0._DP
    balTot = 0._DP

  END SUBROUTINE balStart


  !> Adds a term without species to a balance.
  SUBROUTINE balAdd (val)
    REAL(DP), INTENT(IN) :: val

    balDif(0) = balDif(0)+val
    balTot(0) = balTot(0)+ABS(val)

  END SUBROUTINE balAdd


  !> Largest number of species of one type (size of the storage).
  INTEGER FUNCTION ncMaxSpecies (kind)
    USE EIRMOD_PARMMOD, ONLY: NATM, NMOL, NION, NPHOT, NPLS
    CHARACTER(LEN=*), INTENT(IN) :: kind

    SELECT CASE (kind)
      CASE ('atom')
        ncMaxSpecies = NATM
      CASE ('molecule')
        ncMaxSpecies = NMOL
      CASE ('test_ion')
        ncMaxSpecies = NION
      CASE ('photon')
        ncMaxSpecies = NPHOT
      CASE DEFAULT
        ncMaxSpecies = NPLS
    END SELECT

  END FUNCTION ncMaxSpecies


  !> One term of a balance, resolved by species: index 0 is the sum. If the
  !! storage also distinguishes the species of the incident particle (from), a
  !! second variable (name_by_source) holds this distinction.
  SUBROUTINE balTerm (iStr, name, isOn, row, kind, from, about, isSummed, unit)
    INTEGER, INTENT(IN) :: iStr
    CHARACTER(LEN=*), INTENT(IN) :: name, kind, from, about
    LOGICAL, INTENT(IN) :: isOn, isSummed
    REAL(DP), INTENT(IN) :: row(0:)
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: unit

    INTEGER :: n, nMax, k
    CHARACTER(LEN=8) :: theUnit

    n = ncLength(kind)-1
    IF (n < 1) RETURN
    nMax = ncMaxSpecies(kind)
    theUnit = 'AMP'
    IF (PRESENT(unit)) theUnit = unit
    IF (isSummed) THEN
      IF (theUnit == 'AMP') THEN
        balDif(0:n) = balDif(0:n)+row(0:n)
        balTot(0:n) = balTot(0:n)+ABS(row(0:n))
      ELSE
        CALL balAdd(row(0))
      END IF
    END IF
    IF (.NOT. isOn) RETURN
    CALL ncPut(F_BAL, name, 'stratum '//kind, row(0:n), about, theUnit, [iStr+1])
    IF (from == ' ') RETURN
    IF (SIZE(row) <= nMax+1) RETURN
    DO k = 0, MIN(ncLength(from), SIZE(row)/(nMax+1))-1
      CALL ncPut(F_BAL, name//'_by_source', 'stratum from_'//from//' '//kind, &
                 row(k*(nMax+1):k*(nMax+1)+n), about, theUnit, [iStr+1,k+1])
    END DO

  END SUBROUTINE balTerm


  !> One term of a balance without distinction of species.
  SUBROUTINE balFlux (iStr, name, isOn, val, about, unit, isSummed)
    INTEGER, INTENT(IN) :: iStr
    CHARACTER(LEN=*), INTENT(IN) :: name, about, unit
    LOGICAL, INTENT(IN) :: isOn
    REAL(DP), INTENT(IN) :: val
    LOGICAL, INTENT(IN), OPTIONAL :: isSummed

    IF (PRESENT(isSummed)) THEN
      IF (isSummed) CALL balAdd(val)
    END IF
    IF (isOn) CALL ncPut(F_BAL, name, 'stratum', [val], about, unit, [iStr+1])

  END SUBROUTINE balFlux


  !> Errors of a balance, absolute and relative, as in the text output: an error
  !! at the level of the round-off is set to zero.
  SUBROUTINE balErrors (iStr, kind, isEnergy)
    USE EIRMOD_CCONA, ONLY: EPS10, EPS60
    INTEGER, INTENT(IN) :: iStr
    CHARACTER(LEN=*), INTENT(IN) :: kind
    LOGICAL, INTENT(IN), OPTIONAL :: isEnergy

    INTEGER :: n
    REAL(DP) :: part(0:UBOUND(balDif,1))

    n = ncLength(kind)-1
    IF (PRESENT(isEnergy)) THEN
      balTot(0) = balTot(0)+EPS60
      part(0) = SIGN(1._DP,balDif(0))*MAX(0._DP,ABS(balDif(0))/balTot(0)*100._DP-1.E-5_DP)
      CALL ncPut(F_BAL, 'energy_error_rel_'//kind, 'stratum', part(0:0), &
                 'relative error of the energy balance', '%', [iStr+1])
      balDif(0) = part(0)/100._DP*balTot(0)
      CALL ncPut(F_BAL, 'energy_error_'//kind, 'stratum', balDif(0:0), &
                 'absolute error of the energy balance', 'WATT', [iStr+1])
      balErrE = balErrE+balDif(0)
      balSumE = balSumE+balTot(0)
    ELSE
      balTot(0:n) = balTot(0:n)+EPS60
      part(0:n) = SIGN(1._DP,balDif(0:n))*MAX(0._DP,ABS(balDif(0:n))/balTot(0:n)-EPS10)
      CALL ncPut(F_BAL, 'particle_error_rel_'//kind, 'stratum '//kind, part(0:n)*100._DP, &
                 'relative error of the particle balance', '%', [iStr+1])
      balDif(0:n) = part(0:n)*balTot(0:n)
      CALL ncPut(F_BAL, 'particle_error_'//kind, 'stratum '//kind, balDif(0:n), &
                 'absolute error of the particle balance', 'AMP', [iStr+1])
      balErrP = balErrP+balDif(0)
      balSumP = balSumP+balTot(0)
    END IF

  END SUBROUTINE balErrors


  !> Global particle and energy balances of one stratum (0: sum over strata).
  !! The terms are the same as in the text output (EIRENE_OUTEIR).
  SUBROUTINE putBalances (iStr)
    USE EIRMOD_CCONA, ONLY: EPS60
    USE EIRMOD_COUTAU
    USE EIRMOD_CSPEZ, ONLY: LOGATM, LOGMOL, LOGION, LOGPHOT, LOGPLS
    USE EIRMOD_CESTIM, ONLY: LIVTALV, LIVTALS
    INTEGER, INTENT(IN) :: iStr

    REAL(DP) :: dif, tot

    IF (.NOT. ALLOCATED(balDif)) THEN
      ALLOCATE (balDif(0:MAX(ncLength('atom'),ncLength('molecule'),ncLength('test_ion'), &
                             ncLength('photon'),ncLength('bulk_ion'))))
      ALLOCATE (balTot(0:UBOUND(balDif,1)))
    END IF
    balErrP = 0._DP
    balSumP = 0._DP
    balErrE = 0._DP
    balSumE = 0._DP

    CALL balFlux(iStr, 'FLUXT', .TRUE., FLUXT(iStr), 'influx of test particles from the source', 'AMP')

    ! atoms
    IF (ncAsk%TRCBLA .AND. LOGATM(0,iStr)) THEN
      CALL balStart
      CALL balTerm(iStr, 'WTOTA', .TRUE., &
                   WTOTA(:,iStr), 'atom', ' ', &
                   'atoms from the primary source', .TRUE.)
      CALL balTerm(iStr, 'PPATI', LIVTALV(75), &
                   PPATI(:,iStr), 'atom', ' ', &
                   'atoms from recombining bulk ions', .TRUE.)
      CALL balTerm(iStr, 'PAATI', LIVTALV(10), &
                   PAATI(:,iStr), 'atom', 'atom', &
                   'atoms born by atom - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PMATI', LIVTALV(16), &
                   PMATI(:,iStr), 'atom', 'molecule', &
                   'atoms born by molecule - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PIATI', LIVTALV(22), &
                   PIATI(:,iStr), 'atom', 'test_ion', &
                   'atoms born by test ion - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PPHATI', LIVTALV(28), &
                   PPHATI(:,iStr), 'atom', 'photon', &
                   'atoms born by photon - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PGENAI', LIVTALV(63), &
                   PGENAI(:,iStr), 'atom', ' ', &
                   'atoms lost due to the generation or fluid limit', .TRUE.)
      CALL balTerm(iStr, 'POTATI', LIVTALS(1), &
                   POTATI(:,iStr), 'atom', ' ', &
                   'atoms to the surfaces', .TRUE.)
      CALL balTerm(iStr, 'PRFAAI', LIVTALS(2), &
                   PRFAAI(:,iStr), 'atom', 'atom', &
                   'atoms from the surfaces, origin: atoms', .TRUE.)
      CALL balTerm(iStr, 'PRFMAI', LIVTALS(3), &
                   PRFMAI(:,iStr), 'atom', 'molecule', &
                   'atoms from the surfaces, origin: molecules', .TRUE.)
      CALL balTerm(iStr, 'PRFIAI', LIVTALS(4), &
                   PRFIAI(:,iStr), 'atom', 'test_ion', &
                   'atoms from the surfaces, origin: test ions', .TRUE.)
      CALL balTerm(iStr, 'PRFPHAI', LIVTALS(5), &
                   PRFPHAI(:,iStr), 'atom', 'photon', &
                   'atoms from the surfaces, origin: photons', .TRUE.)
      CALL balErrors(iStr, 'atom')
      CALL balTerm(iStr, 'SPTAATI', LIVTALS(51), &
                   SPTAATI(:,iStr), 'atom', 'atom', &
                   'atoms sputtered, origin: atoms', .FALSE.)
      CALL balTerm(iStr, 'SPTMATI', LIVTALS(52), &
                   SPTMATI(:,iStr), 'atom', 'molecule', &
                   'atoms sputtered, origin: molecules', .FALSE.)
      CALL balTerm(iStr, 'SPTIATI', LIVTALS(53), &
                   SPTIATI(:,iStr), 'atom', 'test_ion', &
                   'atoms sputtered, origin: test ions', .FALSE.)
      CALL balTerm(iStr, 'SPTPHATI', LIVTALS(54), &
                   SPTPHATI(:,iStr), 'atom', 'photon', &
                   'atoms sputtered, origin: photons', .FALSE.)
      CALL balTerm(iStr, 'SPTPATI', LIVTALS(55), &
                   SPTPATI(:,iStr), 'atom', 'bulk_ion', &
                   'atoms sputtered, origin: bulk ions', .FALSE.)
      CALL balFlux(iStr, 'sputtered_as_atom', .TRUE., &
                   SPTAATI(0,iStr)+SPTMATI(0,iStr)+SPTIATI(0,iStr)+ &
                   SPTPHATI(0,iStr)+SPTPATI(0,iStr), &
                   'total flux sputtered as atoms', 'AMP')
      CALL balFlux(iStr, 'SPTATTI', .TRUE., SPTATTI(iStr), &
                   'total flux sputtered by atoms', 'AMP')
      CALL balStart
      CALL balFlux(iStr, 'ETOTA', .TRUE., ETOTA(iStr), &
                   'energy flux of atoms from the primary source', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EPATI', LIVTALV(80), EPATI(iStr), &
                   'energy flux of atoms from recombining bulk ions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EAATI', LIVTALV(34), EAATI(iStr), &
                   'energy flux of atoms from atom - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EMATI', LIVTALV(40), EMATI(iStr), &
                   'energy flux of atoms from molecule - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EIATI', LIVTALV(46), EIATI(iStr), &
                   'energy flux of atoms from test ion - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EPHATI', LIVTALV(52), EPHATI(iStr), &
                   'energy flux of atoms from photon - plasma interactions', 'WATT', .TRUE.)
      CALL balTerm(iStr, 'EGENAI', LIVTALV(67), EGENAI(:,iStr), 'atom', ' ', &
                   'energy of atoms lost due to the generation or fluid limit', .TRUE., 'WATT')
      CALL balTerm(iStr, 'EOTATI', LIVTALS(26), EOTATI(:,iStr), 'atom', ' ', &
                   'energy of atoms to the surfaces', .TRUE., 'WATT')
      CALL balTerm(iStr, 'ERFAAI', LIVTALS(27), ERFAAI(:,iStr), 'atom', ' ', &
                   'energy of atoms from the surfaces, origin: atoms', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFMAI', LIVTALS(28), ERFMAI(:,iStr), 'atom', ' ', &
                   'energy of atoms from the surfaces, origin: molecules', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFIAI', LIVTALS(29), ERFIAI(:,iStr), 'atom', ' ', &
                   'energy of atoms from the surfaces, origin: test ions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFPHAI', LIVTALS(30), ERFPHAI(:,iStr), 'atom', ' ', &
                   'energy of atoms from the surfaces, origin: photons', .FALSE., 'WATT')
      ! reflected energy: the errors of the first three terms cancel, as in the text
      CALL balAdd(ERFAAI(0,iStr)+ERFMAI(0,iStr)+ERFIAI(0,iStr))
      CALL balAdd(ERFPHAI(0,iStr))
      CALL balFlux(iStr, 'ERFATI', .TRUE., &
                   ERFAAI(0,iStr)+ERFMAI(0,iStr)+ERFIAI(0,iStr)+ERFPHAI(0,iStr), &
                   'total energy of atoms from the surfaces', 'WATT')
      CALL balErrors(iStr, 'atom', .TRUE.)
    END IF

    ! molecules
    IF (ncAsk%TRCBLM .AND. LOGMOL(0,iStr)) THEN
      CALL balStart
      CALL balTerm(iStr, 'WTOTM', .TRUE., &
                   WTOTM(:,iStr), 'molecule', ' ', &
                   'molecules from the primary source', .TRUE.)
      CALL balTerm(iStr, 'PPMLI', LIVTALV(76), &
                   PPMLI(:,iStr), 'molecule', ' ', &
                   'molecules from recombining bulk ions', .TRUE.)
      CALL balTerm(iStr, 'PAMLI', LIVTALV(11), &
                   PAMLI(:,iStr), 'molecule', 'atom', &
                   'molecules born by atom - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PMMLI', LIVTALV(17), &
                   PMMLI(:,iStr), 'molecule', 'molecule', &
                   'molecules born by molecule - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PIMLI', LIVTALV(23), &
                   PIMLI(:,iStr), 'molecule', 'test_ion', &
                   'molecules born by test ion - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PPHMLI', LIVTALV(29), &
                   PPHMLI(:,iStr), 'molecule', 'photon', &
                   'molecules born by photon - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PGENMI', LIVTALV(64), &
                   PGENMI(:,iStr), 'molecule', ' ', &
                   'molecules lost due to the generation or fluid limit', .TRUE.)
      CALL balTerm(iStr, 'POTMLI', LIVTALS(7), &
                   POTMLI(:,iStr), 'molecule', ' ', &
                   'molecules to the surfaces', .TRUE.)
      CALL balTerm(iStr, 'PRFAMI', LIVTALS(8), &
                   PRFAMI(:,iStr), 'molecule', 'atom', &
                   'molecules from the surfaces, origin: atoms', .TRUE.)
      CALL balTerm(iStr, 'PRFMMI', LIVTALS(9), &
                   PRFMMI(:,iStr), 'molecule', 'molecule', &
                   'molecules from the surfaces, origin: molecules', .TRUE.)
      CALL balTerm(iStr, 'PRFIMI', LIVTALS(10), &
                   PRFIMI(:,iStr), 'molecule', 'test_ion', &
                   'molecules from the surfaces, origin: test ions', .TRUE.)
      CALL balTerm(iStr, 'PRFPHMI', LIVTALS(11), &
                   PRFPHMI(:,iStr), 'molecule', 'photon', &
                   'molecules from the surfaces, origin: photons', .TRUE.)
      CALL balErrors(iStr, 'molecule')
      CALL balTerm(iStr, 'SPTAMLI', LIVTALS(56), &
                   SPTAMLI(:,iStr), 'molecule', 'atom', &
                   'molecules sputtered, origin: atoms', .FALSE.)
      CALL balTerm(iStr, 'SPTMMLI', LIVTALS(57), &
                   SPTMMLI(:,iStr), 'molecule', 'molecule', &
                   'molecules sputtered, origin: molecules', .FALSE.)
      CALL balTerm(iStr, 'SPTIMLI', LIVTALS(58), &
                   SPTIMLI(:,iStr), 'molecule', 'test_ion', &
                   'molecules sputtered, origin: test ions', .FALSE.)
      CALL balTerm(iStr, 'SPTPHMLI', LIVTALS(59), &
                   SPTPHMLI(:,iStr), 'molecule', 'photon', &
                   'molecules sputtered, origin: photons', .FALSE.)
      CALL balTerm(iStr, 'SPTPMLI', LIVTALS(60), &
                   SPTPMLI(:,iStr), 'molecule', 'bulk_ion', &
                   'molecules sputtered, origin: bulk ions', .FALSE.)
      CALL balFlux(iStr, 'sputtered_as_molecule', .TRUE., &
                   SPTAMLI(0,iStr)+SPTMMLI(0,iStr)+SPTIMLI(0,iStr)+ &
                   SPTPHMLI(0,iStr)+SPTPMLI(0,iStr), &
                   'total flux sputtered as molecules', 'AMP')
      CALL balFlux(iStr, 'SPTMTTI', .TRUE., SPTMTTI(iStr), &
                   'total flux sputtered by molecules', 'AMP')
      CALL balStart
      CALL balFlux(iStr, 'ETOTM', .TRUE., ETOTM(iStr), &
                   'energy flux of molecules from the primary source', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EPMLI', LIVTALV(81), EPMLI(iStr), &
                   'energy flux of molecules from recombining bulk ions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EAMLI', LIVTALV(35), EAMLI(iStr), &
                   'energy flux of molecules from atom - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EMMLI', LIVTALV(41), EMMLI(iStr), &
                   'energy flux of molecules from molecule - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EIMLI', LIVTALV(47), EIMLI(iStr), &
                   'energy flux of molecules from test ion - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EPHMLI', LIVTALV(53), EPHMLI(iStr), &
                   'energy flux of molecules from photon - plasma interactions', 'WATT', .TRUE.)
      CALL balTerm(iStr, 'EGENMI', LIVTALV(68), EGENMI(:,iStr), 'molecule', ' ', &
                   'energy of molecules lost due to the generation or fluid limit', .TRUE., 'WATT')
      CALL balTerm(iStr, 'EOTMLI', LIVTALS(32), EOTMLI(:,iStr), 'molecule', ' ', &
                   'energy of molecules to the surfaces', .TRUE., 'WATT')
      CALL balTerm(iStr, 'ERFAMI', LIVTALS(33), ERFAMI(:,iStr), 'molecule', ' ', &
                   'energy of molecules from the surfaces, origin: atoms', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFMMI', LIVTALS(34), ERFMMI(:,iStr), 'molecule', ' ', &
                   'energy of molecules from the surfaces, origin: molecules', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFIMI', LIVTALS(35), ERFIMI(:,iStr), 'molecule', ' ', &
                   'energy of molecules from the surfaces, origin: test ions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFPHMI', LIVTALS(36), ERFPHMI(:,iStr), 'molecule', ' ', &
                   'energy of molecules from the surfaces, origin: photons', .FALSE., 'WATT')
      ! reflected energy: the errors of the first three terms cancel, as in the text
      CALL balAdd(ERFAMI(0,iStr)+ERFMMI(0,iStr)+ERFIMI(0,iStr))
      CALL balAdd(ERFPHMI(0,iStr))
      CALL balFlux(iStr, 'ERFMLI', .TRUE., &
                   ERFAMI(0,iStr)+ERFMMI(0,iStr)+ERFIMI(0,iStr)+ERFPHMI(0,iStr), &
                   'total energy of molecules from the surfaces', 'WATT')
      CALL balErrors(iStr, 'molecule', .TRUE.)
    END IF

    ! test ions
    IF (ncAsk%TRCBLI .AND. LOGION(0,iStr)) THEN
      CALL balStart
      CALL balTerm(iStr, 'WTOTI', .TRUE., &
                   WTOTI(:,iStr), 'test_ion', ' ', &
                   'test ions from the primary source', .TRUE.)
      CALL balTerm(iStr, 'PPIOI', LIVTALV(77), &
                   PPIOI(:,iStr), 'test_ion', ' ', &
                   'test ions from recombining bulk ions', .TRUE.)
      CALL balTerm(iStr, 'PAIOI', LIVTALV(12), &
                   PAIOI(:,iStr), 'test_ion', 'atom', &
                   'test ions born by atom - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PMIOI', LIVTALV(18), &
                   PMIOI(:,iStr), 'test_ion', 'molecule', &
                   'test ions born by molecule - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PIIOI', LIVTALV(24), &
                   PIIOI(:,iStr), 'test_ion', 'test_ion', &
                   'test ions born by test ion - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PPHIOI', LIVTALV(30), &
                   PPHIOI(:,iStr), 'test_ion', 'photon', &
                   'test ions born by photon - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PGENII', LIVTALV(65), &
                   PGENII(:,iStr), 'test_ion', ' ', &
                   'test ions lost due to the generation or fluid limit', .TRUE.)
      CALL balTerm(iStr, 'POTIOI', LIVTALS(13), &
                   POTIOI(:,iStr), 'test_ion', ' ', &
                   'test ions to the surfaces', .TRUE.)
      CALL balTerm(iStr, 'PRFAII', LIVTALS(14), &
                   PRFAII(:,iStr), 'test_ion', 'atom', &
                   'test ions from the surfaces, origin: atoms', .TRUE.)
      CALL balTerm(iStr, 'PRFMII', LIVTALS(15), &
                   PRFMII(:,iStr), 'test_ion', 'molecule', &
                   'test ions from the surfaces, origin: molecules', .TRUE.)
      CALL balTerm(iStr, 'PRFIII', LIVTALS(16), &
                   PRFIII(:,iStr), 'test_ion', 'test_ion', &
                   'test ions from the surfaces, origin: test ions', .TRUE.)
      CALL balTerm(iStr, 'PRFPHII', LIVTALS(17), &
                   PRFPHII(:,iStr), 'test_ion', 'photon', &
                   'test ions from the surfaces, origin: photons', .TRUE.)
      CALL balErrors(iStr, 'test_ion')
      CALL balTerm(iStr, 'SPTAIOI', LIVTALS(61), &
                   SPTAIOI(:,iStr), 'test_ion', 'atom', &
                   'test ions sputtered, origin: atoms', .FALSE.)
      CALL balTerm(iStr, 'SPTMIOI', LIVTALS(62), &
                   SPTMIOI(:,iStr), 'test_ion', 'molecule', &
                   'test ions sputtered, origin: molecules', .FALSE.)
      CALL balTerm(iStr, 'SPTIIOI', LIVTALS(63), &
                   SPTIIOI(:,iStr), 'test_ion', 'test_ion', &
                   'test ions sputtered, origin: test ions', .FALSE.)
      CALL balTerm(iStr, 'SPTPHIOI', LIVTALS(64), &
                   SPTPHIOI(:,iStr), 'test_ion', 'photon', &
                   'test ions sputtered, origin: photons', .FALSE.)
      CALL balTerm(iStr, 'SPTPIOI', LIVTALS(65), &
                   SPTPIOI(:,iStr), 'test_ion', 'bulk_ion', &
                   'test ions sputtered, origin: bulk ions', .FALSE.)
      CALL balFlux(iStr, 'sputtered_as_test_ion', .TRUE., &
                   SPTAIOI(0,iStr)+SPTMIOI(0,iStr)+SPTIIOI(0,iStr)+ &
                   SPTPHIOI(0,iStr)+SPTPIOI(0,iStr), &
                   'total flux sputtered as test ions', 'AMP')
      CALL balFlux(iStr, 'SPTITTI', .TRUE., SPTITTI(iStr), &
                   'total flux sputtered by test ions', 'AMP')
      CALL balStart
      CALL balFlux(iStr, 'ETOTI', .TRUE., ETOTI(iStr), &
                   'energy flux of test ions from the primary source', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EPIOI', LIVTALV(82), EPIOI(iStr), &
                   'energy flux of test ions from recombining bulk ions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EAIOI', LIVTALV(36), EAIOI(iStr), &
                   'energy flux of test ions from atom - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EMIOI', LIVTALV(42), EMIOI(iStr), &
                   'energy flux of test ions from molecule - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EIIOI', LIVTALV(48), EIIOI(iStr), &
                   'energy flux of test ions from test ion - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EPHIOI', LIVTALV(54), EPHIOI(iStr), &
                   'energy flux of test ions from photon - plasma interactions', 'WATT', .TRUE.)
      CALL balTerm(iStr, 'EELFI', .TRUE., EELFI(:,iStr), 'test_ion', ' ', &
                   'energy gained by test ions from the electric field', .TRUE., 'WATT')
      CALL balTerm(iStr, 'EGENII', LIVTALV(69), EGENII(:,iStr), 'test_ion', ' ', &
                   'energy of test ions lost due to the generation or fluid limit', .TRUE., 'WATT')
      CALL balTerm(iStr, 'EOTIOI', LIVTALS(38), EOTIOI(:,iStr), 'test_ion', ' ', &
                   'energy of test ions to the surfaces', .TRUE., 'WATT')
      CALL balTerm(iStr, 'ERFAII', LIVTALS(39), ERFAII(:,iStr), 'test_ion', ' ', &
                   'energy of test ions from the surfaces, origin: atoms', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFMII', LIVTALS(40), ERFMII(:,iStr), 'test_ion', ' ', &
                   'energy of test ions from the surfaces, origin: molecules', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFIII', LIVTALS(41), ERFIII(:,iStr), 'test_ion', ' ', &
                   'energy of test ions from the surfaces, origin: test ions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFPHII', LIVTALS(42), ERFPHII(:,iStr), 'test_ion', ' ', &
                   'energy of test ions from the surfaces, origin: photons', .FALSE., 'WATT')
      ! reflected energy: the errors of the first three terms cancel, as in the text
      CALL balAdd(ERFAII(0,iStr)+ERFMII(0,iStr)+ERFIII(0,iStr))
      CALL balAdd(ERFPHII(0,iStr))
      CALL balFlux(iStr, 'ERFIOI', .TRUE., &
                   ERFAII(0,iStr)+ERFMII(0,iStr)+ERFIII(0,iStr)+ERFPHII(0,iStr), &
                   'total energy of test ions from the surfaces', 'WATT')
      CALL balErrors(iStr, 'test_ion', .TRUE.)
    END IF

    ! photons
    IF (ncAsk%TRCBLPH .AND. LOGPHOT(0,iStr)) THEN
      CALL balStart
      CALL balTerm(iStr, 'WTOTPH', .TRUE., &
                   WTOTPH(:,iStr), 'photon', ' ', &
                   'photons from the primary source', .TRUE.)
      CALL balTerm(iStr, 'PPPHTI', LIVTALV(78), &
                   PPPHTI(:,iStr), 'photon', ' ', &
                   'photons from recombining bulk ions', .TRUE.)
      CALL balTerm(iStr, 'PAPHTI', LIVTALV(13), &
                   PAPHTI(:,iStr), 'photon', 'atom', &
                   'photons born by atom - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PMPHTI', LIVTALV(19), &
                   PMPHTI(:,iStr), 'photon', 'molecule', &
                   'photons born by molecule - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PIPHTI', LIVTALV(25), &
                   PIPHTI(:,iStr), 'photon', 'test_ion', &
                   'photons born by test ion - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PPHPHTI', LIVTALV(31), &
                   PPHPHTI(:,iStr), 'photon', 'photon', &
                   'photons born by photon - plasma interactions', .TRUE.)
      CALL balTerm(iStr, 'PGENPHI', LIVTALV(66), &
                   PGENPHI(:,iStr), 'photon', ' ', &
                   'photons lost due to the generation or fluid limit', .TRUE.)
      CALL balTerm(iStr, 'POTPHTI', LIVTALS(19), &
                   POTPHTI(:,iStr), 'photon', ' ', &
                   'photons to the surfaces', .TRUE.)
      CALL balTerm(iStr, 'PRFAPHTI', LIVTALS(20), &
                   PRFAPHTI(:,iStr), 'photon', 'atom', &
                   'photons from the surfaces, origin: atoms', .TRUE.)
      CALL balTerm(iStr, 'PRFMPHTI', LIVTALS(21), &
                   PRFMPHTI(:,iStr), 'photon', 'molecule', &
                   'photons from the surfaces, origin: molecules', .TRUE.)
      CALL balTerm(iStr, 'PRFIPHTI', LIVTALS(22), &
                   PRFIPHTI(:,iStr), 'photon', 'test_ion', &
                   'photons from the surfaces, origin: test ions', .TRUE.)
      CALL balTerm(iStr, 'PRFPHPHTI', LIVTALS(23), &
                   PRFPHPHTI(:,iStr), 'photon', 'photon', &
                   'photons from the surfaces, origin: photons', .TRUE.)
      CALL balErrors(iStr, 'photon')
      CALL balTerm(iStr, 'SPTAPHTI', LIVTALS(66), &
                   SPTAPHTI(:,iStr), 'photon', 'atom', &
                   'photons sputtered, origin: atoms', .FALSE.)
      CALL balTerm(iStr, 'SPTMPHTI', LIVTALS(67), &
                   SPTMPHTI(:,iStr), 'photon', 'molecule', &
                   'photons sputtered, origin: molecules', .FALSE.)
      CALL balTerm(iStr, 'SPTIPHTI', LIVTALS(68), &
                   SPTIPHTI(:,iStr), 'photon', 'test_ion', &
                   'photons sputtered, origin: test ions', .FALSE.)
      CALL balTerm(iStr, 'SPTPHPHTI', LIVTALS(69), &
                   SPTPHPHTI(:,iStr), 'photon', 'photon', &
                   'photons sputtered, origin: photons', .FALSE.)
      CALL balTerm(iStr, 'SPTPPHTI', LIVTALS(70), &
                   SPTPPHTI(:,iStr), 'photon', 'bulk_ion', &
                   'photons sputtered, origin: bulk ions', .FALSE.)
      CALL balFlux(iStr, 'sputtered_as_photon', .TRUE., &
                   SPTAPHTI(0,iStr)+SPTMPHTI(0,iStr)+SPTIPHTI(0,iStr)+ &
                   SPTPHPHTI(0,iStr)+SPTPPHTI(0,iStr), &
                   'total flux sputtered as photons', 'AMP')
      CALL balFlux(iStr, 'SPTPHTTI', .TRUE., SPTPHTTI(iStr), &
                   'total flux sputtered by photons', 'AMP')
      CALL balStart
      CALL balFlux(iStr, 'ETOTPH', .TRUE., ETOTPH(iStr), &
                   'energy flux of photons from the primary source', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EPPHTI', LIVTALV(83), EPPHTI(iStr), &
                   'energy flux of photons from recombining bulk ions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EAPHTI', LIVTALV(37), EAPHTI(iStr), &
                   'energy flux of photons from atom - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EMPHTI', LIVTALV(43), EMPHTI(iStr), &
                   'energy flux of photons from molecule - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EIPHTI', LIVTALV(49), EIPHTI(iStr), &
                   'energy flux of photons from test ion - plasma interactions', 'WATT', .TRUE.)
      CALL balFlux(iStr, 'EPHPHTI', LIVTALV(55), EPHPHTI(iStr), &
                   'energy flux of photons from photon - plasma interactions', 'WATT', .TRUE.)
      CALL balTerm(iStr, 'EGENPHI', LIVTALV(70), EGENPHI(:,iStr), 'photon', ' ', &
                   'energy of photons lost due to the generation or fluid limit', .TRUE., 'WATT')
      CALL balTerm(iStr, 'EOTPHTI', LIVTALS(44), EOTPHTI(:,iStr), 'photon', ' ', &
                   'energy of photons to the surfaces', .TRUE., 'WATT')
      CALL balTerm(iStr, 'ERFAPHTI', LIVTALS(45), ERFAPHTI(:,iStr), 'photon', ' ', &
                   'energy of photons from the surfaces, origin: atoms', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFMPHTI', LIVTALS(46), ERFMPHTI(:,iStr), 'photon', ' ', &
                   'energy of photons from the surfaces, origin: molecules', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFIPHTI', LIVTALS(47), ERFIPHTI(:,iStr), 'photon', ' ', &
                   'energy of photons from the surfaces, origin: test ions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'ERFPHPHTI', LIVTALS(48), ERFPHPHTI(:,iStr), 'photon', ' ', &
                   'energy of photons from the surfaces, origin: photons', .FALSE., 'WATT')
      ! reflected energy: the errors of the first three terms cancel, as in the text
      CALL balAdd(ERFAPHTI(0,iStr)+ERFMPHTI(0,iStr)+ERFIPHTI(0,iStr))
      CALL balAdd(ERFPHPHTI(0,iStr))
      CALL balFlux(iStr, 'ERFPHTI', .TRUE., &
                   ERFAPHTI(0,iStr)+ERFMPHTI(0,iStr)+ERFIPHTI(0,iStr)+ERFPHPHTI(0,iStr), &
                   'total energy of photons from the surfaces', 'WATT')
      CALL balErrors(iStr, 'photon', .TRUE.)
    END IF

    ! all test particles
    IF (ncAsk%TRCBLA .OR. ncAsk%TRCBLM .OR. ncAsk%TRCBLI .OR. ncAsk%TRCBLPH) THEN
      CALL balFlux(iStr, 'PTRASH', .TRUE., PTRASH(iStr), 'particles absorbed due to errors', 'AMP')
      CALL balFlux(iStr, 'ETRASH', .TRUE., ETRASH(iStr), 'energy absorbed due to errors', 'WATT')
      dif = balErrP+PTRASH(iStr)
      tot = balSumP+ABS(PTRASH(iStr))+EPS60
      CALL balFlux(iStr, 'particle_error', .TRUE., dif, &
                   'total absolute error of the particle balances that are requested', 'AMP')
      CALL balFlux(iStr, 'particle_error_rel', .TRUE., dif/tot*100._DP, &
                   'total relative error of the particle balances that are requested', '%')
      dif = balErrE+ETRASH(iStr)
      tot = balSumE+ABS(ETRASH(iStr))+EPS60
      CALL balFlux(iStr, 'energy_error', .TRUE., dif, &
                   'total absolute error of the energy balances that are requested', 'WATT')
      CALL balFlux(iStr, 'energy_error_rel', .TRUE., dif/tot*100._DP, &
                   'total relative error of the energy balances that are requested', '%')
    END IF

    ! bulk ions
    IF (ncAsk%TRCBLP .AND. LOGPLS(0,iStr)) THEN
      CALL balTerm(iStr, 'WTOTP', .TRUE., WTOTP(:,iStr), 'bulk_ion', ' ', &
                   'bulk ions of the primary source (scaling of the source)', .FALSE.)
      CALL balTerm(iStr, 'PPPLI', LIVTALV(79), PPPLI(:,iStr), 'bulk_ion', ' ', &
                   'bulk ion flux defining the source of test particles', .FALSE.)
      CALL balTerm(iStr, 'PAPLI', LIVTALV(14), PAPLI(:,iStr), 'bulk_ion', 'atom', &
                   'bulk ions born by atom - plasma interactions', .FALSE.)
      CALL balTerm(iStr, 'PMPLI', LIVTALV(20), PMPLI(:,iStr), 'bulk_ion', 'molecule', &
                   'bulk ions born by molecule - plasma interactions', .FALSE.)
      CALL balTerm(iStr, 'PIPLI', LIVTALV(26), PIPLI(:,iStr), 'bulk_ion', 'test_ion', &
                   'bulk ions born by test ion - plasma interactions', .FALSE.)
      CALL balTerm(iStr, 'PPHPLI', LIVTALV(32), PPHPLI(:,iStr), 'bulk_ion', 'photon', &
                   'bulk ions born by photon - plasma interactions', .FALSE.)
      CALL balTerm(iStr, 'SPTAPLI', LIVTALS(71), SPTAPLI(:,iStr), 'bulk_ion', 'atom', &
                   'bulk ions sputtered, origin: atoms', .FALSE.)
      CALL balTerm(iStr, 'SPTMPLI', LIVTALS(72), SPTMPLI(:,iStr), 'bulk_ion', 'molecule', &
                   'bulk ions sputtered, origin: molecules', .FALSE.)
      CALL balTerm(iStr, 'SPTIPLI', LIVTALS(73), SPTIPLI(:,iStr), 'bulk_ion', 'test_ion', &
                   'bulk ions sputtered, origin: test ions', .FALSE.)
      CALL balTerm(iStr, 'SPTPHPLI', LIVTALS(74), SPTPHPLI(:,iStr), 'bulk_ion', 'photon', &
                   'bulk ions sputtered, origin: photons', .FALSE.)
      CALL balTerm(iStr, 'SPTPPLI', LIVTALS(75), SPTPPLI(:,iStr), 'bulk_ion', 'bulk_ion', &
                   'bulk ions sputtered, origin: bulk ions', .FALSE.)
      CALL balFlux(iStr, 'sputtered_as_bulk_ion', .TRUE., &
                   SPTAPLI(0,iStr)+SPTMPLI(0,iStr)+SPTIPLI(0,iStr)+SPTPHPLI(0,iStr)+SPTPPLI(0,iStr), &
                   'total flux sputtered as bulk ions', 'AMP')
      CALL balFlux(iStr, 'SPTPLTTI', .TRUE., SPTPLTTI(iStr), 'total flux sputtered by bulk ions', 'AMP')
      CALL balFlux(iStr, 'particle_loss_bulk_ion', .TRUE., PPPLI(0,iStr), &
                   'total loss of bulk ions', 'AMP')
      CALL balFlux(iStr, 'particle_gain_bulk_ion', .TRUE., &
                   PAPLI(0,iStr)+PMPLI(0,iStr)+PIPLI(0,iStr)+PPHPLI(0,iStr), &
                   'total gain of bulk ions', 'AMP')
      CALL balFlux(iStr, 'ETOTP', .TRUE., ETOTP(iStr), 'energy flux of the bulk ions of the primary source', 'WATT')
      CALL balTerm(iStr, 'EPPLI', LIVTALV(84), EPPLI(:,iStr), 'bulk_ion', ' ', &
                   'bulk ion energy flux defining the source of test particles', .FALSE., 'WATT')
      CALL balTerm(iStr, 'EAPLI', LIVTALV(38), EAPLI(:,iStr), 'bulk_ion', ' ', &
                   'energy gain of bulk ions from atom - plasma interactions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'EMPLI', LIVTALV(44), EMPLI(:,iStr), 'bulk_ion', ' ', &
                   'energy gain of bulk ions from molecule - plasma interactions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'EIPLI', LIVTALV(50), EIPLI(:,iStr), 'bulk_ion', ' ', &
                   'energy gain of bulk ions from test ion - plasma interactions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'EPHPLI', LIVTALV(56), EPHPLI(:,iStr), 'bulk_ion', ' ', &
                   'energy gain of bulk ions from photon - plasma interactions', .FALSE., 'WATT')
      CALL balFlux(iStr, 'energy_loss_bulk_ion', .TRUE., EPPLI(0,iStr), 'total energy loss of bulk ions', 'WATT')
      CALL balFlux(iStr, 'energy_gain_bulk_ion', .TRUE., &
                   EAPLI(0,iStr)+EMPLI(0,iStr)+EIPLI(0,iStr)+EPHPLI(0,iStr), &
                   'total energy gain of bulk ions', 'WATT')
    END IF

    ! radiation: in the text it is part of the balances of bulk ions and electrons
    IF ((ncAsk%TRCBLP .AND. LOGPLS(0,iStr)) .OR. ncAsk%TRCBLE) THEN
      CALL balTerm(iStr, 'RAELI', LIVTALV(101), RAELI(:,iStr), 'atom', ' ', &
                   'radiation due to electron - atom interactions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'RMELI', LIVTALV(102), RMELI(:,iStr), 'molecule', ' ', &
                   'radiation due to electron - molecule interactions', .FALSE., 'WATT')
      CALL balTerm(iStr, 'RIELI', LIVTALV(103), RIELI(:,iStr), 'test_ion', ' ', &
                   'radiation due to electron - test ion interactions', .FALSE., 'WATT')
      CALL balFlux(iStr, 'radiation', .TRUE., RAELI(0,iStr)+RMELI(0,iStr)+RIELI(0,iStr), &
                   'total radiation', 'WATT')
    END IF

    ! electrons
    IF (ncAsk%TRCBLE) THEN
      CALL balFlux(iStr, 'WTOTE', .TRUE., WTOTE(iStr), 'electron flux of the primary source (PTOTE in the text)', 'AMP')
      CALL balFlux(iStr, 'PAELI', LIVTALV(9), PAELI(iStr), 'electrons born by atom - plasma interactions', 'AMP')
      CALL balFlux(iStr, 'PMELI', LIVTALV(15), PMELI(iStr), 'electrons born by molecule - plasma interactions', 'AMP')
      CALL balFlux(iStr, 'PIELI', LIVTALV(21), PIELI(iStr), 'electrons born by test ion - plasma interactions', 'AMP')
      CALL balFlux(iStr, 'PPHELI', LIVTALV(27), PPHELI(iStr), 'electrons born by photon - plasma interactions', 'AMP')
      CALL balFlux(iStr, 'particle_loss_electron', .TRUE., WTOTE(iStr), 'total loss of electrons', 'AMP')
      CALL balFlux(iStr, 'particle_gain_electron', .TRUE., &
                   PAELI(iStr)+PMELI(iStr)+PIELI(iStr)+PPHELI(iStr), 'total gain of electrons', 'AMP')
      CALL balFlux(iStr, 'EAELI', LIVTALV(33), EAELI(iStr), 'energy gain of electrons from atom - plasma interactions', 'WATT')
      CALL balFlux(iStr, 'EMELI', LIVTALV(39), EMELI(iStr), &
                   'energy gain of electrons from molecule - plasma interactions', 'WATT')
      CALL balFlux(iStr, 'EIELI', LIVTALV(45), EIELI(iStr), &
                   'energy gain of electrons from test ion - plasma interactions', 'WATT')
      CALL balFlux(iStr, 'EPHELI', LIVTALV(51), EPHELI(iStr), &
                   'energy gain of electrons from photon - plasma interactions', 'WATT')
      CALL balFlux(iStr, 'energy_loss_electron', .TRUE., &
                   EMELI(iStr)+EAELI(iStr)+EIELI(iStr)+EPHELI(iStr), &
                   'total energy exchange of electrons (LOSS in the text)', 'WATT')
    END IF

  END SUBROUTINE putBalances


  !=============================================================================
  ! Results: volume tallies and background tallies
  !=============================================================================

  !> Name of the dimension for the cells of the output tallies: 'cell', or
  !! 'tally_cell' if these are scored on a coarser grid.
  FUNCTION ncCell () RESULT (name)
    USE EIRMOD_CGRID, ONLY: NSBOX, NSBOX_TAL
    CHARACTER(LEN=10) :: name

    name = 'cell'
    IF (NSBOX_TAL /= NSBOX) name = 'tally_cell'

  END FUNCTION ncCell


  !> Unit of the integral over the volume of a quantity with a given unit.
  FUNCTION ncUnitTotal (unit) RESULT (total)
    CHARACTER(LEN=*), INTENT(IN) :: unit
    CHARACTER(LEN=40) :: total

    INTEGER :: k

    k = INDEX(unit,'CM**-3')
    total = TRIM(unit)//' CM**3'
    IF (k == 0) RETURN
    IF (unit(k+6:) /= ' ') RETURN
    IF (k == 1) THEN
      total = '1'
    ELSE IF (unit(k-1:k-1) == '*') THEN
      total = unit(:k-2)
    END IF

  END FUNCTION ncUnitTotal


  !> Name of the dimension for a species type (letters as in volKind).
  FUNCTION ncKind (kind) RESULT (name)
    CHARACTER(LEN=1), INTENT(IN) :: kind
    CHARACTER(LEN=12) :: name

    SELECT CASE (kind)
      CASE ('A')
        name = 'atom'
      CASE ('M')
        name = 'molecule'
      CASE ('I')
        name = 'test_ion'
      CASE ('H')
        name = 'photon'
      CASE ('P', 'V')
        name = 'bulk_ion'
      CASE ('S')
        name = 'species'
      CASE ('1')
        name = 'addv_index'
      CASE ('2')
        name = 'colv_index'
      CASE ('3')
        name = 'snapv_index'
      CASE ('4')
        name = 'copv_index'
      CASE ('5')
        name = 'bgkv_index'
      CASE ('6')
        name = 'algv_index'
      CASE ('7')
        name = 'adds_index'
      CASE ('8')
        name = 'algs_index'
      CASE ('9')
        name = 'adin_index'
      CASE DEFAULT
        name = ' '
    END SELECT

  END FUNCTION ncKind


  !> Species type of the particle by which a source tally (10 to 32) is caused.
  FUNCTION ncFrom (iTal) RESULT (kind)
    INTEGER, INTENT(IN) :: iTal
    CHARACTER(LEN=1) :: kind

    SELECT CASE (iTal)
      CASE (9:14)
        kind = 'A'
      CASE (15:20)
        kind = 'M'
      CASE (21:26)
        kind = 'I'
      CASE (27:32)
        kind = 'H'
      CASE DEFAULT
        kind = '0'
    END SELECT

  END FUNCTION ncFrom


  !> Place of item k of a tally in the file: k counts the species, and after
  !! them the species for every species of the incident particle (nExt > 0).
  !! k = 0 is the sum over species. dims: dimensions after stratum, at: position.
  SUBROUTINE ncItem (kind, from, nExt, k, tail, dims, at, nAt, isGood)
    USE EIRMOD_PARMMOD, ONLY: NPLS
    CHARACTER(LEN=1), INTENT(IN) :: kind, from
    INTEGER, INTENT(IN) :: nExt, k
    CHARACTER(LEN=*), INTENT(OUT) :: tail, dims
    INTEGER, INTENT(OUT) :: at(2), nAt
    LOGICAL, INTENT(OUT) :: isGood

    INTEGER :: iRec, iSrc

    tail = ' '
    dims = ' '
    at = 1
    nAt = 0
    isGood = .TRUE.
    SELECT CASE (kind)
      CASE ('0')
        RETURN
      CASE ('1':'9')
        dims = ncKind(kind)
        nAt = 1
        at(1) = k
        IF (k == 0) THEN
          tail = '_sum'
          dims = ' '
          nAt = 0
        END IF
      CASE ('V')
        dims = 'component bulk_ion'
        nAt = 2
        IF (k > 0) THEN
          at(1) = (k-1)/NPLS+1
          at(2) = k-(at(1)-1)*NPLS+1
        ELSE
          tail = '_sum'
          dims = ' '
          nAt = 0
        END IF
      CASE ('S')
        dims = 'species'
        nAt = 1
        at(1) = k+1
      CASE DEFAULT
        iRec = k
        iSrc = 0
        IF (nExt > 0 .AND. k > 0) THEN
          iSrc = (k-1)/nExt
          iRec = k-iSrc*nExt
        END IF
        IF (iSrc == 0) THEN
          dims = ncKind(kind)
          nAt = 1
          at(1) = iRec+1
        ELSE
          tail = '_by_source'
          dims = 'from_'//TRIM(ncKind(from))//' '//ncKind(kind)
          nAt = 2
          at(1) = iSrc+1
          at(2) = iRec+1
          isGood = iSrc < ncLength('from_'//TRIM(ncKind(from)))
        END IF
        isGood = isGood .AND. iRec < ncLength(TRIM(ncKind(kind)))
    END SELECT

  END SUBROUTINE ncItem


  !> Writes one value or one profile of a tally for one stratum.
  SUBROUTINE putItem (iFile, name, suffix, iStr, kind, from, nExt, k, last, val, about, unit)
    INTEGER, INTENT(IN) :: iFile, iStr, nExt, k
    CHARACTER(LEN=*), INTENT(IN) :: name, suffix, last, about, unit
    CHARACTER(LEN=1), INTENT(IN) :: kind, from
    REAL(DP), INTENT(IN) :: val(:)

    CHARACTER(LEN=12) :: tail
    CHARACTER(LEN=40) :: dims, note
    INTEGER :: at(2), nAt
    LOGICAL :: isGood

    CALL ncItem(kind, from, nExt, k, tail, dims, at, nAt, isGood)
    IF (.NOT. isGood) RETURN
    note = ''
    IF (tail == '_by_source' .AND. INDEX(name,'SPT') == 1) note = NOT_SCALED
    IF (iStr < 0) THEN
      CALL ncPut(iFile, name//TRIM(suffix)//TRIM(tail), TRIM(dims)//' '//last, val, about//TRIM(note), unit, at(1:nAt))
    ELSE
      CALL ncPut(iFile, name//TRIM(suffix)//TRIM(tail), 'stratum '//TRIM(dims)//' '//last, val, &
                 about//TRIM(note), unit, [iStr+1,at(1:nAt)])
    END IF

  END SUBROUTINE putItem


  !> Texts for the tallies that have their own list instead of species.
  SUBROUTINE putListText (iFile, name, kind, n, title, spec, unit)
    INTEGER, INTENT(IN) :: iFile, n
    CHARACTER(LEN=*), INTENT(IN) :: name, title(:), spec(:), unit(:)
    CHARACTER(LEN=1), INTENT(IN) :: kind

    IF (n < 1) RETURN
    CALL ncText(iFile, name//'_name', TRIM(ncKind(kind)), title(1:n), 72, 'name of the tally', isFixed=.TRUE.)
    CALL ncText(iFile, name//'_species', TRIM(ncKind(kind)), spec(1:n), 24, 'species of the tally', isFixed=.TRUE.)
    CALL ncText(iFile, name//'_unit', TRIM(ncKind(kind)), unit(1:n), 24, 'unit of the tally', isFixed=.TRUE.)

  END SUBROUTINE putListText


  !> Volume tallies of one stratum (0: sum over strata) that are requested.
  SUBROUTINE putVolume (iStr)
    USE EIRMOD_PARMMOD, ONLY: NRAD, NLIMPS
    USE EIRMOD_COMUSR
    USE EIRMOD_COUTAU
    USE EIRMOD_CESTIM, ONLY: ESTIMV, NADDV, LIVTALV, ALGV, ALGS
    USE EIRMOD_CSDVI
    USE EIRMOD_CGRID, ONLY: NSBOX, NSBOX_TAL, NR1TAL, NP2TAL, NT3TAL, NBMLT
    USE EIRMOD_CGEOM, ONLY: VOLTOT, VOLTAL
    USE EIRMOD_CTEXT, ONLY: TXTTAL, TXTSPC, TXTUNT
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    INTEGER, INTENT(IN) :: iStr
    EXTERNAL :: EIRENE_TALUSR, EIRENE_ALGTAL, EIRENE_INTTAL

    INTEGER :: iReq, iTal, k, kk, kStart, kEnd, nExt, n, nSum, iCount, iLast, iRet, i, j
    INTEGER :: nCov
    REAL(DP) :: total, mean
    REAL(DP), ALLOCATABLE :: val(:), sumVal(:)
    CHARACTER(LEN=72) :: title
    CHARACTER(LEN=24) :: spec, unit
    CHARACTER(LEN=8) :: number
    CHARACTER(LEN=10) :: cells
    CHARACTER(LEN=1) :: kind, from
    LOGICAL :: isWhole, isAlgebraic

    IF (nVolReq < 1) RETURN
    n = NSBOX_TAL
    cells = ncCell()
    isAlgebraic = .FALSE.
    ALLOCATE (val(NRAD), sumVal(n))
    CALL putGeometry(F_VOL)
    CALL ncPut(F_VOL, 'VOLTOT', ' ', [VOLTOT], 'total volume, used for the mean values', 'CM**3')

    DO iReq = 1, nVolReq
      iTal = volAsk(iReq)
      IF (iTal < 0 .OR. iTal > N_VOL) CYCLE

      IF (iTal == 0) THEN
        ! tally of the user, computed after the run
        iCount = 1
        iLast = 1
        DO WHILE (iCount <= iLast)
          title = ' '
          spec = ' '
          unit = ' '
          val = 0._DP
          total = 0._DP
          mean = 0._DP
          iRet = 0
          CALL EIRENE_TALUSR(iCount, val, total, mean, title, spec, unit, iLast, iRet)
          IF (iRet /= 1) THEN
            WRITE (number,'(I0)') iCount
            IF (volFlag(iReq) >= 0) &
              CALL ncPut(F_VOL, 'user_tally_'//TRIM(number), 'stratum cell', val(1:NSBOX), &
                         TRIM(title)//' '//TRIM(spec), unit, [iStr+1])
            CALL ncPut(F_VOL, 'user_tally_'//TRIM(number)//'_total', 'stratum', [total], &
                       TRIM(title)//' '//TRIM(spec)//', total', ncUnitTotal(unit), [iStr+1])
            CALL ncPut(F_VOL, 'user_tally_'//TRIM(number)//'_mean', 'stratum', [mean], &
                       TRIM(title)//' '//TRIM(spec)//', mean value', unit, [iStr+1])
          END IF
          iCount = iCount+1
        END DO
        CYCLE
      END IF

      IF (.NOT. LIVTALV(iTal)) THEN
        CALL ncAtt(F_VOL, 'not_available_'//TRIM(volName(iTal)), 'tally switched off')
        CYCLE
      END IF

      ! algebraic tallies are not stored: compute them again if the data of the
      ! stratum were read from a file (done by EIRENE_OUTEIR for the text output)
      IF (iTal == 62 .AND. ncQuiet .AND. .NOT. isAlgebraic .AND. (NFILEN == 2 .OR. NFILEN == 7)) THEN
        isAlgebraic = .TRUE.
        CALL EIRENE_ALGTAL
        DO i = 1, NALVI
          val(1:n) = ALGV(i,1:n)
          CALL EIRENE_INTTAL(val, VOLTAL, 1, 1, n, ALGVI(i,iStr), NR1TAL, NP2TAL, NT3TAL, NBMLT)
          ALGV(i,1:n) = val(1:n)
        END DO
        DO i = 1, NALSI
          ALGSI(i,iStr) = 0._DP
          DO j = 1, NLIMPS
            ALGSI(i,iStr) = ALGSI(i,iStr)+ALGS(i,j)
          END DO
        END DO
      END IF

      kind = volKind(iTal)
      from = ncFrom(iTal)
      nExt = NEXTVI(iTal)
      title = TXTTAL(1,iTal)
      unit = TXTUNT(1,iTal)
      IF (kind >= '1' .AND. kind <= '6') THEN
        CALL putListText(F_VOL, TRIM(volName(iTal)), kind, NFSTVI(iTal), TXTTAL(:,iTal), &
                         TXTSPC(:,iTal), TXTUNT(:,iTal))
        title = 'see '//TRIM(volName(iTal))//'_name'
        unit = 'see '//TRIM(volName(iTal))//'_unit'
      END IF
      IF (kind == 'V') title = ncNoDirection(title)

      ! range of species
      kStart = 1
      kEnd = NFSTVI(iTal)
      IF (volSpz(iReq,1) > 0) THEN
        kStart = volSpz(iReq,1)
        kEnd = MIN(NFSTVI(iTal), MAX(kStart,volSpz(iReq,2)))
      END IF
      isWhole = kStart == 1 .AND. kEnd == NFSTVI(iTal) .AND. kind >= 'A' .AND. kind /= 'V'
      sumVal = 0._DP
      nSum = 0

      DO k = kStart, kEnd
        ! index of the integrals: every block begins with the sum over species
        kk = k
        IF (nExt > 0) kk = k+(k-1)/nExt
        CALL EIRENE_FETCH_OUTAU(total, iTal, kk, iStr, IUNOUT)
        CALL putItem(F_VOL, TRIM(volName(iTal)), '_total', iStr, kind, from, nExt, k, ' ', [total], &
                     TRIM(title)//', integral over the volume', ncUnitTotal(unit))
        CALL putItem(F_VOL, TRIM(volName(iTal)), '_mean', iStr, kind, from, nExt, k, ' ', [total/VOLTOT], &
                     TRIM(title)//', mean value', unit)
        IF (volFlag(iReq) < 0) CYCLE
        val(1:n) = ESTIMV(NADDV(iTal)+k,1:n)
        CALL putItem(F_VOL, TRIM(volName(iTal)), ' ', iStr, kind, from, nExt, k, cells, val(1:n), title, unit)

        ! sum over species, for the species themselves and for each source
        IF (.NOT. isWhole) CYCLE
        sumVal = sumVal+val(1:n)
        nSum = nSum+1
        IF (nExt > 0) THEN
          IF (nSum < nExt) CYCLE
        ELSE
          IF (k < kEnd) CYCLE
        END IF
        IF (k <= nExt .OR. nExt == 0) THEN
          CALL putItem(F_VOL, TRIM(volName(iTal)), ' ', iStr, kind, from, nExt, 0, cells, sumVal, title, unit)
        ELSE
          CALL ncPut(F_VOL, TRIM(volName(iTal))//'_by_source', 'stratum from_'//TRIM(ncKind(from))//' '// &
                     TRIM(ncKind(kind))//' '//cells, sumVal, title, unit, [iStr+1,(k-1)/nExt+1,1])
        END IF
        sumVal = 0._DP
        nSum = 0
      END DO

      ! integrals over the volume, summed over species
      IF (isWhole) THEN
        CALL EIRENE_FETCH_OUTAU(total, iTal, 0, iStr, IUNOUT)
        CALL putItem(F_VOL, TRIM(volName(iTal)), '_total', iStr, kind, from, nExt, 0, ' ', [total], &
                     TRIM(title)//', integral over the volume', ncUnitTotal(unit))
        CALL putItem(F_VOL, TRIM(volName(iTal)), '_mean', iStr, kind, from, nExt, 0, ' ', [total/VOLTOT], &
                     TRIM(title)//', mean value', unit)
      END IF

      ! standard deviations, for the species or for the sum over species
      DO i = 1, NSIGVI
        IF (IIH(i) /= iTal) CYCLE
        IF (IGH(i) > 0 .AND. (IGH(i) < kStart .OR. IGH(i) > kEnd)) CYCLE
        CALL putItem(F_VOL, TRIM(volName(iTal)), '_std_total', iStr, kind, from, nExt, IGH(i), ' ', [SGMS(i)], &
                     TRIM(title)//', relative standard deviation of the total', '%')
        IF (volFlag(iReq) < 0) CYCLE
        val(1:n) = SIGMA(i,1:n)
        CALL putItem(F_VOL, TRIM(volName(iTal)), '_std', iStr, kind, from, nExt, IGH(i), cells, val(1:n), &
                     TRIM(title)//', relative standard deviation', '%')
      END DO
    END DO

    ! covariances between two tallies, if one of the two is requested
    nCov = NSIGCI
    CALL ncSetDim('covariance_index', nCov)
    CALL ncSetDim('pair', 2)
    DO i = 1, nCov
      IF (.NOT. (ANY(volAsk == IIHC(1,i)) .OR. ANY(volAsk == IIHC(2,i)))) CYCLE
      CALL ncInt(F_VOL, 'covariance_tally', 'covariance_index pair', RESHAPE(IIHC(1:2,1:nCov),[2*nCov]), &
                 'numbers of the two tallies', isFixed=.TRUE.)
      CALL ncInt(F_VOL, 'covariance_species', 'covariance_index pair', RESHAPE(IGHC(1:2,1:nCov),[2*nCov]), &
                 'species indices of the two tallies, 0: sum over species', isFixed=.TRUE.)
      val(1:n) = SIGMAC(0,i,1:n)
      CALL ncPut(F_VOL, 'covariance', 'stratum covariance_index '//cells, val(1:n), &
                 'covariance of the two tallies', ' ', [iStr+1,i])
      CALL ncPut(F_VOL, 'covariance_total', 'stratum covariance_index', [SGMCS(0,i)], &
                 'covariance of the mean values of the two tallies', ' ', [iStr+1,i])
      DO j = 1, 2
        val(1:n) = SIGMAC(j,i,1:n)
        CALL ncPut(F_VOL, 'covariance_std', 'stratum covariance_index pair '//cells, val(1:n), &
                   'standard deviation of each of the two tallies', ' ', [iStr+1,i,j])
        CALL ncPut(F_VOL, 'covariance_std_total', 'stratum covariance_index pair', [SGMCS(j,i)], &
                   'standard deviation of the mean value of each of the two tallies', ' ', [iStr+1,i,j])
      END DO
    END DO

  END SUBROUTINE putVolume


  !> Data of the grid that are needed to use the profiles: centre, volume and
  !! corners of the cells (written once per file).
  SUBROUTINE putGeometry (iFile)
    USE EIRMOD_COMUSR, ONLY: VOL
    USE EIRMOD_CGRID
    USE EIRMOD_CGEOM, ONLY: XPOL, YPOL, NPOINT, VOLTAL
    USE EIRMOD_CLOGAU, ONLY: NLPOL
    USE EIRMOD_CPOLYG, ONLY: NPPLG
    USE EIRMOD_CTRIG, ONLY: XTRIAN, YTRIAN, NECKE, NTRII
    INTEGER, INTENT(IN) :: iFile

    INTEGER :: ir, ip, it, ib, i, k, nCorner
    REAL(DP), ALLOCATABLE :: x(:), y(:)

    IF (.NOT. ncOpen(iFile)) RETURN
    CALL ncInt(iFile, 'LEVGEO', ' ', [LEVGEO], 'type of the grid: 1 slab, 2 circles or ellipses, '// &
               '3 polygons, 4 triangles, 5 tetrahedra, 10 defined by the user', isFixed=.TRUE.)
    CALL ncInt(iFile, 'NR1ST', ' ', [NR1ST], 'number of radial grid surfaces (triangles: number of cells + 1)', &
               isFixed=.TRUE.)
    CALL ncInt(iFile, 'NP2ND', ' ', [NP2ND], 'number of poloidal grid surfaces', isFixed=.TRUE.)
    CALL ncInt(iFile, 'NT3RD', ' ', [NT3RD], 'number of toroidal grid surfaces', isFixed=.TRUE.)
    CALL ncInt(iFile, 'NBMLT', ' ', [NBMLT], 'number of copies of the grid (blocks)', isFixed=.TRUE.)
    CALL ncInt(iFile, 'NSURF', ' ', [NSURF], 'number of cells of the grid, the others are additional cells', &
               isFixed=.TRUE.)
    CALL ncInt(iFile, 'NRADD', ' ', [NRADD], 'number of additional cells', isFixed=.TRUE.)
    CALL putCentres(iFile)
    CALL ncPut(iFile, 'cell_volume', 'cell', VOL(1:NSBOX), 'volume of the cell', 'CM**3', isFixed=.TRUE.)
    IF (NSBOX_TAL /= NSBOX) &
      CALL ncPut(iFile, 'tally_cell_volume', 'tally_cell', VOLTAL(1:NSBOX_TAL), &
                 'volume of the cell of the coarse tally grid', 'CM**3', isFixed=.TRUE.)
    CALL ncInt(iFile, 'cell_type', 'cell', ncCellType(NSBOX,NR1ST,NP2ND,NT3RD,NBMLT), &
               'cell of the grid: 1, additional cell: 2, no cell but place of an average over the grid: 0', isFixed=.TRUE.)
    IF (NSBOX_TAL /= NSBOX) &
      CALL ncInt(iFile, 'tally_cell_type', 'tally_cell', ncTallyCellType(), &
                 'cells of the grid: 1, additional cell: 2, no cell (place of an average, or not used): 0', &
                 isFixed=.TRUE.)

    nCorner = 0
    IF (LEVGEO == 3 .AND. NLPOL) nCorner = 4
    IF (LEVGEO == 4) nCorner = 3
    IF (nCorner == 0) RETURN
    CALL ncSetDim('corner', nCorner)
    ALLOCATE (x(nCorner*NSBOX), y(nCorner*NSBOX))
    x = NF_FILL_DOUBLE
    y = NF_FILL_DOUBLE
    DO ib = 1, NBMLT
      DO it = 1, MAX(1,NT3RD-1)
        IF (LEVGEO == 4) THEN
          DO i = 1, NTRII
            k = (i+((it-1)*NP2T3)*NR1P2+(ib-1)*NSTRD-1)*nCorner
            IF (k+3 > nCorner*NSBOX) CYCLE
            x(k+1:k+3) = XTRIAN(NECKE(1:3,i))
            y(k+1:k+3) = YTRIAN(NECKE(1:3,i))
          END DO
        ELSE
          DO i = 1, NPPLG
            DO ip = NPOINT(1,i), NPOINT(2,i)-1
              DO ir = 1, NR1ST-1
                k = (ir+((ip-1)+(it-1)*NP2T3)*NR1P2+(ib-1)*NSTRD-1)*nCorner
                IF (k+4 > nCorner*NSBOX) CYCLE
                x(k+1:k+4) = [XPOL(ir,ip), XPOL(ir+1,ip), XPOL(ir+1,ip+1), XPOL(ir,ip+1)]
                y(k+1:k+4) = [YPOL(ir,ip), YPOL(ir+1,ip), YPOL(ir+1,ip+1), YPOL(ir,ip+1)]
              END DO
            END DO
          END DO
        END IF
      END DO
    END DO
    CALL ncPut(iFile, 'cell_corner_x', 'cell corner', x, 'first coordinate of the corners of the cell', 'CM', isFixed=.TRUE.)
    CALL ncPut(iFile, 'cell_corner_y', 'cell corner', y, 'second coordinate of the corners of the cell', 'CM', isFixed=.TRUE.)

  END SUBROUTINE putGeometry


  !> Centres of the cells. EIRENE has them for the first toroidal zone and the
  !! first copy of the grid, and not for grids of one dimension.
  SUBROUTINE putCentres (iFile)
    USE EIRMOD_CGRID, ONLY: LEVGEO, NSBOX, NSURF, NR1ST, NP2ND, NT3RD, NBMLT, NR1P2
    USE EIRMOD_CGEOM, ONLY: XCOM, YCOM, NPOINT
    USE EIRMOD_CLOGAU, ONLY: NLPOL
    USE EIRMOD_CPOLYG, ONLY: NPPLG
    USE EIRMOD_CTETRA, ONLY: XTCEN, YTCEN, ZTCEN, NTET
    INTEGER, INTENT(IN) :: iFile

    INTEGER :: cellType(NSBOX), i, j, k, n, ip
    REAL(DP), ALLOCATABLE :: x(:), y(:), z(:)
    LOGICAL, ALLOCATABLE :: isKnown(:)

    ALLOCATE (x(NSBOX), y(NSBOX))
    x = NF_FILL_DOUBLE
    y = NF_FILL_DOUBLE
    IF (LEVGEO == 5) THEN
      ALLOCATE (z(NSBOX))
      z = NF_FILL_DOUBLE
      n = MIN(NTET,NSBOX)
      x(1:n) = XTCEN(1:n)
      y(1:n) = YTCEN(1:n)
      z(1:n) = ZTCEN(1:n)
      CALL ncPut(iFile, 'cell_z', 'cell', z, 'third coordinate of the centre of the cell', 'CM', isFixed=.TRUE.)
    ELSE IF (LEVGEO == 4 .OR. (LEVGEO <= 3 .AND. NLPOL)) THEN
      ALLOCATE (isKnown(NR1ST*NP2ND))
      isKnown = LEVGEO /= 3
      IF (LEVGEO == 3) THEN
        DO i = 1, NPPLG
          DO ip = NPOINT(1,i), NPOINT(2,i)-1
            isKnown(1+(ip-1)*NR1P2:NR1ST+(ip-1)*NR1P2) = .TRUE.
          END DO
        END DO
      END IF
      cellType = ncCellType(NSBOX,NR1ST,NP2ND,NT3RD,NBMLT)
      DO j = 1, MIN(NSBOX,NSURF)
        IF (cellType(j) /= 1) CYCLE
        k = MOD(j-1,NR1ST*NP2ND)+1
        IF (.NOT. isKnown(k)) CYCLE
        x(j) = XCOM(k)
        y(j) = YCOM(k)
      END DO
    END IF
    CALL ncPut(iFile, 'cell_x', 'cell', x, 'first coordinate of the centre of the cell', 'CM', isFixed=.TRUE.)
    CALL ncPut(iFile, 'cell_y', 'cell', y, 'second coordinate of the centre of the cell', 'CM', isFixed=.TRUE.)

  END SUBROUTINE putCentres


  !> Types of the n places of a tally on a grid with n1 x n2 x n3 surfaces in nb copies:
  !! EIRENE stores the averages over a direction at the place after its last cell.
  FUNCTION ncCellType (n, n1, n2, n3, nb) RESULT (cellType)
    INTEGER, INTENT(IN) :: n, n1, n2, n3, nb
    INTEGER :: cellType(n)

    INTEGER :: j, i1, i2, i3

    cellType = 2
    DO j = 1, MIN(n,n1*n2*n3*nb)
      i1 = MOD(j-1,n1)+1
      i2 = MOD((j-1)/n1,n2)+1
      i3 = MOD((j-1)/(n1*n2),n3)+1
      cellType(j) = 1
      IF ((i1 == n1 .AND. n1 > 1) .OR. (i2 == n2 .AND. n2 > 1) .OR. (i3 == n3 .AND. n3 > 1)) cellType(j) = 0
    END DO

  END FUNCTION ncCellType


  !> Types of the cells of the coarse tally grid, from the cells scored in them.
  FUNCTION ncTallyCellType () RESULT (tallyType)
    USE EIRMOD_CGRID, ONLY: NSBOX, NSBOX_TAL, NR1ST, NP2ND, NT3RD, NBMLT
    USE EIRMOD_CGEOM, ONLY: NCLTAL
    INTEGER :: tallyType(NSBOX_TAL)

    INTEGER :: cellType(NSBOX), j, jc

    cellType = ncCellType(NSBOX,NR1ST,NP2ND,NT3RD,NBMLT)
    tallyType = 0
    DO j = 1, NSBOX
      jc = NCLTAL(j)
      IF (jc < 1 .OR. jc > NSBOX_TAL) CYCLE
      IF (cellType(j) == 1 .OR. tallyType(jc) == 0) tallyType(jc) = cellType(j)
    END DO

  END FUNCTION ncTallyCellType


  !> Title of a tally with three components without the name of the component:
  !! these names are in the variable component_name.
  FUNCTION ncNoDirection (title) RESULT (text)
    CHARACTER(LEN=*), INTENT(IN) :: title
    CHARACTER(LEN=LEN(title)) :: text

    INTEGER :: i

    text = title
    i = MAX(INDEX(text, 'PARALLEL'), INDEX(text, 'PERP.'), INDEX(text, 'DIAMAG'))
    IF (i < 2) RETURN
    text = text(1:i-1)
    i = LEN_TRIM(text)
    IF (text(i:i) == ',') text(i:i) = ' '

  END FUNCTION ncNoDirection


  !> Name and species type of background tally no. i (31 to 120: gradients).
  SUBROUTINE ncBackName (i, name, kind)
    INTEGER, INTENT(IN) :: i
    CHARACTER(LEN=*), INTENT(OUT) :: name
    CHARACTER(LEN=1), INTENT(OUT) :: kind

    CHARACTER(LEN=8), PARAMETER :: base(N_BGR) = [ CHARACTER(LEN=8) :: &
      'TE', 'TI', 'DE', 'DI', 'VX', 'VY', 'VZ', 'BX', 'BY', 'BZ', 'BF', 'ADIN', 'EDRIFT', &
      'VOL', 'WGHT', 'BXPERP', 'BYPERP', 'EX', 'EY', 'EZ', 'EF', 'POT', 'BV_VEC', 'PMOM_VEC', &
      'PSI', 'ZI', 'FREE27', 'FREE28', 'FREE29', 'FREE30' ]
    CHARACTER(LEN=1), PARAMETER :: axis(0:2) = ['X', 'Y', 'Z']

    IF (i <= N_BGR) THEN
      name = bgrName(i)
      kind = bgrKind(i)
    ELSE
      name = 'D'//TRIM(base((i-31)/3+1))//'D'//axis(MOD(i-31,3))
      kind = bgrKind((i-31)/3+1)
    END IF

  END SUBROUTINE ncBackName


  !> Values of background tally no. i, species k.
  SUBROUTINE getBackground (i, k, val, isGood)
    USE EIRMOD_PARMMOD, ONLY: NPLS, NPLSV
    USE EIRMOD_COMUSR
    USE EIRMOD_CGRID, ONLY: NSBOX
    INTEGER, INTENT(IN) :: i, k
    REAL(DP), INTENT(OUT) :: val(:)
    LOGICAL, INTENT(OUT) :: isGood

    INTEGER :: n, ks, ico

    n = NSBOX
    isGood = .TRUE.
    ks = MOD(k-1,NPLS)+1
    ico = (k-1)/NPLS
    SELECT CASE (i)
      CASE (1)
        val(1:n) = TEIN(1:n)
      CASE (2)
        val(1:n) = TIIN(MPLSTI(k),1:n)
      CASE (3)
        val(1:n) = DEIN(1:n)
      CASE (4)
        val(1:n) = DIIN(k,1:n)
      CASE (5)
        val(1:n) = VXIN(MPLSV(k),1:n)
      CASE (6)
        val(1:n) = VYIN(MPLSV(k),1:n)
      CASE (7)
        val(1:n) = VZIN(MPLSV(k),1:n)
      CASE (8)
        val(1:n) = BXIN(1:n)
      CASE (9)
        val(1:n) = BYIN(1:n)
      CASE (10)
        val(1:n) = BZIN(1:n)
      CASE (11)
        val(1:n) = BFIN(1:n)
      CASE (12)
        val(1:n) = ADIN(k,1:n)
      CASE (13)
        val(1:n) = EDRIFT(k,1:n)
      CASE (14)
        val(1:n) = VOL(1:n)
      CASE (15)
        val(1:n) = WGHT(k,1:n)
      CASE (16)
        val(1:n) = BXPERP(1:n)
      CASE (17)
        val(1:n) = BYPERP(1:n)
      CASE (18)
        val(1:n) = EXIN(1:n)
      CASE (19)
        val(1:n) = EYIN(1:n)
      CASE (20)
        val(1:n) = EZIN(1:n)
      CASE (21)
        val(1:n) = EFIN(1:n)
      CASE (22)
        val(1:n) = POT(1:n)
      CASE (23)
        val(1:n) = BV_VEC(ico*NPLSV+MPLSV(ks),1:n)
      CASE (24)
        val(1:n) = PMOM_VEC(k,1:n)
      CASE (25)
        val(1:n) = PSI(1:n)
      CASE (26)
        val(1:n) = ZIIN(k,1:n)
      CASE (27)
        val(1:n) = FREE27(1:n)
      CASE (28)
        val(1:n) = FREE28(1:n)
      CASE (29)
        val(1:n) = FREE29(1:n)
      CASE (30)
        val(1:n) = FREE30(1:n)
      CASE (31:120)
        val(1:n) = PLSTLS(NADDP(i)+k,1:n)
      CASE DEFAULT
        isGood = .FALSE.
    END SELECT

  END SUBROUTINE getBackground


  !> Background tallies that are requested (negative numbers in block 11).
  !! iCall = 0: before the run, 1: after the run, only what density models may
  !! have changed (names with _after). Mean values are weighted as in the text.
  SUBROUTINE putBackground (iCall)
    USE EIRMOD_PARMMOD, ONLY: NTALI, NPLS, NRAD
    USE EIRMOD_COMUSR
    USE EIRMOD_CGRID
    USE EIRMOD_CGEOM, ONLY: NSTGRD, NCLTAL
    USE EIRMOD_CINIT, ONLY: CDENMODEL
    USE EIRMOD_CCONA, ONLY: EPS60
    USE EIRMOD_CTEXT, ONLY: TXTPLS, TXTPSP, TXTPUN
    INTEGER, INTENT(IN) :: iCall
    EXTERNAL :: EIRENE_INTTAL, EIRENE_INTVOL

    INTEGER, PARAMETER :: changed(5) = [2, 4, 5, 6, 7]
    INTEGER :: iReq, i, k, kStart, kEnd, ks, ir, ip, it, ib, j, jc, n, nn
    REAL(DP) :: total, mean
    REAL(DP), ALLOCATABLE :: val(:), weight(:), fine(:), wCell(:), sumVal(:)
    CHARACTER(LEN=16) :: name
    CHARACTER(LEN=8) :: suffix
    CHARACTER(LEN=10) :: cells
    CHARACTER(LEN=72) :: title
    CHARACTER(LEN=24) :: unit
    CHARACTER(LEN=1) :: kind
    LOGICAL :: isGood, isCoarse
    LOGICAL, ALLOCATABLE :: isCell(:)

    IF (.NOT. ANY(volAsk < 0)) RETURN
    suffix = ' '
    IF (iCall == 1) THEN
      IF (ALL(CDENMODEL == ' ')) RETURN
      suffix = '_after'
    END IF
    n = NSBOX
    ALLOCATE (val(NRAD), weight(NRAD), fine(NRAD), wCell(NRAD), sumVal(NRAD), isCell(NRAD))

    ! cells of the grid without the empty cells at its upper ends
    isCell = .FALSE.
    DO ib = 1, NBMLT
      DO it = 1, MAX(1,NT3RDM)
        DO ip = 1, MAX(1,NP2NDM)
          DO ir = 1, MAX(1,NR1STM)
            isCell(ir+((ip-1)+(it-1)*NP2T3)*NR1P2+(ib-1)*NSTRD) = .TRUE.
          END DO
        END DO
      END DO
    END DO
    isCell(NSURF+1:NSURF+NRADD) = .TRUE.

    DO iReq = 1, nVolReq
      i = -volAsk(iReq)
      IF (i < 1 .OR. i > NTALI) CYCLE
      IF (iCall == 1 .AND. ALL(changed /= i)) CYCLE
      CALL ncBackName(i, name, kind)
      IF (.NOT. LIVTALI(i)) THEN
        CALL ncAtt(F_VOL, 'not_available_'//TRIM(name), 'tally switched off')
        CYCLE
      END IF
      CALL putGeometry(F_VOL)
      kStart = 1
      kEnd = NFSTPI(i)
      IF (kind == '9') THEN
        kEnd = MIN(kEnd,NAINI)
        CALL putListText(F_VOL, TRIM(name), kind, kEnd, TXTPLS(:,i), TXTPSP(:,i), TXTPUN(:,i))
      END IF
      IF (volSpz(iReq,1) > 0) THEN
        kStart = volSpz(iReq,1)
        kEnd = MIN(kEnd,MAX(kStart,volSpz(iReq,2)))
      END IF
      sumVal = 0._DP

      DO k = kStart, kEnd
        ks = MOD(k-1,NPLS)+1
        IF (iCall == 1 .AND. i /= 2) THEN
          IF (CDENMODEL(ks) == ' ') CYCLE
        END IF
        CALL getBackground(i, k, fine, isGood)
        IF (.NOT. isGood) CYCLE
        WHERE (.NOT. isCell) fine = 0._DP
        title = TXTPLS(k,i)
        unit = TXTPUN(k,i)
        IF (kind == 'V') title = ncNoDirection(title)
        IF (kind == '9') title = 'see '//TRIM(name)//'_name'
        IF (kind == '9') unit = 'see '//TRIM(name)//'_unit'

        ! weights for the mean values
        SELECT CASE (i)
          CASE (1)
            wCell(1:n) = DEIN(1:n)*VOL(1:n)
          CASE (2,5:7,13,23,24)
            wCell(1:n) = DIIN(ks,1:n)*VOL(1:n)
          CASE (3,4)
            wCell(1:n) = VOL(1:n)
          CASE DEFAULT
            wCell(1:n) = 1._DP
        END SELECT
        WHERE (.NOT. isCell(1:n)) wCell(1:n) = 0._DP

        isCoarse = volFlag(iReq) < 0 .AND. NSBOX_TAL /= NSBOX
        IF (isCoarse) THEN
          nn = NSBOX_TAL
          cells = 'tally_cell'
          val = 0._DP
          weight = 0._DP
          DO j = 1, n
            IF (.NOT. isCell(j)) CYCLE
            jc = NCLTAL(j)
            val(jc) = val(jc)+fine(j)*wCell(j)
            weight(jc) = weight(jc)+wCell(j)
          END DO
          IF (i == 14) THEN
            weight = 1._DP
          ELSE
            val(1:nn) = val(1:nn)/(weight(1:nn)+EPS60)
          END IF
        ELSE
          nn = n
          cells = 'cell'
          val(1:n) = fine(1:n)
          weight(1:n) = wCell(1:n)
        END IF
        SELECT CASE (i)
          CASE (1:7,13,14)
            CONTINUE
          CASE DEFAULT
            WHERE (NSTGRD(1:nn) > 0) weight(1:nn) = 0._DP
        END SELECT

        name = ' '
        CALL ncBackName(i, name, kind)
        IF (isCoarse) name = TRIM(name)//'_coarse'
        CALL putItem(F_VOL, TRIM(name), suffix, -1, kind, '0', 0, k, cells, val(1:nn), title, unit)
        IF (i == 4) sumVal(1:nn) = sumVal(1:nn)+val(1:nn)
        IF (i == 4 .AND. k == NFSTPI(i) .AND. kStart == 1 .AND. iCall == 0) &
          CALL putItem(F_VOL, TRIM(name), suffix, -1, kind, '0', 0, 0, cells, sumVal(1:nn), title, unit)

        mean = SUM(weight(1:nn))
        IF (i == 14) THEN
          IF (isCoarse) THEN
            CALL EIRENE_INTVOL(val, 1, 1, nn, total, NR1TAL, NP2TAL, NT3TAL, NBMLT)
          ELSE
            CALL EIRENE_INTVOL(val, 1, 1, nn, total, NR1ST, NP2ND, NT3RD, NBMLT)
          END IF
        ELSE
          IF (isCoarse) THEN
            CALL EIRENE_INTTAL(val, weight, 1, 1, nn, total, NR1TAL, NP2TAL, NT3TAL, NBMLT)
          ELSE
            CALL EIRENE_INTTAL(val, weight, 1, 1, nn, total, NR1ST, NP2ND, NT3RD, NBMLT)
          END IF
        END IF
        mean = total/(mean+EPS60)
        SELECT CASE (i)
          CASE (3,4)
            CALL putItem(F_VOL, TRIM(name), TRIM(suffix)//'_total', -1, kind, '0', 0, k, ' ', [total], &
                         TRIM(title)//', integral over the volume', ncUnitTotal(unit))
          CASE (12,14)
            CALL putItem(F_VOL, TRIM(name), TRIM(suffix)//'_total', -1, kind, '0', 0, k, ' ', [total], &
                         TRIM(title)//', sum over the cells', unit)
        END SELECT
        IF (i /= 14) &
          CALL putItem(F_VOL, TRIM(name), TRIM(suffix)//'_mean', -1, kind, '0', 0, k, ' ', [mean], &
                       TRIM(title)//', weighted mean value', unit)
      END DO
    END DO

  END SUBROUTINE putBackground


  !=============================================================================
  ! Results: surface tallies
  !=============================================================================

  !> Surface tallies of one stratum (0: sum over strata) for the surfaces that
  !! are requested.
  SUBROUTINE putSurfaces (iStr)
    USE EIRMOD_PARMMOD, ONLY: NLIM
    USE EIRMOD_COMUSR, ONLY: NPRT, NSPH, NSPA, NSPAM, NSPAMI, SAREA, NADSI, NALSI
    USE EIRMOD_COUTAU, ONLY: NEXTWI
    USE EIRMOD_CESTIM, ONLY: ESTIMS, NADDW, LIVTALS
    USE EIRMOD_CSDVI, ONLY: NSIGSI, IIHW, IGHW, SIGMAW
    USE EIRMOD_CGRID, ONLY: LEVGEO
    USE EIRMOD_CTRIG, ONLY: INMTI, NTRII
    USE EIRMOD_CLGIN, ONLY: ILIIN, IGJUM0
    USE EIRMOD_CTEXT, ONLY: TXTTLW, TXTSPW, TXTUNW
    INTEGER, INTENT(IN) :: iStr

    INTEGER :: nSurf, iReq, i, k, n, t, nRec, nSrc, iRec, iSrc, iOff, iType, iIn
    INTEGER, ALLOCATABLE :: status(:)
    REAL(DP), ALLOCATABLE :: val(:,:,:), dev(:,:,:), area(:)
    REAL(DP), ALLOCATABLE :: fluxIn(:), heatIn(:), fluxOut(:,:), heatOut(:,:), sputtered(:,:)
    CHARACTER(LEN=10) :: name
    CHARACTER(LEN=12) :: dimRec
    CHARACTER(LEN=40) :: note
    CHARACTER(LEN=72) :: title
    CHARACTER(LEN=24) :: unit
    CHARACTER(LEN=1) :: kind, from
    LOGICAL :: hasDev, isKnown

    nSurf = ncSurfaces()
    IF (nSurf < 1) RETURN
    ALLOCATE (status(nSurf), area(nSurf))
    status = 0
    DO iReq = 1, nSrfReq
      i = srfNum(iReq)
      IF (i < 1 .OR. i > nSurf) CYCLE
      status(i) = 1
      IF (i <= NLIM .AND. ILIIN(i) == 0) THEN
        status(i) = 2
      ELSE IF (IGJUM0(i) /= 0) THEN
        ! deactivated, but it may still be a side of a triangle
        IF (LEVGEO == 4) THEN
          IF (.NOT. ANY(ABS(INMTI(1:3,1:NTRII)) == i)) status(i) = 3
        ELSE
          status(i) = 3
        END IF
      END IF
    END DO
    IF (ALL(status == 0)) RETURN

    area = SAREA(1:nSurf)
    WHERE (area == 666._DP) area = NF_FILL_DOUBLE
    IF (isTimeDep) area(nSurf) = NF_FILL_DOUBLE   ! time horizon
    CALL ncInt(F_SRF, 'surface_status', 'surface', status, '0: not requested, 1: given, '// &
               '2: disabled additional surface, 3: surface is out', isFixed=.TRUE.)
    CALL ncInt(F_SRF, 'surface_iliin', 'surface', ILIIN(1:nSurf), 'type of the surface (ILIIN): > 0 non-transparent; '// &
               '< 0 transparent, the incident fluxes are those in the positive direction, the emitted ones those in '// &
               'the negative direction; -3 transparent, the incident fluxes are the net fluxes', isFixed=.TRUE.)
    CALL ncPut(F_SRF, 'surface_area', 'surface', area, 'area of the surface', 'CM**2', isFixed=.TRUE.)

    ALLOCATE (fluxIn(nSurf), heatIn(nSurf), fluxOut(5,nSurf), heatOut(5,nSurf), sputtered(5,nSurf))
    fluxIn = 0._DP
    heatIn = 0._DP
    fluxOut = 0._DP
    heatOut = 0._DP
    sputtered = 0._DP

    DO t = 1, N_SRF
      name = srfName(t)
      IF (.NOT. LIVTALS(t)) THEN
        IF (ncOpen(F_SRF)) CALL ncAtt(F_SRF, 'not_available_'//TRIM(name), 'tally switched off')
        CYCLE
      END IF
      kind = srfKind(t)
      from = srfFrom(t)
      title = TXTTLW(1,t)
      unit = TXTUNW(1,t)
      dimRec = ncKind(kind)
      nSrc = 0
      SELECT CASE (kind)
        CASE ('0')
          nRec = 1
        CASE ('7')
          nRec = NADSI
          CALL putListText(F_SRF, TRIM(name), kind, nRec, TXTTLW(:,t), TXTSPW(:,t), TXTUNW(:,t))
          title = 'see ADDS_name'
          unit = 'see ADDS_unit'
        CASE ('8')
          nRec = NALSI
          CALL putListText(F_SRF, TRIM(name), kind, nRec, TXTTLW(:,t), TXTSPW(:,t), TXTUNW(:,t))
          title = 'see ALGS_name'
          unit = 'see ALGS_unit'
        CASE DEFAULT
          nRec = ncLength(TRIM(dimRec))
          IF (NEXTWI(t) > 0) nSrc = ncLength('from_'//TRIM(ncKind(from)))-1
      END SELECT
      IF (nRec < 1) CYCLE

      ALLOCATE (val(nRec,0:nSrc,nSurf), dev(nRec,0:nSrc,nSurf))
      val = NF_FILL_DOUBLE
      dev = NF_FILL_DOUBLE
      hasDev = .FALSE.
      DO i = 1, nSurf
        IF (status(i) /= 1) CYCLE
        SELECT CASE (kind)
          CASE ('0', '7', '8')
            val(1:nRec,0,i) = ESTIMS(NADDW(t)+1:NADDW(t)+nRec,i)
          CASE DEFAULT
            DO iSrc = 0, nSrc
              val(1,iSrc,i) = 0._DP
              DO iRec = 1, nRec-1
                k = iRec+iSrc*NEXTWI(t)
                val(iRec+1,iSrc,i) = ESTIMS(NADDW(t)+k,i)
                val(1,iSrc,i) = val(1,iSrc,i)+val(iRec+1,iSrc,i)
              END DO
            END DO
        END SELECT
        DO n = 1, NSIGSI
          IF (IIHW(n) /= t) CYCLE
          iRec = IGHW(n)
          iSrc = 0
          IF (nSrc > 0 .AND. iRec > 0) THEN
            iSrc = (iRec-1)/NEXTWI(t)
            iRec = iRec-iSrc*NEXTWI(t)
          END IF
          IF (kind == '0') iRec = 1
          IF (kind /= '0' .AND. kind /= '7' .AND. kind /= '8') iRec = iRec+1
          IF (iRec < 1 .OR. iRec > nRec .OR. iSrc > nSrc) CYCLE
          dev(iRec,iSrc,i) = SIGMAW(n,i)
          hasDev = .TRUE.
        END DO
      END DO

      CALL ncPut(F_SRF, TRIM(name), 'stratum surface '//TRIM(dimRec), RESHAPE(val(:,0,:),[nRec*nSurf]), &
                 title, unit, [iStr+1])
      IF (hasDev) &
        CALL ncPut(F_SRF, TRIM(name)//'_std', 'stratum surface '//TRIM(dimRec), RESHAPE(dev(:,0,:),[nRec*nSurf]), &
                   TRIM(title)//', relative standard deviation', '%', [iStr+1])
      IF (nSrc > 0) THEN
        note = ''
        IF (INDEX(name,'SPT') == 1) note = NOT_SCALED
        CALL ncPut(F_SRF, TRIM(name)//'_by_source', 'stratum surface from_'//TRIM(ncKind(from))//' '//TRIM(dimRec), &
                   RESHAPE(val,[nRec*(nSrc+1)*nSurf]), TRIM(title)//TRIM(note), unit, [iStr+1])
        IF (hasDev) &
          CALL ncPut(F_SRF, TRIM(name)//'_by_source_std', &
                     'stratum surface from_'//TRIM(ncKind(from))//' '//TRIM(dimRec), &
                     RESHAPE(dev,[nRec*(nSrc+1)*nSurf]), TRIM(title)//', relative standard deviation', '%', [iStr+1])
      END IF

      ! totals over species and types of particles, as in the text output
      isKnown = .TRUE.
      SELECT CASE (kind)
        CASE ('H')
          iType = 1
          iOff = 0
        CASE ('A')
          iType = 2
          iOff = NSPH
        CASE ('M')
          iType = 3
          iOff = NSPA
        CASE ('I')
          iType = 4
          iOff = NSPAM
        CASE ('P')
          iType = 5
          iOff = NSPAMI
        CASE DEFAULT
          isKnown = .FALSE.
      END SELECT
      IF (isKnown) THEN
        iIn = INDEX('HAMIP',from)
        DO i = 1, nSurf
          IF (status(i) /= 1) CYCLE
          SELECT CASE (t)
            CASE (1, 7, 13, 19)
              fluxIn(i) = fluxIn(i)+SUM(val(2:nRec,0,i)*NPRT(iOff+1:iOff+nRec-1))
            CASE (26, 32, 38, 44)
              heatIn(i) = heatIn(i)+val(1,0,i)
            CASE (2:6, 8:12, 14:18, 20:24)
              fluxOut(iIn,i) = fluxOut(iIn,i)+SUM(val(2:nRec,0,i)*NPRT(iOff+1:iOff+nRec-1))
            CASE (27:31, 33:37, 39:43, 45:49)
              heatOut(iIn,i) = heatOut(iIn,i)+val(1,0,i)
            CASE (51:75)
              sputtered(iType,i) = sputtered(iType,i)+val(1,0,i)
          END SELECT
        END DO
      END IF
      DEALLOCATE (val, dev)
    END DO

    DO i = 1, nSurf
      IF (status(i) == 1) CYCLE
      fluxIn(i) = NF_FILL_DOUBLE
      heatIn(i) = NF_FILL_DOUBLE
      fluxOut(:,i) = NF_FILL_DOUBLE
      heatOut(:,i) = NF_FILL_DOUBLE
      sputtered(:,i) = NF_FILL_DOUBLE
    END DO
    CALL ncPut(F_SRF, 'total_flux_incident', 'stratum surface', fluxIn, &
               'incident flux of nuclei, test particles without bulk ions', 'AMP', [iStr+1])
    CALL ncPut(F_SRF, 'total_energy_incident', 'stratum surface', heatIn, &
               'incident energy flux, test particles without bulk ions', 'WATT', [iStr+1])
    CALL ncPut(F_SRF, 'total_flux_emitted', 'stratum surface particle_type', RESHAPE(fluxOut,[5*nSurf]), &
               'emitted flux of nuclei by type of the incident particle', 'AMP', [iStr+1])
    CALL ncPut(F_SRF, 'total_energy_emitted', 'stratum surface particle_type', RESHAPE(heatOut,[5*nSurf]), &
               'emitted energy flux by type of the incident particle', 'WATT', [iStr+1])
    CALL ncPut(F_SRF, 'total_flux_sputtered', 'stratum surface particle_type', RESHAPE(sputtered,[5*nSurf]), &
               'sputtered flux by type of the sputtered particle', 'AMP', [iStr+1])

  END SUBROUTINE putSurfaces


  !> Tallies along non-default standard surfaces, if they are scored there.
  !! All segments of these surfaces are in one list, one surface after the other.
  SUBROUTINE putSegments (iStr)
    USE EIRMOD_PARMMOD, ONLY: NLIM, NSTS, NLIMPS, NLMPGS, NGITT
    USE EIRMOD_COUTAU, ONLY: NFSTWI, NEXTWI
    USE EIRMOD_CESTIM, ONLY: ESTIMS, NADDW, LIVTALS
    USE EIRMOD_CGRID, ONLY: LEVGEO, NR1ST, NP2ND, NT3RD, NR1P2, NP2T3
    USE EIRMOD_CGEOM, ONLY: XPOL, YPOL
    USE EIRMOD_CTRIG, ONLY: XTRIAN, YTRIAN, NECKE, INSPAT, SURF_TRIAN_ORDERED
    USE EIRMOD_CLGIN, ONLY: NSTSI, INUMP, IRPTA, IRPTE
    USE EIRMOD_CTEXT, ONLY: TXTTLW, TXTUNW
    INTEGER, INTENT(IN) :: iStr

    INTEGER, SAVE :: nSeg = 0
    INTEGER, ALLOCATABLE, SAVE :: segSrf(:), segPos(:), segI(:,:)
    REAL(DP), ALLOCATABLE, SAVE :: segX(:,:), segY(:,:), segArc(:)
    INTEGER :: iPass, i, is, j, ir, ip, it, k, iReq, jReq, t, n, kStart, kEnd, nExt
    INTEGER :: nr(3), na(3)
    LOGICAL :: isGiven, isAll
    REAL(DP) :: arc
    REAL(DP), ALLOCATABLE :: val(:), total(:,:)
    CHARACTER(LEN=72) :: title
    CHARACTER(LEN=24) :: unit

    IF (LEVGEO > 4 .OR. NLMPGS == NLIMPS) RETURN
    IF (.NOT. ANY(srfNum(1:nSrfReq) > NLIM .AND. srfNum(1:nSrfReq) <= NLIM+NSTSI .AND. &
                  srfTal(1:nSrfReq) > 0 .AND. srfTal(1:nSrfReq) <= N_SRF .AND. &
                  srfFlag(1:nSrfReq) >= 0)) RETURN

    ! list of the segments: counted first, then filled
    IF (.NOT. ALLOCATED(segSrf)) THEN
      DO iPass = 1, 2
        n = 0
        DO is = 1, NSTSI
          i = NLIM+is
          ! the time horizon is no surface of the grid
          IF (LEVGEO /= 4 .AND. ALL(INUMP(is,1:3) == 0)) CYCLE
          IF (LEVGEO == 4) THEN
            arc = 0._DP
            DO j = 1, SURF_TRIAN_ORDERED(i)%NUMTR
              n = n+1
              IF (iPass == 1) CYCLE
              it = SURF_TRIAN_ORDERED(i)%ITRIAS(j)
              ip = SURF_TRIAN_ORDERED(i)%ITRISI(j)
              segSrf(n) = i
              segPos(n) = NLIM+NSTS+INSPAT(ip,it)
              segI(:,n) = [it, ip, 1]
              segX(1,n) = XTRIAN(NECKE(ip,it))
              segY(1,n) = YTRIAN(NECKE(ip,it))
              segX(2,n) = XTRIAN(NECKE(MOD(ip,3)+1,it))
              segY(2,n) = YTRIAN(NECKE(MOD(ip,3)+1,it))
              arc = arc+SQRT((segX(2,n)-segX(1,n))**2+(segY(2,n)-segY(1,n))**2)
              segArc(n) = arc
            END DO
          ELSE
            na = MAX(1,IRPTA(is,1:3))
            nr = [NR1ST, NP2ND, NT3RD]
            nr = MAX(na,MIN(IRPTE(is,1:3)-1,MAX(1,nr-1)))
            IF (INUMP(is,2) /= 0) THEN
              na(2) = INUMP(is,2)
              nr(2) = na(2)
            ELSE IF (INUMP(is,1) /= 0) THEN
              na(1) = INUMP(is,1)
              nr(1) = na(1)
            ELSE
              na(3) = INUMP(is,3)
              nr(3) = na(3)
            END IF
            DO it = na(3), nr(3)
              arc = 0._DP
              DO ip = na(2), nr(2)
                DO ir = na(1), nr(1)
                  n = n+1
                  IF (iPass == 1) CYCLE
                  segSrf(n) = i
                  segI(:,n) = [ir, ip, it]
                  IF (INUMP(is,2) /= 0) THEN
                    segPos(n) = ir+(it-1)*NR1P2
                    IF (LEVGEO == 3) THEN
                      segX(:,n) = [XPOL(ir,ip), XPOL(ir+1,ip)]
                      segY(:,n) = [YPOL(ir,ip), YPOL(ir+1,ip)]
                    END IF
                  ELSE IF (INUMP(is,1) /= 0) THEN
                    segPos(n) = ip+(it-1)*NP2T3
                    IF (LEVGEO == 3 .AND. NP2ND > 1) THEN
                      segX(:,n) = [XPOL(ir,ip), XPOL(ir,ip+1)]
                      segY(:,n) = [YPOL(ir,ip), YPOL(ir,ip+1)]
                    END IF
                  ELSE
                    segPos(n) = ir+(ip-1)*NR1P2
                  END IF
                  segPos(n) = NLIM+NSTS+segPos(n)+(is-1)*NGITT
                  IF (LEVGEO == 3 .AND. INUMP(is,3) == 0 .AND. segX(1,n) < NF_FILL_DOUBLE) THEN
                    arc = arc+SQRT((segX(2,n)-segX(1,n))**2+(segY(2,n)-segY(1,n))**2)
                    segArc(n) = arc
                  END IF
                END DO
              END DO
            END DO
          END IF
        END DO
        IF (iPass == 1) THEN
          nSeg = n
          ALLOCATE (segSrf(n), segPos(n), segI(3,n), segX(2,n), segY(2,n), segArc(n))
          segX = NF_FILL_DOUBLE
          segY = NF_FILL_DOUBLE
          segArc = NF_FILL_DOUBLE
        END IF
      END DO
    END IF
    IF (nSeg < 1) RETURN

    CALL ncSetDim('segment', nSeg)
    CALL ncInt(F_SRF, 'segment_surface', 'segment', [(ncSurfaceNo(segSrf(j)),j=1,nSeg)], &
               'number of the surface as in the coordinate surface', isFixed=.TRUE.)
    CALL ncInt(F_SRF, 'segment_ir', 'segment', segI(1,:), &
               'radial index of the segment (triangles: number of the triangle)', isFixed=.TRUE.)
    CALL ncInt(F_SRF, 'segment_ip', 'segment', segI(2,:), &
               'poloidal index of the segment (triangles: side of the triangle, 1 to 3)', isFixed=.TRUE.)
    CALL ncInt(F_SRF, 'segment_it', 'segment', segI(3,:), 'toroidal index of the segment', isFixed=.TRUE.)
    IF (LEVGEO >= 3) THEN
      CALL ncPut(F_SRF, 'segment_x1', 'segment', segX(1,:), 'first coordinate of the first end point', 'CM', isFixed=.TRUE.)
      CALL ncPut(F_SRF, 'segment_y1', 'segment', segY(1,:), 'second coordinate of the first end point', 'CM', isFixed=.TRUE.)
      CALL ncPut(F_SRF, 'segment_x2', 'segment', segX(2,:), 'first coordinate of the second end point', 'CM', isFixed=.TRUE.)
      CALL ncPut(F_SRF, 'segment_y2', 'segment', segY(2,:), 'second coordinate of the second end point', 'CM', isFixed=.TRUE.)
      CALL ncPut(F_SRF, 'segment_arc', 'segment', segArc, 'arc length along the surface at the end of the segment', &
                 'CM', isFixed=.TRUE.)
    END IF

    ALLOCATE (val(nSeg))
    DO iReq = 1, nSrfReq
      t = srfTal(iReq)
      IF (.NOT. isWanted(iReq)) CYCLE
      ! one tally may be requested for several surfaces: write them together
      isGiven = .FALSE.
      DO jReq = 1, iReq-1
        isGiven = isGiven .OR. (srfTal(jReq) == t .AND. isWanted(jReq))
      END DO
      IF (isGiven) CYCLE

      nExt = NEXTWI(t)
      isAll = srfKind(t) >= 'A' .AND. NFSTWI(t) >= 1
      ALLOCATE (total(nSeg,0:NFSTWI(t)))
      total = NF_FILL_DOUBLE
      DO jReq = iReq, nSrfReq
        IF (srfTal(jReq) /= t) CYCLE
        IF (.NOT. isWanted(jReq)) CYCLE
        kStart = 1
        kEnd = NFSTWI(t)
        IF (srfSpz(jReq,1) > 0) THEN
          kStart = srfSpz(jReq,1)
          kEnd = MIN(NFSTWI(t),MAX(kStart,srfSpz(jReq,2)))
        END IF
        DO j = 1, nSeg
          IF (segSrf(j) /= srfNum(jReq) .OR. segPos(j) > NLMPGS) CYCLE
          DO k = kStart, kEnd
            total(j,k) = ESTIMS(NADDW(t)+k,segPos(j))
          END DO
          ! sum over species, without the parts by source
          IF (.NOT. isAll .OR. kStart > 1) CYCLE
          k = NFSTWI(t)
          IF (nExt > 0) k = nExt
          IF (kEnd < k) CYCLE
          total(j,0) = SUM(total(j,1:k))
        END DO
      END DO
      DO k = 0, NFSTWI(t)
        IF (ALL(total(:,k) == NF_FILL_DOUBLE)) CYCLE
        val = total(:,k)
        title = TXTTLW(1,t)
        unit = TXTUNW(1,t)
        IF (srfKind(t) == '7' .OR. srfKind(t) == '8') THEN
          title = 'see '//TRIM(srfName(t))//'_name'
          unit = 'see '//TRIM(srfName(t))//'_unit'
        END IF
        CALL putItem(F_SRF, TRIM(srfName(t)), '_segments', iStr, srfKind(t), srfFrom(t), nExt, k, 'segment', &
                     val, TRIM(title)//', along the surface', unit)
      END DO
      DEALLOCATE (total)
    END DO

  CONTAINS

    !> .TRUE. if this request asks for a tally along a surface.
    LOGICAL FUNCTION isWanted (iAsk)
      INTEGER, INTENT(IN) :: iAsk

      isWanted = srfTal(iAsk) >= 1 .AND. srfTal(iAsk) <= N_SRF .AND. srfFlag(iAsk) >= 0 .AND. &
                 srfNum(iAsk) > NLIM .AND. srfNum(iAsk) <= NLIM+NSTSI
      IF (isWanted) isWanted = LIVTALS(srfTal(iAsk)) .AND. ANY(segSrf(1:nSeg) == srfNum(iAsk))

    END FUNCTION isWanted

  END SUBROUTINE putSegments


  !=============================================================================
  ! Results: energy spectra
  !=============================================================================

  !> Energy spectra of one stratum (0: sum over strata).
  SUBROUTINE putSpectra (iStr)
    USE EIRMOD_PARMMOD, ONLY: NADSPC, NLIM
    USE EIRMOD_COMUSR, ONLY: NSPH, NSPA, NSPAM, NSPAMI, TEXTS
    USE EIRMOD_CESTIM, ONLY: ESTIML
    USE EIRMOD_CSDVI, ONLY: NSIGI_SPC
    INTEGER, INTENT(IN) :: iStr

    INTEGER :: i, ie, nBin, nMax, nDeg, iOff(0:4), iMeta(10,NADSPC)
    REAL(DP) :: low, high, middle, rMeta(5,NADSPC)
    REAL(DP), ALLOCATABLE :: bin(:,:,:), val(:,:), dev(:,:), leg(:,:), total(:), totDev(:)
    CHARACTER(LEN=8) :: name(NADSPC)
    CHARACTER(LEN=32) :: unit(NADSPC), unitSum(NADSPC)
    CHARACTER(LEN=16) :: quantity(NADSPC)

    IF (NADSPC < 1) RETURN
    nMax = 0
    nDeg = 0
    DO i = 1, NADSPC
      nMax = MAX(nMax,ESTIML(i)%NSPC+2)
      IF (ESTIML(i)%ISPCOPT == 2) nDeg = MAX(nDeg,ESTIML(i)%ISPLDEG)
    END DO
    CALL ncSetDim('spectrum', NADSPC)
    CALL ncSetDim('bin', nMax)
    CALL ncSetDim('legendre_index', nDeg)
    ALLOCATE (bin(3,nMax,NADSPC), val(nMax,NADSPC), dev(nMax,NADSPC), total(NADSPC), totDev(NADSPC))
    bin = NF_FILL_DOUBLE
    val = NF_FILL_DOUBLE
    dev = NF_FILL_DOUBLE
    iOff = [0, NSPH, NSPA, NSPAM, NSPAMI]

    DO i = 1, NADSPC
      ASSOCIATE (s => ESTIML(i))
        nBin = s%NSPC
        iMeta(:,i) = [s%ISRFCLL, s%ISPCSRF, s%ISPCTYP, s%IPRTYP, s%IPRSP, nBin, 0, s%IDIREC, s%ISPCOPT, s%ISPLDEG]
        IF (s%ISRFCLL == 0) iMeta(2,i) = MERGE(NLIM-s%ISPCSRF, s%ISPCSRF, s%ISPCSRF > NLIM)
        IF (s%LOG) iMeta(7,i) = 1
        rMeta(:,i) = [s%SPCMIN, s%SPCMAX, s%SPCVX, s%SPCVY, s%SPCVZ]
        IF (s%LOG) rMeta(1:2,i) = 10._DP**rMeta(1:2,i)
        IF (s%IDIREC <= 0) rMeta(3:5,i) = NF_FILL_DOUBLE
        name(i) = 'sum'
        IF (s%IPRSP > 0) name(i) = TEXTS(iOff(s%IPRTYP)+s%IPRSP)
        SELECT CASE (s%ISPCTYP)
          CASE (1)
            quantity(i) = 'particle'
            unit(i) = '#/CM**3/EV'
            IF (s%ISRFCLL == 0) unit(i) = 'AMP/EV'
          CASE (2)
            quantity(i) = 'energy'
            unit(i) = 'EV/CM**3/EV'
            IF (s%ISRFCLL == 0) unit(i) = 'WATT/EV'
          CASE DEFAULT
            quantity(i) = 'momentum'
            unit(i) = '(G*CM/S)/CM**3/EV'
        END SELECT
        unitSum(i) = unit(i)(1:LEN_TRIM(unit(i))-3)
        DO ie = 0, nBin+1
          low = s%SPCMIN+(ie-1)*s%SPCDEL
          high = s%SPCMIN+ie*s%SPCDEL
          middle = s%SPCMIN+(ie-0.5_DP)*s%SPCDEL
          IF (s%LOG) THEN
            low = 10._DP**low
            high = 10._DP**high
            middle = 10._DP**middle
          END IF
          IF (ie == 0) low = 0._DP
          bin(1:2,ie+1,i) = [low, high]
          IF (ie > 0 .AND. ie <= nBin) bin(3,ie+1,i) = middle
          IF (ie == nBin+1) bin(2,ie+1,i) = NF_FILL_DOUBLE
          val(ie+1,i) = s%SPC(ie)
          IF (NSIGI_SPC > 0) dev(ie+1,i) = s%SGM(ie)
        END DO
        total(i) = s%SPCS
        IF (NSIGI_SPC > 0) totDev(i) = s%SGMS
      END ASSOCIATE
    END DO

    ! what the spectra are
    CALL ncInt(F_SPC, 'spectrum_place', 'spectrum', iMeta(1,:), &
               '0: at a surface, 1: in a cell of the tally grid, 2: in a cell of the geometry grid', isFixed=.TRUE.)
    CALL ncInt(F_SPC, 'spectrum_where', 'spectrum', iMeta(2,:), 'number of the cell, or of the surface: '// &
               'positive: additional surface, negative: non-default standard surface', isFixed=.TRUE.)
    CALL ncInt(F_SPC, 'spectrum_quantity', 'spectrum', iMeta(3,:), '1: particles, 2: energy, 3: momentum', isFixed=.TRUE.)
    CALL ncText(F_SPC, 'spectrum_quantity_name', 'spectrum', quantity, 16, 'quantity of the spectrum', isFixed=.TRUE.)
    CALL ncInt(F_SPC, 'spectrum_particle_type', 'spectrum', iMeta(4,:), &
               '0: photons, 1: atoms, 2: molecules, 3: test ions, 4: bulk ions', isFixed=.TRUE.)
    CALL ncInt(F_SPC, 'spectrum_species', 'spectrum', iMeta(5,:), 'number of the species, 0: sum over species', &
               isFixed=.TRUE.)
    CALL ncText(F_SPC, 'spectrum_species_name', 'spectrum', name, 8, 'name of the species', isFixed=.TRUE.)
    CALL ncText(F_SPC, 'spectrum_unit', 'spectrum', unit, 32, 'unit of the spectrum', isFixed=.TRUE.)
    CALL ncText(F_SPC, 'spectrum_integral_unit', 'spectrum', unitSum, 32, 'unit of the integral of the spectrum', &
                isFixed=.TRUE.)
    CALL ncInt(F_SPC, 'spectrum_bins', 'spectrum', iMeta(6,:), 'number of energy bins without the two outer bins', &
               isFixed=.TRUE.)
    CALL ncInt(F_SPC, 'spectrum_is_log', 'spectrum', iMeta(7,:), '1: bins of equal width in log10 of the energy', &
               isFixed=.TRUE.)
    CALL ncPut(F_SPC, 'spectrum_energy_min', 'spectrum', rMeta(1,:), 'lower end of the energy range', 'EV', isFixed=.TRUE.)
    CALL ncPut(F_SPC, 'spectrum_energy_max', 'spectrum', rMeta(2,:), 'upper end of the energy range', 'EV', isFixed=.TRUE.)
    IF (ANY(iMeta(8,:) > 0)) THEN
      CALL ncSetDim('coordinate', 3)
      CALL ncPut(F_SPC, 'spectrum_direction', 'spectrum coordinate', RESHAPE(rMeta(3:5,:),[3*NADSPC]), &
                 'unit vector (x, y, z): the energy is that of the motion along it, negative against it', &
                 isFixed=.TRUE.)
    END IF

    ! bins: first and last bin hold everything outside the energy range
    CALL ncPut(F_SPC, 'bin_low', 'spectrum bin', RESHAPE(bin(1,:,:),[nMax*NADSPC]), &
               'lower energy of the bin; the first bin holds everything below the energy range', 'EV', isFixed=.TRUE.)
    CALL ncPut(F_SPC, 'bin_high', 'spectrum bin', RESHAPE(bin(2,:,:),[nMax*NADSPC]), &
               'upper energy of the bin; the last bin of a spectrum has no upper end', 'EV', isFixed=.TRUE.)
    CALL ncPut(F_SPC, 'bin_energy', 'spectrum bin', RESHAPE(bin(3,:,:),[nMax*NADSPC]), &
               'energy at the centre of the bin', 'EV', isFixed=.TRUE.)

    CALL ncPut(F_SPC, 'SPC', 'stratum spectrum bin', RESHAPE(val,[nMax*NADSPC]), &
               'energy spectrum, per energy', 'see spectrum_unit', [iStr+1])
    CALL ncPut(F_SPC, 'SPCS', 'stratum spectrum', total, 'integral of the spectrum', 'see spectrum_integral_unit', [iStr+1])
    IF (NSIGI_SPC > 0) THEN
      CALL ncPut(F_SPC, 'SPC_std', 'stratum spectrum bin', RESHAPE(dev,[nMax*NADSPC]), &
                 'relative standard deviation of the spectrum', '%', [iStr+1])
      CALL ncPut(F_SPC, 'SPCS_std', 'stratum spectrum', totDev, &
                 'relative standard deviation of the integral of the spectrum', '%', [iStr+1])
    END IF

    ! Legendre expansion of the angular distribution
    IF (nDeg > 0) THEN
      ALLOCATE (leg(nDeg,nMax))
      DO i = 1, NADSPC
        IF (ESTIML(i)%ISPCOPT /= 2) CYCLE
        leg = NF_FILL_DOUBLE
        DO ie = 0, ESTIML(i)%NSPC+1
          leg(1:ESTIML(i)%ISPLDEG,ie+1) = ESTIML(i)%SPCAN(1:ESTIML(i)%ISPLDEG,ie)
        END DO
        CALL ncPut(F_SPC, 'SPCAN', 'stratum spectrum bin legendre_index', RESHAPE(leg,[nDeg*nMax]), &
                   'coefficients of the Legendre expansion of the angular distribution', &
                   'see spectrum_unit', [iStr+1,i])
      END DO
    END IF

  END SUBROUTINE putSpectra


  !=============================================================================
  ! Tables: eirene_trajectories.nc and eirene_diagnostics.nc
  !=============================================================================

  !> Defines one table. A column is given as kind|name|unit|meaning, kind is
  !! i (integer) or r (real number).
  SUBROUTINE tabDefine (iTab, iFile, isAll, name, title, columns, textCol)
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    INTEGER, INTENT(IN) :: iTab, iFile
    LOGICAL, INTENT(IN) :: isAll
    CHARACTER(LEN=*), INTENT(IN) :: name, title, columns(:)
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: textCol

    EXTERNAL :: EIRENE_EXIT_OWN
    INTEGER :: n

    n = SIZE(columns)
    IF (n + 2 > M_COL) THEN
      WRITE (IUNOUT,*) 'EIRMOD_NETCDF_OUTPUT: M_COL TOO SMALL FOR TABLE ', name
      CALL EIRENE_EXIT_OWN(1)
    END IF
    tabDef(iTab)%name = name
    tabDef(iTab)%title = title
    tabDef(iTab)%iFile = iFile
    tabDef(iTab)%isAll = isAll
    tabDef(iTab)%col(1:n) = columns
    IF (isAll) THEN
      tabDef(iTab)%col(n+1) = 'i|process||number of the MPI process'
      tabDef(iTab)%col(n+2) = 'i|thread||number of the OpenMP thread'
      n = n+2
    END IF
    tabDef(iTab)%nCol = n
    IF (PRESENT(textCol)) tabDef(iTab)%textCol = textCol

  END SUBROUTINE tabDefine


  !> Part no. n of the definition of a column.
  FUNCTION tabPart (column, n) RESULT (part)
    CHARACTER(LEN=*), INTENT(IN) :: column
    INTEGER, INTENT(IN) :: n
    CHARACTER(LEN=L_DEF) :: part

    INTEGER :: i, iPos, k

    part = column
    DO i = 1, n-1
      iPos = INDEX(part,'|')
      IF (iPos == 0) iPos = LEN(part)
      part = part(iPos+1:)
    END DO
    k = INDEX(part,'|')
    IF (k > 0) part = part(1:k-1)

  END FUNCTION tabPart


  !> Defines all tables.
  SUBROUTINE tabSetup

    hasTabDef = .TRUE.

    CALL tabDefine(NCT_TRACK, F_TRJ, .TRUE., 'event', &
      'events along the test particle histories (TRCHST), one row per event', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|particle||number of the history in the stratum (per process)', &
      'i|type||type of the event, see event_type_name', &
      'i|species||number of the species in the list of all species', &
      'i|level||splitting level', &
      'r|x|CM|position', &
      'r|y|CM|position', &
      'r|z|CM|position', &
      'r|vx||unit vector of the velocity, or reduced velocity parallel to B (is_parallel)', &
      'r|vy||unit vector of the velocity, or reduced velocity parallel to B (is_parallel)', &
      'r|vz||unit vector of the velocity, or reduced velocity parallel to B (is_parallel)', &
      'r|speed|CM/SEC|velocity, or velocity parallel to B (is_parallel)', &
      'i|is_parallel||1: velocity is the reduced one along the magnetic field (test ions)', &
      'r|energy_parallel|EV|energy of the motion parallel to B, only if is_parallel is 1', &
      'r|energy|EV|kinetic energy', &
      'r|weight||statistical weight', &
      'r|time|s|time of flight', &
      'r|generation||number of generations', &
      'i|radial_cell||cell number in 1st (radial or triangle) direction, NRCELL', &
      'i|poloidal_cell||cell number in 2nd (poloidal) direction, NPCELL', &
      'i|toroidal_cell||cell number in 3rd (toroidal) direction, NTCELL', &
      'i|additional_cell||number of the additional cell, NACELL', &
      'i|block||number of the grid block, NBLOCK', &
      'i|cell||number of the cell, as the index cell of the other files', &
      'i|polygon||index of the cell along the polygon, IPOLG', &
      'i|period||toroidal segment, IPERID', &
      'i|toroidal_segment||toroidal segment, NNTCLL', &
      'r|phi|degree|toroidal angle', &
      'i|surface_direction||surface hit: 1 radial, 2 poloidal, 3 toroidal, 4 additional', &
      'i|surface_index||surface hit: number of the radial, poloidal, toroidal or additional surface', &
      'r|surface_cosine||cosine of the angle of incidence', &
      'i|tetrahedron_side||number of the surface at the side of the tetrahedron, INMTIT', &
      'i|itime||flag ITIME: 1 flight through the standard mesh, otherwise the mesh is left out', &
      'i|ifpath||flag IFPATH: 1 collision rates are calculated, otherwise not (vacuum)', &
      'i|iupdte||flag IUPDTE: 1 volume tallies are scored, otherwise not', &
      'i|icol||flag ICOL: 1 conditional expectation estimator, collision already sampled', &
      'r|yield||sputtering yield (only the two sputtering events)', &
      'i|partner||collision partner: 1 ion, 2 neutral (only the elastic collisions)'])

    CALL tabDefine(NCT_CHORD, F_DIA, .FALSE., 'TRCSIG_chord', &
      'points along the lines of sight of input block 12 (TRCSIG)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|chord||number of the line of sight', &
      'i|point||1: given point C2, 2: found start P1, 3: found end P2, 4: jump by periodicity, '// &
      '5: crossing of a surface (with TRCHST)', &
      'r|x|CM|position', &
      'r|y|CM|position', &
      'r|z|CM|position', &
      'r|vx||unit vector along the line', &
      'r|vy||unit vector along the line', &
      'r|vz||unit vector along the line', &
      'i|radial_cell||cell number in 1st (radial or triangle) direction, NRCELL', &
      'i|poloidal_cell||cell number in 2nd (poloidal) direction, NPCELL', &
      'i|toroidal_cell||cell number in 3rd (toroidal) direction, NTCELL', &
      'i|additional_cell||number of the additional cell, NACELL', &
      'i|block||number of the grid block, NBLOCK', &
      'i|polygon||index of the cell along the polygon, IPOLG'])

    CALL tabDefine(NCT_PHASE, F_DIA, .TRUE., 'TRCTIM_phase', &
      'CPU time of the parts of the initialisation (TRCTIM)', &
      [CHARACTER(LEN=L_DEF) :: 'r|cpu_time|s|CPU time'], 'c|name||name of the part')

    CALL tabDefine(NCT_HISTORY, F_DIA, .TRUE., 'TRCTIM_history', &
      'CPU time of every test particle history (TRCTIM)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|particle||number of the history in the stratum (per process)', &
      'r|cpu_time|s|CPU time'])

    CALL tabDefine(NCT_THREAD, F_DIA, .TRUE., 'TRCTIM_thread', &
      'work of the OpenMP threads in the loop over the histories (TRCTIM)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|number||number of the OpenMP thread the row is about', &
      'r|busy_time|s|time in which the thread followed histories', &
      'i|histories||number of histories followed by the thread', &
      'r|reduce_time|s|time to add up the tallies of all threads'])

    CALL tabDefine(NCT_CHKTIM, F_DIA, .TRUE., 'TRCHKTIM', &
      'CPU time spent in following each species (TRCHKTIM)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum, 0: sum over strata', &
      'i|particle_type||1 photon, 2 atom, 3 molecule, 4 test ion', &
      'i|species||number of the species of this type, 0: sum over species', &
      'r|cpu_time|s|CPU time'])

    CALL tabDefine(NCT_SEED, F_DIA, .TRUE., 'TRCRNF_stratum', &
      'start of the random numbers of each stratum (TRCRNF)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|ninitl||input NINITL of the stratum', &
      'i|seed||seed as used'])

    CALL tabDefine(NCT_FIRST, F_DIA, .TRUE., 'TRCRNF_history', &
      'start of the random numbers of each history (TRCRNF, only with NLCRR)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|particle||number of the history in the stratum', &
      'i|seed||seed of the history', &
      'i|seed_stratum||seed of the stratum', &
      'r|random||first random number of the history'])

    CALL tabDefine(NCT_REJECT, F_DIA, .TRUE., 'TRCLST', &
      'efficiency of the rejection sampling of the velocity after collisions (TRCLST)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum after which it was written; numbers are summed since the start', &
      'i|process_type||1 charge exchange (VELOCX), 2 elastic (VELOEL), 3 ion impact (VELOPI)', &
      'i|reaction||number of the reaction (IRCX, IREL, IRPI)', &
      'r|calls||number of calls', &
      'r|samplings||mean number of samplings per call'])

    CALL tabDefine(NCT_CENSUS, F_DIA, .FALSE., 'TRCCEN', &
      'census at the end of the time step (TRCCEN)', &
      [CHARACTER(LEN=L_DEF) :: &
      'r|time_start|s|start of the next time cycle', &
      'r|time_end|s|end of the next time cycle', &
      'i|scores||number of scores on the census', &
      'i|histories||number of histories on the census', &
      'r|flux|AMP|flux on the census, in atoms', &
      'r|flux_error|%|relative standard deviation of the flux'])

    CALL tabDefine(NCT_CENFLX, F_DIA, .FALSE., 'TRCCEN_flux', &
      'fluxes on the census per stratum and species (TRCCEN)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum, 0: sum over strata', &
      'i|particle_type||1 photon, 2 atom, 3 molecule, 4 test ion', &
      'i|species||number of the species of this type, 0: sum over species', &
      'r|flux|AMP|flux on the census'])

    CALL tabDefine(NCT_ADVICE, F_DIA, .FALSE., 'TRCREC', &
      'recommended number of histories per stratum (TRCREC)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|histories||number of histories in the input (NPTS)', &
      'i|recommended||recommended number of histories', &
      'r|ratio||recommended relative weight / actual relative weight'])

    CALL tabDefine(NCT_INTEG, F_DIA, .TRUE., 'TRCSCL_integral', &
      'terms of the particle balance before rescaling (TRCSCL)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|species||number of the species of the particle that is gained or lost, 0: sum over species', &
      'i|from_species||number of the species of the particle it comes from, 0: sum over species', &
      'r|value|AMP|value'], 'c|name||name of the term in EIRENE')

    CALL tabDefine(NCT_SCALE4, F_DIA, .TRUE., 'TRCSCL_total', &
      'equations for the rescaling factors per type of particle, matrix * factors = rhs (TRCSCL)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|stage||1: before the solution, 2: after the solution', &
      'i|row||row: 1 atoms, 2 molecules, 3 test ions, 4 photons', &
      'i|column||column: 1 atoms, 2 molecules, 3 test ions, 4 photons, 0: right hand side', &
      'r|value||value'])

    CALL tabDefine(NCT_SCALES, F_DIA, .TRUE., 'TRCSCL_species', &
      'equations for the rescaling factors per species, matrix * factors = rhs (TRCSCL)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|stage||1: before the solution', &
      'i|row||row: atoms, then molecules, test ions, photons', &
      'i|column||column: atoms, then molecules, test ions, photons; 0: right hand side', &
      'r|value||value'])

    CALL tabDefine(NCT_BGK, F_DIA, .FALSE., 'TRCMOD', &
      'artificial background species for collisions between neutrals (TRCMOD)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|bulk_ion||number of the artificial bulk ion species', &
      'i|is_cross||0: self-collision, 1: collision between two species', &
      'i|type_1||type of the first particle: 0 photon, 1 atom, 2 molecule, 3 test ion', &
      'i|species_1||species of the first particle', &
      'i|bgk_1||index of the first particle in the tally BGKV', &
      'i|reaction_1||number of the elastic reaction (IREL)', &
      'i|type_2||type of the second particle', &
      'i|species_2||species of the second particle', &
      'i|bgk_2||index of the second particle in the tally BGKV'])

    CALL tabDefine(NCT_CROSS, F_DIA, .FALSE., 'TRCMOD_cross', &
      'pairs of artificial background species for cross-collisions (TRCMOD)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|bulk_ion_1||number of the first artificial bulk ion species', &
      'i|bulk_ion_2||number of the second artificial bulk ion species', &
      'i|temperature_1||index of the ion temperature of the first species', &
      'i|temperature_2||index of the ion temperature of the second species', &
      'r|temperature|EV|cross-collision temperature, volume average'])

    CALL tabDefine(NCT_SOURCE, F_DIA, .TRUE., 'TRCSOU', &
      'data of the primary source of each stratum (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|nemod1||1st digit of NEMODS: energy of the source particles', &
      'i|nemod2||2nd digit of NEMODS', &
      'i|nemod3||3rd digit of NEMODS', &
      'r|snorm||length of the vector (SORCTX, SORCTY, SORCTZ) in the input'])

    CALL tabDefine(NCT_RANGE, F_DIA, .TRUE., 'TRCSOU_range', &
      'flags of the source ranges of each stratum (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|range||number of the source range (sub-stratum)', &
      'i|iicsor||value of IICSOR', &
      'i|itisor||value of ITISOR', &
      'i|ifpsor||value of IFPSOR', &
      'i|iupsor||value of IUPSOR'])

    CALL tabDefine(NCT_RECOMB, F_DIA, .FALSE., 'TRCSOU_recombination', &
      'volume recombination, integrated over the grid (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|bulk_ion||number of the bulk ion species', &
      'i|reaction||number of the recombination reaction (IRRC), 0: sum', &
      'r|particles|AMP|loss of ions', &
      'r|ion_energy|WATT|loss of ion energy', &
      'r|electron_energy|WATT|loss of electron energy', &
      'r|momentum_x|G*CM/SEC*AMP|loss of momentum, x', &
      'r|momentum_y|G*CM/SEC*AMP|loss of momentum, y', &
      'r|momentum_z|G*CM/SEC*AMP|loss of momentum, z'])

    CALL tabDefine(NCT_BREMS, F_DIA, .FALSE., 'TRCSOU_bremsstrahlung', &
      'bremsstrahlung, integrated over the grid (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|bulk_ion||number of the bulk ion species', &
      'r|power|WATT|bremsstrahlung'])

    CALL tabDefine(NCT_VOLSRC, F_DIA, .FALSE., 'TRCSOU_volume', &
      'volume sources (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|range||number of the source range (sub-stratum)', &
      'i|reaction||number of the recombination reaction (IRRC)', &
      'i|bulk_ion||number of the bulk ion species', &
      'i|cells||number of cells with a source (ICMX)', &
      'r|flux|AMP|strength of the source'])

    CALL tabDefine(NCT_STEP, F_DIA, .FALSE., 'TRCSOU_step', &
      'step functions for the sampling of surface sources (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|step||number of the step function', &
      'i|point||number of the point along the surface', &
      'i|species||number of the species (only species with a flux)', &
      'r|arc|CM|arc length at the start of the step', &
      'r|flux|AMP/CM|flux per arc length; fill value at the last point'])

    CALL tabDefine(NCT_STEPTOT, F_DIA, .FALSE., 'TRCSOU_step_total', &
      'step functions, integrated along the surface (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|step||number of the step function', &
      'i|species||number of the species', &
      'r|flux|AMP|particle flux', &
      'r|kinetic_energy|WATT|flux of kinetic energy', &
      'r|sheath_energy|WATT|energy gained in the sheath'])

    CALL tabDefine(NCT_STEPSUB, F_DIA, .FALSE., 'TRCSOU_step_range', &
      'part of a step function used by a source range (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum', &
      'i|range||number of the source range (sub-stratum)', &
      'i|direction||direction of the step function: 1 radial, 2 poloidal, 3 toroidal', &
      'i|step||number of the step function', &
      'i|species||species used for the sampling, 0: all', &
      'r|arc_start|CM|start of the part', &
      'r|arc_end|CM|end of the part', &
      'r|random_start||start of the range of the random numbers', &
      'r|random_end||end of the range of the random numbers'])

    CALL tabDefine(NCT_STEPMOD, F_DIA, .FALSE., 'TRCSOU_step_state', &
      'how the step functions were set (TRCSOU)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum, fill value: not known', &
      'i|step||number of the step function'], &
      'c|state||set by default model, was already set, reversed, or initialised')

    CALL tabDefine(NCT_LINE, F_DIA, .FALSE., 'TRCSIG_line', &
      'emission lines, integrated over the grid (TRCSIG)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stratum||number of the stratum, 0: sum over strata', &
      'i|line||number of the line', &
      'i|component||number of the part of the emission (coupling to a species), 0: sum', &
      'i|addv_index||index of the profile in the volume tally ADDV', &
      'r|einstein|1/s|Einstein coefficient', &
      'r|energy|EV|energy of the transition', &
      'r|flux|AMP|emitted photons', &
      'r|power|WATT|emitted power'], 'c|name||name of the line, or of the coupling')

    CALL tabDefine(NCT_SLOPE, F_DIA, .FALSE., 'TRCSIG_slope', &
      'range used to fit the slope of the line integrated spectrum (TRCSIG)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|chord||number of the line of sight', &
      'r|energy_start|EV|start of the range', &
      'r|energy_end|EV|end of the range', &
      'r|temperature_max|EV|largest ion temperature along the line'])

    CALL tabDefine(NCT_TILINE, F_DIA, .FALSE., 'TRCSIG_temperature', &
      'ion temperature from the slope of the line integrated spectrum (TRCSIG)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|chord||number of the line of sight', &
      'r|value|EV|temperature'])

    CALL tabDefine(NCT_FLXSUM, F_DIA, .FALSE., 'TRCINT_flux_sum', &
      'wall fluxes for the plasma code, control of the sum over the segments (TRCINT)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|surface||number of the non-default standard surface', &
      'i|species||number of the species, 0: none', &
      'r|standard||value of the surface', &
      'r|resolved||sum over the segments of the surface'], 'c|name||name of the flux')

    CALL tabDefine(NCT_FLXOLD, F_DIA, .FALSE., 'TRCINT_flux_old', &
      'wall fluxes for the plasma code, comparison with the older diagnostics (TRCINT)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|surface||number of the non-default standard surface', &
      'i|species||number of the species, 0: none', &
      'r|new||new value', &
      'r|old||value of the older diagnostics'], 'c|name||name of the flux')

    CALL tabDefine(NCT_BACK, F_DIA, .FALSE., 'TRCINT_background', &
      'volume averages of the background data (TRCINT)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|stage||1: before the Monte Carlo calculation, 2: after the routine MODUSR', &
      'i|index||number of the species or of the reaction, 0: none', &
      'r|value||volume average (VOL: total volume in cm**3)'], 'c|name||name of the data in EIRENE')

    CALL tabDefine(NCT_TARGET, F_DIA, .FALSE., 'TRCINT_target', &
      'data along the target surfaces from the plasma code (TRCINT)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|target||number of the target (and of the stratum)', &
      'i|point||number of the point along the target', &
      'r|arc|CM|arc length at the start of the segment', &
      'r|particle_flux|AMP/CM|particle flux, all ions; fill value at the last point', &
      'r|energy_flux|WATT/CM|energy flux, all ions', &
      'r|te|EV|electron temperature', &
      'r|ti|EV|ion temperature, 1st species', &
      'r|sheath||sheath potential / electron temperature', &
      'r|sheath_given||sheath potential / electron temperature as given by the plasma code', &
      'r|vx|CM/SEC|velocity of the 1st species', &
      'r|vy|CM/SEC|velocity of the 1st species', &
      'r|vz|CM/SEC|velocity of the 1st species'])

    CALL tabDefine(NCT_TARTOT, F_DIA, .FALSE., 'TRCINT_target_total', &
      'integrals along the target surfaces (TRCINT)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|target||number of the target (and of the stratum)', &
      'i|bulk_ion||number of the bulk ion species, 0: all', &
      'r|particle_flux|AMP|particle flux', &
      'r|kinetic_energy|WATT|energy flux without sheath (row of bulk_ion 0)', &
      'r|sheath_energy|WATT|energy gained in the sheath (row of bulk_ion 0)', &
      'r|energy_flux|WATT|sum of the two (row of bulk_ion 0)'])

    CALL tabDefine(NCT_MACH, F_DIA, .FALSE., 'TRCINT_mach', &
      'Mach numbers at the target surfaces (TRCINT)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|target||number of the target (and of the stratum)', &
      'i|point||number of the point along the target', &
      'i|bulk_ion||number of the bulk ion species', &
      'r|parallel||Mach number parallel to the magnetic field', &
      'r|toroidal||Mach number in toroidal direction'])

    CALL tabSetupFixed

  END SUBROUTINE tabSetup


  !> Defines the tables of the file eirene_setup.nc.
  SUBROUTINE tabSetupFixed

    CALL tabDefine(NCT_REFDAT, F_SET, .FALSE., 'TRCREF_database', &
      'pairs of materials of the reflection database (TRCREF)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|file||number of the pair (IFILE)', &
      'r|wall_mass|amu|mass number of the wall material', &
      'r|wall_charge||nuclear charge number of the wall material', &
      'r|particle_mass|amu|mass number of the particle', &
      'r|particle_charge||nuclear charge number of the particle', &
      'r|energy_factor||factor ERDC for the reduced energy'])

    CALL tabDefine(NCT_REFBEH, F_SET, .FALSE., 'TRCREF_behrisch', &
      'reflection data of the Behrisch matrix, used without database (TRCREF)', &
      [CHARACTER(LEN=L_DEF) :: &
      'r|energy||reduced energy', &
      'r|probability||reflection probability', &
      'r|mean_energy||mean energy of the reflected particles'])

    CALL tabDefine(NCT_REFREP, F_SET, .TRUE., 'TRCREF_replaced', &
      'pairs that are not in the reflection database, and the pair used instead (TRCREF)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|species||number of the species in the list of all species', &
      'i|surface||number of the surface, negative: non-default standard surface', &
      'r|wall_mass|amu|mass number of the wall material', &
      'r|wall_charge||nuclear charge number of the wall material', &
      'r|particle_mass|amu|mass number of the particle', &
      'r|particle_charge||nuclear charge number of the particle', &
      'r|reduced_energy||factor EREDUC for the reduced energy', &
      'i|file||number of the pair used instead (IFILE)', &
      'r|energy_factor||factor ERDC of the pair used instead', &
      'r|ratio||ratio of the factors (F_REDUC)'])

    CALL tabDefine(NCT_SPTSPZ, F_SET, .FALSE., 'TRCREF_sputter_species', &
      'species in the sputter model (TRCREF)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|species||number of the species in the list of all species', &
      'i|projectile||number as projectile (IPROJ), 0: none', &
      'i|self_target||number of the target for self-sputtering (IPROJS), 0: none'])

    CALL tabDefine(NCT_SPTSRF, F_SET, .FALSE., 'TRCREF_sputter_surface', &
      'surfaces in the sputter model (TRCREF)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|surface||number of the surface, negative: non-default standard surface', &
      'i|target||number of the target material (ITARG), 0: not known', &
      'i|atom||number of the sputtered atom'], 'c|material||target material')

    CALL tabDefine(NCT_AMMONIA, F_SET, .FALSE., 'TRCREF_ammonia', &
      'species in the ammonia model of the routine REFUSR (TRCREF)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|index||number of the atom or molecule, 0: none', &
      'i|value||number of the species, or 1: belongs to the group, 0: not'], 'c|name||name in REFUSR')

    CALL tabDefine(NCT_SURLIM, F_SET, .FALSE., 'TRCSUR_limit', &
      'limits of the additional surfaces with RLB below 0 (TRCSUR)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|surface||number of the surface', &
      'i|type||1: linear inequality, 2: inequality of second order', &
      'i|number||number of the inequality of this type', &
      'r|a0||constant (ALIMS, ALIMS0)', &
      'r|a1||factor of x (XLIMS, XLIMS1)', &
      'r|a2||factor of y (YLIMS, YLIMS1)', &
      'r|a3||factor of z (ZLIMS, ZLIMS1)', &
      'r|a4||factor of x**2 (XLIMS2)', &
      'r|a5||factor of y**2 (YLIMS2)', &
      'r|a6||factor of z**2 (ZLIMS2)', &
      'r|a7||factor of x*y (XLIMS3)', &
      'r|a8||factor of x*z (YLIMS3)', &
      'r|a9||factor of y*z (ZLIMS3)'])

    CALL tabDefine(NCT_CONTOUR, F_SET, .FALSE., 'TRCSUR_contour', &
      'contours for the finite element mesh (TRCSUR, ILPLG)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|contour||number of the contour', &
      'i|segment||number of the segment along the contour', &
      'i|idiag||flag IDIAG', &
      'i|index_1||first grid index, or 0 (IRIP)', &
      'i|index_2||second grid index, or 0 (IRIP)', &
      'r|x1|CM|start of the segment', &
      'r|y1|CM|start of the segment', &
      'r|x2|CM|end of the segment', &
      'r|y2|CM|end of the segment'])

    CALL tabDefine(NCT_TRISURF, F_SET, .FALSE., 'TRCGRD_surface', &
      'sides of triangles that form the surfaces (TRCGRD, LEVGEO 4)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|surface||number of the surface, negative: non-default standard surface', &
      'i|number||number of the side along the surface', &
      'i|triangle||number of the triangle', &
      'i|side||number of the side of the triangle', &
      'i|node_1||first node of the side', &
      'i|node_2||second node of the side', &
      'r|arc|CM|arc length at the end of the side'])

    CALL tabDefine(NCT_PROCESS, F_SET, .FALSE., 'TRCAMD_process', &
      'collision processes of all species (TRCAMD)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|species||number of the colliding species in the list of all species', &
      'i|type||1 electron impact, 2 charge exchange, 3 elastic, 4 ion impact, 5 recombination', &
      'i|number||number of the process of this type (IREI, IRCX, IREL, IRPI, IRRC)', &
      'i|bulk_ion||bulk ion species it collides with, or that recombines; fill value: electrons', &
      'i|reaction||number of the reaction in input block 4 (KK), negative: default model', &
      'r|factor||scaling factor of the rate', &
      'i|modcol_1||flag MODCOL(1)', &
      'i|modcol_2||flag MODCOL(2)', &
      'i|modcol_3||flag MODCOL(3)', &
      'i|modcol_4||flag MODCOL(4)', &
      'i|estimator_particle||particle balance: 0 track length estimator, 1 collision estimator', &
      'i|estimator_momentum||momentum balance: 0 track length estimator, 1 collision estimator', &
      'i|estimator_energy||energy balance: 0 track length estimator, 1 collision estimator', &
      'i|bgk_index||index of a collision between neutrals (IBGK), fill value: none', &
      'r|electrons||number of electrons produced', &
      'r|electron_energy_min|EV|energy change of the electrons per collision, smallest value', &
      'r|electron_energy_max|EV|energy change of the electrons per collision, largest value', &
      'r|heavy_energy_min|EV|energy given to the heavy products, smallest value', &
      'r|heavy_energy_max|EV|energy given to the heavy products, largest value', &
      'r|secondaries||total number of test particles produced'])

    CALL tabDefine(NCT_PRODUCT, F_SET, .FALSE., 'TRCAMD_product', &
      'products of the collision processes (TRCAMD)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|type||type of the process, as in TRCAMD_process', &
      'i|number||number of the process of this type', &
      'i|species||number of the product in the list of all species', &
      'r|count||number of particles produced; charge exchange, recombination: 1 per row', &
      'r|energy_factor||energy of all products of this type: factor of the energy of the colliding particle', &
      'r|heavy_factor||energy of all products of this type: factor of the heavy energy of the process'])

    CALL tabDefine(NCT_FIT, F_SET, .FALSE., 'TRCAMD_fit', &
      'data read for the reactions of input block 4 and of the default emission lines (TRCAMD)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|reaction||number of the reaction (IR), negative: default model, above NREACI: default data of the emission lines', &
      'i|quantity||0 potential, 1 cross section, 2 rate, 3 momentum rate, 4 energy rate, 5 other, 6 photon', &
      'i|form||1 one parameter fit, 2 two parameter fit, 3 table (2D), 4 table (1D), 5 internal model', &
      'r|min_1||lower limit of the first parameter, as natural logarithm', &
      'r|max_1||upper limit of the first parameter, as natural logarithm', &
      'r|min_2||lower limit of the second parameter, as natural logarithm', &
      'r|max_2||upper limit of the second parameter, as natural logarithm', &
      'r|arrhenius_rate||Arrhenius factor of the rate', &
      'r|arrhenius_energy||Arrhenius factor of the energy rate'], &
      'c|name||file, type of data and name of the reaction')

    CALL tabDefine(NCT_COEF, F_SET, .FALSE., 'TRCAMD_coefficient', &
      'coefficients of the fits (TRCAMD)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|reaction||number of the reaction (IR), negative: default model, above NREACI: default data of the emission lines', &
      'i|quantity||as in TRCAMD_fit', &
      'i|i||index of the power of the first parameter + 1', &
      'i|k||index of the power of the second parameter + 1', &
      'r|value||coefficient'])

    CALL tabDefine(NCT_PHOTON, F_SET, .FALSE., 'TRCAMD_photon', &
      'reactions of the photons (TRCAMD)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|photon||number of the photon species', &
      'i|number||number of the reaction of this species', &
      'i|bulk_ion||background species', &
      'i|bulk_ion_after||background species after the reaction', &
      'i|reaction||number of the reaction (KK)', &
      'i|updf||flag UPDF', &
      'i|mode||flag MODE', &
      'i|type_1||type of the first product', &
      'i|species_1||species of the first product', &
      'i|type_2||type of the second product', &
      'i|species_2||species of the second product'])

    CALL tabDefine(NCT_INPUT14, F_SET, .FALSE., 'TRCINT_input', &
      'data of input block 14 as read by the interface to the plasma code, wall segments (TRCINT)', &
      [CHARACTER(LEN=L_DEF) :: &
      'i|index||index of the value (species, target, tally or surface), 0: none', &
      'r|value||value, logical input: 1 true, 0 false'], 'c|name||name of the input, or text')

  END SUBROUTINE tabSetupFixed


  !> Makes room for one more row.
  SUBROUTINE tabGrow (iTab)
    INTEGER, INTENT(IN) :: iTab

    INTEGER :: nOld, nNew
    REAL(DP), ALLOCATABLE :: val(:,:)
    CHARACTER(LEN=L_TXT), ALLOCATABLE :: txt(:)

    nOld = 0
    IF (ALLOCATED(ncTable(iTab)%val)) nOld = SIZE(ncTable(iTab)%val,1)
    IF (ncTable(iTab)%nRow < nOld) RETURN
    nNew = MAX(64,2*nOld)
    ALLOCATE (val(nNew,tabDef(iTab)%nCol))
    IF (nOld > 0) val(1:nOld,:) = ncTable(iTab)%val
    CALL MOVE_ALLOC (val, ncTable(iTab)%val)
    IF (tabDef(iTab)%textCol /= ' ') THEN
      ALLOCATE (txt(nNew))
      txt = ' '
      IF (nOld > 0) txt(1:nOld) = ncTable(iTab)%txt
      CALL MOVE_ALLOC (txt, ncTable(iTab)%txt)
    END IF

  END SUBROUTINE tabGrow


  !> Writes rows to the end of a table of a file.
  SUBROUTINE tabWrite (iTab, nRow, val, txt)
    INTEGER, INTENT(IN) :: iTab, nRow
    REAL(DP), INTENT(IN) :: val(:,:)
    CHARACTER(LEN=L_TXT), INTENT(IN) :: txt(:)

    INTEGER :: iFile, ncid, iStat, iVar, idRow, iCol, i, iFirst
    INTEGER, ALLOCATABLE :: number(:)
    LOGICAL :: isInt
    CHARACTER(LEN=64) :: name
    CHARACTER(LEN=:), ALLOCATABLE :: buffer

    IF (nRow <= 0) RETURN
    iFile = tabDef(iTab)%iFile
    IF (.NOT. ncOpen(iFile)) RETURN
    ncid = ncFile(iFile)%ncid

    iStat = NF_INQ_DIMID(ncid, TRIM(tabDef(iTab)%name)//'_row', idRow)
    IF (iStat /= NF_NOERR) THEN
      CALL tabMake(iTab, idRow)
      IF (ncFile(iFile)%ncid < 0) RETURN
    END IF

    iFirst = ncTable(iTab)%nDone+1
    ALLOCATE (number(nRow))
    DO iCol = -1, tabDef(iTab)%nCol
      isInt = .TRUE.
      IF (iCol == -1) THEN
        name = 'time_step'
        number = iStepRun
      ELSE IF (iCol == 0) THEN
        name = 'iteration'
        number = iIterEir
      ELSE
        name = tabPart(tabDef(iTab)%col(iCol),2)
        isInt = tabDef(iTab)%col(iCol)(1:1) == 'i'
        IF (isInt) THEN
          DO i = 1, nRow
            number(i) = NF_FILL_INT
            IF (ABS(val(i,iCol)) < REAL(HUGE(1),DP)) number(i) = NINT(val(i,iCol))
          END DO
        END IF
      END IF
      name = TRIM(tabDef(iTab)%name)//'_'//name
      iStat = NF_INQ_VARID(ncid, TRIM(name), iVar)
      IF (ncBad(iFile, iStat, name)) RETURN
      IF (isInt) THEN
        iStat = NF_PUT_VARA_INT(ncid, iVar, [iFirst], [nRow], number)
      ELSE
        iStat = NF_PUT_VARA_DOUBLE(ncid, iVar, [iFirst], [nRow], val(1:nRow,iCol))
      END IF
      IF (ncBad(iFile, iStat, name)) RETURN
    END DO

    IF (tabDef(iTab)%textCol /= ' ') THEN
      name = TRIM(tabDef(iTab)%name)//'_'//tabPart(tabDef(iTab)%textCol,2)
      ALLOCATE (CHARACTER(LEN=L_TXT*nRow) :: buffer)
      DO i = 1, nRow
        buffer((i-1)*L_TXT+1:i*L_TXT) = ncClean(txt(i))
      END DO
      iStat = NF_INQ_VARID(ncid, TRIM(name), iVar)
      IF (ncBad(iFile, iStat, name)) RETURN
      iStat = NF_PUT_VARA_TEXT(ncid, iVar, [1,iFirst], [L_TXT,nRow], buffer)
      IF (ncBad(iFile, iStat, name)) RETURN
    END IF
    ncTable(iTab)%nDone = ncTable(iTab)%nDone+nRow

  END SUBROUTINE tabWrite


  !> Makes the dimension and the variables of a table in its file.
  SUBROUTINE tabMake (iTab, idRow)
    INTEGER, INTENT(IN) :: iTab
    INTEGER, INTENT(OUT) :: idRow

    INTEGER :: iFile, ncid, iStat, iVar, iCol, idText, nType
    CHARACTER(LEN=64) :: name
    CHARACTER(LEN=L_DEF) :: column, unit, about

    iFile = tabDef(iTab)%iFile
    ncid = ncFile(iFile)%ncid
    iStat = NF_DEF_DIM(ncid, TRIM(tabDef(iTab)%name)//'_row', NF_UNLIMITED, idRow)
    IF (ncBad(iFile, iStat, tabDef(iTab)%name)) RETURN
    CALL ncAtt(iFile, 'table_'//TRIM(tabDef(iTab)%name), tabDef(iTab)%title)
    IF (ncFile(iFile)%ncid < 0) RETURN

    DO iCol = -1, tabDef(iTab)%nCol
      IF (iCol == -1) THEN
        column = 'i|time_step||number of the time step, as the variable time_step'
      ELSE IF (iCol == 0) THEN
        column = 'i|iteration||number of the internal iteration'
      ELSE
        column = tabDef(iTab)%col(iCol)
      END IF
      name = TRIM(tabDef(iTab)%name)//'_'//tabPart(column,2)
      nType = NF_DOUBLE
      IF (column(1:1) == 'i') nType = NF_INT
      iStat = NF_DEF_VAR(ncid, TRIM(name), nType, 1, [idRow], iVar)
      IF (ncBad(iFile, iStat, name)) RETURN
      IF (nType == NF_INT) THEN
        iStat = NF_PUT_ATT_INT(ncid, iVar, '_FillValue', NF_INT, 1, [NF_FILL_INT])
      ELSE
        iStat = NF_PUT_ATT_DOUBLE(ncid, iVar, '_FillValue', NF_DOUBLE, 1, [NF_FILL_DOUBLE])
      END IF
      IF (ncBad(iFile, iStat, name)) RETURN
      about = tabPart(column,4)
      iStat = NF_PUT_ATT_TEXT(ncid, iVar, 'long_name', LEN_TRIM(about), about)
      unit = tabPart(column,3)
      IF (unit /= ' ') iStat = NF_PUT_ATT_TEXT(ncid, iVar, 'units', LEN_TRIM(unit), unit)
      IF (iTab == NCT_TRACK) THEN
        iStat = NF_DEF_VAR_CHUNKING(ncid, iVar, NF_CHUNKED, [8192])
        IF (ncBad(iFile, iStat, name)) RETURN
      END IF
    END DO

    IF (tabDef(iTab)%textCol /= ' ') THEN
      WRITE (name,'(A,I0)') 'text_', L_TXT
      iStat = NF_INQ_DIMID(ncid, TRIM(name), idText)
      IF (iStat /= NF_NOERR) iStat = NF_DEF_DIM(ncid, TRIM(name), L_TXT, idText)
      IF (ncBad(iFile, iStat, name)) RETURN
      name = TRIM(tabDef(iTab)%name)//'_'//tabPart(tabDef(iTab)%textCol,2)
      iStat = NF_DEF_VAR(ncid, TRIM(name), NF_CHAR, 2, [idText,idRow], iVar)
      IF (ncBad(iFile, iStat, name)) RETURN
      about = tabPart(tabDef(iTab)%textCol,4)
      iStat = NF_PUT_ATT_TEXT(ncid, iVar, 'long_name', LEN_TRIM(about), about)
      iStat = NF_PUT_ATT_TEXT(ncid, iVar, '_Encoding', 5, 'ascii')
    END IF

    IF (iTab == NCT_TRACK) THEN
      CALL ncSetDim('event_type_number', N_EVENT)
      CALL ncText(iFile, 'event_type_name', 'event_type_number', eventName, 24, &
                  'name of the event, position 1 is event_type 1', isFixed=.TRUE.)
      CALL ncLabelSpecies(iFile)
    END IF

  END SUBROUTINE tabMake


  !> Writes the list of all species, so that it can be found in this file, too.
  SUBROUTINE ncLabelSpecies (iFile)
    USE EIRMOD_COMUSR, ONLY: TEXTS, NSPTOT
    INTEGER, INTENT(IN) :: iFile

    INTEGER :: i

    CALL ncText(iFile, 'species_name', 'species', [CHARACTER(LEN=8) :: 'none', (TEXTS(i),i=1,NSPTOT)], 8, &
                'name of the species', isFixed=.TRUE.)

  END SUBROUTINE ncLabelSpecies


  !> Writes the rows in memory (process 0).
  SUBROUTINE tabFlush (iTab)
    INTEGER, INTENT(IN) :: iTab

    IF (ncTable(iTab)%nRow <= 0) RETURN
    CALL tabFlushRows(iTab, ncTable(iTab)%nRow)
    ncTable(iTab)%nRow = 0

  END SUBROUTINE tabFlush


  !> Writes the first nRow rows in memory.
  SUBROUTINE tabFlushRows (iTab, nRow)
    INTEGER, INTENT(IN) :: iTab, nRow

    IF (ALLOCATED(ncTable(iTab)%txt)) THEN
      CALL tabWrite(iTab, nRow, ncTable(iTab)%val, ncTable(iTab)%txt)
    ELSE
      CALL tabWrite(iTab, nRow, ncTable(iTab)%val, [CHARACTER(LEN=L_TXT) :: ' '])
    END IF

  END SUBROUTINE tabFlushRows


  !> Collects the rows of all processes and writes all tables. Called by all
  !! processes at the end of a run.
  SUBROUTINE tabCollect
    USE EIRMOD_CPES, ONLY: MY_PE, NPRS
    USE EIRMOD_MPI

    INTEGER :: iTab, iPe, iErr, nRow, nCol, nWidth, iFirst, i, k
    REAL(DP) :: head(1)
    REAL(DP), ALLOCATABLE :: buffer(:)
    CHARACTER(LEN=L_TXT), ALLOCATABLE :: txt(:)
    LOGICAL :: isAny, hasText
#if ( defined(USE_MPI) && !defined(OPEN_MPI) && !defined(GFORTRAN) && !defined(CRAY) )
    EXTERNAL :: MPI_SEND, MPI_RECV
#endif

    IF (.NOT. hasTabDef) CALL tabSetup
    IF (MY_PE == 0) THEN
      DO iTab = 1, N_TABLE
        CALL tabFlush(iTab)
      END DO
    END IF

    isAny = ncAsk%TRCHST .OR. ncAsk%TRCTIM .OR. ncAsk%TRCRNF .OR. ncAsk%TRCLST .OR. &
            ncAsk%TRCSOU .OR. ncAsk%TRCSCL .OR. ncAsk%TRCHKTIM .OR. ncAsk%TRCREF
    IF (NPRS <= 1 .OR. .NOT. isAny) RETURN

    DO iTab = 1, N_TABLE
      IF (.NOT. tabDef(iTab)%isAll) CYCLE
      nCol = tabDef(iTab)%nCol
      hasText = tabDef(iTab)%textCol /= ' '
      nWidth = nCol
      IF (hasText) nWidth = nCol+L_TXT

      IF (MY_PE == 0) THEN
        DO iPe = 1, NPRS-1
          ! blocks of rows, the last one has no rows
          DO
            CALL MPI_RECV (head, 1, MPI_DOUBLE_PRECISION, iPe, iTab, MPI_COMM_WORLD, &
                           MPI_STATUS_IGNORE, iErr)
            nRow = NINT(head(1))
            IF (nRow <= 0) EXIT
            ALLOCATE (buffer(nRow*nWidth), txt(nRow))
            CALL MPI_RECV (buffer, nRow*nWidth, MPI_DOUBLE_PRECISION, iPe, iTab, MPI_COMM_WORLD, &
                           MPI_STATUS_IGNORE, iErr)
            txt = ' '
            IF (hasText) THEN
              DO k = 1, L_TXT
                DO i = 1, nRow
                  txt(i)(k:k) = ACHAR(NINT(buffer((nCol+k-1)*nRow+i)))
                END DO
              END DO
            END IF
            CALL tabWrite(iTab, nRow, RESHAPE(buffer(1:nRow*nCol),[nRow,nCol]), txt)
            DEALLOCATE (buffer, txt)
          END DO
        END DO

      ELSE
        iFirst = 1
        DO
          nRow = MIN(N_BLOCK,ncTable(iTab)%nRow-iFirst+1)
          head(1) = REAL(MAX(0,nRow),DP)
          CALL MPI_SEND (head, 1, MPI_DOUBLE_PRECISION, 0, iTab, MPI_COMM_WORLD, iErr)
          IF (nRow <= 0) EXIT
          ALLOCATE (buffer(nRow*nWidth))
          DO k = 1, nCol
            buffer((k-1)*nRow+1:k*nRow) = ncTable(iTab)%val(iFirst:iFirst+nRow-1,k)
          END DO
          IF (hasText) THEN
            DO k = 1, L_TXT
              DO i = 1, nRow
                buffer((nCol+k-1)*nRow+i) = IACHAR(ncTable(iTab)%txt(iFirst+i-1)(k:k))
              END DO
            END DO
          END IF
          CALL MPI_SEND (buffer, nRow*nWidth, MPI_DOUBLE_PRECISION, 0, iTab, MPI_COMM_WORLD, iErr)
          DEALLOCATE (buffer)
          iFirst = iFirst+nRow
        END DO
        ncTable(iTab)%nRow = 0
      END IF
    END DO

  END SUBROUTINE tabCollect


  !> Adds one row to a table. May be called by all threads and processes. The
  !! tables that are not filled by all processes keep the rows of process 0.
  !!
  !! The caller asks for ncAsk first, so that nothing is done without request.
  SUBROUTINE EIRENE_NCOUT_ROW (iTab, val, text)
    USE EIRMOD_CPES, ONLY: MY_PE
!$  USE OMP_LIB, ONLY: OMP_GET_THREAD_NUM
    INTEGER, INTENT(IN) :: iTab
    REAL(DP), INTENT(IN) :: val(:)
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: text

    INTEGER :: nRow, nVal, iThread

    nVal = SIZE(val)
    iThread = 0
!$  iThread = OMP_GET_THREAD_NUM()

!$OMP CRITICAL (EIRENE_NCOUT)
    IF (.NOT. hasTabDef) CALL tabSetup
    IF ((tabDef(iTab)%isAll .OR. MY_PE == 0) .AND. &
        .NOT. (isSetupDone .AND. tabDef(iTab)%iFile == F_SET)) THEN
      CALL tabGrow(iTab)
      nRow = ncTable(iTab)%nRow+1
      ncTable(iTab)%nRow = nRow
      ncTable(iTab)%val(nRow,:) = ncNone
      ncTable(iTab)%val(nRow,1:nVal) = val
      IF (tabDef(iTab)%isAll) THEN
        ncTable(iTab)%val(nRow,tabDef(iTab)%nCol-1) = MY_PE
        ncTable(iTab)%val(nRow,tabDef(iTab)%nCol) = iThread
      END IF
      IF (tabDef(iTab)%textCol /= ' ') THEN
        ncTable(iTab)%txt(nRow) = ' '
        IF (PRESENT(text)) ncTable(iTab)%txt(nRow) = text
      END IF
      ! many rows: process 0 writes them already now
      IF (nRow >= N_BLOCK .AND. MY_PE == 0 .AND. isInUse) CALL tabFlush(iTab)
    END IF
!$OMP END CRITICAL (EIRENE_NCOUT)

  END SUBROUTINE EIRENE_NCOUT_ROW


  !> As EIRENE_NCOUT_ROW for a row of integer numbers.
  SUBROUTINE EIRENE_NCOUT_ROWI (iTab, iVal, text)
    INTEGER, INTENT(IN) :: iTab
    INTEGER, INTENT(IN) :: iVal(:)
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: text

    CALL EIRENE_NCOUT_ROW(iTab, REAL(iVal,DP), text)

  END SUBROUTINE EIRENE_NCOUT_ROWI


  !> CPU time of a part of the program (TRCTIM); iItem: number that is added to
  !! the name.
  SUBROUTINE EIRENE_NCOUT_PHASE (name, seconds, iItem)
    CHARACTER(LEN=*), INTENT(IN) :: name
    REAL(DP), INTENT(IN) :: seconds
    INTEGER, INTENT(IN), OPTIONAL :: iItem

    CHARACTER(LEN=L_TXT) :: text

    IF (.NOT. ncAsk%TRCTIM) RETURN
    text = name
    IF (PRESENT(iItem)) WRITE (text,'(A,1X,I0)') name, iItem
    CALL EIRENE_NCOUT_ROW(NCT_PHASE, [seconds], text)

  END SUBROUTINE EIRENE_NCOUT_PHASE


  !> Rows with index and flag (1 true, 0 false) for an array of flags.
  SUBROUTINE EIRENE_NCOUT_FLAGS (iTab, name, isTrue)
    INTEGER, INTENT(IN) :: iTab
    CHARACTER(LEN=*), INTENT(IN) :: name
    LOGICAL, INTENT(IN) :: isTrue(:)

    INTEGER :: i

    DO i = 1, SIZE(isTrue)
      CALL EIRENE_NCOUT_ROW(iTab, [REAL(i,DP),ncNum(isTrue(i))], name)
    END DO

  END SUBROUTINE EIRENE_NCOUT_FLAGS


  !> Rows with surface, species and two values that are compared; the first
  !! element belongs to species iFirst.
  SUBROUTINE EIRENE_NCOUT_PAIRS (iTab, name, iSurf, iFirst, val1, val2)
    INTEGER, INTENT(IN) :: iTab, iSurf, iFirst
    CHARACTER(LEN=*), INTENT(IN) :: name
    REAL(DP), INTENT(IN) :: val1(:), val2(:)

    INTEGER :: i

    DO i = 1, SIZE(val1)
      CALL EIRENE_NCOUT_ROW(iTab, [REAL(iSurf,DP),REAL(iFirst+i-1,DP),val1(i),val2(i)], name)
    END DO

  END SUBROUTINE EIRENE_NCOUT_PAIRS


  !=============================================================================
  ! Data collected by the routines of EIRENE
  !=============================================================================

  !> Converts a flag to a number.
  REAL(DP) FUNCTION ncNum (isTrue)
    LOGICAL, INTENT(IN) :: isTrue

    ncNum = 0._DP
    IF (isTrue) ncNum = 1._DP

  END FUNCTION ncNum


  !> One event of the test particle history that is followed by this thread
  !! (TRCHST), with the data printed by EIRENE_CHCTRC (events 1 to 21) or in
  !! EIRENE_LOCATE (particle after the interaction with the source surface).
  SUBROUTINE EIRENE_NCOUT_TRACK (x, y, z, iEvent, yield, partner)
    USE EIRMOD_COMPRT
    USE EIRMOD_PARMMOD, ONLY: NSPZ
    USE EIRMOD_CLOGAU, ONLY: NLPLG, NLPOL, NLTOR, NLTRA, NLTET
    USE EIRMOD_CUPD, ONLY: NNTCLL
    USE EIRMOD_CTETRA, ONLY: INMTIT
    USE EIRMOD_CFPLK, ONLY: LCART, VLXPAR, VLYPAR, VLZPAR, VELPAR, E0PAR
    USE EIRMOD_COMSPL, ONLY: NLEVEL
    USE EIRMOD_COMSOU, ONLY: NLSRF
    USE EIRMOD_CCONA, ONLY: DEGRAD
    REAL(DP), INTENT(IN) :: x, y, z
    INTEGER, INTENT(IN) :: iEvent
    REAL(DP), INTENT(IN), OPTIONAL :: yield
    INTEGER, INTENT(IN), OPTIONAL :: partner

    REAL(DP) :: val(38)
    LOGICAL :: isSurface

    val = ncNone
    val(1) = ISTRA
    val(2) = NPANU
    val(3) = iEvent
    IF (ISPZ > 0 .AND. ISPZ <= NSPZ) THEN
      val(4) = ISPZ
    ELSE IF (iEvent /= 23) THEN
      ! not a particle but a line of sight
      IF (ncAsk%TRCSIG .AND. ISPZ == 0 .AND. ANY([x,y,z] /= chordPoint)) CALL EIRENE_NCOUT_CHORD(NPANU, 5)
      RETURN
    END IF
    IF (iEvent == 12) val(5) = NLEVEL
    val(6:8) = [x, y, z]
    IF (ITYP == 3 .AND. .NOT. LCART) THEN
      val(9:12) = [VLXPAR, VLYPAR, VLZPAR, VELPAR]
      val(13) = 1
      val(14) = E0PAR
    ELSE
      val(9:12) = [VELX, VELY, VELZ, VEL]
      val(13) = 0
    END IF
    val(15) = E0
    val(16) = WEIGHT
    val(17) = TIME
    val(18) = XGENER
    val(19) = NRCELL
    IF (NLPOL) val(20) = NPCELL
    IF (NLTOR) val(21) = NTCELL
    val(22) = NACELL
    val(23) = NBLOCK
    val(24) = NCELL
    IF (NLPLG) val(25) = IPOLG
    IF (NLTRA) THEN
      val(26) = IPERID
      val(27) = NNTCLL
      val(28) = PHI/DEGRAD
    END IF
    isSurface = (iEvent >= 8 .AND. iEvent <= 11) .OR. iEvent == 19 .OR. &
                (iEvent >= 22 .AND. iEvent <= 25)
    IF (iEvent == 1) isSurface = NLSRF(MAX(1,ISTRA))
    IF (isSurface) THEN
      IF (NLSRFX) THEN
        val(29:30) = [1, MRSURF]
      ELSE IF (NLSRFY) THEN
        val(29:30) = [2, MPSURF]
      ELSE IF (NLSRFZ) THEN
        val(29:30) = [3, MTSURF]
      ELSE IF (NLSRFA) THEN
        val(29:30) = [4, MASURF]
      END IF
      val(31) = SCOS
    END IF
    IF (NLTET .AND. IPOLGN > 0 .AND. MRSURF > 0) val(32) = INMTIT(IPOLGN,MRSURF)
    val(33) = ITIME
    val(34) = IFPATH
    val(35) = IUPDTE
    val(36) = ICOL
    IF (PRESENT(yield)) val(37) = yield
    IF (PRESENT(partner)) val(38) = partner
    CALL EIRENE_NCOUT_ROW(NCT_TRACK, val)

  END SUBROUTINE EIRENE_NCOUT_TRACK


  !> One point of a line of sight (TRCSIG).
  SUBROUTINE EIRENE_NCOUT_CHORD (iChord, iPoint)
    USE EIRMOD_COMPRT
    USE EIRMOD_CLOGAU, ONLY: NLPLG, NLPOL, NLTOR
    INTEGER, INTENT(IN) :: iChord, iPoint

    REAL(DP) :: val(14)

    val = ncNone
    val(1:2) = [iChord, iPoint]
    val(3:8) = [X0, Y0, Z0, VELX, VELY, VELZ]
    chordPoint = [X0, Y0, Z0]
    val(9) = NRCELL
    IF (NLPOL) val(10) = NPCELL
    IF (NLTOR) val(11) = NTCELL
    val(12) = NACELL
    val(13) = NBLOCK
    IF (NLPLG) val(14) = IPOLG
    CALL EIRENE_NCOUT_ROW(NCT_CHORD, val)

  END SUBROUTINE EIRENE_NCOUT_CHORD


  !> Rows with stratum, particle type, species and value, for species 0 to
  !! nSpec of one particle type and all strata.
  SUBROUTINE ncByType (iTab, iType, nSpec, val, isSumMissing)
    USE EIRMOD_COMSOU, ONLY: NSTRAI
    INTEGER, INTENT(IN) :: iTab, iType, nSpec
    REAL(DP), INTENT(IN) :: val(0:,0:)
    LOGICAL, INTENT(IN) :: isSumMissing

    INTEGER :: i, iStr
    REAL(DP) :: one

    DO iStr = 0, NSTRAI
      DO i = 0, nSpec
        one = val(i,iStr)
        IF (isSumMissing) THEN
          IF (i > 0 .AND. iStr == 0) one = SUM(val(i,1:))
          IF (i == 0 .AND. iStr > 0) one = SUM(val(1:,iStr))
          IF (i == 0 .AND. iStr == 0) one = SUM(val(1:,1:))
        END IF
        IF (nSpec > 0) CALL EIRENE_NCOUT_ROW(iTab, [REAL(iStr,DP),REAL(iType,DP),REAL(i,DP),one])
      END DO
    END DO

  END SUBROUTINE ncByType


  !> Fluxes on the census (TRCCEN).
  SUBROUTINE EIRENE_NCOUT_CENSUS (fluxPhot, fluxAtom, fluxMol, fluxIon, errorFlux, nHist)
    USE EIRMOD_COMUSR, ONLY: NPHOTI, NATMI, NMOLI, NIONI
    USE EIRMOD_COMNNL, ONLY: FLXCEN, DTIMV, TIME0, IPRNL
    REAL(DP), INTENT(IN) :: fluxPhot(0:,0:), fluxAtom(0:,0:), fluxMol(0:,0:), fluxIon(0:,0:)
    REAL(DP), INTENT(IN) :: errorFlux
    INTEGER, INTENT(IN) :: nHist

    CALL EIRENE_NCOUT_ROW(NCT_CENSUS, [TIME0,TIME0+DTIMV,REAL(IPRNL,DP),REAL(nHist,DP),FLXCEN,errorFlux])
    CALL ncByType(NCT_CENFLX, 1, NPHOTI, fluxPhot, .FALSE.)
    CALL ncByType(NCT_CENFLX, 2, NATMI, fluxAtom, .FALSE.)
    CALL ncByType(NCT_CENFLX, 3, NMOLI, fluxMol, .FALSE.)
    CALL ncByType(NCT_CENFLX, 4, NIONI, fluxIon, .FALSE.)

  END SUBROUTINE EIRENE_NCOUT_CENSUS


  !> CPU time per species (TRCHKTIM); the sums are not yet in the arrays.
  SUBROUTINE EIRENE_NCOUT_PARTTIME (timePhot, timeAtom, timeMol, timeIon)
    USE EIRMOD_COMUSR, ONLY: NPHOTI, NATMI, NMOLI, NIONI
    REAL(DP), INTENT(IN) :: timePhot(0:,0:), timeAtom(0:,0:), timeMol(0:,0:), timeIon(0:,0:)

    CALL ncByType(NCT_CHKTIM, 1, NPHOTI, timePhot, .TRUE.)
    CALL ncByType(NCT_CHKTIM, 2, NATMI, timeAtom, .TRUE.)
    CALL ncByType(NCT_CHKTIM, 3, NMOLI, timeMol, .TRUE.)
    CALL ncByType(NCT_CHKTIM, 4, NIONI, timeIon, .TRUE.)

  END SUBROUTINE EIRENE_NCOUT_PARTTIME


  !> Efficiency of the rejection sampling (TRCLST), as in EIRENE_OUTLST.
  SUBROUTINE EIRENE_NCOUT_LAST
    USE EIRMOD_COMPRT, ONLY: ISTRA
    USE EIRMOD_CLAST
    USE EIRMOD_COMXS, ONLY: NRCXI, NRELI, NRPII
    USE EIRMOD_CCONA, ONLY: EPS60

    INTEGER :: i

    DO i = 1, NRCXI
      IF (IFLRCX(i) > 0) CALL EIRENE_NCOUT_ROW(NCT_REJECT, &
        [REAL(ISTRA,DP),1._DP,REAL(i,DP),REAL(NCMEAN(i),DP),XCMEAN(i)/(NCMEAN(i)+EPS60)])
    END DO
    DO i = 1, NRELI
      IF (IFLREL(i) > 0) CALL EIRENE_NCOUT_ROW(NCT_REJECT, &
        [REAL(ISTRA,DP),2._DP,REAL(i,DP),REAL(NEMEAN(i),DP),XEMEAN(i)/(NEMEAN(i)+EPS60)])
    END DO
    DO i = 1, NRPII
      IF (IFLRPI(i) > 0) CALL EIRENE_NCOUT_ROW(NCT_REJECT, &
        [REAL(ISTRA,DP),3._DP,REAL(i,DP),REAL(NPMEAN(i),DP),XPMEAN(i)/(NPMEAN(i)+EPS60)])
    END DO

  END SUBROUTINE EIRENE_NCOUT_LAST


  !> Species and surfaces in the sputter model (TRCREF).
  SUBROUTINE EIRENE_NCOUT_SPUTTER (iProj, iSelf, iTarget, material, iAtom)
    USE EIRMOD_COMUSR, ONLY: NSPTOT, NTIME
    USE EIRMOD_CADGEO, ONLY: NLIMI
    USE EIRMOD_PARMMOD, ONLY: NLIM
    USE EIRMOD_CLGIN, ONLY: ILIIN, NSTSI, IGJUM0
    INTEGER, INTENT(IN) :: iProj(:), iSelf(:), iTarget(:), iAtom(:)
    CHARACTER(LEN=*), INTENT(IN) :: material(:)

    INTEGER :: i, is
    CHARACTER(LEN=L_TXT) :: text

    DO i = 1, NSPTOT
      CALL EIRENE_NCOUT_ROWI(NCT_SPTSPZ, [i,iProj(i),iSelf(i)])
    END DO
    DO i = 1, NLIMI+NSTSI
      is = i
      IF (i > NLIMI) is = NLIM+i-NLIMI
      IF (is > NLIM .AND. i-NLIMI == NSTSI .AND. NTIME >= 1) THEN
        text = 'time horizon'
      ELSE IF (ILIIN(is) <= 0) THEN
        text = 'transparent surface'
      ELSE IF (ILIIN(is) == 2) THEN
        text = 'absorbing surface'
      ELSE IF (ILIIN(is) >= 3) THEN
        text = 'periodicity or mirror surface'
      ELSE IF (is <= NLIM .AND. IGJUM0(MIN(is,NLIM)) == 1) THEN
        text = 'surface out'
      ELSE IF (iTarget(is) > 0 .AND. iTarget(is) <= SIZE(material)) THEN
        text = material(iTarget(is))
      ELSE
        text = 'not identified'
      END IF
      IF (is > NLIM) THEN
        CALL EIRENE_NCOUT_ROWI(NCT_SPTSRF, [NLIM-is,iTarget(is),iAtom(is)], text)
      ELSE
        CALL EIRENE_NCOUT_ROWI(NCT_SPTSRF, [is,iTarget(is),iAtom(is)], text)
      END IF
    END DO

  END SUBROUTINE EIRENE_NCOUT_SPUTTER


  !> Recommended number of histories (TRCREC).
  SUBROUTINE EIRENE_NCOUT_ADVICE
    USE EIRMOD_CAI, ONLY: NRECOM, RATIO
    USE EIRMOD_COMSOU, ONLY: NPTS, NSTRAI

    INTEGER :: i

    IF (NSTRAI == 1) RETURN
    DO i = 1, NSTRAI
      CALL EIRENE_NCOUT_ROW(NCT_ADVICE, [REAL(i,DP),REAL(NPTS(i),DP),REAL(NRECOM(i),DP),RATIO(i)])
    END DO

  END SUBROUTINE EIRENE_NCOUT_ADVICE


  !> Terms of the particle balance of a stratum, before rescaling (TRCSCL).
  SUBROUTINE EIRENE_NCOUT_INTEGRALS (iStr)
    USE EIRMOD_PARMMOD, ONLY: NATM, NMOL, NION
    USE EIRMOD_COMUSR, ONLY: NATMI, NMOLI, NIONI
    USE EIRMOD_COUTAU
    INTEGER, INTENT(IN) :: iStr

    CALL oneTerm('PAATI', PAATI(:,iStr), NATM, NATMI, NATMI)
    CALL oneTerm('PRFAAI', PRFAAI(:,iStr), NATM, NATMI, NATMI)
    CALL oneTerm('POTATI', POTATI(:,iStr), NATM, NATMI, 0)
    CALL oneTerm('PGENAI', PGENAI(:,iStr), NATM, NATMI, 0)
    CALL oneTerm('PMATI', PMATI(:,iStr), NATM, NATMI, NMOLI)
    CALL oneTerm('PRFMAI', PRFMAI(:,iStr), NATM, NATMI, NMOLI)
    CALL oneTerm('PIATI', PIATI(:,iStr), NATM, NATMI, NIONI)
    CALL oneTerm('PRFIAI', PRFIAI(:,iStr), NATM, NATMI, NIONI)
    CALL oneTerm('PAMLI', PAMLI(:,iStr), NMOL, NMOLI, NATMI)
    CALL oneTerm('PRFAMI', PRFAMI(:,iStr), NMOL, NMOLI, NATMI)
    CALL oneTerm('PMMLI', PMMLI(:,iStr), NMOL, NMOLI, NMOLI)
    CALL oneTerm('PRFMMI', PRFMMI(:,iStr), NMOL, NMOLI, NMOLI)
    CALL oneTerm('POTMLI', POTMLI(:,iStr), NMOL, NMOLI, 0)
    CALL oneTerm('PGENMI', PGENMI(:,iStr), NMOL, NMOLI, 0)
    CALL oneTerm('PIMLI', PIMLI(:,iStr), NMOL, NMOLI, NIONI)
    CALL oneTerm('PRFIMI', PRFIMI(:,iStr), NMOL, NMOLI, NIONI)
    CALL oneTerm('PAIOI', PAIOI(:,iStr), NION, NIONI, NATMI)
    CALL oneTerm('PRFAII', PRFAII(:,iStr), NION, NIONI, NATMI)
    CALL oneTerm('PMIOI', PMIOI(:,iStr), NION, NIONI, NMOLI)
    CALL oneTerm('PRFMII', PRFMII(:,iStr), NION, NIONI, NMOLI)
    CALL oneTerm('PIIOI', PIIOI(:,iStr), NION, NIONI, NIONI)
    CALL oneTerm('PRFIII', PRFIII(:,iStr), NION, NIONI, NIONI)
    CALL oneTerm('POTIOI', POTIOI(:,iStr), NION, NIONI, 0)
    CALL oneTerm('PGENII', PGENII(:,iStr), NION, NIONI, 0)
    CALL oneTerm('PPATI', PPATI(:,iStr), NATM, NATMI, 0)
    CALL oneTerm('WTOTA', WTOTA(:,iStr), NATM, NATMI, 0)
    CALL oneTerm('PPMLI', PPMLI(:,iStr), NMOL, NMOLI, 0)
    CALL oneTerm('WTOTM', WTOTM(:,iStr), NMOL, NMOLI, 0)
    CALL oneTerm('PPIOI', PPIOI(:,iStr), NION, NIONI, 0)
    CALL oneTerm('WTOTI', WTOTI(:,iStr), NION, NIONI, 0)

  CONTAINS

    !> One term: blocks of 0:nMax species, one block for the sum over the
    !! species it comes from, then one block for each of them, if resolved.
    SUBROUTINE oneTerm (name, val, nMax, nSpec, nFrom)
      CHARACTER(LEN=*), INTENT(IN) :: name
      REAL(DP), INTENT(IN) :: val(0:)
      INTEGER, INTENT(IN) :: nMax, nSpec, nFrom

      INTEGER :: i, k

      IF (nSpec <= 0) RETURN
      DO k = 0, nFrom
        IF (k*(nMax+1)+nSpec > UBOUND(val,1)) EXIT
        DO i = 0, nSpec
          CALL EIRENE_NCOUT_ROW(NCT_INTEG, [REAL(iStr,DP),REAL(i,DP),REAL(k,DP),val(k*(nMax+1)+i)], name)
        END DO
      END DO

    END SUBROUTINE oneTerm

  END SUBROUTINE EIRENE_NCOUT_INTEGRALS


  !> Equations for the rescaling factors (TRCSCL).
  SUBROUTINE EIRENE_NCOUT_MATRIX (iTab, iStr, iStage, matrix, rhs)
    INTEGER, INTENT(IN) :: iTab, iStr, iStage
    REAL(DP), INTENT(IN) :: matrix(:,:), rhs(:)

    INTEGER :: i, k

    DO i = 1, SIZE(rhs)
      DO k = 0, SIZE(rhs)
        IF (k == 0) THEN
          CALL EIRENE_NCOUT_ROW(iTab, [REAL(iStr,DP),REAL(iStage,DP),REAL(i,DP),0._DP,rhs(i)])
        ELSE
          CALL EIRENE_NCOUT_ROW(iTab, [REAL(iStr,DP),REAL(iStage,DP),REAL(i,DP),REAL(k,DP),matrix(i,k)])
        END IF
      END DO
    END DO

  END SUBROUTINE EIRENE_NCOUT_MATRIX


  !> Volume recombination and bremsstrahlung (TRCSOU).
  SUBROUTINE EIRENE_NCOUT_RECOMB (isUsed, brems)
    USE EIRMOD_PARMMOD, ONLY: NPLS
    USE EIRMOD_COMUSR, ONLY: NPLSI
    USE EIRMOD_COMSOU, ONLY: SREC, EIO, EEL, MOM_VEC
    USE EIRMOD_COMXS, ONLY: NPRCI, LGPRC
    LOGICAL, INTENT(IN) :: isUsed(:)
    REAL(DP), INTENT(IN) :: brems(:)

    INTEGER :: i, k, iReac

    DO i = 1, NPLSI
      IF (isUsed(i)) THEN
        DO k = 0, NPRCI(i)
          iReac = 0
          IF (k > 0) iReac = LGPRC(i,k)
          CALL EIRENE_NCOUT_ROW(NCT_RECOMB, [REAL(i,DP),REAL(iReac,DP),-SREC(i,iReac),EIO(i,iReac), &
            EEL(i,iReac),MOM_VEC(i,iReac),MOM_VEC(i+NPLS,iReac),MOM_VEC(i+2*NPLS,iReac)])
        END DO
      END IF
      CALL EIRENE_NCOUT_ROW(NCT_BREMS, [REAL(i,DP),brems(i)])
    END DO

  END SUBROUTINE EIRENE_NCOUT_RECOMB


  !> A step function for the sampling of surface sources (TRCSOU).
  SUBROUTINE EIRENE_NCOUT_STEPFUN (iStep, nPoint, flux, fluxKin, fluxSheath)
    USE EIRMOD_CSTEP, ONLY: RRSTEP, FLSTEP, NSPSTI, NSPSTE
    INTEGER, INTENT(IN) :: iStep, nPoint
    REAL(DP), INTENT(IN) :: flux(:), fluxKin(:), fluxSheath(:)

    INTEGER :: i, k
    REAL(DP) :: one

    DO i = NSPSTI(iStep), NSPSTE(iStep)
      IF (flux(i) <= 0._DP) CYCLE
      DO k = 1, nPoint
        one = ncNone
        IF (k < nPoint) one = FLSTEP(i,iStep,k)
        CALL EIRENE_NCOUT_ROW(NCT_STEP, [REAL(iStep,DP),REAL(k,DP),REAL(i,DP),RRSTEP(iStep,k),one])
      END DO
      CALL EIRENE_NCOUT_ROW(NCT_STEPTOT, [REAL(iStep,DP),REAL(i,DP),flux(i),fluxKin(i),fluxSheath(i)])
    END DO

  END SUBROUTINE EIRENE_NCOUT_STEPFUN


  !> Data along a target surface that come from a plasma code (TRCINT).
  SUBROUTINE EIRENE_NCOUT_TARGET (iTarg, nPoint, sheath, energyKin, energySheath)
    USE EIRMOD_COMUSR, ONLY: NPLSI
    USE EIRMOD_CSTEP
    USE EIRMOD_CCONA, ONLY: EPS60
    INTEGER, INTENT(IN) :: iTarg, nPoint
    REAL(DP), INTENT(IN) :: sheath(:), energyKin, energySheath

    INTEGER :: i

    DO i = 1, nPoint-1
      CALL EIRENE_NCOUT_ROW(NCT_TARGET, [REAL(iTarg,DP),REAL(i,DP),RRSTEP(iTarg,i),FLSTEP(0,iTarg,i), &
        ELSTEP(0,iTarg,i),TESTEP(iTarg,i),TISTEP(1,iTarg,i),sheath(i)/(TESTEP(iTarg,i)+EPS60), &
        SHSTEP(iTarg,i),VXSTEP(1,iTarg,i),VYSTEP(1,iTarg,i),VZSTEP(1,iTarg,i)])
    END DO
    CALL EIRENE_NCOUT_ROW(NCT_TARGET, [REAL(iTarg,DP),REAL(nPoint,DP),RRSTEP(iTarg,nPoint)])
    CALL EIRENE_NCOUT_ROW(NCT_TARTOT, [REAL(iTarg,DP),0._DP,FLTOT(0,iTarg),energyKin,energySheath, &
      energyKin+energySheath])
    DO i = 1, NPLSI
      CALL EIRENE_NCOUT_ROW(NCT_TARTOT, [REAL(iTarg,DP),REAL(i,DP),FLTOT(i,iTarg)])
    END DO

  END SUBROUTINE EIRENE_NCOUT_TARGET


  !> Volume averages of the background data (TRCINT).
  SUBROUTINE EIRENE_NCOUT_BACKAVE (iStage)
    USE EIRMOD_PARMMOD, ONLY: NSTORDR, NRAD, NPLS, NPLSTI, NPLSV, NREI, NREC, NREL
    USE EIRMOD_CGRID, ONLY: NSURFM
    USE EIRMOD_COMUSR, ONLY: VOL, DEIN, TEIN, DIIN, TIIN, VXIN, VYIN, VZIN
    USE EIRMOD_COMXS, ONLY: EELEI1, TABEI1, TABRC1, TABEL3, EPLEL3
    INTEGER, INTENT(IN) :: iStage

    INTEGER :: i, k
    REAL(DP) :: cells(NSURFM)

    CALL EIRENE_NCOUT_ROW(NCT_BACK, [REAL(iStage,DP),0._DP,SUM(VOL(1:NSURFM))], 'VOL')
    CALL average('DEIN', 0, DEIN(1:NSURFM))
    CALL average('TEIN', 0, TEIN(1:NSURFM))
    IF (NSTORDR >= NRAD) THEN
      DO i = 1, NREI
        CALL average('EELEI1', i, EELEI1(i,1:NSURFM))
        CALL average('TABEI1', i, TABEI1(i,1:NSURFM))
      END DO
      DO i = 1, NREC
        CALL average('TABRC1', i, TABRC1(i,1:NSURFM))
      END DO
      DO i = 1, NREL
        DO k = 1, NSURFM
          cells(k) = SUM(TABEL3(i,k,:))
        END DO
        CALL average('TABEL3', i, cells)
        DO k = 1, NSURFM
          cells(k) = SUM(EPLEL3(i,k,:))
        END DO
        CALL average('EPLEL3', i, cells)
      END DO
    END IF
    DO i = 1, NPLS
      CALL average('DIIN', i, DIIN(i,1:NSURFM))
    END DO
    DO i = 1, NPLSTI
      CALL average('TIIN', i, TIIN(i,1:NSURFM))
    END DO
    DO i = 1, NPLSV
      CALL average('VXIN', i, VXIN(i,1:NSURFM))
      CALL average('VYIN', i, VYIN(i,1:NSURFM))
      CALL average('VZIN', i, VZIN(i,1:NSURFM))
    END DO

  CONTAINS

    !> Volume average of one profile.
    SUBROUTINE average (name, iItem, val)
      USE EIRMOD_CCONA, ONLY: EPS60
      CHARACTER(LEN=*), INTENT(IN) :: name
      INTEGER, INTENT(IN) :: iItem
      REAL(DP), INTENT(IN) :: val(:)

      INTEGER :: j
      REAL(DP) :: total

      total = 0._DP
      DO j = 1, SIZE(val)
        total = total+val(j)*VOL(j)
      END DO
      total = total/(SUM(VOL(1:NSURFM))+EPS60)
      CALL EIRENE_NCOUT_ROW(NCT_BACK, [REAL(iStage,DP),REAL(iItem,DP),total], name)

    END SUBROUTINE average

  END SUBROUTINE EIRENE_NCOUT_BACKAVE

  !=============================================================================
  ! eirene_setup.nc
  !=============================================================================

  !> Writes the fixed data of the run that are requested. Called once, at the
  !! start of the first EIRENE call; the tables that are filled later are added
  !! at the end of this call.
  SUBROUTINE putSetup

    IF (ncAsk%TRCGRD) CALL setGrid
    IF (ncAsk%TRCSUR) CALL setSurfaces
    IF (ncAsk%TRCREF) CALL setReflection
    IF (ncAsk%TRCAMD) CALL setProcesses
    IF (ncAsk%TRCAMD) CALL setFits
    IF (ncAsk%TRCTAL) CALL setTallies
    IF (ncAsk%TRCNAL) CALL setSplitting

  END SUBROUTINE putSetup


  !> Real numbers in the file eirene_setup.nc.
  SUBROUTINE setReal (name, dims, val, about, unit)
    CHARACTER(LEN=*), INTENT(IN) :: name, dims, about
    REAL(DP), INTENT(IN) :: val(:)
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: unit

    CALL ncPut(F_SET, name, dims, val, about, unit, isFixed=.TRUE.)

  END SUBROUTINE setReal


  !> Integer numbers in the file eirene_setup.nc.
  SUBROUTINE setInt (name, dims, val, about)
    CHARACTER(LEN=*), INTENT(IN) :: name, dims, about
    INTEGER, INTENT(IN) :: val(:)

    CALL ncInt(F_SET, name, dims, val, about, isFixed=.TRUE.)

  END SUBROUTINE setInt


  !> TRCGRD: the standard grid.
  SUBROUTINE setGrid
    USE EIRMOD_PARMMOD, ONLY: NLIM, NLIMPS
    USE EIRMOD_CGRID
    USE EIRMOD_CGEOM, ONLY: XPOL, YPOL, NPOINT
    USE EIRMOD_CPOLYG, ONLY: BGL, BGLP, NPPLG, NRPLG
    USE EIRMOD_CTRIG, ONLY: XTRIAN, YTRIAN, NECKE, NCHBAR, NSEITE, INMTI, NTRII, NRKNOT, SURF_TRIAN
    USE EIRMOD_CTETRA, ONLY: XTETRA, YTETRA, ZTETRA, NTECK, NTBAR, NTSEITE, INMTIT, &
                             PTETX, PTETY, PTETZ, NCOOR, NTET
    USE EIRMOD_CLOGAU, ONLY: NLTRA, NLTOR, NLPOL

    INTEGER :: i, j, n, it, is, iNo

    IF (.NOT. ncOpen(F_SET)) RETURN
    CALL putGeometry(F_SET)

    CALL ncSetDim('radial_surface', NR1ST)
    CALL ncSetDim('poloidal_surface', NP2ND)
    IF (LEVGEO <= 2) &
      CALL setReal('RSURF', 'radial_surface', RSURF(1:NR1ST), 'radial (x) grid surfaces', 'CM')
    IF (LEVGEO == 2) THEN
      CALL setReal('EP1', 'radial_surface', EP1(1:NR1ST), 'shift of the centre of the ellipses', 'CM')
      CALL setReal('ELL', 'radial_surface', ELL(1:NR1ST), 'elongation of the ellipses')
      CALL setReal('TRI', 'radial_surface', TRI(1:NR1ST), 'triangularity of the ellipses')
    END IF
    IF (NLPOL .AND. LEVGEO == 1) &
      CALL setReal('PSURF', 'poloidal_surface', PSURF(1:NP2ND), 'grid surfaces in y direction', 'CM')
    IF (NLPOL .AND. LEVGEO == 2) &
      CALL setReal('PSURF', 'poloidal_surface', PSURF(1:NP2ND), 'poloidal grid surfaces', 'rad')

    SELECT CASE (LEVGEO)
      CASE (2, 3)
        IF (LEVGEO == 3) THEN
          CALL ncSetDim('grid_part', NPPLG)
          CALL setInt('NPOINT_first', 'grid_part', NPOINT(1,1:NPPLG), &
                      'first point of the valid parts of the polygons, index on poloidal_surface from 1')
          CALL setInt('NPOINT_last', 'grid_part', NPOINT(2,1:NPPLG), &
                      'last point of the valid parts of the polygons, index on poloidal_surface from 1')
        END IF
        n = NP2ND
        IF (LEVGEO == 3) n = MAX(1,NRPLG)
        CALL ncSetDim('polygon_point', n)
        IF (LEVGEO == 3 .OR. NLPOL) THEN
          CALL setReal('XPOL', 'radial_surface polygon_point', &
                       RESHAPE(TRANSPOSE(XPOL(1:NR1ST,1:n)),[NR1ST*n]), 'corners of the grid cells', 'CM')
          CALL setReal('YPOL', 'radial_surface polygon_point', &
                       RESHAPE(TRANSPOSE(YPOL(1:NR1ST,1:n)),[NR1ST*n]), 'corners of the grid cells', 'CM')
          CALL setReal('BGL', 'radial_surface polygon_point', &
                       RESHAPE(TRANSPOSE(BGL(1:NR1ST,1:n)),[NR1ST*n]), &
                       'arc length along the radial surfaces (at z = 0)', 'CM')
          CALL setReal('BGLP', 'radial_surface polygon_point', &
                       RESHAPE(TRANSPOSE(BGLP(1:NR1ST,1:n)),[NR1ST*n]), &
                       'arc length along the poloidal surfaces (at z = 0)', 'CM')
        END IF

      CASE (4)
        CALL ncSetDim('node', NRKNOT)
        CALL ncSetDim('triangle', NTRII)
        CALL ncSetDim('side', 3)
        CALL setReal('XTRIAN', 'node', XTRIAN(1:NRKNOT), 'nodes of the triangles', 'CM')
        CALL setReal('YTRIAN', 'node', YTRIAN(1:NRKNOT), 'nodes of the triangles', 'CM')
        CALL setInt('NECKE', 'triangle side', RESHAPE(NECKE(1:3,1:NTRII),[3*NTRII]), &
                    'nodes of the triangle, index on node from 1; side i is from node i to node i+1 (3: to 1)')
        CALL setInt('NCHBAR', 'triangle side', RESHAPE(NCHBAR(1:3,1:NTRII),[3*NTRII]), &
                    'number of the triangle at the other side, 0: none')
        CALL setInt('NSEITE', 'triangle side', RESHAPE(NSEITE(1:3,1:NTRII),[3*NTRII]), &
                    'number of the side of the triangle at the other side, 0: none')
        CALL setInt('INMTI', 'triangle side', RESHAPE(INMTI(1:3,1:NTRII),[3*NTRII]), &
                    'number of the surface at the side: 0 none, up to NLIM additional surface, '// &
                    'above NLIM non-default standard surface NLIM+i')
        CALL setInt('NLIM', ' ', [NLIM], 'number of additional surfaces')
        DO j = 1, NLIMPS
          iNo = ncSurfaceNo(j)
          DO i = 1, SURF_TRIAN(j)%NUMTR
            it = SURF_TRIAN(j)%ITRIAS(i)
            is = SURF_TRIAN(j)%ITRISI(i)
            CALL EIRENE_NCOUT_ROW(NCT_TRISURF, [REAL([iNo,i,it,is,NECKE(is,it),NECKE(MOD(is,3)+1,it)],DP), &
                                                SURF_TRIAN(j)%BGLT(i+1)])
          END DO
        END DO

      CASE (5)
        CALL ncSetDim('node', NCOOR)
        CALL ncSetDim('tetrahedron', NTET)
        CALL ncSetDim('tetrahedron_side', 4)
        CALL setReal('XTETRA', 'node', XTETRA(1:NCOOR), 'nodes of the tetrahedra', 'CM')
        CALL setReal('YTETRA', 'node', YTETRA(1:NCOOR), 'nodes of the tetrahedra', 'CM')
        CALL setReal('ZTETRA', 'node', ZTETRA(1:NCOOR), 'nodes of the tetrahedra', 'CM')
        CALL setInt('NTECK', 'tetrahedron tetrahedron_side', RESHAPE(NTECK(1:4,1:NTET),[4*NTET]), &
                    'nodes of the tetrahedron, index on node from 1')
        CALL setInt('NTBAR', 'tetrahedron tetrahedron_side', RESHAPE(NTBAR(1:4,1:NTET),[4*NTET]), &
                    'number of the tetrahedron at the other side, 0: none')
        CALL setInt('NTSEITE', 'tetrahedron tetrahedron_side', RESHAPE(NTSEITE(1:4,1:NTET),[4*NTET]), &
                    'number of the side of the tetrahedron at the other side, 0: none')
        CALL setInt('INMTIT', 'tetrahedron tetrahedron_side', RESHAPE(INMTIT(1:4,1:NTET),[4*NTET]), &
                    'number of the surface at the side: 0 none, up to NLIM additional surface, '// &
                    'above NLIM non-default standard surface NLIM+i')
        CALL setReal('PTETX', 'tetrahedron tetrahedron_side', RESHAPE(PTETX(1:4,1:NTET),[4*NTET]), 'outer normal')
        CALL setReal('PTETY', 'tetrahedron tetrahedron_side', RESHAPE(PTETY(1:4,1:NTET),[4*NTET]), 'outer normal')
        CALL setReal('PTETZ', 'tetrahedron tetrahedron_side', RESHAPE(PTETZ(1:4,1:NTET),[4*NTET]), 'outer normal')
    END SELECT

    IF (.NOT. NLPOL) THEN
      CALL setReal('YDF', ' ', [YDF], 'length in the ignorable poloidal or y direction')
      CALL setReal('YIA', ' ', [YIA], 'start in the ignorable poloidal or y direction')
      CALL setReal('YAA', ' ', [YAA], 'end in the ignorable poloidal or y direction')
    END IF
    IF (.NOT. NLTOR) THEN
      CALL setReal('ZDF', ' ', [ZDF], 'length in the ignorable toroidal or z direction (cm or degrees)')
      CALL setReal('ZIA', ' ', [ZIA], 'start in the ignorable toroidal or z direction (cm or degrees)')
      CALL setReal('ZAA', ' ', [ZAA], 'end in the ignorable toroidal or z direction (cm or degrees)')
    END IF
    IF (NLTRA) THEN
      CALL setReal('ROA', ' ', [ROA], 'large radius', 'CM')
      CALL setReal('RMTOR', ' ', [RMTOR], 'radius at which the torus is cut to straight pieces', 'CM')
    END IF
    n = 0
    IF (NLTOR) THEN
      n = NT3RD
    ELSE IF (NLTRA) THEN
      n = NTTRA
    END IF
    IF (n > 0) THEN
      CALL ncSetDim('toroidal_surface', n)
      CALL setReal('ZSURF', 'toroidal_surface', ZSURF(1:n), 'toroidal (rad) or z (cm) grid surfaces')
      CALL setReal('ZZONE', 'toroidal_surface', [ZZONE(1:n-1),NF_FILL_DOUBLE], &
                   'centre of the toroidal (rad) or z (cm) grid zones')
    END IF

  END SUBROUTINE setGrid


  !> TRCSUR: equations and limits of the surfaces.
  SUBROUTINE setSurfaces
    USE EIRMOD_PARMMOD, ONLY: NLIM, NLIMPS, NOPTIM
    USE EIRMOD_CADGEO
    USE EIRMOD_CGRID, ONLY: NSBOX
    USE EIRMOD_CLGIN
    LOGICAL, EXTERNAL :: EIRENE_BITGET

    INTEGER :: n, i, j, k, m
    REAL(DP), ALLOCATABLE :: val(:,:)
    INTEGER, ALLOCATABLE :: num(:,:)

    IF (.NOT. ncOpen(F_SET)) RETURN
    n = ncSurfaces()
    IF (n < 1) RETURN
    CALL setInt('IGJUM0', 'surface', IGJUM0(1:n), '1: the surface is not defined (switched off)')
    CALL setInt('ILIIN', 'surface', ILIIN(1:n), 'type: 1 reflecting, 2 absorbing, 3 mirror, > 3 periodic, '// &
                '<= 0 transparent')
    CALL setInt('ILSIDE', 'surface', ILSIDE(1:n), 'input ILSIDE: how the two sides of the surface act, 0: both as ILIIN')
    CALL setInt('ILEQUI', 'surface', ILEQUI(1:n), &
                'input ILEQUI: number of the surface whose equation is used (< 0: opposite sign), 0: own equation')
    CALL setInt('ILFIT', 'surface', ILFIT(1:n), 'input ILFIT: fit of the end points to other surfaces, 0: none')
    CALL setInt('ILCOL', 'surface', ILCOL(1:n), 'input ILCOL: colour in plots')
    CALL setInt('ILPLG', 'surface', ILPLG(1:n), 'input ILPLG: contour for the finite element mesh, 0: none')
    CALL ncSetDim('switch', 6)
    CALL setInt('ISWICH', 'surface switch', RESHAPE(ISWICH(1:6,1:n),[6*n]), &
                'input ILSWCH: switches that are changed when a particle crosses the surface')

    ! non-default standard surfaces
    IF (n > NLIM) THEN
      ALLOCATE (num(3,n))
      CALL ncSetDim('direction', 3)
      num = 0
      num(:,NLIM+1:n) = TRANSPOSE(INUMP(1:n-NLIM,1:3))
      CALL setInt('INUMP', 'surface direction', RESHAPE(num,[3*n]), 'standard surfaces: number of the '// &
                  'radial, poloidal, toroidal grid surface, 0: not in this direction')
      num(:,NLIM+1:n) = TRANSPOSE(IRPTA(1:n-NLIM,1:3))
      CALL setInt('IRPTA', 'surface direction', RESHAPE(num,[3*n]), &
                  'standard surfaces: first radial, poloidal, toroidal index')
      num(:,NLIM+1:n) = TRANSPOSE(IRPTE(1:n-NLIM,1:3))
      CALL setInt('IRPTE', 'surface direction', RESHAPE(num,[3*n]), &
                  'standard surfaces: last radial, poloidal, toroidal index')
      DEALLOCATE (num)
    END IF

    ! additional surfaces
    IF (NLIMI > 0) THEN
      m = NLIMI
      CALL ncSetDim('additional_surface', m)
      CALL ncSetDim('coefficient', 10)
      CALL ncSetDim('point', 5)
      CALL ncSetDim('coordinate', 3)
      CALL ncSetDim('limit', 2)
      CALL setReal('RLB', 'additional_surface', RLB(1:m), 'form of the limits (RLBND): > 0 box or points, '// &
                   '< 0 inequalities (TRCSUR_limit), 0 none')
      CALL setInt('JUMLIM', 'additional_surface', JUMLIM(1:m), &
                  'coordinate that is eliminated in the calculation of the intersections')
      ALLOCATE (val(10,m))
      DO i = 1, m
        val(:,i) = [A0LM(i), A1LM(i), A2LM(i), A3LM(i), A4LM(i), A5LM(i), A6LM(i), A7LM(i), A8LM(i), A9LM(i)]
        IF (IGJUM0(i) /= 0) val(:,i) = NF_FILL_DOUBLE
      END DO
      CALL setReal('surface_equation', 'additional_surface coefficient', RESHAPE(val,[10*m]), &
                   'a0+a1*x+a2*y+a3*z+a4*x**2+a5*y**2+a6*z**2+a7*x*y+a8*x*z+a9*y*z = 0 (cm)')
      DEALLOCATE (val)
      ALLOCATE (val(6,m))
      val = NF_FILL_DOUBLE
      DO i = 1, m
        IF (IGJUM0(i) == 0 .AND. RLB(i) > 0._DP) &
          val(:,i) = [XLIMS1(1,i), YLIMS1(1,i), ZLIMS1(1,i), XLIMS2(1,i), YLIMS2(1,i), ZLIMS2(1,i)]
      END DO
      CALL setReal('surface_box', 'additional_surface limit coordinate', RESHAPE(val,[6*m]), &
                   'smallest and largest x, y, z on the surface, for RLB > 0', 'CM')
      DEALLOCATE (val)
      ALLOCATE (val(15,m))
      val = NF_FILL_DOUBLE
      DO i = 1, m
        k = 0
        IF (RLB(i) >= 2._DP) k = INT(RLB(i))
        IF (IGJUM0(i) /= 0) k = 0
        IF (k >= 2) val(1:6,i) = [P1(1:3,i), P2(1:3,i)]
        IF (k >= 3) val(7:9,i) = P3(1:3,i)
        IF (k >= 4) val(10:12,i) = P4(1:3,i)
        IF (k >= 5) val(13:15,i) = P5(1:3,i)
      END DO
      CALL setReal('surface_point', 'additional_surface point coordinate', RESHAPE(val,[15*m]), &
                   'corners of the surface, for RLB from 2 to 5, after a fit to other surfaces', 'CM')
      DEALLOCATE (val)
      DO i = 1, m
        IF (IGJUM0(i) /= 0 .OR. RLB(i) >= 0._DP) CYCLE
        DO j = 1, ILIN(i)
          CALL EIRENE_NCOUT_ROW(NCT_SURLIM, [REAL(i,DP), 1._DP, REAL(j,DP), ALIMS(j,i), XLIMS(j,i), &
                                             YLIMS(j,i), ZLIMS(j,i)])
        END DO
        DO j = 1, ISCN(i)
          CALL EIRENE_NCOUT_ROW(NCT_SURLIM, [REAL(i,DP), 2._DP, REAL(j,DP), ALIMS0(j,i), &
            XLIMS1(j,i), YLIMS1(j,i), ZLIMS1(j,i), XLIMS2(j,i), YLIMS2(j,i), ZLIMS2(j,i), &
            XLIMS3(j,i), YLIMS3(j,i), ZLIMS3(j,i)])
        END DO
      END DO
    END IF

    ! surfaces that need not be checked
    CALL ncSetDim('other_surface', n)
    ALLOCATE (num(n,n))
    DO j = 1, n
      DO i = 1, n
        IF (NLIMPB >= NLIMPS) THEN
          num(i,j) = IGJUM1(j,i)
        ELSE
          num(i,j) = NINT(ncNum(EIRENE_BITGET(IGJUM1,0,NLIMPS,j,i,BIT_SIZE(i))))
        END IF
      END DO
    END DO
    CALL setInt('IGJUM1', 'surface other_surface', RESHAPE(num,[n*n]), &
                '1: the other surface is not checked for a particle that starts at the surface')
    DO j = 1, n
      DO i = 1, n
        IF (NLIMPB >= NLIMPS) THEN
          num(i,j) = IGJUM2(j,i)
        ELSE
          num(i,j) = NINT(ncNum(EIRENE_BITGET(IGJUM2,0,NLIMPS,j,i,BIT_SIZE(i))))
        END IF
      END DO
    END DO
    CALL setInt('IGJUM2', 'surface other_surface', RESHAPE(num,[n*n]), '1: the first of the two '// &
                'intersections with the other surface is ignored for a particle that starts at the surface')
    DEALLOCATE (num)
    m = MIN(NSBOX,NOPTIM)
    IF (m > 0) THEN
      CALL ncSetDim('checked_cell', m)
      ALLOCATE (num(n,m))
      DO j = 1, m
        DO i = 1, n
          IF (NLIMPB >= NLIMPS) THEN
            num(i,j) = IGJUM3(j,i)
          ELSE
            num(i,j) = NINT(ncNum(EIRENE_BITGET(IGJUM3,0,NOPTIM,j,i,BIT_SIZE(i))))
          END IF
        END DO
      END DO
      CALL setInt('IGJUM3', 'checked_cell surface', RESHAPE(num,[n*m]), &
                  '1: the surface is not checked for a particle in the cell')
      CALL setInt('NLIMII', 'checked_cell', NLIMII(1:m), 'first additional surface that is checked in the cell')
      CALL setInt('NLIMIE', 'checked_cell', NLIMIE(1:m), 'last additional surface that is checked in the cell')
    END IF

  END SUBROUTINE setSurfaces


  !> TRCREF: input of the reflection and sputter models of all surfaces.
  SUBROUTINE setReflection
    USE EIRMOD_CLGIN

    INTEGER :: n

    IF (.NOT. ncOpen(F_SET)) RETURN
    n = ncSurfaces()
    IF (n < 1) RETURN
    CALL setInt('ILIIN', 'surface', ILIIN(1:n), 'type: 1 reflecting, 2 absorbing, 3 mirror, > 3 periodic, '// &
                '<= 0 transparent')
    CALL setInt('ILREF', 'surface', ILREF(1:n), 'model for the reflection: 1 database, 2 Behrisch matrix, 3 to 9 user')
    CALL setInt('ILSPT', 'surface', ILSPT(1:n), 'model for sputtering, two digits MN: N physical, M chemical sputtering')
    CALL ncSetDim('sputter_type', 2)
    CALL setInt('ISPUT', 'surface sputter_type', RESHAPE(ISPUT(1:2,1:n),[2*n]), &
                'model for physical and for chemical sputtering')
    CALL ofSpeciesInt('ISRS', ISRS, 'species that is sputtered physically')
    CALL ofSpeciesInt('ISRC', ISRC, 'species that is sputtered chemically')
    CALL ofSpeciesInt('LCHSPNWL', LCHSPNWL, 'flag of the chemical sputtering of non-carbon walls')
    CALL ofSpecies('TRANSP1', TRANSP(:,1,:), 'probability to pass the surface, in positive direction')
    CALL ofSpecies('TRANSP2', TRANSP(:,2,:), 'probability to pass the surface, in negative direction')
    CALL ofSpecies('RECYCF', RECYCF, 'factor of the probability of the fast reflection')
    CALL ofSpecies('RECYCT', RECYCT, 'recycling coefficient: part of the incident nuclei that comes back')
    CALL ofSpecies('RECPRM', RECPRM, 'parameter of a reflection model of the user')
    CALL ofSpecies('EXPPL', EXPPL, 'exponent of the dependence of the particle reflection on the angle of incidence (ILREF 2)')
    CALL ofSpecies('EXPEL', EXPEL, 'exponent of the dependence of the energy reflection on the angle of incidence (ILREF 2)')
    CALL ofSpecies('EXPIL', EXPIL, 'parameter of the angular distribution of the reflected particles (ILREF 2)')
    CALL ofSpecies('RECYCS', RECYCS, 'physical sputtering: yield or factor of the yield, see ILSPT')
    CALL ofSpecies('RECYCC', RECYCC, 'chemical sputtering: yield or factor of the yield, see ILSPT')
    CALL ofSpecies('SPTPRM', SPTPRM, 'parameter of a sputter model of the user')
    CALL ofSpecies('ESPUTS', ESPUTS, 'parameter of the energy of physically sputtered particles')
    CALL ofSpecies('ESPUTC', ESPUTC, 'parameter of the energy of chemically sputtered particles')

  CONTAINS

    !> One property per surface and species; val(species, 0:surface).
    SUBROUTINE ofSpecies (name, val, about)
      USE EIRMOD_COMUSR, ONLY: NSPTOT
      CHARACTER(LEN=*), INTENT(IN) :: name, about
      REAL(DP), INTENT(IN) :: val(:,0:)

      REAL(DP) :: buffer(0:NSPTOT,n)

      buffer(0,:) = NF_FILL_DOUBLE
      buffer(1:NSPTOT,:) = val(1:NSPTOT,1:n)
      CALL setReal(name, 'surface species', RESHAPE(buffer,[(NSPTOT+1)*n]), about)

    END SUBROUTINE ofSpecies


    !> As ofSpecies for integer numbers.
    SUBROUTINE ofSpeciesInt (name, val, about)
      USE EIRMOD_COMUSR, ONLY: NSPTOT
      CHARACTER(LEN=*), INTENT(IN) :: name, about
      INTEGER, INTENT(IN) :: val(:,0:)

      INTEGER :: buffer(0:NSPTOT,n)

      buffer(0,:) = NF_FILL_INT
      buffer(1:NSPTOT,:) = val(1:NSPTOT,1:n)
      CALL setInt(name, 'surface species', RESHAPE(buffer,[(NSPTOT+1)*n]), about)

    END SUBROUTINE ofSpeciesInt

  END SUBROUTINE setReflection


  !> TRCREF: the reflection data, which are read in the first EIRENE call.
  SUBROUTINE putDatabase
    USE EIRMOD_PARMMOD, ONLY: NHD6
    USE EIRMOD_CREF, ONLY: TM, TC, WM, WC, ERDC
    USE EIRMOD_CLOGAU, ONLY: NLTRIM

    INTEGER :: i

    IF (.NOT. NLTRIM) RETURN
    DO i = 1, NHD6
      CALL EIRENE_NCOUT_ROW(NCT_REFDAT, [REAL(i,DP), WM(i), WC(i), TM(i), TC(i), ERDC(i)])
    END DO

  END SUBROUTINE putDatabase


  !> TRCAMD: collision processes of all species and their products.
  SUBROUTINE setProcesses
    USE EIRMOD_COMUSR
    USE EIRMOD_COMXS
    USE EIRMOD_PHOTON, ONLY: PHV_NPHOTI, PHV_LGPHOT, PHV_N1STOTPH, PHV_N2NDOTPH

    INTEGER :: i, k

    IF (.NOT. ncOpen(F_SET)) RETURN
    CALL ncLabelSpecies(F_SET)
    CALL setInt('NREII', ' ', [NREII], 'number of electron impact processes')
    CALL setInt('NRCXI', ' ', [NRCXI], 'number of charge exchange processes')
    CALL setInt('NRELI', ' ', [NRELI], 'number of elastic processes')
    CALL setInt('NRPII', ' ', [NRPII], 'number of ion impact processes')
    CALL setInt('NRRCI', ' ', [NRRCI], 'number of recombination processes')

    DO i = 1, NATMI
      CALL oneSpecies(NSPH+i, NAEII(i), LGAEI(i,1:), NACXI(i), LGACX(i,1:,:), NAELI(i), LGAEL(i,1:,:), &
                      NAPII(i), LGAPI(i,1:,:), LGAEI(i,0), LGACX(i,0,0), LGAEL(i,0,0), LGAPI(i,0,0))
    END DO
    DO i = 1, NMOLI
      CALL oneSpecies(NSPA+i, NMEII(i), LGMEI(i,1:), NMCXI(i), LGMCX(i,1:,:), NMELI(i), LGMEL(i,1:,:), &
                      NMPII(i), LGMPI(i,1:,:), LGMEI(i,0), LGMCX(i,0,0), LGMEL(i,0,0), LGMPI(i,0,0))
    END DO
    DO i = 1, NIONI
      CALL oneSpecies(NSPAM+i, NIEII(i), LGIEI(i,1:), NICXI(i), LGICX(i,1:,:), NIELI(i), LGIEL(i,1:,:), &
                      NIPII(i), LGIPI(i,1:,:), LGIEI(i,0), LGICX(i,0,0), LGIEL(i,0,0), LGIPI(i,0,0))
    END DO
    DO i = 1, NPLSI
      IF (LGPRC(i,0) == 0) CYCLE
      DO k = 1, NPRCI(i)
        CALL recombination(i, LGPRC(i,k))
      END DO
    END DO

    IF (NPHOTI < 1 .OR. .NOT. ALLOCATED(PHV_NPHOTI)) RETURN
    DO i = 1, NPHOTI
      DO k = 1, PHV_NPHOTI(i)
        CALL EIRENE_NCOUT_ROW(NCT_PHOTON, REAL([i, k, PHV_LGPHOT(i,k,1:5), &
          PHV_N1STOTPH(i,k,1:2), PHV_N2NDOTPH(i,k,1:2)],DP))
      END DO
    END DO

  CONTAINS

    !> All processes of one species of test particles.
    SUBROUTINE oneSpecies (iSpz, nEi, lEi, nCx, lCx, nEl, lEl, nPi, lPi, hasEi, hasCx, hasEl, hasPi)
      USE EIRMOD_CGRID, ONLY: NSBOX
      USE EIRMOD_PARMMOD, ONLY: NSTORDR, NRAD
      INTEGER, INTENT(IN) :: iSpz, nEi, nCx, nEl, nPi, lEi(:), lCx(:,0:), lEl(:,0:), lPi(:,0:)
      INTEGER, INTENT(IN) :: hasEi, hasCx, hasEl, hasPi
      REAL(DP), EXTERNAL :: EIRENE_FEELEI1, EIRENE_FEHVEI1, EIRENE_FEELPI3, EIRENE_FEHVPI3

      INTEGER :: j, ir, ipl, ic
      REAL(DP) :: row(20), low(2), high(2), bgk

      IF (hasEi /= 0) THEN
        DO j = 1, nEi
          ir = lEi(j)
          low = HUGE(1._DP)
          high = -HUGE(1._DP)
          DO ic = 1, NSBOX
            IF (LGVAC(ic,NPLSI+1)) CYCLE
            IF (NSTORDR >= NRAD) THEN
              low = MIN(low, [EELEI1(ir,ic), EHVEI1(ir,ic)])
              high = MAX(high, [EELEI1(ir,ic), EHVEI1(ir,ic)])
            ELSE
              row(1:2) = [EIRENE_FEELEI1(ir,ic), EIRENE_FEHVEI1(ir,ic)]
              low = MIN(low, row(1:2))
              high = MAX(high, row(1:2))
            END IF
          END DO
          CALL noRange(low, high)
          row(1:5) = [REAL(iSpz,DP), 1._DP, REAL(ir,DP), ncNone, REAL(NREAEI(ir),DP)]
          row(6) = FACREI(ir,1)
          row(7:13) = [MODCOL(1,1:4,ir), IESTEI(ir,1:3)]
          row(14:20) = [ncNone, PELEI(ir), low(1), high(1), low(2), high(2), P2NEI(ir)]
          CALL EIRENE_NCOUT_ROW(NCT_PROCESS, row)
          CALL products(1, ir, NSPAMI, NPLSI, PPLEI(ir,1:NPLSI), EPLEI(ir,0,1:2))
          CALL products(1, ir, NSPH, NATMI, PATEI(ir,1:NATMI), EATEI(ir,0,1:2))
          CALL products(1, ir, NSPA, NMOLI, PMLEI(ir,1:NMOLI), EMLEI(ir,0,1:2))
          CALL products(1, ir, NSPAM, NIONI, PIOEI(ir,1:NIONI), EIOEI(ir,0,1:2))
        END DO
      END IF

      IF (hasCx /= 0) THEN
        DO j = 1, nCx
          ir = lCx(j,0)
          ipl = lCx(j,1)
          row = ncNone
          row(1:5) = REAL([iSpz, 2, ir, ipl, NREACX(ir)],DP)
          row(6) = FACRCX(ir,1)
          row(7:13) = [MODCOL(3,1:4,ir), IESTCX(ir,1:3)]
          CALL EIRENE_NCOUT_ROW(NCT_PROCESS, row)
          CALL oneProduct(2, ir, N1STX(ir,1), N1STX(ir,2))
          CALL oneProduct(2, ir, N2NDX(ir,1), N2NDX(ir,2))
        END DO
      END IF

      IF (hasEl /= 0) THEN
        DO j = 1, nEl
          ir = lEl(j,0)
          ipl = lEl(j,1)
          bgk = ncNone
          IF (NPBGKP(ipl,1) /= 0) bgk = NPBGKP(ipl,1)
          row = ncNone
          row(1:5) = REAL([iSpz, 3, ir, ipl, NREAEL(ir)],DP)
          row(6) = FACREL(ir,1)
          row(7:13) = [MODCOL(5,1:4,ir), IESTEL(ir,1:3)]
          row(14) = bgk
          CALL EIRENE_NCOUT_ROW(NCT_PROCESS, row)
        END DO
      END IF

      IF (hasPi /= 0) THEN
        DO j = 1, nPi
          ir = lPi(j,0)
          ipl = lPi(j,1)
          low = HUGE(1._DP)
          high = -HUGE(1._DP)
          DO ic = 1, NSBOX
            IF (LGVAC(ic,ipl)) CYCLE
            row(1) = 0._DP
            IF (NSTORDR >= NRAD) THEN
              IF (PELPI(ir) /= 0._DP) row(1) = EELPI3(ir,ic,1)
              row(2) = EHVPI3(ir,ic,1)
            ELSE
              IF (PELPI(ir) /= 0._DP) row(1) = EIRENE_FEELPI3(ir,ic)
              row(2) = EIRENE_FEHVPI3(ir,ic)
            END IF
            low = MIN(low, row(1:2))
            high = MAX(high, row(1:2))
          END DO
          CALL noRange(low, high)
          row(1:5) = REAL([iSpz, 4, ir, ipl, NREAPI(ir)],DP)
          row(6) = FACRPI(ir,1)
          row(7:13) = [MODCOL(4,1:4,ir), IESTPI(ir,1:3)]
          row(14:20) = [ncNone, PELPI(ir), low(1), high(1), low(2), high(2), P2NPI(ir)]
          CALL EIRENE_NCOUT_ROW(NCT_PROCESS, row)
          CALL products(4, ir, NSPAMI, NPLSI, PPLPI(ir,1:NPLSI), EPLPI(ir,0,1:2))
          CALL products(4, ir, NSPH, NATMI, PATPI(ir,1:NATMI), EATPI(ir,0,1:2))
          CALL products(4, ir, NSPA, NMOLI, PMLPI(ir,1:NMOLI), EMLPI(ir,0,1:2))
          CALL products(4, ir, NSPAM, NIONI, PIOPI(ir,1:NIONI), EIOPI(ir,0,1:2))
        END DO
      END IF

    END SUBROUTINE oneSpecies


    !> No cell with plasma: no smallest and largest value.
    SUBROUTINE noRange (low, high)
      REAL(DP), INTENT(INOUT) :: low(2), high(2)

      WHERE (low > high)
        low = ncNone
        high = ncNone
      END WHERE

    END SUBROUTINE noRange


    !> Products of one type of particle.
    SUBROUTINE products (iType, ir, iOff, n, count, energy)
      INTEGER, INTENT(IN) :: iType, ir, iOff, n
      REAL(DP), INTENT(IN) :: count(:), energy(2)

      INTEGER :: j

      DO j = 1, n
        IF (count(j) == 0._DP) CYCLE
        CALL EIRENE_NCOUT_ROW(NCT_PRODUCT, [REAL(iType,DP), REAL(ir,DP), REAL(iOff+j,DP), count(j), energy(1:2)])
      END DO

    END SUBROUTINE products


    !> One product, given by type of particle and number of the species.
    SUBROUTINE oneProduct (iType, ir, iPart, iSpec)
      INTEGER, INTENT(IN) :: iType, ir, iPart, iSpec

      INTEGER :: iOff(0:4)

      IF (iPart < 0 .OR. iPart > 4 .OR. iSpec < 1) RETURN
      iOff = [0, NSPH, NSPA, NSPAM, NSPAMI]
      CALL EIRENE_NCOUT_ROW(NCT_PRODUCT, REAL([iType, ir, iOff(iPart)+iSpec, 1],DP))

    END SUBROUTINE oneProduct


    !> One recombination process of a bulk ion.
    SUBROUTINE recombination (ipl, ir)
      INTEGER, INTENT(IN) :: ipl, ir

      REAL(DP) :: row(20)

      row = ncNone
      row(1:5) = REAL([NSPAMI+ipl, 5, ir, ipl, NREARC(ir)],DP)
      row(6) = FACRRC(ir,1)
      row(7:10) = MODCOL(6,1:4,ir)
      CALL EIRENE_NCOUT_ROW(NCT_PROCESS, row)
      CALL oneProduct(5, ir, 3, NIOPRC(ir))
      CALL oneProduct(5, ir, 4, NPLPRC(ir))
      CALL oneProduct(5, ir, 1, NATPRC(ir))
      CALL oneProduct(5, ir, 2, NMLPRC(ir))
      CALL oneProduct(5, ir, 0, NPHPRC(ir))
      CALL oneProduct(5, ir, 3, NIOPRC_2(ir))
      CALL oneProduct(5, ir, 4, NPLPRC_2(ir))
      CALL oneProduct(5, ir, 1, NATPRC_2(ir))
      CALL oneProduct(5, ir, 2, NMLPRC_2(ir))
      CALL oneProduct(5, ir, 0, NPHPRC_2(ir))

    END SUBROUTINE recombination

  END SUBROUTINE setProcesses


  !> TRCAMD: data of the reactions.
  SUBROUTINE setFits
    USE EIRMOD_COMXS

    INTEGER :: ir

    IF (.NOT. ALLOCATED(REACDAT)) RETURN
    DO ir = LBOUND(REACDAT,1), UBOUND(REACDAT,1)
      IF (REACDAT(ir)%LPOT) CALL oneFit(ir, 0, REACDAT(ir)%POT)
      IF (REACDAT(ir)%LCRS) CALL oneFit(ir, 1, REACDAT(ir)%CRS)
      IF (REACDAT(ir)%LRTC) CALL oneFit(ir, 2, REACDAT(ir)%RTC)
      IF (REACDAT(ir)%LRTCMW) CALL oneFit(ir, 3, REACDAT(ir)%RTCMW)
      IF (REACDAT(ir)%LRTCEW) CALL oneFit(ir, 4, REACDAT(ir)%RTCEW)
      IF (REACDAT(ir)%LOTH) CALL oneFit(ir, 5, REACDAT(ir)%OTH)
      IF (REACDAT(ir)%LPHR) CALL oneFit(ir, 6, REACDAT(ir)%PHR)
    END DO

  CONTAINS

    !> One set of data.
    SUBROUTINE oneFit (ir, iWhat, fit)
      INTEGER, INTENT(IN) :: ir, iWhat
      TYPE(FIT_FORMS), POINTER, INTENT(IN) :: fit

      INTEGER :: i, k, iNo, iH, iStat
      INTEGER, PARAMETER :: what(0:12) = [0, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 5, 5]
      CHARACTER(LEN=L_TXT) :: text

      IF (.NOT. ASSOCIATED(fit)) RETURN
      ! the line of input block 4 that belongs to these data
      text = ' '
      IF (ir < 0) text = 'default model'
      IF (ir > NREACI) text = 'default data of the emission lines'
      IF (ALLOCATED(REACLINES)) THEN
        DO i = 1, SIZE(REACLINES)
          IF (REACLINES(i)%NO /= ir) CYCLE
          iNo = -1
          IF (INDEX(REACLINES(i)%H_SELECT,'P.') > 0) THEN
            iNo = 6
          ELSE
            k = INDEX(REACLINES(i)%H_SELECT,'.')
            READ (REACLINES(i)%H_SELECT(k+1:),*,IOSTAT=iStat) iH
            IF (iStat == 0 .AND. iH >= 0 .AND. iH <= 12) iNo = what(iH)
          END IF
          IF (iNo == iWhat) text = TRIM(REACLINES(i)%FILE)//' '//TRIM(REACLINES(i)%H_SELECT)//' '// &
                                   TRIM(ADJUSTL(REACLINES(i)%REAC_STRING))//' '//REACLINES(i)%REACTYP
        END DO
      END IF
      CALL EIRENE_NCOUT_ROW(NCT_FIT, [REAL(ir,DP), REAL(iWhat,DP), REAL(fit%IFIT,DP), &
        fit%RC1MIN, fit%RC1MAX, fit%RC2MIN, fit%RC2MAX, REACDAT(ir)%EARRH0, REACDAT(ir)%EARRH1], text)
      IF (fit%IFIT /= 1 .AND. fit%IFIT /= 2) RETURN
      IF (.NOT. ASSOCIATED(fit%POLY)) RETURN
      IF (.NOT. ASSOCIATED(fit%POLY%DBLPOL)) RETURN
      DO k = LBOUND(fit%POLY%DBLPOL,2), UBOUND(fit%POLY%DBLPOL,2)
        DO i = LBOUND(fit%POLY%DBLPOL,1), UBOUND(fit%POLY%DBLPOL,1)
          CALL EIRENE_NCOUT_ROW(NCT_COEF, [REAL(ir,DP), REAL(iWhat,DP), REAL(i,DP), REAL(k,DP), &
                                           fit%POLY%DBLPOL(i,k)])
        END DO
      END DO

    END SUBROUTINE oneFit

  END SUBROUTINE setFits


  !> TRCTAL: tallies that are calculated in this run.
  SUBROUTINE setTallies
    USE EIRMOD_PARMMOD, ONLY: NTALV, NTALS, NTALG
    USE EIRMOD_CESTIM, ONLY: LIVTALV, LMISTALV, LIVTALS, LMISTALS
    USE EIRMOD_COMUSR, ONLY: LIVTALI, LSMOPRO
    USE EIRMOD_CTEXT, ONLY: TXTTAL, TXTUNT, TXTTLW, TXTUNW, TXTPLS, TXTPUN

    INTEGER :: i
    CHARACTER(LEN=10) :: name(NTALG)
    CHARACTER(LEN=1) :: kind

    IF (.NOT. ncOpen(F_SET)) RETURN
    CALL ncSetDim('volume_tally', NTALV)
    CALL ncSetDim('surface_tally', NTALS)
    CALL ncSetDim('background_tally', NTALG)
    CALL ncText(F_SET, 'volume_tally_name', 'volume_tally', volName, 10, 'name', isFixed=.TRUE.)
    CALL ncText(F_SET, 'volume_tally_title', 'volume_tally', TXTTAL(1,1:NTALV), 72, 'meaning', isFixed=.TRUE.)
    CALL ncText(F_SET, 'volume_tally_unit', 'volume_tally', TXTUNT(1,1:NTALV), 24, 'unit', isFixed=.TRUE.)
    CALL setInt('volume_tally_state', 'volume_tally', state(LIVTALV(1:NTALV),LMISTALV(1:NTALV)), &
                '1: calculated, 0: not calculated, -1: switched off by the input')
    CALL ncText(F_SET, 'surface_tally_name', 'surface_tally', srfName, 10, 'name', isFixed=.TRUE.)
    CALL ncText(F_SET, 'surface_tally_title', 'surface_tally', TXTTLW(1,1:NTALS), 72, 'meaning', isFixed=.TRUE.)
    CALL ncText(F_SET, 'surface_tally_unit', 'surface_tally', TXTUNW(1,1:NTALS), 24, 'unit', isFixed=.TRUE.)
    CALL setInt('surface_tally_state', 'surface_tally', state(LIVTALS(1:NTALS),LMISTALS(1:NTALS)), &
                '1: calculated, 0: not calculated, -1: switched off by the input')
    DO i = 1, NTALG
      CALL ncBackName(i, name(i), kind)
    END DO
    CALL ncText(F_SET, 'background_tally_name', 'background_tally', name, 10, 'name', isFixed=.TRUE.)
    CALL ncText(F_SET, 'background_tally_title', 'background_tally', TXTPLS(1,1:NTALG), 72, 'meaning', &
                isFixed=.TRUE.)
    CALL ncText(F_SET, 'background_tally_unit', 'background_tally', TXTPUN(1,1:NTALG), 24, 'unit', isFixed=.TRUE.)
    CALL setInt('background_tally_state', 'background_tally', &
                MERGE(1,0,LIVTALI(1:NTALG))+MERGE(1,0,LIVTALI(1:NTALG).AND.LSMOPRO(1:NTALG)), &
                '0: not used, 1: used, 2: used and smoothed')

  CONTAINS

    !> State of a tally.
    ELEMENTAL INTEGER FUNCTION state (isOn, isOff)
      LOGICAL, INTENT(IN) :: isOn, isOff

      state = 0
      IF (isOn) state = 1
      IF (isOff) state = -1

    END FUNCTION state

  END SUBROUTINE setTallies


  !> TRCNAL: surfaces with splitting or Russian roulette.
  SUBROUTINE setSplitting
    USE EIRMOD_PARMMOD, ONLY: N1ST, N2ND, N3RD, NLIM
    USE EIRMOD_COMSPL, ONLY: NLSPLT, RNUMB
    USE EIRMOD_CGRID, ONLY: NR1ST, NP2ND, NT3RD
    USE EIRMOD_CADGEO, ONLY: NLIMI

    CALL oneDirection('radial_surface', NR1ST, 0, N1ST)
    CALL oneDirection('poloidal_surface', NP2ND, N1ST, N2ND)
    CALL oneDirection('toroidal_grid_surface', NT3RD, N1ST+N2ND, N3RD)
    CALL oneDirection('additional_surface', NLIMI, N1ST+N2ND+N3RD, NLIM)

  CONTAINS

    !> Surfaces of one direction; iOff: position in the arrays, nMax: number
    !! of places there. Triangles and tetrahedra have more surfaces than
    !! places, no splitting is possible there.
    SUBROUTINE oneDirection (name, n, iOff, nMax)
      CHARACTER(LEN=*), INTENT(IN) :: name
      INTEGER, INTENT(IN) :: n, iOff, nMax

      INTEGER :: isSplit(MAX(1,n)), m
      REAL(DP) :: number(MAX(1,n))

      IF (n < 1) RETURN
      m = MIN(n, nMax)
      isSplit = 0
      number = 0._DP
      WHERE (NLSPLT(iOff+1:iOff+m)) isSplit(1:m) = 1
      number(1:m) = RNUMB(iOff+1:iOff+m)
      CALL ncSetDim(name, n)
      CALL setInt('splitting_'//name, name, isSplit, &
                  '1: particles are split or play Russian roulette at the surface')
      CALL setReal('splitting_'//name//'_number', name, number, &
                   'splitting parameter of the surface')

    END SUBROUTINE oneDirection

  END SUBROUTINE setSplitting

  !=============================================================================
  ! Calls from the main program of EIRENE
  !=============================================================================

  !> Start of a run, before the histories are followed. Called by all processes,
  !! once per internal iteration.
  SUBROUTINE EIRENE_NCOUT_BEGIN
    USE EIRMOD_CPES, ONLY: MY_PE
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    USE EIRMOD_COMUSR, ONLY: NTIME, ITIMV, IITER
    USE EIRMOD_COMNNL, ONLY: TIME0, DTIMV, NPRNLI

    IF (.NOT. hasShared) CALL shareInput
    IF (netcdfOutput == 0) RETURN

    IF (isNewCall) iCallRun = iCallRun+1
    isNewCall = .FALSE.
    IF (isNewStep) THEN
      iStepRun = iStepRun+1
      ncFile%isBegun = .FALSE.
      ncFile%isBad = .FALSE.
      isTimeDep = NTIME >= 1 .AND. NPRNLI > 0
      isAppend = netcdfAppend == 1 .AND. isTimeDep
      timeStart = TIME0
      timeEnd = TIME0
      IF (isTimeDep) timeEnd = TIME0+DTIMV
    END IF
    isNewStep = .FALSE.
    iStepEir = ITIMV
    iIterEir = IITER
    IF (MY_PE /= 0) RETURN

    IF (netcdfAppend == 1 .AND. .NOT. isTimeDep .AND. .NOT. hasToldAppend) THEN
      WRITE (IUNOUT,*) 'NETCDF_APPEND= 1 HAS NO EFFECT: NO TIME-DEPENDENT MODE'
      hasToldAppend = .TRUE.
    END IF
    IF (.NOT. hasTabDef) CALL tabSetup
    isInUse = .TRUE.
    IF (.NOT. isSetupDone) CALL putSetup
    CALL putBackground(0)
    CALL ncCloseAll

  END SUBROUTINE EIRENE_NCOUT_BEGIN


  !> Gives the input to the other processes.
  SUBROUTINE shareInput
    USE EIRMOD_CPES, ONLY: MY_PE, NPRS
    USE EIRMOD_MPI
#if ( defined(USE_MPI) && !defined(OPEN_MPI) && !defined(GFORTRAN) && !defined(CRAY) )
    EXTERNAL :: MPI_BCAST
#endif

    INTEGER :: buffer(28), iErr

    hasShared = .TRUE.
    IF (NPRS <= 1) RETURN
    buffer = 0
    IF (MY_PE == 0) THEN
      buffer(1:3) = [netcdfOutput, netcdfAppend, MERGE(1,0,isTaken)]
      buffer(4:27) = MERGE(1, 0, [ncAsk%TRCNAL, ncAsk%TRCMOD, ncAsk%TRCSIG, ncAsk%TRCGRD, &
        ncAsk%TRCSUR, ncAsk%TRCREF, ncAsk%TRCAMD, ncAsk%TRCINT, ncAsk%TRCLST, ncAsk%TRCSOU, &
        ncAsk%TRCREC, ncAsk%TRCTIM, ncAsk%TRCBLA, ncAsk%TRCBLM, ncAsk%TRCBLI, ncAsk%TRCBLPH, &
        ncAsk%TRCBLP, ncAsk%TRCBLE, ncAsk%TRCTAL, ncAsk%TRCCEN, ncAsk%TRCRNF, ncAsk%TRCHKTIM, &
        ncAsk%TRCSCL, ncAsk%TRCHST])
    END IF
    CALL MPI_BCAST (buffer, 28, MPI_INTEGER, 0, MPI_COMM_WORLD, iErr)
    IF (MY_PE == 0) RETURN
    netcdfOutput = buffer(1)
    netcdfAppend = buffer(2)
    ncQuiet = netcdfOutput == 1
    ncAsk = ei_nc_ask_t(buffer(4) == 1, buffer(5) == 1, buffer(6) == 1, buffer(7) == 1, &
      buffer(8) == 1, buffer(9) == 1, buffer(10) == 1, buffer(11) == 1, buffer(12) == 1, &
      buffer(13) == 1, buffer(14) == 1, buffer(15) == 1, buffer(16) == 1, buffer(17) == 1, &
      buffer(18) == 1, buffer(19) == 1, buffer(20) == 1, buffer(21) == 1, buffer(22) == 1, &
      buffer(23) == 1, buffer(24) == 1, buffer(25) == 1, buffer(26) == 1, buffer(27) == 1)

  END SUBROUTINE shareInput


  !> Results of one stratum (iStr = 0: sum over strata), if they are requested.
  !! Called by process 0.
  SUBROUTINE EIRENE_NCOUT_STRATUM (iStr)
    USE EIRMOD_COMSOU, ONLY: NSTRAI
    USE EIRMOD_COUTAU, ONLY: XMCP
    INTEGER, INTENT(IN) :: iStr

    LOGICAL :: isLoaded

    IF (netcdfOutput == 0) RETURN
    IF (iStr > nStrSave) RETURN
    IF (.NOT. (strReq(iStr) .OR. (NSTRAI == 1 .AND. strReq(0)))) RETURN

    isLoaded = XMCP(iStr) >= 1._DP
    IF (isLoaded) CALL loadStratum(iStr, isLoaded)
    CALL putSummary(iStr, isLoaded)
    IF (XMCP(iStr) < 1._DP) RETURN
    IF (isLoaded) THEN
      CALL putVolume(iStr)
      CALL putSurfaces(iStr)
      CALL putSegments(iStr)
      IF (nSpcReq > 0) CALL putSpectra(iStr)
    END IF
    IF (isRequested(F_BAL)) CALL putBalances(iStr)

  END SUBROUTINE EIRENE_NCOUT_STRATUM


  !> Brings the results of a stratum back to the storage, as EIRENE_OUTEIR does.
  SUBROUTINE loadStratum (iStr, isLoaded)
    USE EIRMOD_COMPRT, ONLY: IUNOUT
    USE EIRMOD_COMSOU, ONLY: NSTRAI, NLSYMP, NLSYMT
    USE EIRMOD_CSPEI, ONLY: IESTR
    USE EIRMOD_COMUSR, ONLY: NFILEN
    USE EIRMOD_CESTIM
    USE EIRMOD_CSDVI
    USE EIRMOD_PARMMOD, ONLY: NADSPC, NVOLTL, NRTAL
    USE EIRMOD_CGRID, ONLY: NR1TAL, NP2TAL, NT3TAL
    USE EIRMOD_CTRCEI, ONLY: TRCFLE
    INTEGER, INTENT(IN) :: iStr
    LOGICAL, INTENT(OUT) :: isLoaded
    EXTERNAL :: EIRENE_RSTRT, EIRENE_SYMET

    isLoaded = iStr == IESTR
    IF (isLoaded) RETURN
    IF (.NOT. (NFILEN == 1 .OR. NFILEN == 2 .OR. ((NFILEN == 6 .OR. NFILEN == 7) .AND. iStr == 0))) THEN
      WRITE (IUNOUT,*) 'WARNING: NETCDF OUTPUT WITHOUT TALLIES AND SPECTRA FOR STRATUM ', iStr
      WRITE (IUNOUT,*) 'THEY ARE NOT AVAILABLE WITH NFILE-N = ', NFILEN
      RETURN
    END IF
    IESTR = iStr
    CALL EIRENE_RSTRT (iStr, NSTRAI, NESTM1, NESTM2, NADSPC, ESTIMV, ESTIMS, ESTIML, &
                       NSDVI1, SDVI1, NSDVI2, SDVI2, NSDVC1, SIGMAC, NSDVC2, SGMCS, NSIGI_SPC, TRCFLE)
    IF (NLSYMP(iStr) .OR. NLSYMT(iStr)) &
      CALL EIRENE_SYMET (ESTIMV, NVOLTL, NRTAL, NR1TAL, NP2TAL, NT3TAL, NLSYMP(iStr), NLSYMT(iStr))
    isLoaded = .TRUE.

  END SUBROUTINE loadStratum


  !> Background tallies that have been changed after the run. Called by process 0.
  SUBROUTINE EIRENE_NCOUT_BACKGROUND

    IF (netcdfOutput == 0) RETURN
    CALL putBackground(1)
    CALL ncCloseAll

  END SUBROUTINE EIRENE_NCOUT_BACKGROUND


  !> End of an internal iteration, or of a time step (isLast). Called by all
  !! processes. Writes the tables and closes the files.
  SUBROUTINE EIRENE_NCOUT_END (isLast)
    LOGICAL, INTENT(IN) :: isLast

    IF (netcdfOutput == 0) RETURN
#if ( defined(USE_EXT_OPENMP) && !defined(USE_OPENMP) )
!$OMP MASTER
#endif
    CALL endStep(isLast)
#if ( defined(USE_EXT_OPENMP) && !defined(USE_OPENMP) )
!$OMP END MASTER
#endif

  END SUBROUTINE EIRENE_NCOUT_END


  !> Work of EIRENE_NCOUT_END.
  SUBROUTINE endStep (isLast)
    USE EIRMOD_CPES, ONLY: MY_PE
    USE EIRMOD_COMUSR, ONLY: NTIME, ITIMV
    LOGICAL, INTENT(IN) :: isLast

    INTEGER :: iFile

    IF (MY_PE == 0 .AND. ncAsk%TRCREF .AND. .NOT. isSetupDone) CALL putDatabase
    CALL tabCollect
    IF (MY_PE == 0) THEN
      IF (ncAsk%TRCSCL) CALL putScaling
      ! a file that is requested is always made, so that no old file is left
      DO iFile = 1, N_FILE
        IF (ncFile(iFile)%isBegun .OR. .NOT. isRequested(iFile)) CYCLE
        IF (iFile == F_SET .AND. ncFile(iFile)%isMade) CYCLE
        IF (.NOT. ncOpen(iFile)) CYCLE
      END DO
      CALL ncCloseAll
    END IF
    isSetupDone = .TRUE.
    isInUse = .FALSE.
    IF (isLast) THEN
      isNewStep = .TRUE.
      isNewCall = NTIME < 1 .OR. ITIMV >= NTIME
    END IF

  END SUBROUTINE endStep


  !> TRCSCL: factors used to rescale the volume tallies of every stratum.
  SUBROUTINE putScaling
    USE EIRMOD_COMUSR, ONLY: NATMI, NMOLI, NIONI, NPHOTI
    USE EIRMOD_COMSOU, ONLY: NSTRAI
    USE EIRMOD_COUTAU, ONLY: FASCL, FMSCL, FISCL, FPHSCL

    CHARACTER(LEN=*), PARAMETER :: about = 'factor by which the volume tallies of this species are rescaled'

    CALL ncPut(F_DIA, 'FASCL', 'stratum atom', RESHAPE(FASCL(0:NATMI,0:NSTRAI),[(NATMI+1)*(NSTRAI+1)]), about, '1')
    IF (NMOLI > 0) &
      CALL ncPut(F_DIA, 'FMSCL', 'stratum molecule', RESHAPE(FMSCL(0:NMOLI,0:NSTRAI),[(NMOLI+1)*(NSTRAI+1)]), about, '1')
    IF (NIONI > 0) &
      CALL ncPut(F_DIA, 'FISCL', 'stratum test_ion', RESHAPE(FISCL(0:NIONI,0:NSTRAI),[(NIONI+1)*(NSTRAI+1)]), about, '1')
    IF (NPHOTI > 0) &
      CALL ncPut(F_DIA, 'FPHSCL', 'stratum photon', RESHAPE(FPHSCL(0:NPHOTI,0:NSTRAI),[(NPHOTI+1)*(NSTRAI+1)]), about, '1')

  END SUBROUTINE putScaling


  !> .TRUE. if something is requested that belongs to the file.
  LOGICAL FUNCTION isRequested (iFile)
    INTEGER, INTENT(IN) :: iFile

    isRequested = .FALSE.
    SELECT CASE (iFile)
      CASE (F_SUM)
        isRequested = ANY(strReq)
      CASE (F_BAL)
        isRequested = ANY(strReq) .AND. (ncAsk%TRCBLA .OR. ncAsk%TRCBLM .OR. ncAsk%TRCBLI .OR. &
                      ncAsk%TRCBLPH .OR. ncAsk%TRCBLP .OR. ncAsk%TRCBLE)
      CASE (F_VOL)
        isRequested = ANY(volAsk < 0) .OR. (ANY(strReq) .AND. nVolReq > 0)
      CASE (F_SRF)
        isRequested = ANY(strReq) .AND. nSrfReq > 0
      CASE (F_SPC)
        isRequested = ANY(strReq) .AND. nSpcReq > 0
      CASE (F_TRJ)
        isRequested = ncAsk%TRCHST
      CASE (F_SET)
        isRequested = ncAsk%TRCGRD .OR. ncAsk%TRCSUR .OR. ncAsk%TRCREF .OR. ncAsk%TRCAMD .OR. &
                      ncAsk%TRCTAL .OR. ncAsk%TRCNAL .OR. ncAsk%TRCINT
      CASE (F_DIA)
        isRequested = ncAsk%TRCMOD .OR. ncAsk%TRCSIG .OR. ncAsk%TRCINT .OR. ncAsk%TRCLST .OR. &
                      ncAsk%TRCSOU .OR. ncAsk%TRCREC .OR. ncAsk%TRCTIM .OR. ncAsk%TRCCEN .OR. &
                      ncAsk%TRCRNF .OR. ncAsk%TRCHKTIM .OR. ncAsk%TRCSCL
    END SELECT

  END FUNCTION isRequested

#else

  !=============================================================================
  ! Program without netCDF: nothing is requested, nothing is done
  !=============================================================================

  SUBROUTINE EIRENE_NCOUT_BEGIN

  END SUBROUTINE EIRENE_NCOUT_BEGIN


  SUBROUTINE EIRENE_NCOUT_STRATUM (iStr)
    INTEGER, INTENT(IN) :: iStr

    IF (iStr < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_STRATUM


  SUBROUTINE EIRENE_NCOUT_BACKGROUND

  END SUBROUTINE EIRENE_NCOUT_BACKGROUND


  SUBROUTINE EIRENE_NCOUT_END (isLast)
    LOGICAL, INTENT(IN) :: isLast

    IF (isLast) RETURN

  END SUBROUTINE EIRENE_NCOUT_END


  SUBROUTINE EIRENE_NCOUT_ROW (iTab, val, text)
    INTEGER, INTENT(IN) :: iTab
    REAL(DP), INTENT(IN) :: val(:)
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: text

    IF (iTab < 0 .OR. SIZE(val) < 0 .OR. PRESENT(text)) RETURN

  END SUBROUTINE EIRENE_NCOUT_ROW


  SUBROUTINE EIRENE_NCOUT_ROWI (iTab, iVal, text)
    INTEGER, INTENT(IN) :: iTab
    INTEGER, INTENT(IN) :: iVal(:)
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: text

    IF (iTab < 0 .OR. SIZE(iVal) < 0 .OR. PRESENT(text)) RETURN

  END SUBROUTINE EIRENE_NCOUT_ROWI


  SUBROUTINE EIRENE_NCOUT_PHASE (name, seconds, iItem)
    CHARACTER(LEN=*), INTENT(IN) :: name
    REAL(DP), INTENT(IN) :: seconds
    INTEGER, INTENT(IN), OPTIONAL :: iItem

    IF (LEN(name) < 0 .OR. seconds < 0 .OR. PRESENT(iItem)) RETURN

  END SUBROUTINE EIRENE_NCOUT_PHASE


  SUBROUTINE EIRENE_NCOUT_FLAGS (iTab, name, isTrue)
    INTEGER, INTENT(IN) :: iTab
    CHARACTER(LEN=*), INTENT(IN) :: name
    LOGICAL, INTENT(IN) :: isTrue(:)

    IF (iTab < 0 .OR. LEN(name) < 0 .OR. SIZE(isTrue) < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_FLAGS


  SUBROUTINE EIRENE_NCOUT_PAIRS (iTab, name, iSurf, iFirst, val1, val2)
    INTEGER, INTENT(IN) :: iTab, iSurf, iFirst
    CHARACTER(LEN=*), INTENT(IN) :: name
    REAL(DP), INTENT(IN) :: val1(:), val2(:)

    IF (iTab < 0 .OR. iSurf < 0 .OR. iFirst < 0 .OR. LEN(name) < 0 .OR. SIZE(val1) < 0 .OR. SIZE(val2) < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_PAIRS


  SUBROUTINE EIRENE_NCOUT_SPUTTER (iProj, iSelf, iTarget, material, iAtom)
    INTEGER, INTENT(IN) :: iProj(:), iSelf(:), iTarget(:), iAtom(:)
    CHARACTER(LEN=*), INTENT(IN) :: material(:)

    IF (SIZE(iProj) < 0 .OR. SIZE(iSelf) < 0 .OR. SIZE(iTarget) < 0 .OR. SIZE(iAtom) < 0 .OR. SIZE(material) < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_SPUTTER


  SUBROUTINE EIRENE_NCOUT_TRACK (x, y, z, iEvent, yield, partner)
    REAL(DP), INTENT(IN) :: x, y, z
    INTEGER, INTENT(IN) :: iEvent
    REAL(DP), INTENT(IN), OPTIONAL :: yield
    INTEGER, INTENT(IN), OPTIONAL :: partner

    IF (x < 0 .OR. y < 0 .OR. z < 0 .OR. iEvent < 0 .OR. PRESENT(yield) .OR. PRESENT(partner)) RETURN

  END SUBROUTINE EIRENE_NCOUT_TRACK


  SUBROUTINE EIRENE_NCOUT_CHORD (iChord, iPoint)
    INTEGER, INTENT(IN) :: iChord, iPoint

    IF (iChord < 0 .OR. iPoint < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_CHORD


  SUBROUTINE EIRENE_NCOUT_CENSUS (fluxPhot, fluxAtom, fluxMol, fluxIon, errorFlux, nHist)
    REAL(DP), INTENT(IN) :: fluxPhot(0:,0:), fluxAtom(0:,0:), fluxMol(0:,0:), fluxIon(0:,0:)
    REAL(DP), INTENT(IN) :: errorFlux
    INTEGER, INTENT(IN) :: nHist

    IF (SIZE(fluxPhot) < 0 .OR. SIZE(fluxAtom) < 0 .OR. SIZE(fluxMol) < 0 .OR. SIZE(fluxIon) < 0 .OR. &
        errorFlux < 0 .OR. nHist < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_CENSUS


  SUBROUTINE EIRENE_NCOUT_LAST

  END SUBROUTINE EIRENE_NCOUT_LAST


  SUBROUTINE EIRENE_NCOUT_PARTTIME (timePhot, timeAtom, timeMol, timeIon)
    REAL(DP), INTENT(IN) :: timePhot(0:,0:), timeAtom(0:,0:), timeMol(0:,0:), timeIon(0:,0:)

    IF (SIZE(timePhot) < 0 .OR. SIZE(timeAtom) < 0 .OR. SIZE(timeMol) < 0 .OR. SIZE(timeIon) < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_PARTTIME


  SUBROUTINE EIRENE_NCOUT_INTEGRALS (iStr)
    INTEGER, INTENT(IN) :: iStr

    IF (iStr < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_INTEGRALS


  SUBROUTINE EIRENE_NCOUT_MATRIX (iTab, iStr, iStage, matrix, rhs)
    INTEGER, INTENT(IN) :: iTab, iStr, iStage
    REAL(DP), INTENT(IN) :: matrix(:,:), rhs(:)

    IF (iTab < 0 .OR. iStr < 0 .OR. iStage < 0 .OR. SIZE(matrix) < 0 .OR. SIZE(rhs) < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_MATRIX


  SUBROUTINE EIRENE_NCOUT_RECOMB (isUsed, brems)
    LOGICAL, INTENT(IN) :: isUsed(:)
    REAL(DP), INTENT(IN) :: brems(:)

    IF (SIZE(isUsed) < 0 .OR. SIZE(brems) < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_RECOMB


  SUBROUTINE EIRENE_NCOUT_STEPFUN (iStep, nPoint, flux, fluxKin, fluxSheath)
    INTEGER, INTENT(IN) :: iStep, nPoint
    REAL(DP), INTENT(IN) :: flux(:), fluxKin(:), fluxSheath(:)

    IF (iStep < 0 .OR. nPoint < 0 .OR. SIZE(flux) < 0 .OR. SIZE(fluxKin) < 0 .OR. SIZE(fluxSheath) < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_STEPFUN


  SUBROUTINE EIRENE_NCOUT_ADVICE

  END SUBROUTINE EIRENE_NCOUT_ADVICE


  SUBROUTINE EIRENE_NCOUT_TARGET (iTarg, nPoint, sheath, energyKin, energySheath)
    INTEGER, INTENT(IN) :: iTarg, nPoint
    REAL(DP), INTENT(IN) :: sheath(:), energyKin, energySheath

    IF (iTarg < 0 .OR. nPoint < 0 .OR. SIZE(sheath) < 0 .OR. energyKin < 0 .OR. energySheath < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_TARGET


  SUBROUTINE EIRENE_NCOUT_BACKAVE (iStage)
    INTEGER, INTENT(IN) :: iStage

    IF (iStage < 0) RETURN

  END SUBROUTINE EIRENE_NCOUT_BACKAVE

#endif

END MODULE EIRMOD_NETCDF_OUTPUT
