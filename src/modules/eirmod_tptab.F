!!! Pointer table of thread-private variables for the hot
!!! particle-tracking routines. Without native thread-local storage
!!! (gfortran on macOS) every access of a THREADPRIVATE variable is a
!!! library call. A hot routine instead looks up only tpTab (one call)
!!! and reaches the variables through its pointer components
!!! (ASSOCIATE): the routine body keeps the original names. With native
!!! thread-local storage the table changes nothing.
!!!
!!! Invariant: every component points to the current target of the
!!! variable of the same name of the same thread whenever a routine that
!!! uses the table runs. Ensured by refreshing the table
!!! - in every thread at the start of every stratum, before the particle
!!!   loop (EIRENE_TPTAB_SET, EIRENE_MCARLO);
!!! - at the end of EIRENE_SWITCH_PARTINFO, which re-points the generic
!!!   tally and cross-section pointers (EIRENE_TPTAB_SWITCH: those
!!!   entries);
!!! - at the start of the routines that call a hot routine outside the
!!!   particle loop (EIRENE_LININT, EIRENE_IF3COP, EIRENE_SAVE_TALLIES).
!!! A routine that re-points, allocates or deallocates one of these
!!! variables inside the particle loop, or a new caller of a hot
!!! routine, must refresh the table afterwards.
!!!
!!! Maintenance (by hand): a thread-private variable used by a routine
!!! of the table gets a pointer component of the same name in
!!! ei_tptab_t, a line in EIRENE_TPTAB_SET (and in EIRENE_TPTAB_SWITCH
!!! if EIRENE_SWITCH_PARTINFO re-points it) and an entry in the
!!! ASSOCIATE of the routine. The table is used by the 23 routines
!!! EIRENE_COLLIDE, EIRENE_STDCOL, EIRENE_ESCAPE, EIRENE_FOLNEUT,
!!! EIRENE_FPATH, EIRENE_FGAUSS, EIRENE_TIME_TO_STANDARD_SURFACE,
!!! EIRENE_VELOCX, EIRENE_VELOEL, EIRENE_GAUMEH, EIRENE_UPDATE,
!!! EIRENE_UPDATE_SURFACE, EIRENE_UPTBGK, EIRENE_UPTUSR (user_iter),
!!! EIRENE_TIMER, EIRENE_TIMER_TRIANGLE_MESH, EIRENE_TIMEA1,
!!! EIRENE_TIMET, EIRENE_TIMET_CYLINDER_GEOMETRY,
!!! EIRENE_TIMET_TOR_APPROX and, in the SOLPS_WG interface,
!!! EIRENE_UPTCOP, EIRENE_SAVE_TALLIES, EIRENE_IF3COP.
!!!
!!! Saved data of this module (coding_rules.md): tpTab (THREADPRIVATE,
!!! the table of the thread) and the dummy targets below (shared, never
!!! referenced: targets of the components whose variable is not
!!! associated or not allocated).
      MODULE EIRMOD_TPTAB
      USE EIRMOD_PRECISION, ONLY: DP
      IMPLICIT NONE
      PRIVATE
      PUBLIC :: tpTab, EIRENE_TPTAB_SET, EIRENE_TPTAB_SWITCH
      TYPE :: ei_tptab_t
        INTEGER, POINTER :: ITYP => NULL()
        REAL(DP), POINTER :: WEIGHT => NULL()
        REAL(DP), POINTER :: VEL => NULL()
        INTEGER, POINTER :: NPBGKX => NULL()
        INTEGER, POINTER :: IUPDTE => NULL()
        INTEGER, POINTER :: NCOU => NULL()
        REAL(DP), POINTER :: CLPD(:) => NULL()
        REAL(DP), POINTER :: E0 => NULL()
        REAL(DP), POINTER :: CNDYNX => NULL()
        INTEGER, POINTER :: NUPC(:) => NULL()
        INTEGER, POINTER :: NRCELL => NULL()
        INTEGER, POINTER :: NBLCKA => NULL()
        INTEGER, POINTER :: IMETCL(:) => NULL()
        LOGICAL, POINTER :: LEDENX => NULL()
        LOGICAL, POINTER :: LVXDENX => NULL()
        LOGICAL, POINTER :: LVYDENX => NULL()
        LOGICAL, POINTER :: LVZDENX => NULL()
        LOGICAL, POINTER :: LPDENX => NULL()
        REAL(DP), POINTER :: PDENX(:) => NULL()
        LOGICAL, POINTER :: LMETSP(:) => NULL()
        INTEGER, POINTER :: NMETOFF => NULL()
        INTEGER, POINTER :: IXSPZ => NULL()
        REAL(DP), POINTER :: VXDENX(:) => NULL()
        REAL(DP), POINTER :: VELX => NULL()
        REAL(DP), POINTER :: VYDENX(:) => NULL()
        REAL(DP), POINTER :: VELY => NULL()
        REAL(DP), POINTER :: VZDENX(:) => NULL()
        REAL(DP), POINTER :: VELZ => NULL()
        REAL(DP), POINTER :: SIGTOT => NULL()
        REAL(DP), POINTER :: SIGBGK => NULL()
        LOGICAL, POINTER :: LPXX => NULL()
        LOGICAL, POINTER :: LSCX => NULL()
        INTEGER, POINTER :: NDXX => NULL()
        INTEGER, POINTER :: NDXXA => NULL()
        LOGICAL, POINTER :: LEXX => NULL()
        REAL(DP), POINTER :: EXX(:) => NULL()
        INTEGER, POINTER :: LGXCX(:,:) => NULL()
        INTEGER, POINTER :: LGXEL(:,:) => NULL()
        INTEGER, POINTER :: LGXEI(:) => NULL()
        INTEGER, POINTER :: LGXPI(:,:) => NULL()
        LOGICAL, POINTER :: LMXPL_VEC => NULL()
        INTEGER, POINTER :: NCLMT => NULL()
        INTEGER, POINTER :: ICLMT(:) => NULL()
        REAL(DP), POINTER :: EDENX(:) => NULL()
        REAL(DP), POINTER :: XSTOR(:,:) => NULL()
        REAL(DP), POINTER :: XSTORV(:) => NULL()
        INTEGER, POINTER :: NXPII => NULL()
        INTEGER, POINTER :: IPLS => NULL()
        INTEGER, POINTER :: ISTRA => NULL()
        REAL(DP), POINTER :: SIGVPI(:) => NULL()
        LOGICAL, POINTER :: LEXEL => NULL()
        REAL(DP), POINTER :: EXEL(:) => NULL()
        REAL(DP), POINTER :: ESIGPI(:,:) => NULL()
        LOGICAL, POINTER :: LRXEL => NULL()
        REAL(DP), POINTER :: RXEL(:,:) => NULL()
        LOGICAL, POINTER :: LEX => NULL()
        LOGICAL, POINTER :: LPXPL => NULL()
        INTEGER, POINTER :: NTS_PXPLA => NULL()
        LOGICAL, POINTER :: LPXEL => NULL()
        LOGICAL, POINTER :: LPXAT => NULL()
        INTEGER, POINTER :: NTS_PXATA => NULL()
        LOGICAL, POINTER :: LPXML => NULL()
        INTEGER, POINTER :: NTS_PXMLA => NULL()
        LOGICAL, POINTER :: LPXIO => NULL()
        INTEGER, POINTER :: NTS_PXIOA => NULL()
        LOGICAL, POINTER :: LEXAT => NULL()
        REAL(DP), POINTER :: EXAT(:) => NULL()
        LOGICAL, POINTER :: LEXML => NULL()
        REAL(DP), POINTER :: EXML(:) => NULL()
        LOGICAL, POINTER :: LEXIO => NULL()
        REAL(DP), POINTER :: EXIO(:) => NULL()
        LOGICAL, POINTER :: LEXPL => NULL()
        REAL(DP), POINTER :: EXPL(:,:) => NULL()
        REAL(DP), POINTER :: X0 => NULL()
        REAL(DP), POINTER :: Y0 => NULL()
        REAL(DP), POINTER :: Z0 => NULL()
        INTEGER, POINTER :: NXEII => NULL()
        REAL(DP), POINTER :: RMASSX => NULL()
        REAL(DP), POINTER :: SIGVEI(:) => NULL()
        REAL(DP), POINTER :: MXPL_VEC(:,:) => NULL()
        INTEGER, POINTER :: NXELI => NULL()
        REAL(DP), POINTER :: SIGVEL(:) => NULL()
        REAL(DP), POINTER :: ESIGEI(:,:) => NULL()
        INTEGER, POINTER :: NXCXI => NULL()
        REAL(DP), POINTER :: SIGVCX(:) => NULL()
        REAL(DP), POINTER :: ESIGCX(:,:) => NULL()
        REAL(DP), POINTER :: PXEL(:) => NULL()
        REAL(DP), POINTER :: ESIGEL(:,:) => NULL()
        REAL(DP), POINTER :: SIGEIT => NULL()
        REAL(DP), POINTER :: SIGPIT => NULL()
        REAL(DP), POINTER :: SIGCXT => NULL()
        REAL(DP), POINTER :: SIGELT => NULL()
        REAL(DP), POINTER :: ZMFPI => NULL()
        INTEGER, POINTER :: IUNOUT => NULL()
        INTEGER, POINTER :: IC_ION => NULL()
        INTEGER, POINTER :: IC_NEUT => NULL()
        REAL(DP), POINTER :: XGENER => NULL()
        LOGICAL, POINTER :: LGPART => NULL()
        REAL(DP), POINTER :: WMINC => NULL()
        INTEGER, POINTER :: IFPATH => NULL()
        REAL(DP), POINTER :: ZDT1 => NULL()
        INTEGER, POINTER :: IPHOT => NULL()
        LOGICAL, POINTER :: NLTRC => NULL()
        LOGICAL, POINTER :: NLSRFX => NULL()
        LOGICAL, POINTER :: NLSRFY => NULL()
        LOGICAL, POINTER :: NLSRFZ => NULL()
        REAL(DP), POINTER :: CRTXG => NULL()
        REAL(DP), POINTER :: CRTYG => NULL()
        REAL(DP), POINTER :: CRTZG => NULL()
        REAL(DP), POINTER :: SCOS_SAVE => NULL()
        REAL(DP), POINTER :: SCOS => NULL()
        REAL(DP), POINTER :: ZT => NULL()
        REAL(DP), POINTER :: TL => NULL()
        INTEGER, POINTER :: IPOLG => NULL()
        INTEGER, POINTER :: IPOLGN => NULL()
        LOGICAL, POINTER :: NLSRFA => NULL()
        INTEGER, POINTER :: ITCELL => NULL()
        INTEGER, POINTER :: IPCELL => NULL()
        INTEGER, POINTER :: MRSURF => NULL()
        INTEGER, POINTER :: NTCELL => NULL()
        INTEGER, POINTER :: NPCELL => NULL()
        INTEGER, POINTER :: MSURFG => NULL()
        INTEGER, POINTER :: IATM => NULL()
        INTEGER, POINTER :: MPSURF => NULL()
        INTEGER, POINTER :: IRCELL => NULL()
        LOGICAL, POINTER :: NLTRJ => NULL()
        INTEGER, POINTER :: ICOL => NULL()
        REAL(DP), POINTER :: X01 => NULL()
        REAL(DP), POINTER :: X00 => NULL()
        REAL(DP), POINTER :: Y00 => NULL()
        REAL(DP), POINTER :: Z00 => NULL()
        REAL(DP), POINTER :: Z01 => NULL()
        INTEGER, POINTER :: NJUMP => NULL()
        INTEGER, POINTER :: NIMINT => NULL()
        REAL(DP), POINTER :: TT => NULL()
        REAL(DP), POINTER :: TS => NULL()
        REAL(DP), POINTER :: TF => NULL()
        INTEGER, POINTER :: NCOUNT(:) => NULL()
        INTEGER, POINTER :: NCOUNP(:) => NULL()
        INTEGER, POINTER :: ISRFCL => NULL()
        INTEGER, POINTER :: NCELL => NULL()
        LOGICAL, POINTER :: LGTIME => NULL()
        INTEGER, POINTER :: IIMINT(:) => NULL()
        REAL(DP), POINTER :: TIMINT(:) => NULL()
        REAL(DP), POINTER :: TIME => NULL()
        INTEGER, POINTER :: ITRJ => NULL()
        INTEGER, POINTER :: MTSURF => NULL()
        INTEGER, POINTER :: NINCX => NULL()
        INTEGER, POINTER :: NACELL => NULL()
        INTEGER, POINTER :: NLEVEL => NULL()
        INTEGER, POINTER :: MAXLEV => NULL()
        REAL(DP), POINTER :: WMINL => NULL()
        INTEGER, POINTER :: MSURF => NULL()
        INTEGER, POINTER :: IPERID => NULL()
        INTEGER, POINTER :: MASURF => NULL()
        INTEGER, POINTER :: NBLOCK => NULL()
        INTEGER, POINTER :: ITIME => NULL()
        REAL(DP), POINTER :: PHI => NULL()
        INTEGER, POINTER :: NPANU => NULL()
        INTEGER, POINTER :: EIRENE_ITHREAD => NULL()
        INTEGER, POINTER :: IMOL => NULL()
        INTEGER, POINTER :: IION => NULL()
        INTEGER, POINTER :: ISPZ => NULL()
        INTEGER, POINTER :: NINCZ => NULL()
        INTEGER, POINTER :: NINCY => NULL()
        LOGICAL, POINTER :: LGLAST => NULL()
        REAL(DP), POINTER :: ADDV(:,:) => NULL()
        REAL(DP), POINTER :: BGKV(:,:) => NULL()
        INTEGER, POINTER :: NTIM(:) => NULL()
        INTEGER, POINTER :: NCOUP => NULL()
        REAL(DP), POINTER :: ALPD(:) => NULL()
        INTEGER, POINTER :: LUPC(:) => NULL()
        INTEGER, POINTER :: MUPC(:) => NULL()
        INTEGER, POINTER :: JUPC(:) => NULL()
        INTEGER, POINTER :: NCOUT => NULL()
        REAL(DP), POINTER :: BLPD(:) => NULL()
        INTEGER, POINTER :: KUPC(:) => NULL()
        INTEGER, POINTER :: NNTCLL => NULL()
        INTEGER, POINTER :: NGENX => NULL()
        REAL(DP), POINTER :: WMINV => NULL()
        INTEGER, POINTER :: NXCXIM => NULL()
        REAL(DP), POINTER :: RPST(:) => NULL()
        REAL(DP), POINTER :: RSPLST(:,:) => NULL()
        INTEGER, POINTER :: IPST(:) => NULL()
        INTEGER, POINTER :: ISPLST(:,:) => NULL()
        INTEGER, POINTER :: NXPIIM => NULL()
        INTEGER, POINTER :: NXELIM => NULL()
        REAL(DP), POINTER :: CVRSSX => NULL()
        REAL(DP), POINTER :: COPV(:,:) => NULL()
        LOGICAL, POINTER :: LCART => NULL()
        REAL(DP), POINTER :: VLXPAR => NULL()
        REAL(DP), POINTER :: VLYPAR => NULL()
        REAL(DP), POINTER :: VLZPAR => NULL()
        REAL(DP), POINTER :: VELPAR => NULL()
        INTEGER, POINTER :: IFLREL(:) => NULL()
        INTEGER, POINTER :: NEMEAN(:) => NULL()
        REAL(DP), POINTER :: XEMEAN(:) => NULL()
        REAL(DP), POINTER :: SGEVMX(:) => NULL()
        INTEGER, POINTER :: INIV2 => NULL()
        REAL(DP), POINTER :: FG1(:) => NULL()
        REAL(DP), POINTER :: FG2(:) => NULL()
        REAL(DP), POINTER :: FG3(:) => NULL()
        INTEGER, POINTER :: IFLRCX(:) => NULL()
        INTEGER, POINTER :: NCMEAN(:) => NULL()
        REAL(DP), POINTER :: XCMEAN(:) => NULL()
        REAL(DP), POINTER :: SGCVMX(:) => NULL()
        REAL(DP), POINTER :: SPUMP(:,:) => NULL()
        LOGICAL, POINTER :: COLFLAG => NULL()
        REAL(DP), POINTER :: CRTX => NULL()
        REAL(DP), POINTER :: CRTY => NULL()
        REAL(DP), POINTER :: CRTZ => NULL()
        INTEGER, POINTER :: IMETWL(:) => NULL()
        INTEGER, POINTER :: NWLMT => NULL()
        INTEGER, POINTER :: IWLMT(:) => NULL()
        REAL(DP), POINTER :: WGHTSP => NULL()
        REAL(DP), POINTER :: WGHTSC => NULL()
        REAL(DP), POINTER :: WMINS => NULL()
        REAL(DP), POINTER :: ERFPHPHT(:,:) => NULL()
        REAL(DP), POINTER :: ERFAAT(:,:) => NULL()
        REAL(DP), POINTER :: ERFMML(:,:) => NULL()
        REAL(DP), POINTER :: ERFIIO(:,:) => NULL()
        INTEGER, POINTER :: INIV4 => NULL()
        REAL(DP), POINTER :: FC1(:) => NULL()
        REAL(DP), POINTER :: FC2(:) => NULL()
        REAL(DP), POINTER :: FC3(:) => NULL()
        REAL(DP), POINTER :: EOTPHT(:,:) => NULL()
        REAL(DP), POINTER :: POTPHT(:,:) => NULL()
        REAL(DP), POINTER :: EOTPL(:,:) => NULL()
        REAL(DP), POINTER :: POTPL(:,:) => NULL()
        REAL(DP), POINTER :: PRFPIO(:,:) => NULL()
        REAL(DP), POINTER :: ERFPIO(:,:) => NULL()
        REAL(DP), POINTER :: EOTIO(:,:) => NULL()
        REAL(DP), POINTER :: POTIO(:,:) => NULL()
        REAL(DP), POINTER :: EOTAT(:,:) => NULL()
        REAL(DP), POINTER :: POTAT(:,:) => NULL()
        REAL(DP), POINTER :: PRFPAT(:,:) => NULL()
        REAL(DP), POINTER :: ERFPAT(:,:) => NULL()
        REAL(DP), POINTER :: PRFPML(:,:) => NULL()
        REAL(DP), POINTER :: ERFPML(:,:) => NULL()
        REAL(DP), POINTER :: EOTML(:,:) => NULL()
        REAL(DP), POINTER :: POTML(:,:) => NULL()
        REAL(DP), POINTER :: ERFAML(:,:) => NULL()
        REAL(DP), POINTER :: ERFMAT(:,:) => NULL()
        REAL(DP), POINTER :: ERFIAT(:,:) => NULL()
        REAL(DP), POINTER :: ERFAIO(:,:) => NULL()
        REAL(DP), POINTER :: ERFIML(:,:) => NULL()
        REAL(DP), POINTER :: ERFMIO(:,:) => NULL()
        REAL(DP), POINTER :: EAPL(:,:) => NULL()
        REAL(DP), POINTER :: EMPL(:,:) => NULL()
        REAL(DP), POINTER :: EIPL(:,:) => NULL()
        REAL(DP), POINTER :: MAPL_VEC(:,:) => NULL()
        REAL(DP), POINTER :: MMPL_VEC(:,:) => NULL()
        REAL(DP), POINTER :: MIPL_VEC(:,:) => NULL()
        REAL(DP), POINTER :: MPHPL_VEC(:,:) => NULL()
        REAL(DP), POINTER :: EAEL(:) => NULL()
        REAL(DP), POINTER :: EMEL(:) => NULL()
        REAL(DP), POINTER :: EIEL(:) => NULL()
        REAL(DP), POINTER :: PDENA(:,:) => NULL()
        REAL(DP), POINTER :: EDENA(:,:) => NULL()
        REAL(DP), POINTER :: PDENM(:,:) => NULL()
        REAL(DP), POINTER :: PDENI(:,:) => NULL()
        REAL(DP), POINTER :: PAEL(:) => NULL()
        REAL(DP), POINTER :: PMEL(:) => NULL()
        REAL(DP), POINTER :: PIEL(:) => NULL()
        REAL(DP), POINTER :: PIAT(:,:) => NULL()
        REAL(DP), POINTER :: PAAT(:,:) => NULL()
        REAL(DP), POINTER :: PMAT(:,:) => NULL()
        REAL(DP), POINTER :: PIML(:,:) => NULL()
        REAL(DP), POINTER :: PAML(:,:) => NULL()
        REAL(DP), POINTER :: PMML(:,:) => NULL()
        REAL(DP), POINTER :: PIIO(:,:) => NULL()
        REAL(DP), POINTER :: PAIO(:,:) => NULL()
        REAL(DP), POINTER :: PMIO(:,:) => NULL()
        REAL(DP), POINTER :: PGENA(:,:) => NULL()
        REAL(DP), POINTER :: VGENA(:,:) => NULL()
        REAL(DP), POINTER :: EGENA(:,:) => NULL()
        REAL(DP), POINTER :: EDENI(:,:) => NULL()
        REAL(DP), POINTER :: EDENM(:,:) => NULL()
      END TYPE ei_tptab_t
      TYPE(ei_tptab_t), SAVE :: tpTab
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP THREADPRIVATE(tpTab)
#endif
!  Targets for the entries whose variable is not associated or not
!  allocated (an ASSOCIATE selector must not be a null pointer). The hot
!  routines do not reference such a variable, so these are never used.
      INTEGER, TARGET, SAVE :: dummyInt0
      INTEGER, TARGET, SAVE :: dummyInt1(0)
      INTEGER, TARGET, SAVE :: dummyInt2(0,0)
      LOGICAL, TARGET, SAVE :: dummyLog0
      LOGICAL, TARGET, SAVE :: dummyLog1(0)
      REAL(DP), TARGET, SAVE :: dummyReal0
      REAL(DP), TARGET, SAVE :: dummyReal1(0)
      REAL(DP), TARGET, SAVE :: dummyReal2(0,0)

      CONTAINS

!!! All entries: every thread, at the start of every stratum.
      SUBROUTINE EIRENE_TPTAB_SET
      USE EIRMOD_CESTIM, ONLY: LEDENX, LVXDENX, LVYDENX, LVZDENX,
     .  LPDENX, PDENX, VXDENX, VYDENX, VZDENX, LPXX, LSCX, NDXX, NDXXA,
     .  LEXX, EXX, LMXPL_VEC, EDENX, LEXEL, EXEL, LRXEL, RXEL, LEX,
     .  LPXPL, NTS_PXPLA, LPXEL, LPXAT, NTS_PXATA, LPXML, NTS_PXMLA,
     .  LPXIO, NTS_PXIOA, LEXAT, EXAT, LEXML, EXML, LEXIO, EXIO, LEXPL,
     .  EXPL, MXPL_VEC, PXEL, ADDV, BGKV, COPV, SPUMP, ERFPHPHT,
     .  ERFAAT, ERFMML, ERFIIO, EOTPHT, POTPHT, EOTPL, POTPL, PRFPIO,
     .  ERFPIO, EOTIO, POTIO, EOTAT, POTAT, PRFPAT, ERFPAT, PRFPML,
     .  ERFPML, EOTML, POTML, ERFAML, ERFMAT, ERFIAT, ERFAIO, ERFIML,
     .  ERFMIO, EAPL, EMPL, EIPL, MAPL_VEC, MMPL_VEC, MIPL_VEC,
     .  MPHPL_VEC, EAEL, EMEL, EIEL, PDENA, EDENA, PDENM, PDENI, PAEL,
     .  PMEL, PIEL, PIAT, PAAT, PMAT, PIML, PAML, PMML, PIIO, PAIO,
     .  PMIO, PGENA, VGENA, EGENA, EDENI, EDENM
      USE EIRMOD_CFPLK, ONLY: LCART, VLXPAR, VLYPAR, VLZPAR, VELPAR,
     .  COLFLAG
      USE EIRMOD_CLAST, ONLY: IFLREL, NEMEAN, XEMEAN, SGEVMX, IFLRCX,
     .  NCMEAN, XCMEAN, SGCVMX
      USE EIRMOD_COMPRT, ONLY: ITYP, WEIGHT, VEL, IUPDTE, E0, NRCELL,
     .  NBLCKA, NMETOFF, IXSPZ, VELX, VELY, VELZ, IPLS, ISTRA, X0, Y0,
     .  Z0, IUNOUT, IC_ION, IC_NEUT, XGENER, LGPART, IFPATH, ZDT1,
     .  IPHOT, NLTRC, NLSRFX, NLSRFY, NLSRFZ, CRTXG, CRTYG, CRTZG,
     .  SCOS_SAVE, SCOS, ZT, TL, IPOLG, IPOLGN, NLSRFA, MRSURF, NTCELL,
     .  NPCELL, MSURFG, IATM, MPSURF, NLTRJ, ICOL, NJUMP, NIMINT, TT,
     .  TS, TF, NCELL, LGTIME, IIMINT, TIMINT, TIME, ITRJ, MTSURF,
     .  NINCX, NACELL, MSURF, IPERID, MASURF, NBLOCK, ITIME, PHI,
     .  NPANU, IMOL, IION, ISPZ, NINCZ, NINCY, LGLAST, NTIM, RPST,
     .  IPST, CRTX, CRTY, CRTZ, WGHTSP, WGHTSC
      USE EIRMOD_COMSPL, ONLY: WMINC, NLEVEL, MAXLEV, WMINL, WMINV,
     .  RSPLST, ISPLST, WMINS
      USE EIRMOD_COMUSR, ONLY: RMASSX, NGENX
      USE EIRMOD_COMXS, ONLY: NPBGKX, SIGTOT, SIGBGK, LGXCX, LGXEL,
     .  LGXEI, LGXPI, XSTOR, XSTORV, NXPII, SIGVPI, ESIGPI, NXEII,
     .  SIGVEI, NXELI, SIGVEL, ESIGEI, NXCXI, SIGVCX, ESIGCX, ESIGEL,
     .  SIGEIT, SIGPIT, SIGCXT, SIGELT, ZMFPI, NXCXIM, NXPIIM, NXELIM
      USE EIRMOD_CRAND, ONLY: INIV2, FG1, FG2, FG3, INIV4, FC1, FC2,
     .  FC3
      USE EIRMOD_CSDVI, ONLY: IMETCL, LMETSP, NCLMT, ICLMT, IMETWL,
     .  NWLMT, IWLMT
      USE EIRMOD_CUPD, ONLY: NCOU, CLPD, NUPC, ITCELL, IPCELL, IRCELL,
     .  X01, X00, Y00, Z00, Z01, NCOUNT, NCOUNP, ISRFCL, NCOUP, ALPD,
     .  LUPC, MUPC, JUPC, NCOUT, BLPD, KUPC, NNTCLL
      USE EIRMOD_CZT1, ONLY: CNDYNX, CVRSSX
      USE EIRMOD_OPENMP, ONLY: EIRENE_ITHREAD
      IMPLICIT NONE
      tpTab%ITYP => ITYP
      tpTab%WEIGHT => dummyReal0
      IF (ASSOCIATED(WEIGHT)) tpTab%WEIGHT => WEIGHT
      tpTab%VEL => dummyReal0
      IF (ASSOCIATED(VEL)) tpTab%VEL => VEL
      tpTab%NPBGKX => dummyInt0
      IF (ASSOCIATED(NPBGKX)) tpTab%NPBGKX => NPBGKX
      tpTab%IUPDTE => dummyInt0
      IF (ASSOCIATED(IUPDTE)) tpTab%IUPDTE => IUPDTE
      tpTab%NCOU => NCOU
      tpTab%CLPD => dummyReal1
      IF (ALLOCATED(CLPD)) tpTab%CLPD => CLPD
      tpTab%E0 => dummyReal0
      IF (ASSOCIATED(E0)) tpTab%E0 => E0
      tpTab%CNDYNX => dummyReal0
      IF (ASSOCIATED(CNDYNX)) tpTab%CNDYNX => CNDYNX
      tpTab%NUPC => dummyInt1
      IF (ALLOCATED(NUPC)) tpTab%NUPC => NUPC
      tpTab%NRCELL => NRCELL
      tpTab%NBLCKA => NBLCKA
      tpTab%IMETCL => dummyInt1
      IF (ASSOCIATED(IMETCL)) tpTab%IMETCL => IMETCL
      tpTab%LEDENX => dummyLog0
      IF (ASSOCIATED(LEDENX)) tpTab%LEDENX => LEDENX
      tpTab%LVXDENX => dummyLog0
      IF (ASSOCIATED(LVXDENX)) tpTab%LVXDENX => LVXDENX
      tpTab%LVYDENX => dummyLog0
      IF (ASSOCIATED(LVYDENX)) tpTab%LVYDENX => LVYDENX
      tpTab%LVZDENX => dummyLog0
      IF (ASSOCIATED(LVZDENX)) tpTab%LVZDENX => LVZDENX
      tpTab%LPDENX => dummyLog0
      IF (ASSOCIATED(LPDENX)) tpTab%LPDENX => LPDENX
      tpTab%PDENX => dummyReal1
      IF (ASSOCIATED(PDENX)) tpTab%PDENX => PDENX
      tpTab%LMETSP => dummyLog1
      IF (ALLOCATED(LMETSP)) tpTab%LMETSP => LMETSP
      tpTab%NMETOFF => NMETOFF
      tpTab%IXSPZ => IXSPZ
      tpTab%VXDENX => dummyReal1
      IF (ASSOCIATED(VXDENX)) tpTab%VXDENX => VXDENX
      tpTab%VELX => dummyReal0
      IF (ASSOCIATED(VELX)) tpTab%VELX => VELX
      tpTab%VYDENX => dummyReal1
      IF (ASSOCIATED(VYDENX)) tpTab%VYDENX => VYDENX
      tpTab%VELY => dummyReal0
      IF (ASSOCIATED(VELY)) tpTab%VELY => VELY
      tpTab%VZDENX => dummyReal1
      IF (ASSOCIATED(VZDENX)) tpTab%VZDENX => VZDENX
      tpTab%VELZ => dummyReal0
      IF (ASSOCIATED(VELZ)) tpTab%VELZ => VELZ
      tpTab%SIGTOT => dummyReal0
      IF (ASSOCIATED(SIGTOT)) tpTab%SIGTOT => SIGTOT
      tpTab%SIGBGK => dummyReal0
      IF (ASSOCIATED(SIGBGK)) tpTab%SIGBGK => SIGBGK
      tpTab%LPXX => dummyLog0
      IF (ASSOCIATED(LPXX)) tpTab%LPXX => LPXX
      tpTab%LSCX => dummyLog0
      IF (ASSOCIATED(LSCX)) tpTab%LSCX => LSCX
      tpTab%NDXX => NDXX
      tpTab%NDXXA => NDXXA
      tpTab%LEXX => dummyLog0
      IF (ASSOCIATED(LEXX)) tpTab%LEXX => LEXX
      tpTab%EXX => dummyReal1
      IF (ASSOCIATED(EXX)) tpTab%EXX => EXX
      tpTab%LGXCX => dummyInt2
      IF (ALLOCATED(LGXCX)) tpTab%LGXCX => LGXCX
      tpTab%LGXEL => dummyInt2
      IF (ALLOCATED(LGXEL)) tpTab%LGXEL => LGXEL
      tpTab%LGXEI => dummyInt1
      IF (ALLOCATED(LGXEI)) tpTab%LGXEI => LGXEI
      tpTab%LGXPI => dummyInt2
      IF (ALLOCATED(LGXPI)) tpTab%LGXPI => LGXPI
      tpTab%LMXPL_VEC => dummyLog0
      IF (ASSOCIATED(LMXPL_VEC)) tpTab%LMXPL_VEC => LMXPL_VEC
      tpTab%NCLMT => dummyInt0
      IF (ASSOCIATED(NCLMT)) tpTab%NCLMT => NCLMT
      tpTab%ICLMT => dummyInt1
      IF (ASSOCIATED(ICLMT)) tpTab%ICLMT => ICLMT
      tpTab%EDENX => dummyReal1
      IF (ASSOCIATED(EDENX)) tpTab%EDENX => EDENX
      tpTab%XSTOR => dummyReal2
      IF (ALLOCATED(XSTOR)) tpTab%XSTOR => XSTOR
      tpTab%XSTORV => dummyReal1
      IF (ALLOCATED(XSTORV)) tpTab%XSTORV => XSTORV
      tpTab%NXPII => dummyInt0
      IF (ASSOCIATED(NXPII)) tpTab%NXPII => NXPII
      tpTab%IPLS => IPLS
      tpTab%ISTRA => dummyInt0
      IF (ASSOCIATED(ISTRA)) tpTab%ISTRA => ISTRA
      tpTab%SIGVPI => dummyReal1
      IF (ASSOCIATED(SIGVPI)) tpTab%SIGVPI => SIGVPI
      tpTab%LEXEL => dummyLog0
      IF (ASSOCIATED(LEXEL)) tpTab%LEXEL => LEXEL
      tpTab%EXEL => dummyReal1
      IF (ASSOCIATED(EXEL)) tpTab%EXEL => EXEL
      tpTab%ESIGPI => dummyReal2
      IF (ASSOCIATED(ESIGPI)) tpTab%ESIGPI => ESIGPI
      tpTab%LRXEL => dummyLog0
      IF (ASSOCIATED(LRXEL)) tpTab%LRXEL => LRXEL
      tpTab%RXEL => dummyReal2
      IF (ASSOCIATED(RXEL)) tpTab%RXEL => RXEL
      tpTab%LEX => dummyLog0
      IF (ASSOCIATED(LEX)) tpTab%LEX => LEX
      tpTab%LPXPL => dummyLog0
      IF (ASSOCIATED(LPXPL)) tpTab%LPXPL => LPXPL
      tpTab%NTS_PXPLA => NTS_PXPLA
      tpTab%LPXEL => dummyLog0
      IF (ASSOCIATED(LPXEL)) tpTab%LPXEL => LPXEL
      tpTab%LPXAT => dummyLog0
      IF (ASSOCIATED(LPXAT)) tpTab%LPXAT => LPXAT
      tpTab%NTS_PXATA => NTS_PXATA
      tpTab%LPXML => dummyLog0
      IF (ASSOCIATED(LPXML)) tpTab%LPXML => LPXML
      tpTab%NTS_PXMLA => NTS_PXMLA
      tpTab%LPXIO => dummyLog0
      IF (ASSOCIATED(LPXIO)) tpTab%LPXIO => LPXIO
      tpTab%NTS_PXIOA => NTS_PXIOA
      tpTab%LEXAT => dummyLog0
      IF (ASSOCIATED(LEXAT)) tpTab%LEXAT => LEXAT
      tpTab%EXAT => dummyReal1
      IF (ASSOCIATED(EXAT)) tpTab%EXAT => EXAT
      tpTab%LEXML => dummyLog0
      IF (ASSOCIATED(LEXML)) tpTab%LEXML => LEXML
      tpTab%EXML => dummyReal1
      IF (ASSOCIATED(EXML)) tpTab%EXML => EXML
      tpTab%LEXIO => dummyLog0
      IF (ASSOCIATED(LEXIO)) tpTab%LEXIO => LEXIO
      tpTab%EXIO => dummyReal1
      IF (ASSOCIATED(EXIO)) tpTab%EXIO => EXIO
      tpTab%LEXPL => dummyLog0
      IF (ASSOCIATED(LEXPL)) tpTab%LEXPL => LEXPL
      tpTab%EXPL => dummyReal2
      IF (ASSOCIATED(EXPL)) tpTab%EXPL => EXPL
      tpTab%X0 => dummyReal0
      IF (ASSOCIATED(X0)) tpTab%X0 => X0
      tpTab%Y0 => dummyReal0
      IF (ASSOCIATED(Y0)) tpTab%Y0 => Y0
      tpTab%Z0 => dummyReal0
      IF (ASSOCIATED(Z0)) tpTab%Z0 => Z0
      tpTab%NXEII => dummyInt0
      IF (ASSOCIATED(NXEII)) tpTab%NXEII => NXEII
      tpTab%RMASSX => dummyReal0
      IF (ASSOCIATED(RMASSX)) tpTab%RMASSX => RMASSX
      tpTab%SIGVEI => dummyReal1
      IF (ASSOCIATED(SIGVEI)) tpTab%SIGVEI => SIGVEI
      tpTab%MXPL_VEC => dummyReal2
      IF (ASSOCIATED(MXPL_VEC)) tpTab%MXPL_VEC => MXPL_VEC
      tpTab%NXELI => dummyInt0
      IF (ASSOCIATED(NXELI)) tpTab%NXELI => NXELI
      tpTab%SIGVEL => dummyReal1
      IF (ASSOCIATED(SIGVEL)) tpTab%SIGVEL => SIGVEL
      tpTab%ESIGEI => dummyReal2
      IF (ASSOCIATED(ESIGEI)) tpTab%ESIGEI => ESIGEI
      tpTab%NXCXI => dummyInt0
      IF (ASSOCIATED(NXCXI)) tpTab%NXCXI => NXCXI
      tpTab%SIGVCX => dummyReal1
      IF (ASSOCIATED(SIGVCX)) tpTab%SIGVCX => SIGVCX
      tpTab%ESIGCX => dummyReal2
      IF (ASSOCIATED(ESIGCX)) tpTab%ESIGCX => ESIGCX
      tpTab%PXEL => dummyReal1
      IF (ASSOCIATED(PXEL)) tpTab%PXEL => PXEL
      tpTab%ESIGEL => dummyReal2
      IF (ASSOCIATED(ESIGEL)) tpTab%ESIGEL => ESIGEL
      tpTab%SIGEIT => dummyReal0
      IF (ASSOCIATED(SIGEIT)) tpTab%SIGEIT => SIGEIT
      tpTab%SIGPIT => dummyReal0
      IF (ASSOCIATED(SIGPIT)) tpTab%SIGPIT => SIGPIT
      tpTab%SIGCXT => dummyReal0
      IF (ASSOCIATED(SIGCXT)) tpTab%SIGCXT => SIGCXT
      tpTab%SIGELT => dummyReal0
      IF (ASSOCIATED(SIGELT)) tpTab%SIGELT => SIGELT
      tpTab%ZMFPI => dummyReal0
      IF (ASSOCIATED(ZMFPI)) tpTab%ZMFPI => ZMFPI
      tpTab%IUNOUT => IUNOUT
      tpTab%IC_ION => IC_ION
      tpTab%IC_NEUT => IC_NEUT
      tpTab%XGENER => dummyReal0
      IF (ASSOCIATED(XGENER)) tpTab%XGENER => XGENER
      tpTab%LGPART => LGPART
      tpTab%WMINC => dummyReal0
      IF (ASSOCIATED(WMINC)) tpTab%WMINC => WMINC
      tpTab%IFPATH => dummyInt0
      IF (ASSOCIATED(IFPATH)) tpTab%IFPATH => IFPATH
      tpTab%ZDT1 => ZDT1
      tpTab%IPHOT => IPHOT
      tpTab%NLTRC => NLTRC
      tpTab%NLSRFX => NLSRFX
      tpTab%NLSRFY => NLSRFY
      tpTab%NLSRFZ => NLSRFZ
      tpTab%CRTXG => CRTXG
      tpTab%CRTYG => CRTYG
      tpTab%CRTZG => CRTZG
      tpTab%SCOS_SAVE => SCOS_SAVE
      tpTab%SCOS => SCOS
      tpTab%ZT => ZT
      tpTab%TL => TL
      tpTab%IPOLG => dummyInt0
      IF (ASSOCIATED(IPOLG)) tpTab%IPOLG => IPOLG
      tpTab%IPOLGN => IPOLGN
      tpTab%NLSRFA => NLSRFA
      tpTab%ITCELL => ITCELL
      tpTab%IPCELL => IPCELL
      tpTab%MRSURF => dummyInt0
      IF (ASSOCIATED(MRSURF)) tpTab%MRSURF => MRSURF
      tpTab%NTCELL => NTCELL
      tpTab%NPCELL => NPCELL
      tpTab%MSURFG => dummyInt0
      IF (ASSOCIATED(MSURFG)) tpTab%MSURFG => MSURFG
      tpTab%IATM => IATM
      tpTab%MPSURF => dummyInt0
      IF (ASSOCIATED(MPSURF)) tpTab%MPSURF => MPSURF
      tpTab%IRCELL => IRCELL
      tpTab%NLTRJ => NLTRJ
      tpTab%ICOL => ICOL
      tpTab%X01 => X01
      tpTab%X00 => X00
      tpTab%Y00 => Y00
      tpTab%Z00 => Z00
      tpTab%Z01 => Z01
      tpTab%NJUMP => NJUMP
      tpTab%NIMINT => NIMINT
      tpTab%TT => TT
      tpTab%TS => TS
      tpTab%TF => TF
      tpTab%NCOUNT => dummyInt1
      IF (ALLOCATED(NCOUNT)) tpTab%NCOUNT => NCOUNT
      tpTab%NCOUNP => dummyInt1
      IF (ALLOCATED(NCOUNP)) tpTab%NCOUNP => NCOUNP
      tpTab%ISRFCL => ISRFCL
      tpTab%NCELL => dummyInt0
      IF (ASSOCIATED(NCELL)) tpTab%NCELL => NCELL
      tpTab%LGTIME => LGTIME
      tpTab%IIMINT => dummyInt1
      IF (ALLOCATED(IIMINT)) tpTab%IIMINT => IIMINT
      tpTab%TIMINT => dummyReal1
      IF (ALLOCATED(TIMINT)) tpTab%TIMINT => TIMINT
      tpTab%TIME => dummyReal0
      IF (ASSOCIATED(TIME)) tpTab%TIME => TIME
      tpTab%ITRJ => ITRJ
      tpTab%MTSURF => dummyInt0
      IF (ASSOCIATED(MTSURF)) tpTab%MTSURF => MTSURF
      tpTab%NINCX => NINCX
      tpTab%NACELL => NACELL
      tpTab%NLEVEL => dummyInt0
      IF (ASSOCIATED(NLEVEL)) tpTab%NLEVEL => NLEVEL
      tpTab%MAXLEV => dummyInt0
      IF (ASSOCIATED(MAXLEV)) tpTab%MAXLEV => MAXLEV
      tpTab%WMINL => dummyReal0
      IF (ASSOCIATED(WMINL)) tpTab%WMINL => WMINL
      tpTab%MSURF => dummyInt0
      IF (ASSOCIATED(MSURF)) tpTab%MSURF => MSURF
      tpTab%IPERID => dummyInt0
      IF (ASSOCIATED(IPERID)) tpTab%IPERID => IPERID
      tpTab%MASURF => dummyInt0
      IF (ASSOCIATED(MASURF)) tpTab%MASURF => MASURF
      tpTab%NBLOCK => NBLOCK
      tpTab%ITIME => dummyInt0
      IF (ASSOCIATED(ITIME)) tpTab%ITIME => ITIME
      tpTab%PHI => dummyReal0
      IF (ASSOCIATED(PHI)) tpTab%PHI => PHI
      tpTab%NPANU => dummyInt0
      IF (ASSOCIATED(NPANU)) tpTab%NPANU => NPANU
      tpTab%EIRENE_ITHREAD => EIRENE_ITHREAD
      tpTab%IMOL => IMOL
      tpTab%IION => IION
      tpTab%ISPZ => dummyInt0
      IF (ASSOCIATED(ISPZ)) tpTab%ISPZ => ISPZ
      tpTab%NINCZ => NINCZ
      tpTab%NINCY => NINCY
      tpTab%LGLAST => LGLAST
      tpTab%ADDV => dummyReal2
      IF (ASSOCIATED(ADDV)) tpTab%ADDV => ADDV
      tpTab%BGKV => dummyReal2
      IF (ASSOCIATED(BGKV)) tpTab%BGKV => BGKV
      tpTab%NTIM => dummyInt1
      IF (ALLOCATED(NTIM)) tpTab%NTIM => NTIM
      tpTab%NCOUP => NCOUP
      tpTab%ALPD => dummyReal1
      IF (ALLOCATED(ALPD)) tpTab%ALPD => ALPD
      tpTab%LUPC => dummyInt1
      IF (ALLOCATED(LUPC)) tpTab%LUPC => LUPC
      tpTab%MUPC => dummyInt1
      IF (ALLOCATED(MUPC)) tpTab%MUPC => MUPC
      tpTab%JUPC => dummyInt1
      IF (ALLOCATED(JUPC)) tpTab%JUPC => JUPC
      tpTab%NCOUT => NCOUT
      tpTab%BLPD => dummyReal1
      IF (ALLOCATED(BLPD)) tpTab%BLPD => BLPD
      tpTab%KUPC => dummyInt1
      IF (ALLOCATED(KUPC)) tpTab%KUPC => KUPC
      tpTab%NNTCLL => NNTCLL
      tpTab%NGENX => dummyInt0
      IF (ASSOCIATED(NGENX)) tpTab%NGENX => NGENX
      tpTab%WMINV => dummyReal0
      IF (ASSOCIATED(WMINV)) tpTab%WMINV => WMINV
      tpTab%NXCXIM => dummyInt0
      IF (ASSOCIATED(NXCXIM)) tpTab%NXCXIM => NXCXIM
      tpTab%RPST => dummyReal1
      IF (ALLOCATED(RPST)) tpTab%RPST => RPST
      tpTab%RSPLST => dummyReal2
      IF (ALLOCATED(RSPLST)) tpTab%RSPLST => RSPLST
      tpTab%IPST => dummyInt1
      IF (ASSOCIATED(IPST)) tpTab%IPST => IPST
      tpTab%ISPLST => dummyInt2
      IF (ALLOCATED(ISPLST)) tpTab%ISPLST => ISPLST
      tpTab%NXPIIM => dummyInt0
      IF (ASSOCIATED(NXPIIM)) tpTab%NXPIIM => NXPIIM
      tpTab%NXELIM => dummyInt0
      IF (ASSOCIATED(NXELIM)) tpTab%NXELIM => NXELIM
      tpTab%CVRSSX => dummyReal0
      IF (ASSOCIATED(CVRSSX)) tpTab%CVRSSX => CVRSSX
      tpTab%COPV => dummyReal2
      IF (ASSOCIATED(COPV)) tpTab%COPV => COPV
      tpTab%LCART => LCART
      tpTab%VLXPAR => VLXPAR
      tpTab%VLYPAR => VLYPAR
      tpTab%VLZPAR => VLZPAR
      tpTab%VELPAR => VELPAR
      tpTab%IFLREL => dummyInt1
      IF (ALLOCATED(IFLREL)) tpTab%IFLREL => IFLREL
      tpTab%NEMEAN => dummyInt1
      IF (ALLOCATED(NEMEAN)) tpTab%NEMEAN => NEMEAN
      tpTab%XEMEAN => dummyReal1
      IF (ALLOCATED(XEMEAN)) tpTab%XEMEAN => XEMEAN
      tpTab%SGEVMX => dummyReal1
      IF (ALLOCATED(SGEVMX)) tpTab%SGEVMX => SGEVMX
      tpTab%INIV2 => INIV2
      tpTab%FG1 => FG1
      tpTab%FG2 => FG2
      tpTab%FG3 => FG3
      tpTab%IFLRCX => dummyInt1
      IF (ALLOCATED(IFLRCX)) tpTab%IFLRCX => IFLRCX
      tpTab%NCMEAN => dummyInt1
      IF (ALLOCATED(NCMEAN)) tpTab%NCMEAN => NCMEAN
      tpTab%XCMEAN => dummyReal1
      IF (ALLOCATED(XCMEAN)) tpTab%XCMEAN => XCMEAN
      tpTab%SGCVMX => dummyReal1
      IF (ALLOCATED(SGCVMX)) tpTab%SGCVMX => SGCVMX
      tpTab%SPUMP => dummyReal2
      IF (ASSOCIATED(SPUMP)) tpTab%SPUMP => SPUMP
      tpTab%COLFLAG => COLFLAG
      tpTab%CRTX => CRTX
      tpTab%CRTY => CRTY
      tpTab%CRTZ => CRTZ
      tpTab%IMETWL => dummyInt1
      IF (ASSOCIATED(IMETWL)) tpTab%IMETWL => IMETWL
      tpTab%NWLMT => dummyInt0
      IF (ASSOCIATED(NWLMT)) tpTab%NWLMT => NWLMT
      tpTab%IWLMT => dummyInt1
      IF (ASSOCIATED(IWLMT)) tpTab%IWLMT => IWLMT
      tpTab%WGHTSP => WGHTSP
      tpTab%WGHTSC => WGHTSC
      tpTab%WMINS => dummyReal0
      IF (ASSOCIATED(WMINS)) tpTab%WMINS => WMINS
      tpTab%ERFPHPHT => dummyReal2
      IF (ASSOCIATED(ERFPHPHT)) tpTab%ERFPHPHT => ERFPHPHT
      tpTab%ERFAAT => dummyReal2
      IF (ASSOCIATED(ERFAAT)) tpTab%ERFAAT => ERFAAT
      tpTab%ERFMML => dummyReal2
      IF (ASSOCIATED(ERFMML)) tpTab%ERFMML => ERFMML
      tpTab%ERFIIO => dummyReal2
      IF (ASSOCIATED(ERFIIO)) tpTab%ERFIIO => ERFIIO
      tpTab%INIV4 => INIV4
      tpTab%FC1 => FC1
      tpTab%FC2 => FC2
      tpTab%FC3 => FC3
      tpTab%EOTPHT => dummyReal2
      IF (ASSOCIATED(EOTPHT)) tpTab%EOTPHT => EOTPHT
      tpTab%POTPHT => dummyReal2
      IF (ASSOCIATED(POTPHT)) tpTab%POTPHT => POTPHT
      tpTab%EOTPL => dummyReal2
      IF (ASSOCIATED(EOTPL)) tpTab%EOTPL => EOTPL
      tpTab%POTPL => dummyReal2
      IF (ASSOCIATED(POTPL)) tpTab%POTPL => POTPL
      tpTab%PRFPIO => dummyReal2
      IF (ASSOCIATED(PRFPIO)) tpTab%PRFPIO => PRFPIO
      tpTab%ERFPIO => dummyReal2
      IF (ASSOCIATED(ERFPIO)) tpTab%ERFPIO => ERFPIO
      tpTab%EOTIO => dummyReal2
      IF (ASSOCIATED(EOTIO)) tpTab%EOTIO => EOTIO
      tpTab%POTIO => dummyReal2
      IF (ASSOCIATED(POTIO)) tpTab%POTIO => POTIO
      tpTab%EOTAT => dummyReal2
      IF (ASSOCIATED(EOTAT)) tpTab%EOTAT => EOTAT
      tpTab%POTAT => dummyReal2
      IF (ASSOCIATED(POTAT)) tpTab%POTAT => POTAT
      tpTab%PRFPAT => dummyReal2
      IF (ASSOCIATED(PRFPAT)) tpTab%PRFPAT => PRFPAT
      tpTab%ERFPAT => dummyReal2
      IF (ASSOCIATED(ERFPAT)) tpTab%ERFPAT => ERFPAT
      tpTab%PRFPML => dummyReal2
      IF (ASSOCIATED(PRFPML)) tpTab%PRFPML => PRFPML
      tpTab%ERFPML => dummyReal2
      IF (ASSOCIATED(ERFPML)) tpTab%ERFPML => ERFPML
      tpTab%EOTML => dummyReal2
      IF (ASSOCIATED(EOTML)) tpTab%EOTML => EOTML
      tpTab%POTML => dummyReal2
      IF (ASSOCIATED(POTML)) tpTab%POTML => POTML
      tpTab%ERFAML => dummyReal2
      IF (ASSOCIATED(ERFAML)) tpTab%ERFAML => ERFAML
      tpTab%ERFMAT => dummyReal2
      IF (ASSOCIATED(ERFMAT)) tpTab%ERFMAT => ERFMAT
      tpTab%ERFIAT => dummyReal2
      IF (ASSOCIATED(ERFIAT)) tpTab%ERFIAT => ERFIAT
      tpTab%ERFAIO => dummyReal2
      IF (ASSOCIATED(ERFAIO)) tpTab%ERFAIO => ERFAIO
      tpTab%ERFIML => dummyReal2
      IF (ASSOCIATED(ERFIML)) tpTab%ERFIML => ERFIML
      tpTab%ERFMIO => dummyReal2
      IF (ASSOCIATED(ERFMIO)) tpTab%ERFMIO => ERFMIO
      tpTab%EAPL => dummyReal2
      IF (ASSOCIATED(EAPL)) tpTab%EAPL => EAPL
      tpTab%EMPL => dummyReal2
      IF (ASSOCIATED(EMPL)) tpTab%EMPL => EMPL
      tpTab%EIPL => dummyReal2
      IF (ASSOCIATED(EIPL)) tpTab%EIPL => EIPL
      tpTab%MAPL_VEC => dummyReal2
      IF (ASSOCIATED(MAPL_VEC)) tpTab%MAPL_VEC => MAPL_VEC
      tpTab%MMPL_VEC => dummyReal2
      IF (ASSOCIATED(MMPL_VEC)) tpTab%MMPL_VEC => MMPL_VEC
      tpTab%MIPL_VEC => dummyReal2
      IF (ASSOCIATED(MIPL_VEC)) tpTab%MIPL_VEC => MIPL_VEC
      tpTab%MPHPL_VEC => dummyReal2
      IF (ASSOCIATED(MPHPL_VEC)) tpTab%MPHPL_VEC => MPHPL_VEC
      tpTab%EAEL => dummyReal1
      IF (ASSOCIATED(EAEL)) tpTab%EAEL => EAEL
      tpTab%EMEL => dummyReal1
      IF (ASSOCIATED(EMEL)) tpTab%EMEL => EMEL
      tpTab%EIEL => dummyReal1
      IF (ASSOCIATED(EIEL)) tpTab%EIEL => EIEL
      tpTab%PDENA => dummyReal2
      IF (ASSOCIATED(PDENA)) tpTab%PDENA => PDENA
      tpTab%EDENA => dummyReal2
      IF (ASSOCIATED(EDENA)) tpTab%EDENA => EDENA
      tpTab%PDENM => dummyReal2
      IF (ASSOCIATED(PDENM)) tpTab%PDENM => PDENM
      tpTab%PDENI => dummyReal2
      IF (ASSOCIATED(PDENI)) tpTab%PDENI => PDENI
      tpTab%PAEL => dummyReal1
      IF (ASSOCIATED(PAEL)) tpTab%PAEL => PAEL
      tpTab%PMEL => dummyReal1
      IF (ASSOCIATED(PMEL)) tpTab%PMEL => PMEL
      tpTab%PIEL => dummyReal1
      IF (ASSOCIATED(PIEL)) tpTab%PIEL => PIEL
      tpTab%PIAT => dummyReal2
      IF (ASSOCIATED(PIAT)) tpTab%PIAT => PIAT
      tpTab%PAAT => dummyReal2
      IF (ASSOCIATED(PAAT)) tpTab%PAAT => PAAT
      tpTab%PMAT => dummyReal2
      IF (ASSOCIATED(PMAT)) tpTab%PMAT => PMAT
      tpTab%PIML => dummyReal2
      IF (ASSOCIATED(PIML)) tpTab%PIML => PIML
      tpTab%PAML => dummyReal2
      IF (ASSOCIATED(PAML)) tpTab%PAML => PAML
      tpTab%PMML => dummyReal2
      IF (ASSOCIATED(PMML)) tpTab%PMML => PMML
      tpTab%PIIO => dummyReal2
      IF (ASSOCIATED(PIIO)) tpTab%PIIO => PIIO
      tpTab%PAIO => dummyReal2
      IF (ASSOCIATED(PAIO)) tpTab%PAIO => PAIO
      tpTab%PMIO => dummyReal2
      IF (ASSOCIATED(PMIO)) tpTab%PMIO => PMIO
      tpTab%PGENA => dummyReal2
      IF (ASSOCIATED(PGENA)) tpTab%PGENA => PGENA
      tpTab%VGENA => dummyReal2
      IF (ASSOCIATED(VGENA)) tpTab%VGENA => VGENA
      tpTab%EGENA => dummyReal2
      IF (ASSOCIATED(EGENA)) tpTab%EGENA => EGENA
      tpTab%EDENI => dummyReal2
      IF (ASSOCIATED(EDENI)) tpTab%EDENI => EDENI
      tpTab%EDENM => dummyReal2
      IF (ASSOCIATED(EDENM)) tpTab%EDENM => EDENM
      RETURN
      END SUBROUTINE EIRENE_TPTAB_SET

!!! The entries EIRENE_SWITCH_PARTINFO re-points or allocates: at its
!!! end.
      SUBROUTINE EIRENE_TPTAB_SWITCH
      USE EIRMOD_CESTIM, ONLY: LEDENX, LVXDENX, LVYDENX, LVZDENX,
     .  LPDENX, PDENX, VXDENX, VYDENX, VZDENX, LPXX, LSCX, LEXX, EXX,
     .  LMXPL_VEC, EDENX, LEXEL, EXEL, LRXEL, RXEL, LEX, LPXPL, LPXEL,
     .  LPXAT, LPXML, LPXIO, LEXAT, EXAT, LEXML, EXML, LEXIO, EXIO,
     .  LEXPL, EXPL, MXPL_VEC, PXEL
      USE EIRMOD_COMUSR, ONLY: RMASSX, NGENX
      USE EIRMOD_COMXS, ONLY: NPBGKX, LGXCX, LGXEL, LGXEI, LGXPI,
     .  NXPII, NXEII, NXELI, NXCXI, NXCXIM, NXPIIM, NXELIM
      USE EIRMOD_CZT1, ONLY: CNDYNX, CVRSSX
      IMPLICIT NONE
      tpTab%NPBGKX => dummyInt0
      IF (ASSOCIATED(NPBGKX)) tpTab%NPBGKX => NPBGKX
      tpTab%CNDYNX => dummyReal0
      IF (ASSOCIATED(CNDYNX)) tpTab%CNDYNX => CNDYNX
      tpTab%LEDENX => dummyLog0
      IF (ASSOCIATED(LEDENX)) tpTab%LEDENX => LEDENX
      tpTab%LVXDENX => dummyLog0
      IF (ASSOCIATED(LVXDENX)) tpTab%LVXDENX => LVXDENX
      tpTab%LVYDENX => dummyLog0
      IF (ASSOCIATED(LVYDENX)) tpTab%LVYDENX => LVYDENX
      tpTab%LVZDENX => dummyLog0
      IF (ASSOCIATED(LVZDENX)) tpTab%LVZDENX => LVZDENX
      tpTab%LPDENX => dummyLog0
      IF (ASSOCIATED(LPDENX)) tpTab%LPDENX => LPDENX
      tpTab%PDENX => dummyReal1
      IF (ASSOCIATED(PDENX)) tpTab%PDENX => PDENX
      tpTab%VXDENX => dummyReal1
      IF (ASSOCIATED(VXDENX)) tpTab%VXDENX => VXDENX
      tpTab%VYDENX => dummyReal1
      IF (ASSOCIATED(VYDENX)) tpTab%VYDENX => VYDENX
      tpTab%VZDENX => dummyReal1
      IF (ASSOCIATED(VZDENX)) tpTab%VZDENX => VZDENX
      tpTab%LPXX => dummyLog0
      IF (ASSOCIATED(LPXX)) tpTab%LPXX => LPXX
      tpTab%LSCX => dummyLog0
      IF (ASSOCIATED(LSCX)) tpTab%LSCX => LSCX
      tpTab%LEXX => dummyLog0
      IF (ASSOCIATED(LEXX)) tpTab%LEXX => LEXX
      tpTab%EXX => dummyReal1
      IF (ASSOCIATED(EXX)) tpTab%EXX => EXX
      tpTab%LGXCX => dummyInt2
      IF (ALLOCATED(LGXCX)) tpTab%LGXCX => LGXCX
      tpTab%LGXEL => dummyInt2
      IF (ALLOCATED(LGXEL)) tpTab%LGXEL => LGXEL
      tpTab%LGXEI => dummyInt1
      IF (ALLOCATED(LGXEI)) tpTab%LGXEI => LGXEI
      tpTab%LGXPI => dummyInt2
      IF (ALLOCATED(LGXPI)) tpTab%LGXPI => LGXPI
      tpTab%LMXPL_VEC => dummyLog0
      IF (ASSOCIATED(LMXPL_VEC)) tpTab%LMXPL_VEC => LMXPL_VEC
      tpTab%EDENX => dummyReal1
      IF (ASSOCIATED(EDENX)) tpTab%EDENX => EDENX
      tpTab%NXPII => dummyInt0
      IF (ASSOCIATED(NXPII)) tpTab%NXPII => NXPII
      tpTab%LEXEL => dummyLog0
      IF (ASSOCIATED(LEXEL)) tpTab%LEXEL => LEXEL
      tpTab%EXEL => dummyReal1
      IF (ASSOCIATED(EXEL)) tpTab%EXEL => EXEL
      tpTab%LRXEL => dummyLog0
      IF (ASSOCIATED(LRXEL)) tpTab%LRXEL => LRXEL
      tpTab%RXEL => dummyReal2
      IF (ASSOCIATED(RXEL)) tpTab%RXEL => RXEL
      tpTab%LEX => dummyLog0
      IF (ASSOCIATED(LEX)) tpTab%LEX => LEX
      tpTab%LPXPL => dummyLog0
      IF (ASSOCIATED(LPXPL)) tpTab%LPXPL => LPXPL
      tpTab%LPXEL => dummyLog0
      IF (ASSOCIATED(LPXEL)) tpTab%LPXEL => LPXEL
      tpTab%LPXAT => dummyLog0
      IF (ASSOCIATED(LPXAT)) tpTab%LPXAT => LPXAT
      tpTab%LPXML => dummyLog0
      IF (ASSOCIATED(LPXML)) tpTab%LPXML => LPXML
      tpTab%LPXIO => dummyLog0
      IF (ASSOCIATED(LPXIO)) tpTab%LPXIO => LPXIO
      tpTab%LEXAT => dummyLog0
      IF (ASSOCIATED(LEXAT)) tpTab%LEXAT => LEXAT
      tpTab%EXAT => dummyReal1
      IF (ASSOCIATED(EXAT)) tpTab%EXAT => EXAT
      tpTab%LEXML => dummyLog0
      IF (ASSOCIATED(LEXML)) tpTab%LEXML => LEXML
      tpTab%EXML => dummyReal1
      IF (ASSOCIATED(EXML)) tpTab%EXML => EXML
      tpTab%LEXIO => dummyLog0
      IF (ASSOCIATED(LEXIO)) tpTab%LEXIO => LEXIO
      tpTab%EXIO => dummyReal1
      IF (ASSOCIATED(EXIO)) tpTab%EXIO => EXIO
      tpTab%LEXPL => dummyLog0
      IF (ASSOCIATED(LEXPL)) tpTab%LEXPL => LEXPL
      tpTab%EXPL => dummyReal2
      IF (ASSOCIATED(EXPL)) tpTab%EXPL => EXPL
      tpTab%NXEII => dummyInt0
      IF (ASSOCIATED(NXEII)) tpTab%NXEII => NXEII
      tpTab%RMASSX => dummyReal0
      IF (ASSOCIATED(RMASSX)) tpTab%RMASSX => RMASSX
      tpTab%MXPL_VEC => dummyReal2
      IF (ASSOCIATED(MXPL_VEC)) tpTab%MXPL_VEC => MXPL_VEC
      tpTab%NXELI => dummyInt0
      IF (ASSOCIATED(NXELI)) tpTab%NXELI => NXELI
      tpTab%NXCXI => dummyInt0
      IF (ASSOCIATED(NXCXI)) tpTab%NXCXI => NXCXI
      tpTab%PXEL => dummyReal1
      IF (ASSOCIATED(PXEL)) tpTab%PXEL => PXEL
      tpTab%NGENX => dummyInt0
      IF (ASSOCIATED(NGENX)) tpTab%NGENX => NGENX
      tpTab%NXCXIM => dummyInt0
      IF (ASSOCIATED(NXCXIM)) tpTab%NXCXIM => NXCXIM
      tpTab%NXPIIM => dummyInt0
      IF (ASSOCIATED(NXPIIM)) tpTab%NXPIIM => NXPIIM
      tpTab%NXELIM => dummyInt0
      IF (ASSOCIATED(NXELIM)) tpTab%NXELIM => NXELIM
      tpTab%CVRSSX => dummyReal0
      IF (ASSOCIATED(CVRSSX)) tpTab%CVRSSX => CVRSSX
      RETURN
      END SUBROUTINE EIRENE_TPTAB_SWITCH

      END MODULE EIRMOD_TPTAB
