! 23.08.06: VPX, VPY, VRX, VRY changed to ALLOCATABLE, SAVE to speed up
!           subroutine call (save time in storage allocation)
cdr Jan 17: remove local allocatable cndyn.. arrays. These are now
cdr         set in code initialisation phase
cdr may 18: revised, particle currents, particle flux,...., comments..
cdr         I am not sure that the rad and pol normal vectors are correct.
cdr         In solps5.0 we use the underlying polygon grid.

      MODULE EIRMOD_UPTUSR

      PUBLIC

      CONTAINS
C
C
      SUBROUTINE EIRENE_UPTUSR(XSTOR2,XSTORV2,WV,IFLAG)
C
C  USER-SUPPLIED TRACKLENGTH ESTIMATOR, VOLUME-AVERAGED
C
      USE EIRMOD_PRECISION
      USE EIRMOD_PARMMOD
      USE EIRMOD_CESTIM
      USE EIRMOD_COMUSR
      USE EIRMOD_COMPRT
      USE EIRMOD_CUPD
      USE EIRMOD_COMXS
      USE EIRMOD_CSPEZ
      USE EIRMOD_CGRID
      USE EIRMOD_CLOGAU
      USE EIRMOD_COMSIG
      USE EIRMOD_CCONA
      USE EIRMOD_CPOLYG
      USE EIRMOD_CZT1
      USE EIRMOD_CTRIG
      USE EIRMOD_CGEOM, ONLY: NCLTAL
      use eirmod_extrab25

      USE EIRMOD_TPTAB, ONLY: tpTab
      IMPLICIT NONE
      REAL(DP), INTENT(IN) :: XSTOR2(MSTOR1,MSTOR2,N2ND+N3RD),
     .                        XSTORV2(NSTORV,N2ND+N3RD), WV
      INTEGER, INTENT(IN) :: IFLAG
C  data kept between calls (thread-private with OpenMP), as one
C  variable: one thread-private access per call where thread-local
C  storage is emulated
      TYPE :: ei_uptusr_save_t
        REAL(DP), ALLOCATABLE :: VPX(:),VPY(:),VRX(:),VRY(:)
        INTEGER :: IFIRST = 0
        INTEGER :: IA0, IA1, IA2, IA3, IA4
      END TYPE ei_uptusr_save_t
      TYPE(ei_uptusr_save_t), SAVE :: uptusrSave
C  IRD: GEOMETRY CELL OF THE TRACK (UNIT VECTORS), ICL: ITS SCORING CELL
      INTEGER :: I, IRD, ICL
      integer :: icou
      real(dp) :: wtr,vr,vp,dist
      external :: eirene_masage

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP THREADPRIVATE(uptusrSave)
#endif
C  thread-private variables through the pointer table (EIRMOD_TPTAB)
      ASSOCIATE (ITYP => tpTab%ITYP, VEL => tpTab%VEL,
     .  NCOU => tpTab%NCOU,
     .  CLPD => tpTab%CLPD, E0 => tpTab%E0, NUPC => tpTab%NUPC,
     .  NRCELL => tpTab%NRCELL, NBLCKA => tpTab%NBLCKA,
     .  VELX => tpTab%VELX,
     .  VELY => tpTab%VELY, XSTOR => tpTab%XSTOR,
     .  XSTORV => tpTab%XSTORV,
     .  IATM => tpTab%IATM, IMOL => tpTab%IMOL, ADDV => tpTab%ADDV)

      ASSOCIATE (IFIRST => uptusrSave%IFIRST, IA0 => uptusrSave%IA0,
     .  IA1 => uptusrSave%IA1,
     .           IA2 => uptusrSave%IA2, IA3 => uptusrSave%IA3,
     .           IA4 => uptusrSave%IA4)

      IF (IFIRST.EQ.0) THEN
        IFIRST=1
C
CDR
CDR  PROVIDE A RADIAL UNIT VECTOR PER CELL
CDR  VRX,VRY NEEDED FOR PROJECTING PARTICLE VELOCITIES
CDR  SAME FOR POLOIDAL UNIT VECTOR VPX,VPY
C
        if (.not.allocated(plnxtri)) then
          call eirene_masage('radial and poloidal unit vectors not')
          call eirene_masage('available in uptusr')
          call eirene_masage('no velocity components scored')
          return
        endif

        IF (ALLOCATED(uptusrSave%VPX)) DEALLOCATE(uptusrSave%VPX,
     .    uptusrSave%VPY,uptusrSave%VRX,uptusrSave%VRY)
        ALLOCATE (uptusrSave%VPX(NRAD))
        ALLOCATE (uptusrSave%VPY(NRAD))
        ALLOCATE (uptusrSave%VRX(NRAD))
        ALLOCATE (uptusrSave%VRY(NRAD))
        uptusrSave%VPX=0.
        uptusrSave%VPY=0.
        uptusrSave%VRX=0.
        uptusrSave%VRY=0.
        DO I=1,NTRII
          uptusrSave%VRX(I)=PLNXTRI(i)    ! radial unit vector
          uptusrSave%VRY(I)=PLNYTRI(i)    ! => bxperp, byperp
          uptusrSave%VPX(I)=PPLNXTRI(i)   ! poloidal unit vector
          uptusrSave%VPY(I)=PPLNYTRI(i) ! => BXIN, BYIN TO BE NORMALIZED
        END DO

cdr  increments for tally number iadv
!pb  MOD_ADDV is no incremental value. It is a flag indicating whether all the
!pb  rates used for emissivity lines are to be stored or whether storage saving
!pb  mode ist to be used, only storing the rates for the latest used line
!pb     IA0=MOD_ADDV        !  RADIAL CURRENT
        IA0=0               !  RADIAL CURRENT
        IA1=IA0+NATMI+NMOLI !  RADIAL ENERGY FLUX
        IA2=IA1+NATMI+NMOLI !  POLOIDAL CURRENT
        IA3=IA2+NATMI+NMOLI !  POLOIDAL ENERGY FLUX
        IA4=IA3+NATMI+NMOLI !  FLUX (ANGLE-AVERAGED)
      ENDIF

csw
csw added for B2.5 coupling (ank_mods in eirene_mc.F of B2.5)
csw so-called 'STANDARD' option in SOLPS4.3 user/uptusr.f from Vlad
csw 21oct2011
csw
      if (.not.allocated(plnxtri)) return
      ASSOCIATE (VPX => uptusrSave%VPX, VPY => uptusrSave%VPY,
     .  VRX => uptusrSave%VRX,
     .           VRY => uptusrSave%VRY)
C
C  WV=WEIGHT/VEL
C
C  ATOMS
      IF (ITYP.EQ.1) THEN
        DO 20 ICOU=1,NCOU

          if (ncou.gt.1) then
            XSTOR(:,:) = XSTOR2(:,:,ICOU)
            XSTORV(:)  = XSTORV2(:,ICOU)
          endif

          DIST=CLPD(ICOU)
          WTR=WV*DIST
          IRD=NRCELL+NUPC(ICOU)*NR1ST+NBLCKA
          ICL=NCLTAL(IRD)
C
cdr       IF (LGVAC(IRD,0)) GOTO 20   ! score neutral fluxes also in Vac. region !
C
CDR
C  particle current, radial component  (CM/SEC)
          VR=(VELX*VRX(IRD)+VELY*VRY(IRD))*VEL
          if(ia0+iatm.gt.nadv) goto 20
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA0+IATM,ICL)=ADDV(IA0+IATM,ICL)+WTR*VR
          if(ia1+iatm.gt.nadv) goto 20
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA1+IATM,ICL)=ADDV(IA1+IATM,ICL)+WTR*VR*E0
C  particle current, poloidal component (CM/SEC)
          VP=(VELX*VPX(IRD)+VELY*VPY(IRD))*VEL
          if(ia2+iatm.gt.nadv) goto 20
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA2+IATM,ICL)=ADDV(IA2+IATM,ICL)+WTR*VP
          if(ia3+iatm.gt.nadv) goto 20
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA3+IATM,ICL)=ADDV(IA3+IATM,ICL)+WTR*VP*E0

c  particle current: toroidal component (cm/sec)
c    can be found from default tallies: vden_xzy scalar product bxin,....bzin
c    note   particle current, cartesian, vden_xyz is now a default tally.

C  particle flux, integrated over all directions
          if(ia4+iatm.gt.nadv) goto 20
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA4+IATM,ICL)=ADDV(IA4+IATM,ICL)+WTR*VEL
CDR
   20   CONTINUE
C
C  MOLECULES
      ELSEIF (ITYP.EQ.2) THEN
CDR
        DO 200 ICOU=1,NCOU
          DIST=CLPD(ICOU)
          WTR=WV*DIST
          IRD=NRCELL+NUPC(ICOU)*NR1ST+NBLCKA
          ICL=NCLTAL(IRD)
C
          IF (LGVAC(IRD,0)) GOTO 200
C  particle current, radial component  (CM/SEC)
          VR=(VELX*VRX(IRD)+VELY*VRY(IRD))*VEL
          if(ia0+natmi+imol.gt.nadv) goto 200
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(NATMI+IMOL,ICL)=ADDV(NATMI+IMOL,ICL)+WTR*VR
          if(ia1+natmi+imol.gt.nadv) goto 200
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA1+NATMI+IMOL,ICL)=ADDV(IA1+NATMI+IMOL,ICL)+WTR*VR*E0
C  particle current, poloidal component (CM/SEC)
          VP=(VELX*VPX(IRD)+VELY*VPY(IRD))*VEL
          if(ia2+natmi+imol.gt.nadv) goto 200
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA2+NATMI+IMOL,ICL)=ADDV(IA2+NATMI+IMOL,ICL)+WTR*VP
          if(ia3+natmi+imol.gt.nadv) goto 200
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA3+NATMI+IMOL,ICL)=ADDV(IA3+NATMI+IMOL,ICL)+WTR*VP*E0

c  particle current: toroidal component (cm/sec)
c    can be found from default tallies: vden_xzy scalar product bxin,....bzin
c    note   particle current, cartesian, vden_xyz is now a default tally.

c::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
C  particle flux, integrated over all directions

          if(ia4+NATMI+IMOL.gt.nadv) goto 200
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          ADDV(IA4+NATMI+IMOL,ICL)=ADDV(IA4+NATMI+IMOL,ICL)+WTR*VEL
C
  200   CONTINUE
CDR
C
C  TEST IONS
      ELSEIF (ITYP.EQ.3) THEN
C  TO BE WRITTEN
C
      ENDIF
C
      RETURN
      END ASSOCIATE
      END ASSOCIATE
      END ASSOCIATE
      END SUBROUTINE EIRENE_UPTUSR

      END MODULE EIRMOD_UPTUSR
