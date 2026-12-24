
      subroutine eirene_read_target_data (iun, iunout, ntrg, nflai)

      use eirmod_precision
      use eirmod_parmmod
      use eirmod_braeir

      implicit none

      integer, intent(in) :: iun, iunout, ntrg, nflai
!pb      integer, intent(out) :: nfc
      integer :: i, j, ntr_ion, ntrgi, ier, ifl, ndat, itrg
      CHARACTER(256) :: sstr, line
      external :: eirene_locstr, eirene_exit_own

!pb      nfc = 0

      OPEN (UNIT=IUN,ACCESS='SEQUENTIAL',FORM='FORMATTED',ERR=1986)
      REWIND IUN

c number of targets:
      write(sstr,'(a)')
     .          '*** TARGET DATA'
      CALL EIRENE_locstr(iun,sstr,ier)
      if(ier /=0) then
        write(iunout,*) 'READ_TARGET_DATA: ',trim(sstr),' not found'
        close(iun)
        call EIRENE_exit_own(1)
      endif
      call eirene_skip_comments(iun,line)

      read(line,*) ntrgi
      if (ntrgi /= ntrg) then
        write (iunout,*) 'READ_TARGET_DATA:', trim(sstr)
        write (iunout,*) ' wrong number of targets in plasma file'
!       write (iunout,*) ' check for correct number in file ',filename
        call EIRENE_exit_own(1)
      endif

      if (.not.allocated(trgt)) allocate(trgt(ntrg))

c read target data
      do itrg = 1, ntrg
c misc target data for target ITRG
        write (sstr,'(a,i0,a)') '*** MISC TARGET DATA #',itrg
        CALL EIRENE_locstr(iun,sstr,ier)
        if(ier /=0) then
          write(iunout,*) 'READ_TARGET_DATA: tag ',trim(sstr),
     .                    ' not found'
          close(iun)
          call EIRENE_exit_own(1)
        endif
        call eirene_skip_comments(iun,line)

        read(line,*) ndat
        call eirene_alloc_target_data (itrg, ndat, nflai)
!pb        nfc = nfc + ndat
        trgt(itrg)%ntrgdat = ndat

        do i = 1, ndat
          read (iun,*) j, trgt(itrg)%faces(i), trgt(itrg)%fcori(i),
     .                 trgt(itrg)%tet(i),
     .                 trgt(itrg)%fe(i), trgt(itrg)%fsh(i),
     .                 trgt(itrg)%flength(i)
        enddo

c read data for ion IFL and target ITRG
        do ifl = 1, nflai
          write (sstr,'(a,i0,a,i0)') '*** ION #',ifl,
     .           ' TARGET DATA #',itrg
          CALL EIRENE_locstr(iun,sstr,ier)
          if(ier /=0) then
            write(iunout,*) 'READ_TARGET_DATA: tag ',trim(sstr),
     .                      ' not found'
            close(iun)
            call EIRENE_exit_own(1)
          endif
          call eirene_skip_comments(iun,line)

!  line: mass, nuclear charge and (mean) charge of the fluid, which is
!  the B2.5 fluid of this number (IFLB), whatever its charge is
          read(iun,*) ntr_ion

          if (ntr_ion /= ndat) then
            write (iunout,*) 'READ_TARGET_DATA:', trim(sstr)
            write (iunout,*) ' wrong number of faces in target file'
!         write (iunout,*) ' check for correct number in file ',filename
            call EIRENE_exit_own(1)
          endif

          do i = 1, ndat
            read (31,*)
     .        j,trgt(itrg)%flux(i,ifl),trgt(itrg)%tit(i),
     .          trgt(itrg)%dnit(i,ifl),trgt(itrg)%vxt(i,ifl),
     .          trgt(itrg)%vyt(i,ifl),trgt(itrg)%vzt(i,ifl),
     .          trgt(itrg)%fi(i,ifl),trgt(itrg)%fel(i,ifl),
     .          trgt(itrg)%vpart(i,ifl),trgt(itrg)%mach(i,ifl),
     .          trgt(itrg)%usr(i,ifl),trgt(itrg)%zit(i,ifl)
          end do

        end do

      end do

      return
 1986 WRITE(IUNOUT,*)
     w      "ERROR IN READ_TARGET_DATA: CANNOT OPEN FORT.31",
     w      " (PLASMA BACKGROUND)"
      CALL EIRENE_EXIT_OWN (1)
      return

      contains

      subroutine eirene_skip_comments(iun,line)
      integer, intent(in) :: iun
      character(*), intent(out) :: line

      read(iun,'(a)') line
      do while (line(1:1) == '*')
        read(iun,'(a)') line
      enddo

      return
      end subroutine eirene_skip_comments


      end subroutine eirene_read_target_data
