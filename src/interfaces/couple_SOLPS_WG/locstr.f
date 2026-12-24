C ===== SOURCE: locstr_usr.f
csw
csw routine to find a specific string in unit fp
csw mar2006
csw s.wiesen@fz-juelich.de
csw
      subroutine eirene_locstr(fp,sstr,ier)
      implicit none
      integer, intent(in) :: fp
      integer, intent(out) :: ier
      character(*), intent(in) :: sstr
      character(256) :: line
      integer :: ierror, ipass

!  from the present position (the sections are mostly read in their
!  order in the file), then from the start of the file
      ier=1
      do ipass = 1, 2
         do
            read(fp,'(a256)',iostat=ierror) line
            if(ierror /= 0) exit

            if( index(line,sstr) > 0) then
               ier = 0
               return
            endif
         enddo
         rewind(fp)
      enddo
      end
