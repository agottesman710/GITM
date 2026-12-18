! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine check_for_nans_ions(cMarker)

  use ModSizeGitm
  use ModGITM
  use ModPlanet
  use ModGitmGeometry, only: Longitude_GB, Latitude_GB
  use ieee_arithmetic

  implicit none

  character(LEN=*), intent(in) :: cMarker
  integer :: iBlock, iLon, iLat, iAlt, iIon
  logical :: IsFound

  IsFound = .false.
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        do iAlt = -1, nAlts + 2
          do iIon = 1, nIons
            if (ieee_is_nan(iDensityS(iAlt, iLon, iLat, iIon, iBlock))) then
              write(*, *) 'Nan found in iDensityS : '
              write(*, *) cMarker
              write(*, *) iLon, iLat, iAlt, iProc, iIon, iBlock
              call write_location
              IsFound = .true.
            endif
            if (ieee_is_nan(IVelocity(iAlt, iLon, iLat, 1, iBlock))) then
              write(*, *) 'Nan found in iVelocity!! : '
              write(*, *) cMarker
              write(*, *) iLon, iLat, iAlt, iProc, iIon, iBlock
              IsFound = .true.
            endif
            if (iDensityS(iAlt, iLon, iLat, iIon, iBlock) < 0.0) then
              write(*, *) 'Negative density found in iDensityS : '
              write(*, *) cMarker
              write(*, *) iLon, iLat, iAlt, iProc, iIon, iBlock
              call write_location
              IsFound = .true.
            endif
          enddo
        enddo
      enddo
    enddo
  enddo

  if (IsFound) call stop_gitm("Stopping...")

contains

  subroutine write_location
    ! Where the bad value is (degrees, km) and which ion
    write(*, *) '=> Lon:', Longitude_GB(iLon, iLat, iBlock)*180.0/pi, &
      'Lat:', Latitude_GB(iLon, iLat, iBlock)*180.0/pi, &
      'Alt:', Altitude_GB(iAlt, iLon, iLat, iBlock)/1000.0, &
      'ion: ', trim(cIons(iIon))
  end subroutine write_location

end subroutine check_for_nans_ions

subroutine check_for_nans_neutrals(cMarker)

  use ModSizeGitm
  use ModGITM
  use ModPlanet
  use ieee_arithmetic

  implicit none

  character(LEN=*), intent(in) :: cMarker
  integer :: iBlock, iLon, iLat, iAlt, iNeu
  logical :: IsFound

  IsFound = .false.
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        do iAlt = -1, nAlts + 2
          do iNeu = 1, nSpecies
            if (ieee_is_nan(nDensityS(iAlt, iLon, iLat, iNeu, iBlock))) then
              write(*, *) 'Nan found in nDensityS : '
              write(*, *) cMarker
              write(*, *) iLon, iLat, iAlt, iProc, iNeu, iBlock
              IsFound = .true.
            endif
            if (nDensityS(iAlt, iLon, iLat, iNeu, iBlock) < 0.0) then
              write(*, *) 'Negative density found in nDensityS : '
              write(*, *) cMarker
              write(*, *) iLon, iLat, iAlt, iProc, iNeu, iBlock
              IsFound = .true.
            endif
          enddo
        enddo
      enddo
    enddo
  enddo

  if (IsFound) call stop_gitm("Stopping...")

end subroutine check_for_nans_neutrals

subroutine check_for_nans_temps(cMarker)

  use ModSizeGitm
  use ModGITM
  use ModPlanet
  use ieee_arithmetic

  implicit none

  character(LEN=*), intent(in) :: cMarker
  integer :: iBlock, iLon, iLat, iAlt, iNeu
  logical :: IsFound

  IsFound = .false.
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        do iAlt = -1, nAlts + 2
          if (ieee_is_nan(Temperature(iAlt, iLon, iLat, iBlock))) then
            write(*, *) 'Nan found in Temperature : '
            write(*, *) cMarker
            write(*, *) iLon, iLat, iAlt, iProc, iBlock
            IsFound = .true.
          endif
          if (ieee_is_nan(iTemperature(iAlt, iLon, iLat, iBlock))) then
            write(*, *) 'Nan found in iTemperature : '
            write(*, *) cMarker
            write(*, *) iLon, iLat, iAlt, iProc, iBlock
            IsFound = .true.
          endif
          if (ieee_is_nan(eTemperature(iAlt, iLon, iLat, iBlock))) then
            write(*, *) 'Nan found in eTemperature : '
            write(*, *) cMarker
            write(*, *) iLon, iLat, iAlt, iProc, iBlock
            IsFound = .true.
          endif
          ! Check for negative Temperatures:
          if (Temperature(iAlt, iLon, iLat, iBlock) < 0.0) then
            write(*, *) 'Negative found in Temperature : '
            write(*, *) cMarker
            write(*, *) iLon, iLat, iAlt, iProc, iBlock
            IsFound = .true.
          endif
          if (iTemperature(iAlt, iLon, iLat, iBlock) < 0.0) then
            write(*, *) 'Negative found in iTemperature : '
            write(*, *) cMarker
            write(*, *) iLon, iLat, iAlt, iProc, iBlock
            IsFound = .true.
          endif
          if (eTemperature(iAlt, iLon, iLat, iBlock) < 0.0) then
            write(*, *) 'Negative found in eTemperature : '
            write(*, *) cMarker
            write(*, *) iLon, iLat, iAlt, iProc, iBlock
            IsFound = .true.
          endif
        enddo
      enddo
    enddo
  enddo

  if (IsFound) call stop_gitm("Stopping...")

end subroutine check_for_nans_temps

subroutine correct_min_ion_density
  ! Corrects for ion densities below MinIonDensity

  use ModSizeGitm
  use ModGitm
  use ModInputs, only: minIonDensity, minIonDensityAdvect, iDebugLevel
  implicit none
  integer :: iBlock, iLon, iLat, iAlt, iIon

  if (minval(IDensityS(:, :, :, :, 1:nBlocks)) < MinIonDensity) then
    if (iDebugLevel > 5) &
      write(*, *) "low ion density found... replacing with min ion density"
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      do iIon = 1, nIons
        if (iIon > nIonsAdvect) then
          if (minval(IDensityS(:, :, :, iIon, iBlock)) < MinIonDensity) then
            do iLat = -1, nLats + 2
              do iLon = -1, nLons + 2
                do iAlt = -1, nAlts + 2
                  if (iDensityS(iAlt, iLon, iLat, iIon, iBlock) < MinIonDensity) then
                    if (iDebugLevel > 7) &
                      write(*, *) ' -> low density found in iDensityS : ', &
                      iLon, iLat, iAlt, iProc, iIon, iDensityS(iAlt, iLon, iLat, iIon, iBlock), &
                      MinIonDensity
                    iDensityS(iAlt, iLon, iLat, iIon, iBlock) = MinIonDensity
                  endif
                enddo
              enddo
            enddo
          endif
        else
          if (minval(IDensityS(:, :, :, iIon, iBlock)) < MinIonDensityAdvect) then
            do iLat = -1, nLats + 2
              do iLon = -1, nLons + 2
                do iAlt = -1, nAlts + 2
                  if (iDensityS(iAlt, iLon, iLat, iIon, iBlock) < MinIonDensityAdvect) then
                    if (iDebugLevel > 7) &
                      write(*, *) ' -> low density found in iDensityS : ', &
                      iLon, iLat, iAlt, iProc, iIon, iDensityS(iAlt, iLon, iLat, iIon, iBlock), &
                      MinIonDensity
                    iDensityS(iAlt, iLon, iLat, iIon, iBlock) = MinIonDensityAdvect
                  endif
                enddo
              enddo
            enddo
          endif
        endif
      enddo
    enddo
  endif

  return

end subroutine correct_min_ion_density
