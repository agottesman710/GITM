! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

!------------------------------------------------------------------------------
! $Id: get_location.f90,v 1.4 2013/10/12 04:01:00 kopmanis Exp $
!
! Author: Angeline G. Burrell (AGB), UMichigan, Jan 2013
!
! Modified: AGB, UMichigan, Feb 2013 - added BlockLocationIndex
!
! LocationIndex: A routine to retireve the longitude, latitude, and block
!                indeces for a specified location.  Shamelessly stolen from
!                another place in the GITM code and put in a subroutine so that
!                it can be used in multiple places.  Exit statements were
!                added to prevent additional cycling through do-loops.
!
! Inputs: LonFind = Desired longitude
!         LatFind = Desired latitude
!
! Outputs: iiBlock = Block index containing the desired location
!          iiLon   = Longitude index for LonFind
!          iiLat   = Latitude index for LatFind
!          rLon    = Longitude interpolation scaling factor
!          rLat    = Latitude interpolation scaling factor
!
! BlockLocationIndex: A routine just like LocationIndex, but for a specified
!                     block
!
! Inputs: LonFind = Desired Longitude
!         LatFind = Desired Latitude
!         iBlock  = Block index containing the desired longitude and latitude
!
! Outputs: iiLon   = Longitude index for LonFind
!          iiLat   = Latitude index for LatFind
!          rLon    = Longitude interpolation scaling factor
!          rLat    = Latitude interpolation scaling factor
!
! BlockAltIndex: A routine similar to BlockLocationIndex, but for a specified
!                altitude
!
! Inputs: AltFind = Desired Altitude
!         iBlock  = Block index containing the desired longitude and latitude
!         iLon    = Longitude index
!         iLat    = Latitude index
!
! Outputs: iiAlt  = Altitude index for AltFind
!          rAlt   = Altitude interpolation scaling factor
!------------------------------------------------------------------------------

subroutine LocationIndex(LonFind, LatFind, iiBlock, iiLon, iiLat, rLon, rLat)

  use ModGITM
  use ModGitmGeometry, only: CoordJ_GB, CoordK_GB, lonlat_to_coord

  real, intent(in) :: LonFind, LatFind
  integer, intent(out) :: iiBlock, iiLon, iiLat
  real, intent(out) :: rLon, rLat

  integer iBlock, iLon, iLat
  real :: CoordJFind, CoordKFind

  call lonlat_to_coord(LonFind, LatFind, CoordJFind, CoordKFind)

  iiBlock = -1
  iiLon = -1
  iiLat = -1

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle

    if ((CoordJ_GB(0, iBlock) + CoordJ_GB(1, iBlock))/2 <= CoordJFind .and. &
        (CoordJ_GB(nLons, iBlock) + CoordJ_GB(nLons + 1, iBlock))/2 > CoordJFind) then

      if ((CoordK_GB(0, iBlock) + CoordK_GB(1, iBlock))/2 <= CoordKFind .and. &
          (CoordK_GB(nLats, iBlock) + CoordK_GB(nLats + 1, iBlock))/2 > CoordKFind) then

        iiBlock = iBlock

        do iLon = 0, nLons
          if (CoordJ_GB(iLon, iBlock) <= CoordJFind .and. &
              CoordJ_GB(iLon + 1, iBlock) > CoordJFind) then
            iiLon = iLon
            rLon = 1.0 - (CoordJFind - CoordJ_GB(iLon, iBlock))/ &
                   (CoordJ_GB(iLon + 1, iBlock) - CoordJ_GB(iLon, iBlock))
            exit
          endif
        enddo

        do iLat = 0, nLats
          if (CoordK_GB(iLat, iBlock) <= CoordKFind .and. &
              CoordK_GB(iLat + 1, iBlock) > CoordKFind) then
            iiLat = iLat
            rLat = 1.0 - (CoordKFind - CoordK_GB(iLat, iBlock))/ &
                   (CoordK_GB(iLat + 1, iBlock) - CoordK_GB(iLat, iBlock))
            exit
          endif
        enddo

        if (iiLon >= 0 .and. iiLat >= 0) then
          exit
        endif
      endif
    endif
  enddo

end subroutine LocationIndex

subroutine BlockLocationIndex(LonFind, LatFind, iBlock, iiLon, iiLat, rLon, rLat)

  use ModGITM
  use ModGitmGeometry, only: CoordJ_GB, CoordK_GB, lonlat_to_coord

  real, intent(in) :: LonFind, LatFind
  integer, intent(in) :: iBlock
  integer, intent(out) :: iiLon, iiLat
  real, intent(out) :: rLon, rLat

  integer iLon, iLat
  real :: CoordJFind, CoordKFind

  call lonlat_to_coord(LonFind, LatFind, CoordJFind, CoordKFind)

  iiLon = -1
  iiLat = -1
  rLon = -1.0
  rLat = -1.0

  if ((CoordJ_GB(0, iBlock) + CoordJ_GB(1, iBlock))/2 <= CoordJFind .and. &
      (CoordJ_GB(nLons, iBlock) + CoordJ_GB(nLons + 1, iBlock))/2 > CoordJFind) then

    if ((CoordK_GB(0, iBlock) + CoordK_GB(1, iBlock))/2 <= CoordKFind .and. &
        (CoordK_GB(nLats, iBlock) + CoordK_GB(nLats + 1, iBlock))/2 > CoordKFind) then

      do iLon = 0, nLons
        if (CoordJ_GB(iLon, iBlock) <= CoordJFind .and. &
            CoordJ_GB(iLon + 1, iBlock) > CoordJFind) then
          iiLon = iLon
          rLon = 1.0 - (CoordJFind - CoordJ_GB(iLon, iBlock))/ &
                 (CoordJ_GB(iLon + 1, iBlock) - CoordJ_GB(iLon, iBlock))
          exit
        endif
      enddo

      do iLat = 0, nLats
        if (CoordK_GB(iLat, iBlock) <= CoordKFind .and. &
            CoordK_GB(iLat + 1, iBlock) > CoordKFind) then
          iiLat = iLat
          rLat = 1.0 - (CoordKFind - CoordK_GB(iLat, iBlock))/ &
                 (CoordK_GB(iLat + 1, iBlock) - CoordK_GB(iLat, iBlock))
          exit
        endif
      enddo
    endif
  endif

end subroutine BlockLocationIndex

subroutine BlockAltIndex(AltFind, iBlock, iLon, iLat, iAlt, rAlt)

  use ModGITM

  real, intent(in)     :: AltFind
  integer, intent(in)  :: iBlock, iLon, iLat
  integer, intent(out) :: iAlt
  real, intent(out)    :: rAlt

  integer jAlt

  iAlt = -1
  rAlt = -1.0

  do jAlt = 0, nAlts
    if (Altitude_GB(jAlt, iLon, iLat, iBlock) <= AltFind .and. &
        Altitude_GB(jAlt + 1, iLon, iLat, iBlock) > AltFind) then
      iAlt = jAlt
      rAlt = 1.0 - (AltFind - Altitude_GB(iAlt, iLon, iLat, iBlock)) &
             /(Altitude_GB(iAlt + 1, iLon, iLat, iBlock) &
               - Altitude_GB(iAlt, iLon, iLat, iBlock))
      exit
    endif
  enddo

end subroutine BlockAltIndex
