! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine init_iri

  use EUA_ModIri90, ONLY: iri90

  use ModGITM
  use ModInputs
  use ModConstants
  use ModPlanet
  use ModTime

  implicit none

  ! iri variables

  !  character, dimension(1:80) :: ccirnm, ursinm

  integer :: iBlock, iAlt, iLat, iLon, iIon

  call report("init_iri", 1)

  do iBlock = 1, nBlocks
    iTemperature(:, :, :, iBlock) = 200.0
    eTemperature(:, :, :, iBlock) = 200.0
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        do iAlt = -1, nAlts + 2

          IDensityS(iAlt, iLon, iLat, :, iBlock) = 1.0

          IDensityS(iAlt, iLon, iLat, nIons, iBlock) = 0.0
          do iIon = 1, nIons - 1
            IDensityS(iAlt, iLon, iLat, nIons, iBlock) = &
              IDensityS(iAlt, iLon, iLat, nIons, iBlock) + &
              IDensityS(iAlt, iLon, iLat, iIon, iBlock)
          enddo

        enddo
      enddo
    enddo

  enddo

end subroutine init_iri
