! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine set_horizontal_bcs(iBlock)

  use ModSizeGitm
  use ModPlanet, only: nSpecies, nIons
  use ModInputs, only: LatStart, LatEnd, LonStart, LonEnd, GitmBCsDir, UseGitmBCs
  use ModReadGitm3d
  use ModGITM
  use ModGitmGeometry, only: Longitude_GB, Latitude_GB, is_domain_edge, &
                             iMinJ_, iMaxJ_, iMinK_, iMaxK_
  use ModTime, only: CurrentTime

  implicit none

  integer, intent(in) :: iBlock
  integer :: iAlt, iIon, iSpecies, iLat, iLon, iErr, iDir
  logical :: IsFirstTime = .true.

  character(len=nGitmVarCharLength), allocatable :: vars(:)
  ! --> declared in ModReadGitm3d --> real, allocatable :: GitmFileData(:,:)
  real, allocatable :: lonsBCs(:), latsBCs(:), altsBCs(:)
  integer :: nVars, nPoints, iPoint, iVar

  logical :: IsWestBC = .false.
  logical :: IsEastBC = .false.
  logical :: IsSouthBC = .false.
  logical :: IsNorthBC = .false.

  call report("set_horizontal_bcs", 2)

  if (IsFirstTime .and. UseGitmBCs) then

    iErr = 0

    call GitmSetDir(GitmBCsDir)
    call GetGitmFileList(iErr)
    if (iErr /= 0) then
      call stop_gitm("Error in trying to read GITM 3D Filelist in horizontal bcs")
    endif

    call GetGitmGeneralHeaderInfo(iErr)
    if (iErr /= 0) then
      call stop_gitm("Error in reading gitm header information in horizontal bcs")
    endif

    call GitmGetnVars(nVars)
    if (iErr /= 0) then
      call stop_gitm("Error in getting number of variables in horizontal bcs")
    endif

    allocate(vars(nVars))
    call GitmGetVars(vars)

    ! Need to calculate the number of boundary points.

    nPoints = 0

    ! Western Boundary
    if (is_domain_edge(iBlock, iMinJ_)) then
      nPoints = nPoints + (nAlts + 4)*(nLats + 4)*2
      IsWestBC = .true.
    endif

    ! Eastern Boundary
    if (is_domain_edge(iBlock, iMaxJ_)) then
      nPoints = nPoints + (nAlts + 4)*(nLats + 4)*2
      IsEastBC = .true.
    endif

    ! South Boundary
    if (is_domain_edge(iBlock, iMinK_)) then
      nPoints = nPoints + (nAlts + 4)*(nLons + 4)*2
      IsSouthBC = .true.
    endif

    ! North Boundary
    if (is_domain_edge(iBlock, iMaxK_)) then
      nPoints = nPoints + (nAlts + 4)*(nLons + 4)*2
      IsNorthBC = .true.
    endif

    call GitmSetnPointsToGet(nPoints)

    allocate(GitmFileData(nPoints, nVars))
    allocate(lonsBCs(nPoints))
    allocate(latsBCs(nPoints))
    allocate(altsBCs(nPoints))

    iPoint = 1

    if (IsWestBC) then
      do iLon = 0, -1, -1
        do iLat = -1, nLats + 2
          do iAlt = -1, nAlts + 2
            lonsBCs(iPoint) = Longitude_GB(iLon, iLat, iBlock)
            latsBCs(iPoint) = Latitude_GB(iLon, iLat, iBlock)
            altsBCs(iPoint) = Altitude_GB(iAlt, iLon, iLat, iBlock)
            iPoint = iPoint + 1
          enddo
        enddo
      enddo
    endif

    if (IsEastBC) then
      do iLon = nLons + 1, nLons + 2
        do iLat = -1, nLats + 2
          do iAlt = -1, nAlts + 2
            lonsBCs(iPoint) = Longitude_GB(iLon, iLat, iBlock)
            latsBCs(iPoint) = Latitude_GB(iLon, iLat, iBlock)
            altsBCs(iPoint) = Altitude_GB(iAlt, iLon, iLat, iBlock)
            iPoint = iPoint + 1
          enddo
        enddo
      enddo
    endif

    if (IsSouthBC) then
      do iLon = -1, nLons + 2
        do iLat = 0, -1, -1
          do iAlt = -1, nAlts + 2
            lonsBCs(iPoint) = Longitude_GB(iLon, iLat, iBlock)
            latsBCs(iPoint) = Latitude_GB(iLon, iLat, iBlock)
            altsBCs(iPoint) = Altitude_GB(iAlt, iLon, iLat, iBlock)
            iPoint = iPoint + 1
          enddo
        enddo
      enddo
    endif

    if (IsNorthBC) then
      do iLon = -1, nLons + 2
        do iLat = nLats + 1, nLats + 2
          do iAlt = -1, nAlts + 2
            lonsBCs(iPoint) = Longitude_GB(iLon, iLat, iBlock)
            latsBCs(iPoint) = Latitude_GB(iLon, iLat, iBlock)
            altsBCs(iPoint) = Altitude_GB(iAlt, iLon, iLat, iBlock)
            iPoint = iPoint + 1
          enddo
        enddo
      enddo
    endif

    if (iPoint > 1) then

      ! Convert to degrees and km
      lonsBCs = lonsBCs*360.0/twopi
      latsBCs = latsBCs*360.0/twopi
      altsBCs = altsBCs/1000.0

      call GitmSetGrid(lonsBCs, latsBCs, altsBCs)

    endif

    IsFirstTime = .false.

  endif

  if (UseGitmBCs) then

    call GitmUpdateTime(CurrentTime, iErr)
    if (iErr == 0) then
      call GitmGetData(GitmFileData)
    else
      write(*, *) 'Error in getting GITM data in set_horizontal_BCs!'
      call stop_gitm('Must Stop!')
    endif

    iPoint = 1

    if (IsWestBC) then
      do iLon = 0, -1, -1
        do iLat = -1, nLats + 2
          do iAlt = -1, nAlts + 2
            call set_horizontal_bcs_1point(iLon, iLat, iAlt, iBlock, iPoint)
            iPoint = iPoint + 1
          enddo
        enddo
      enddo
    endif

    if (IsEastBC) then
      do iLon = nLons + 1, nLons + 2
        do iLat = -1, nLats + 2
          do iAlt = -1, nAlts + 2
            call set_horizontal_bcs_1point(iLon, iLat, iAlt, iBlock, iPoint)
            iPoint = iPoint + 1
          enddo
        enddo
      enddo
    endif

    if (IsSouthBC) then
      do iLon = -1, nLons + 2
        do iLat = 0, -1, -1
          do iAlt = -1, nAlts + 2
            call set_horizontal_bcs_1point(iLon, iLat, iAlt, iBlock, iPoint)
            iPoint = iPoint + 1
          enddo
        enddo
      enddo
    endif

    if (IsNorthBC) then
      do iLon = -1, nLons + 2
        do iLat = nLats + 1, nLats + 2
          do iAlt = -1, nAlts + 2
            call set_horizontal_bcs_1point(iLon, iLat, iAlt, iBlock, iPoint)
            iPoint = iPoint + 1
          enddo
        enddo
      enddo
    endif

  else

    ! Western Boundary

    if (is_domain_edge(iBlock, iMinJ_)) then

      do iLon = 0, -1, -1

        do iSpecies = 1, nSpecies
          VerticalVelocity(:, iLon, :, iSpecies, iBlock) = &
            VerticalVelocity(:, iLon + 1, :, iSpecies, iBlock)
          nDensityS(:, iLon, :, iSpecies, iBlock) = &
            nDensityS(:, iLon + 1, :, iSpecies, iBlock)
        enddo

        Rho(:, iLon, :, iBlock) = &
          Rho(:, iLon + 1, :, iBlock)
        Temperature(:, iLon, :, iBlock) = &
          Temperature(:, iLon + 1, :, iBlock)
        iTemperature(:, iLon, :, iBlock) = &
          iTemperature(:, iLon + 1, :, iBlock)
        eTemperature(:, iLon, :, iBlock) = &
          eTemperature(:, iLon + 1, :, iBlock)

        do iIon = 1, nIons
          IDensityS(:, iLon, :, iIon, iBlock) = &
            IDensityS(:, iLon + 1, :, iIon, iBlock)
        enddo

        Velocity(:, iLon, :, iNorth_, iBlock) = &
          Velocity(:, iLon + 1, :, iNorth_, iBlock)
        Velocity(:, iLon, :, iEast_, iBlock) = &
          Velocity(:, iLon + 1, :, iEast_, iBlock)
        Velocity(:, iLon, :, iUp_, iBlock) = &
          Velocity(:, iLon + 1, :, iUp_, iBlock)

        iVelocity(:, iLon, :, iNorth_, iBlock) = &
          iVelocity(:, iLon + 1, :, iNorth_, iBlock)
        iVelocity(:, iLon, :, iEast_, iBlock) = &
          iVelocity(:, iLon + 1, :, iEast_, iBlock)
        iVelocity(:, iLon, :, iUp_, iBlock) = &
          iVelocity(:, iLon + 1, :, iUp_, iBlock)

      enddo
    endif

    if (is_domain_edge(iBlock, iMaxJ_)) then

      do iLon = nLons + 1, nLons + 2

        do iSpecies = 1, nSpecies
          VerticalVelocity(:, iLon, :, iSpecies, iBlock) = &
            VerticalVelocity(:, iLon - 1, :, iSpecies, iBlock)
          nDensityS(:, iLon, :, iSpecies, iBlock) = &
            nDensityS(:, iLon - 1, :, iSpecies, iBlock)
!              nDensityS(:,iLon,:,iSpecies,iBlock) = &
!                   2*nDensityS(:,iLon-1,:,iSpecies,iBlock) - &
!                   nDensityS(:,iLon-2,:,iSpecies,iBlock)
        enddo

        Rho(:, iLon, :, iBlock) = &
          Rho(:, iLon - 1, :, iBlock)
        Temperature(:, iLon, :, iBlock) = &
          Temperature(:, iLon - 1, :, iBlock)
        iTemperature(:, iLon, :, iBlock) = &
          iTemperature(:, iLon - 1, :, iBlock)
        eTemperature(:, iLon, :, iBlock) = &
          eTemperature(:, iLon - 1, :, iBlock)

!           Rho(:,iLon,:,iBlock) = &
!                2*Rho(:,iLon-1,:,iBlock) - &
!                Rho(:,iLon-2,:,iBlock)
!           Temperature(:,iLon,:,iBlock)= &
!                2*Temperature(:,iLon-1,:,iBlock) - &
!                Temperature(:,iLon-2,:,iBlock)
!           iTemperature(:,iLon,:,iBlock) = &
!                2*iTemperature(:,iLon-1,:,iBlock) - &
!                iTemperature(:,iLon-2,:,iBlock)
!           eTemperature(:,iLon,:,iBlock) = &
!                2*eTemperature(:,iLon-1,:,iBlock) - &
!                eTemperature(:,iLon-2,:,iBlock)

        do iIon = 1, nIons
          IDensityS(:, iLon, :, iIon, iBlock) = &
            IDensityS(:, iLon - 1, :, iIon, iBlock)
!              IDensityS(:,iLon,:,iIon,iBlock) = &
!                   2*IDensityS(:,iLon-1,:,iIon,iBlock) - &
!                   IDensityS(:,iLon-2,:,iIon,iBlock)
        enddo

        Velocity(:, iLon, :, iNorth_, iBlock) = &
          Velocity(:, iLon - 1, :, iNorth_, iBlock)
        Velocity(:, iLon, :, iEast_, iBlock) = &
          Velocity(:, iLon - 1, :, iEast_, iBlock)
        Velocity(:, iLon, :, iUp_, iBlock) = &
          Velocity(:, iLon - 1, :, iUp_, iBlock)

        iVelocity(:, iLon, :, iNorth_, iBlock) = &
          iVelocity(:, iLon - 1, :, iNorth_, iBlock)
        iVelocity(:, iLon, :, iEast_, iBlock) = &
          iVelocity(:, iLon - 1, :, iEast_, iBlock)
        iVelocity(:, iLon, :, iUp_, iBlock) = &
          iVelocity(:, iLon - 1, :, iUp_, iBlock)

      enddo
    endif

    ! Southern Boundary

    if (is_domain_edge(iBlock, iMinK_)) then

      do iLat = 0, -1, -1

        do iSpecies = 1, nSpecies
          VerticalVelocity(:, :, iLat, iSpecies, iBlock) = &
            VerticalVelocity(:, :, iLat + 1, iSpecies, iBlock)
          nDensityS(:, :, iLat, iSpecies, iBlock) = &
            nDensityS(:, :, iLat + 1, iSpecies, iBlock)
!              nDensityS(:,:,iLat,iSpecies,iBlock) = &
!                   2*nDensityS(:,:,iLat+1,iSpecies,iBlock)- &
!                   nDensityS(:,:,iLat+2,iSpecies,iBlock)
        enddo

        Rho(:, :, iLat, iBlock) = &
          Rho(:, :, iLat + 1, iBlock)
        Temperature(:, :, iLat, iBlock) = &
          Temperature(:, :, iLat + 1, iBlock)
!           Rho(:, :,iLat,iBlock) = &
!                2*Rho(:,:,iLat+1,iBlock) - &
!                Rho(:,:,iLat+2,iBlock)
!           Temperature(:,:,iLat,iBlock)= &
!                2*Temperature(:,:,iLat+1,iBlock)- &
!                Temperature(:,:,iLat+2,iBlock)
        iTemperature(:, :, iLat, iBlock) = iTemperature(:, :, iLat + 1, iBlock)
        eTemperature(:, :, iLat, iBlock) = eTemperature(:, :, iLat + 1, iBlock)

        do iIon = 1, nIons
          IDensityS(:, :, iLat, iIon, iBlock) = &
            IDensityS(:, :, iLat + 1, iIon, iBlock)
        enddo

        Velocity(:, :, iLat, iNorth_, iBlock) = &
          Velocity(:, :, iLat + 1, iNorth_, iBlock)
        Velocity(:, :, iLat, iEast_, iBlock) = &
          Velocity(:, :, iLat + 1, iEast_, iBlock)
        Velocity(:, :, iLat, iUp_, iBlock) = &
          Velocity(:, :, iLat + 1, iUp_, iBlock)

        iVelocity(:, :, iLat, iNorth_, iBlock) = &
          iVelocity(:, :, iLat + 1, iNorth_, iBlock)
        iVelocity(:, :, iLat, iEast_, iBlock) = &
          iVelocity(:, :, iLat + 1, iEast_, iBlock)
        iVelocity(:, :, iLat, iUp_, iBlock) = &
          iVelocity(:, :, iLat + 1, iUp_, iBlock)

      enddo
    endif

    if (is_domain_edge(iBlock, iMaxK_)) then

      do iLat = nLats + 1, nLats + 2

        do iSpecies = 1, nSpecies
          VerticalVelocity(:, :, iLat, iSpecies, iBlock) = &
            VerticalVelocity(:, :, iLat - 1, iSpecies, iBlock)
          nDensityS(:, :, iLat, iSpecies, iBlock) = &
            nDensityS(:, :, iLat - 1, iSpecies, iBlock)
!              nDensityS(:,:,iLat,iSpecies,iBlock) = &
!                   2*nDensityS(:,:,iLat-1,iSpecies,iBlock) - &
!                   nDensityS(:,:,iLat-2,iSpecies,iBlock)
        enddo

        Rho(:, :, iLat, iBlock) = &
          Rho(:, :, iLat - 1, iBlock)
        Temperature(:, :, iLat, iBlock) = &
          Temperature(:, :, iLat - 1, iBlock)
!           Rho(:, :,iLat,iBlock) = &
!                2*Rho(:,:,iLat-1,iBlock) - &
!                Rho(:,:,iLat-2,iBlock)
!           Temperature(:,:,iLat,iBlock)= &
!                2*Temperature(:,:,iLat-1,iBlock) - &
!                Temperature(:,:,iLat-2,iBlock)
        iTemperature(:, :, iLat, iBlock) = iTemperature(:, :, iLat - 1, iBlock)
        eTemperature(:, :, iLat, iBlock) = eTemperature(:, :, iLat - 1, iBlock)

        do iIon = 1, nIons
          IDensityS(:, :, iLat, iIon, iBlock) = &
            IDensityS(:, :, iLat - 1, iIon, iBlock)
        enddo

        Velocity(:, :, iLat, iNorth_, iBlock) = &
          Velocity(:, :, iLat - 1, iNorth_, iBlock)
        Velocity(:, :, iLat, iEast_, iBlock) = &
          Velocity(:, :, iLat - 1, iEast_, iBlock)
        Velocity(:, :, iLat, iUp_, iBlock) = &
          Velocity(:, :, iLat - 1, iUp_, iBlock)

        iVelocity(:, :, iLat, iNorth_, iBlock) = &
          iVelocity(:, :, iLat - 1, iNorth_, iBlock)
        iVelocity(:, :, iLat, iEast_, iBlock) = &
          iVelocity(:, :, iLat - 1, iEast_, iBlock)
        iVelocity(:, :, iLat, iUp_, iBlock) = &
          iVelocity(:, :, iLat - 1, iUp_, iBlock)

      enddo
    endif

  endif

end subroutine set_horizontal_bcs

subroutine set_horizontal_bcs_1point(iLon, iLat, iAlt, iBlock, iPoint)

  use ModPlanet
  use ModGITM
  use ModReadGitm3d

  implicit none

  integer, intent(in) :: iLon, iLat, iAlt, iBlock, iPoint
  integer :: iDir, iSpecies

  Rho(iAlt, iLon, iLat, iBlock) = GitmFileData(iPoint, iRho_)

  ! Densities:
  do iSpecies = 1, nSpeciesTotal
    NDensityS(iAlt, iLon, iLat, iSpecies, iBlock) = &
      GitmFileData(iPoint, iSpecies + iNeutralStart_ - 1)
  enddo
  do iSpecies = 1, nIons
    IDensityS(iAlt, iLon, iLat, iSpecies, iBlock) = &
      GitmFileData(iPoint, iSpecies + iIonStart_ - 1)
  enddo

  ! Need to calculate tempunit to get normalized temperature
  MeanMajorMass(iAlt, iLon, iLat, iBlock) = 0.0
  do iSpecies = 1, nSpeciesTotal
    MeanMajorMass(iAlt, iLon, iLat, iBlock) = &
      MeanMajorMass(iAlt, iLon, iLat, iBlock) + &
      Mass(iSpecies)*NDensityS(iAlt, iLon, iLat, iSpecies, iBlock)/ &
      sum(NDensityS(iAlt, iLon, iLat, :, iBlock))
  enddo
  TempUnit(iAlt, iLon, iLat, iBlock) = MeanMajorMass(iAlt, iLon, iLat, iBlock)/Boltzmanns_Constant

  ! Temperatures:
  Temperature(iAlt, iLon, iLat, iBlock) = &
    GitmFileData(iPoint, iTn_)/TempUnit(iAlt, iLon, iLat, iBlock)
  eTemperature(iAlt, iLon, iLat, iBlock) = GitmFileData(iPoint, iTe_)
  iTemperature(iAlt, iLon, iLat, iBlock) = GitmFileData(iPoint, iTe_ + 1)

  ! Velocities:
  do iDir = 1, 3
    Velocity(iAlt, iLon, iLat, iDir, iBlock) = &
      GitmFileData(iPoint, iVn_ + iDir - 1)
    iVelocity(iAlt, iLon, iLat, iDir, iBlock) = &
      GitmFileData(iPoint, iVi_ + iDir - 1)
  enddo
  ! Vertical Velocities:
  do iSpecies = 1, nSpecies
    VerticalVelocity(iAlt, iLon, iLat, iSpecies, iBlock) = &
      GitmFileData(iPoint, iVn_ + 3 + iSpecies - 1)
  enddo

end subroutine set_horizontal_bcs_1point

