! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine initialize_gitm(TimeIn)

  use ModGITM
  use ModInputs
  use ModConstants
  use ModPlanet
  use ModRates
  use ModTime
  use ModEUV
  use ModIndicesInterfaces
  use ModReadGitm3d
  use ModKind, ONLY: Real8_
  use ModCO2Fomichev, only: initialize_fomichev_cooling
  use ModB107, only: read_b107
  use ModGitmBatl, only: iProcFirst
  use ModGitmGeometry, only: set_block_geometry, Longitude_GB, Latitude_GB
  use ModGitmHorizOps, only: UAM_Gradient

  implicit none


  real(Real8_), intent(in) :: TimeIn
  integer :: iLat, iAlt, iBlock, iSpecies, iLon, iError, nAltsMean, iilon, iilat, iDir

  real :: TempAve
  real :: TempDiff
  real :: InvScaleHeightS(-1:nLons + 2, -1:nLats + 2)

  real :: LogRho(-1:nLons + 2, -1:nLats + 2), NewSumRho(-1:nLons + 2, -1:nLats + 2)
  real :: GradAlt_CD(nAlts, nLons, nLats, 3)

  real :: TempUnit_const, t, h, meanaltzero, altdiff, dAlt

  logical :: IsThere, IsOk, IsDone, IsFirstTime = .true.


  ! These are for setting initial conditions from a GITM run:
  character(len=nGitmVarCharLength), allocatable :: vars(:)
  real, allocatable :: lonsICs(:), latsICs(:), altsICs(:)
  integer :: nPoints, iPoint, nVars

  !----------------------------------------------------------------------------

  !! Sorry but this is a double-negative
  !! This checks to see if the planet is not, not Titan.
  !! That is to say, it checks to see if this is actually Titan.

  if (.not. (index(cPlanet, "Titan") == 0)) then
    call init_radcooling
  endif

  if (.not. IsFirstTime) return

  IsFirstTime = .false.

  call start_timing("initialize")
  call report("initialize", 1)

  if (UseB107) call read_b107(cB107File)

  ! ------------------------------------------------------------------------
  ! initialize stuff
  ! ------------------------------------------------------------------------

  if (TimeIn /= CurrentTime) then
    CurrentTime = TimeIn
    call time_real_to_int(CurrentTime, iTimeArray)
    call fix_vernal_time
  endif

  call get_f107(CurrentTime, f107, iError)
  call get_f107a(CurrentTime, f107a, iError)

  call init_grid

  ! Several blocks per processor (BATL) are verified decomposition
  ! invariant for Earth; #GITMBCS keeps global per-boundary state.
  if (nBlocks > 1 .and. UseGitmBCs) &
    call stop_gitm("#GITMBCS cannot run with more than one block per processor")

  if (DoRestart) then
    call read_inputs(trim(restartInDir)//"/header.rst")
    call set_inputs
    call read_restart(restartInDir)
    call init_msis
!     if (UsePerturbation) call user_create_perturbation
  endif

  call set_RrTempInd

  inquire(file='GITM.STOP', EXIST=IsThere)
  if (IsThere .and. iProc == 0) then
    open(iOutputUnit_, file='GITM.STOP', status='OLD')
    close(iOutputUnit_, status='DELETE')
  endif

  !\
  ! Initialize the EUV wave spectrum
  !/

  call init_euv

  Gravity_GB = 0.0

  if (.not. DoRestart) then

    if (UseStretchedAltitude) then
      call init_altitude
    else

      ! A uniform grid spans AltMin to AltMax literally, with no default
      ! top to fall back on
      if (AltMax <= AltMin) then
        write(*, *) 'A uniform grid needs an AltMax above AltMin in #ALTITUDE.'
        write(*, *) 'AltMin, AltMax (km) : ', AltMin/1000.0, AltMax/1000.0
        call stop_gitm('Incorrect altitude range for a uniform grid')
      endif

      if (UseTopography) then
        if (AltMin > 1.0) then
          write(*, *) 'When using topography, the minimum altitude'
          write(*, *) 'must be zero.  Stopping...'
          call stop_gitm('Incorrect minimum altitude')
        endif
        altzero = 0.0
        call init_topography

        meanAltZero = sum(altzero(:, :, 1:nBlocks))/(nlons*nlats*nblocks)
        altdiff = AltMinUniform - meanAltZero
        naltsmean = floor(nalts - nalts*((AltMax - AltMinUniform)/(AltMax)))

        do iBlock = 1, nBlocks
          if (Unused_B(iBlock)) cycle
          do iLat = -1, nLats + 2
            do iLon = -1, nLons + 2
              iiLon = min(max(iLon, 1), nLons)
              iilat = min(max(iLat, 1), nLats)

              do iAlt = -1, nAltsmean

                dAlt = (AltMinUniform - AltZero(iiLon, iiLat, iBlock))/nAltsmean
                Altitude_GB(iAlt, iLon, iLat, iBlock) = &
                  AltZero(iiLon, iiLat, iBlock) + ialt*dAlt
              enddo

            enddo
          enddo

          dAlt = (AltMax - AltMinUniform)/(nAlts - naltsmean)

          do iAlt = 1, (nAlts + 2) - naltsmean
            Altitude_GB(iAlt + naltsmean, :, :, 1:nBlocks) = &
              AltMinUniform + iAlt*dAlt
          enddo
        enddo

      else
        ! Uniform grid
        do iAlt = -1, nAlts + 2
          Altitude_GB(iAlt, :, :, 1:nBlocks) = &
            AltMin + (iAlt - 0.5)*(AltMax - AltMin)/nAlts
        enddo
      endif

    endif
  endif

  ! The altitude column shared by the blocks (used for blocks created by AMR
  ! and for the quantities that depend on altitude only). Processors without
  ! blocks get it from the lowest ranked processor with blocks.
  IsThere = .false.
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    AltitudeColumn_G = Altitude_GB(:, 1, 1, iBlock)
    IsThere = .true.
    exit
  enddo
  call bcast_column(AltitudeColumn_G, IsThere)

  ! Vertical and horizontal cell sizes, radial distance, gravity, cell
  ! volumes and gradient coefficients of every block
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    call set_block_geometry(iBlock)
  enddo

  if (iDebugLevel > 2) then
    do iAlt = -1, nAlts + 2
      write(*, *) "===>Altitude : ", &
        iAlt, Altitude_GB(iAlt, 1, 1, 1), RadialDistance_GB(iAlt, 1, 1, 1), &
        Gravity_GB(iAlt, 1, 1, 1)
    enddo
  endif

  if (UseTopography) then
     !!! What about the maxi tricks ??? Why is that there???
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      call UAM_gradient(Altitude_GB(:, :, :, iBlock), GradAlt_CD, iBlock)
      dAltDLon_CB(:, :, :, iBlock) = GradAlt_CD(:, :, :, iEast_)
      dAltDLat_CB(:, :, :, iBlock) = GradAlt_CD(:, :, :, iNorth_)
    enddo
  else
    dAltDLon_CB = 0.
    dAltDLat_CB = 0.
  endif

  call init_heating_efficiency

!! Some Titan-Specific Startup Routines here (Regardless of Restart or Not)

  if (.not. (index(cPlanet, "Titan") == 0)) then
    call init_magheat
    call init_isochem
    call init_aerosol
  endif

  if (.not. (index(cPlanet, "Mars") == 0)) then
    call init_isochem
  endif

  !if (.not. DoRestart .and. .not. UseGitmBCs) then
  if (.not. DoRestart) then

    Potential = 0.0
    Velocity = 0.0
    IVelocity = 0.0
    VerticalVelocity = 0.0

    if (UseMsis) then
      call init_msis
    else

      TempUnit_const = 1.*Mass(1)/Boltzmanns_Constant
      TempAve = (TempMax + TempMin)/2/TempUnit_const
      TempDiff = (TempMax - TempMin)/2/TempUnit_const

      do iBlock = 1, nBlocks
        if (Unused_B(iBlock)) cycle

        do iAlt = -1, nAlts + 2
          call get_temperature(0.0, 0.0, Altitude_GB(iAlt, 1, 1, iBlock), t, h)
          Temperature(iAlt, :, :, iBlock) = t/TempUnit_const
          eTemperature(iAlt, :, :, iBlock) = t
          iTemperature(iAlt, :, :, iBlock) = t
        enddo

        do iAlt = -1, nAlts + 2

          Rho(iAlt, :, :, iBlock) = 0.0

          NewSumRho = 0.0

          do iSpecies = 1, nSpecies

            InvScaleHeightS = -Gravity_GB(iAlt, :, :, iBlock)* &
                              Mass(iSpecies)/ &
                              (Temperature(iAlt, :, :, iBlock)*TempUnit_const* &
                               Boltzmanns_Constant)

            if (iAlt < 2) then
              LogNS(iAlt, :, :, iSpecies, iBlock) = &
                -(Altitude_GB(iAlt, :, :, iBlock) - AltMin) &
                *InvScaleHeightS + LogNS0(iSpecies)
            elseif (iAlt > 1 .and. iAlt < nAlts + 2) then
              LogNS(iAlt, :, :, iSpecies, iBlock) = &
                LogNS(iAlt - 1, :, :, iSpecies, iBlock) &
                - (Altitude_GB(iAlt, :, :, iBlock) &
                   - Altitude_GB(iAlt - 1, :, :, iBlock))*InvScaleHeightS &
                - (Temperature(iAlt + 1, :, :, iBlock) &
                   - Temperature(iAlt - 1, :, :, iBlock)) &
                /(2.0*Temperature(iAlt, :, :, iBlock))
            else
              LogNS(iAlt, :, :, iSpecies, iBlock) = &
                LogNS(iAlt - 1, :, :, iSpecies, iBlock) &
                - (Altitude_GB(iAlt, :, :, iBlock) &
                   - Altitude_GB(iAlt - 1, :, :, iBlock))*InvScaleHeightS &
                - (Temperature(iAlt, :, :, iBlock) &
                   - Temperature(iAlt - 1, :, :, iBlock)) &
                /(Temperature(iAlt, :, :, iBlock))
            endif

            NewSumRho = NewSumRho + &
                        Mass(iSpecies)*exp(LogNS(iAlt, :, :, iSpecies, iBlock))

          enddo

          do iSpecies = 1, nSpecies

            NDensityS(iAlt, :, :, iSpecies, iBlock) = &
              exp(LogNS(iAlt, :, :, iSpecies, iBlock))

            NDensity(iAlt, :, :, iBlock) = NDensity(iAlt, :, :, iBlock) + &
                                           NDensityS(iAlt, :, :, iSpecies, iBlock)

            Rho(iAlt, :, :, iBlock) = Rho(iAlt, :, :, iBlock) + &
                                      Mass(iSpecies)*NDensityS(iAlt, :, :, iSpecies, iBlock)

          enddo

        enddo

      enddo

    endif

    if (UseIRI .and. IsEarth) then
      call init_iri
    else
      if (IsEarth) then
        do iBlock = 1, nBlocks
          if (Unused_B(iBlock)) cycle
          IDensityS(:, :, :, :, iBlock) = 1.00e8
          IDensityS(:, :, :, ie_, iBlock) = 1.00e8*(nIons - 1)
          eTemperature(:, :, :, iBlock) = 500.0
          iTemperature(:, :, :, iBlock) = 500.0
        enddo
      endif
    endif

  endif

  if (UseGitmBCs) then

    iError = 0

    call GitmSetDir(GitmBCsDir)
    call GetGitmFileList(iError)
    if (iError /= 0) then
      call stop_gitm("Error in trying to read GITM 3D Filelist in horizontal bcs")
    endif

    call GetGitmGeneralHeaderInfo(iError)
    if (iError /= 0) then
      call stop_gitm("Error in reading gitm header information in horizontal bcs")
    endif

    call GitmGetnVars(nVars)
    if (iError /= 0) then
      call stop_gitm("Error in getting number of variables in horizontal bcs")
    endif

    allocate(vars(nVars))
    call GitmGetVars(vars)

    ! Need to calculate the number of boundary points.

    nPoints = (nAlts + 4)*(nLats + 4)*(nLons + 4)
    call GitmSetnPointsToGet(nPoints)

    allocate(GitmFileData(nPoints, nVars))
    allocate(lonsICs(nPoints))
    allocate(latsICs(nPoints))
    allocate(altsICs(nPoints))

    iPoint = 1
    iBlock = 1
    do iAlt = -1, nAlts + 2
      do iLat = -1, nLats + 2
        do iLon = -1, nLons + 2
          lonsICs(iPoint) = Longitude_GB(iLon, iLat, iBlock)
          latsICs(iPoint) = Latitude_GB(iLon, iLat, iBlock)
          altsICs(iPoint) = Altitude_GB(iAlt, iLon, iLat, iBlock)
          iPoint = iPoint + 1
        enddo
      enddo
    enddo

    ! Convert to degrees and km
    lonsICs = lonsICs*360.0/twopi
    latsICs = latsICs*360.0/twopi
    altsICs = altsICs/1000.0

    call GitmSetGrid(lonsICs, latsICs, altsICs)

    call GitmUpdateTime(TimeIn, iError)
    if (iError == 0) then
      call GitmGetData(GitmFileData)
    else
      write(*, *) 'Error in getting GITM data in initialize!'
      call stop_gitm('Must Stop!')
    endif

    iPoint = 1
    do iAlt = -1, nAlts + 2
      do iLat = -1, nLats + 2
        do iLon = -1, nLons + 2
          call set_horizontal_bcs_1point(iLon, iLat, iAlt, iBlock, iPoint)
          iPoint = iPoint + 1
        enddo
      enddo
    enddo

    deallocate(vars, GitmFileData, lonsICs, latsICs, altsICs)
    call GitmShutDown

    if (DoCheckForNans) then
      call check_for_nans_ions("Set ICs 3DGITM")
      call check_for_nans_neutrals("Set ICs 3DGITM")
      call check_for_nans_temps("Set ICs 3DGITM")
    endif

  endif

  if (UseHmeTides) then
    call init_hme
    call update_hme_tides
    call modify_initial_after_tides
  endif

  if (UseFileTides) then
    call init_file_tides
    call update_file_tides
    call modify_initial_after_tides
  endif

  ! Use the same altitude for all IE (ionospheric electrodynamics)
  ! Map requested value to nearest GITM altitude
  iAltIERef = minloc(abs(AltitudeColumn_G(1:nAlts) - IEReferenceAlt*1000.0), 1)
  AltIERef = AltitudeColumn_G(iAltIERef)
  if ((iProc == 0) .and. (iDebugLevel >= 2)) write(*, *) &
    '=> IE reference altitude (km), requested / used / index : ', &
    IEReferenceAlt, AltIERef/1000.0, iAltIERef

  call init_b0

  ! calc_ion_v starts from the previous step's IVelocityPar, which is not in
  ! restart files. Rebuild it (only where B has values)
  if (DoRestart .and. maxval(B0(:, :, :, iMag_, 1:nBlocks)) > 0.0) then
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      do iDir = 1, 3
        where (B0(:, :, :, iMag_, iBlock) > 0.0)
          IVelocityPar(:, :, :, iDir, iBlock) = &
            sum(IVelocity(:, :, :, 1:3, iBlock)*B0(:, :, :, 1:3, iBlock), dim=4)* &
            B0(:, :, :, iDir, iBlock)/B0(:, :, :, iMag_, iBlock)**2
        elsewhere
          IVelocityPar(:, :, :, iDir, iBlock) = 0.0
        end where
      enddo
    enddo
  endif

  if (IsEarth) then
    call report("subsolr", 2)
    call SUBSOLR(iTimeArray(1), iJulianDay, iTimeArray(4), &
                 iTimeArray(5), iTimeArray(6), SubsolarLatitude, &
                 SubsolarLongitude)
  else
    call get_subsolar(CurrentTime, VernalTime, &
                      SubsolarLongitude, SubsolarLatitude)
  endif

  call init_get_potential
  ! The auroral energy bins are needed before the first aurora call (the
  ! SWMF coupling uses them for the spectrum from IE)
  call init_energy_deposition

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    call calc_physics(iBlock)
  enddo

  if (UseDynamo .and. .not. Is1D) then
    call UA_calc_electrodynamics(iLon, iLat)
  else
    call UA_calc_electrodynamics_1d
  endif
  ! In the SWMF there are no IE values before the first coupling: the
  ! potential and aurora are set when UA runs
  if (.not. IsFramework) then
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      call get_potential(iBlock)
    enddo
    call get_potential(0)
  endif

  if (.not. Is1D) call exchange_messages_sphere

  call calc_pressure

  ! The iLon and iLat are dummy variables...
  ! Do not initialize GITM's electrodynamics yet within SWMF
  ! if (.not. IsFramework) call UA_calc_electrodynamics(iLon, iLat)

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    call calc_eddy_diffusion_coefficient(iBlock)
    call calc_rates(iBlock)
  enddo

  if (UseCO2FomichevCooling) then
    if (IsEarth) then
      call initialize_fomichev_cooling()
    else if (iProc == 0) then
      write(*, *) ' WARNING: Fomichev CO2 cooling is only implemented for Earth.'
    endif
  endif

  call end_timing("initialize")


contains
  !============================================================================
  subroutine bcast_column(Column_G, IsSet)

    ! Copy Column_G from iProcFirst to the processors where IsSet is false
    ! (those without blocks). Processors with blocks keep their own values.

    use ModMpi

    real, intent(inout) :: Column_G(-1:nAlts + 2)
    logical, intent(in) :: IsSet

    real :: Buffer_G(-1:nAlts + 2)
    integer :: iError
    !--------------------------------------------------------------------------
    Buffer_G = Column_G
    call MPI_BCAST(Buffer_G, nAlts + 4, MPI_REAL, iProcFirst, iCommGITM, iError)
    if (.not. IsSet) Column_G = Buffer_G

  end subroutine bcast_column
  !============================================================================
end subroutine initialize_gitm
