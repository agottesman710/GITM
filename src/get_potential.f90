! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine init_get_potential

  use ModGITM
  use ModTime
  use ModInputs
  use ModIEGITM
  use ModErrors
  use ModElectrodynamics, only: IEModel_

  implicit none

  integer :: iError = 0, iFile

  call report("init_get_potential", 2)

  allocate(IEModel_)
  IEModel_ = ieModel()

  call IEModel_%verbose(iDebugLevel)

  call IEModel_%efield_model(cPotentialModel)
  call IEModel_%aurora_model(cAuroralModel)

  ! Most likely do not need to change, use the default.
  call IEModel_%model_dir("extIE/")

  ! If we are using AMIE files, set north and south files:
  call IEModel_%filename_north(cAMIEFileNorth)
  call IEModel_%filename_south(cAMIEFileSouth)

  ! If we have a list of files, then set them this way:
  if (nAMIENorth > 0) then
    call IEModel_%nfiles_north(nAMIENorth)
    do iFile = 1, nAMIENorth
      call IEModel_%filename_list_north(iFile, cAMIEListNorth(iFile))
    enddo
  endif

  ! If we have a list of files, then set them this way:
  if (nAMIESouth > 0) then
    call IEModel_%nfiles_south(nAMIESouth)
    do iFile = 1, nAMIESouth
      call IEModel_%filename_list_south(iFile, cAMIEListSouth(iFile))
    enddo
  endif

  ! If there were errors picking settings, stop before initializing
  if (.not. isOk) then
    call set_error("Failed to initialize ieModel! Exiting!")
    call report_errors
    call stop_gitm("Error setting requested IEModel parameters, did not initialize.")
  endif

  ! Initialize the IE library after setting it up:
  call IEModel_%init()

  ! Set the time!
  call IEModel_%time_real(CurrentTime)

  ! Load in indices for the 0th time-step
  call set_ie_indices(IEModel_, CurrentTime)

  ! Check that correct indices are present:
  call IEModel_%check_indices

  call report("ieModel indices were checked", 5)

  ! If there were errors initializing, stop here
  if (.not. isOk) then
    call set_error("Failed to initialize ieModel! Exiting!")
    call report_errors
    call stop_gitm("Failed to initialize ieModel in get_potential. Check indices, probably.")
  endif

  ! Now run some checks on user's settings:
  if (iProc == 0) then
    if (IEModel_%iAurora_ == iOvationPrime_) then
      if (NormalizeAuroraToHP) &
        call raise_warning("You probably should not use NormalizeAuroraToHP and Ovation")

      if (UseIonAurora .and. IsKappaAurora) &
        call raise_warning("Kappa aurora & ion precipitation cannot be used simultaneously, yet.")
    endif
  endif

  if (IEModel_%iAurora_ /= iFRE_ .and. IEModel_%iAurora_ /= iFTA_ .and. NormalizeAuroraToHP) &
    call raise_warning("You probably should not be normalizing aurora with non-FRE models")

  if (iProc == 0) then
    if ((IEModel_%iAurora_ == iSwmfAur_) .and. &
        (.not. (UseWaveAurora .or. UseMonoAurora))) &
      call raise_warning( &
      "Using SWMF-coupled aurora, but only e- diffuse! Maybe change #AURORATYPES?")

    if (IEModel_%iAurora_ == iSwmfSpec_) then
      ! Options for SWMF Spectrum aurora
      if (.not. UseWaveAurora) &
        call raise_warning("SWMFSpec does not include wave precip. "// &
                           "Running without wave aurora is not recommended!")
      if (UseDiffuseAurora) &
        call raise_warning("SWMFSpec includes e- diffuse precip. "// &
                           "Recommend setting UseDiffuseAurora=False")
      if (UseMonoAurora) &
        call raise_warning("SWMFSpec includes e- monoenergetic precip. "// &
                           "Recommend setting UseMonoAurora=False")
      if (UseIonAurora) &
        call raise_warning("SWMFSpec includes Ion/Hyd precip. "// &
                           "Recommend setting UseIonAurora=False")
    endif
  endif

  if (cPlanet == "Earth") then
    if (IEModel_%iAurora_ == iZero_) &
      call raise_warning("!!!! Warning!!!! Running on Earth with no aurora!!! ")
    if (IEModel_%iEfield_ == iZero_) &
      call raise_warning("!!!! Warning!!!! Running on Earth with no high latitude potential!!! ")
  endif

  ! The SWMF aurora (from IE) is zero until the first coupling and can be
  ! zero for a while after it (CIMI): do not stop on zero aurora then.
  ! Done on all processors.
  if ((IEModel_%iAurora_ == iSwmfSpec_) .or. (IEModel_%iAurora_ == iSwmfAur_)) then
    if (.not. AllowAurWODiffuse) then
      AllowAurWODiffuse = .true. ! This is used in aurora
      if (iProc == 0) &
        call raise_warning("Overriding user inputs, setting AllowAurWODiffuse=True")
    endif
    if (doStopIfNoAurora) then
      doStopIfNoAurora = .false.
      if (iProc == 0) &
        call raise_warning("Overriding user inputs, setting doStopIfNoAurora=False")
    endif
  endif

  ! Initialize the grid:
  call IEModel_%nMlts(nLons + 4)
  call IEModel_%nLats(nLats + 4)

  call report("done with init_get_potential", 2)

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iError /= 0) call set_error("MPI Barrier falied in init_get_potential")

end subroutine init_get_potential

!--------------------------------------------------------------------
! get_potential
!--------------------------------------------------------------------

subroutine get_potential(iBlock)

  use ModGITM
  use ModTime
  use ModInputs
  use ModUserGITM
  use ModErrors
  use ModElectrodynamics, only: IEModel_, DynamoSolveLatBound
  use ModIndicesInterfaces
  use ModMpi
  use ModSources, only: eSpectralFlux, iSpectralFlux

  implicit none

  integer, intent(in) :: iBlock

  integer :: iError, iLat, iLon, iAlt, iPot, nPot, iDir, nDir = 1
  integer :: jBlock
  logical :: IsFirstTime = .true.
  logical, allocatable, save :: IsFirstPotential(:)  ! (nBlocksMax)
  logical, allocatable, save :: IsFirstAurora(:)     ! (nBlocksMax)
  integer :: iLastGrid = 0
  ! Aurora maxima of the blocks refreshed in the current call sequence
  ! (1 diffuse, 2 wave, 3 mono, 4 ion, 5 spectrum); checked by
  ! get_potential(0).
  integer, parameter :: nAuroraMax = 5
  real, allocatable, save :: AuroraMax_IB(:, :)       ! (nAuroraMax, nBlocksMax)
  logical, allocatable, save :: IsAuroraRefreshed_B(:) ! (nBlocksMax)
  real :: AuroraMax_I(nAuroraMax + 1)
  real :: mP, dis, TempWeight
  real :: LocalSumDiffPot, MeanDiffPot, LatBoundNow
  real :: PotentialMin_North, PotentialMin_South
  real :: PotentialMax_North, PotentialMax_South

  real, dimension(-1:nLons + 2, -1:nLats + 2) :: TempPotential2d
  real, dimension(-1:nLons + 2, -1:nLats + 2, 2) :: TempPotential, AMIEPotential
  real, dimension(-1:nLons + 2, -1:nLats + 2) :: Grid, dynamo, SubMLats, SubMLons
  real, dimension(-1:nLons + 2, -1:nLats + 2) :: lats, mlts, EFlux
  real, dimension(-1:nLons + 2, -1:nLats + 2) :: polarCap
  real :: by, bz, CuspLat, CuspMlt

  logical :: UAl_UseGridBasedEIE

  call start_timing("get_potential")
  call report("get_potential", 2)

  if (.not. allocated(IsFirstPotential)) then
    allocate(IsFirstPotential(nBlocksMax), IsFirstAurora(nBlocksMax), &
             AuroraMax_IB(nAuroraMax, nBlocksMax), IsAuroraRefreshed_B(nBlocksMax))
    IsFirstPotential = .true.
    IsFirstAurora = .true.
    AuroraMax_IB = 0.0
    IsAuroraRefreshed_B = .false.
  endif

  iError = 0

  if (index(cPlanet, "Earth") == 0) then

    potential = 0.0
    ! Constant for every block (as before the transposition, when the array
    ! had no block index): initialize.f90 calls get_potential(1) only, and the
    ! t=0 output must see 0.0001 in all blocks.
    ElectronEnergyFluxDiffuse(:, :, :) = 0.0001
    return

  endif

  ! After AMR changed the grid every block refreshes its potential and aurora
  if (iLastGrid /= iNewGrid) then
    IsFirstPotential = .true.
    IsFirstAurora = .true.
    iLastGrid = iNewGrid
  endif

  ! get_potential(0): the reductions over all blocks, called by every
  ! processor after its block loop (also by processors without blocks), so
  ! that every processor makes the same collective calls and the results do
  ! not depend on the number of blocks per processor.
  if (iBlock == 0) then

    ! The cross polar cap potential: the extremes over every local block,
    ! reduced across processors.

    ! Same per-processor semantics as the single-block code: 0 if no local
    ! block qualifies, otherwise the extreme over the qualifying blocks.
    PotentialMax_North = -huge(1.0)
    PotentialMin_North = huge(1.0)
    PotentialMax_South = -huge(1.0)
    PotentialMin_South = huge(1.0)

    do jBlock = 1, nBlocks
      if (Unused_B(jBlock)) cycle
      if (maxval(Mlatitude(:, :, :, jBlock)) > 45.0) then
        PotentialMax_North = max(PotentialMax_North, &
                                 maxval(MagnetosphericPotential(:, :, :, jBlock))/1000.0)
        PotentialMin_North = min(PotentialMin_North, &
                                 minval(MagnetosphericPotential(:, :, :, jBlock))/1000.0)
      endif
      if (minval(Mlatitude(:, :, :, jBlock)) < -45.0) then
        PotentialMax_South = max(PotentialMax_South, &
                                 maxval(MagnetosphericPotential(:, :, :, jBlock))/1000.0)
        PotentialMin_South = min(PotentialMin_South, &
                                 minval(MagnetosphericPotential(:, :, :, jBlock))/1000.0)
      endif
    enddo
    if (PotentialMax_North == -huge(1.0)) PotentialMax_North = 0.0
    if (PotentialMin_North == huge(1.0)) PotentialMin_North = 0.0
    if (PotentialMax_South == -huge(1.0)) PotentialMax_South = 0.0
    if (PotentialMin_South == huge(1.0)) PotentialMin_South = 0.0

    call get_min_value_across_pes(PotentialMin_North)
    call get_max_value_across_pes(PotentialMax_North)
    call get_min_value_across_pes(PotentialMin_South)
    call get_max_value_across_pes(PotentialMax_South)

    ! Volt -> kV
    CPCPn = (PotentialMax_North - PotentialMin_North)
    CPCPs = (PotentialMax_South - PotentialMin_South)

    if (iDebugLevel >= 1) &
      write(*, *) "==> CPC Potential (North, South): ", CPCPn, CPCPs

    if ((CPCPn == 0) .and. (CPCPs == 0)) then
      if (doStopIfNoPotential) then
        call set_error("CPCP is zero and model is not zero! Must Stop!")
        call report_errors
        call stop_gitm("Stopping in get_potential")
      endif
    endif

    ! Stop if a requested aurora is zero everywhere. The aurora is refreshed
    ! in the same call sequence on every processor, so the check runs only
    ! then.
    AuroraMax_I = 0.0
    do jBlock = 1, nBlocks
      if (.not. IsAuroraRefreshed_B(jBlock)) cycle
      AuroraMax_I(1:nAuroraMax) = &
        max(AuroraMax_I(1:nAuroraMax), AuroraMax_IB(:, jBlock))
      AuroraMax_I(nAuroraMax + 1) = 1.0
    enddo
    IsAuroraRefreshed_B = .false.
    call MPI_ALLREDUCE(MPI_IN_PLACE, AuroraMax_I, nAuroraMax + 1, MPI_REAL, &
                       MPI_MAX, iCommGITM, iError)
    if (AuroraMax_I(nAuroraMax + 1) > 0.0 .and. doStopIfNoAurora) then
      if (AuroraMax_I(1) == 0 .and. UseDiffuseAurora) &
        call stop_no_aurora("Diffuse")
      if (AuroraMax_I(2) == 0 .and. UseWaveAurora) call stop_no_aurora("Wave")
      if (AuroraMax_I(3) == 0 .and. UseMonoAurora) call stop_no_aurora("Mono")
      if (AuroraMax_I(4) == 0 .and. UseIonAurora) call stop_no_aurora("Ion")
      ! CIMI gives no precipitation for the first few iterations
      if (AuroraMax_I(5) == 0 .and. UseSpectrumAurora) &
        call stop_no_aurora("Spectrum")
    endif

    call end_timing("get_potential")
    RETURN
  endif

  ! Grid might be reset by calc_electrodynamics
  call IEModel_%nMlts(nLons + 4)
  call IEModel_%nLats(nLats + 4)

  if (floor((tSimulation - dt)/DtPotential) /= &
      floor((tsimulation)/DtPotential) .or. IsFirstPotential(iBlock)) then

    call IEModel_%time_real(CurrentTime)

    call report("Getting Potential", 1)
    call set_ie_indices(IEModel_, CurrentTime)

    Potential(:, :, :, iBlock) = 0.0
    DynamoPotential(:, :, :, iBlock) = 0.0
    do iAlt = -1, nAlts + 2

      call iemodel_%grid( &
        MLT(iAlt, -1:nLons + 2, -1:nLats + 2, iBlock), &
        MLatitude(iAlt, -1:nLons + 2, -1:nLats + 2, iBlock))

      if (.not. isOk) then
        call set_error("Error in routine get_potential (SetGrid):")
        call report_errors
        call stop_gitm("Stopping in get_potential")
      endif

      if (iDebugLevel > 1 .and. iAlt == 1) &
        write(*, *) "==> Getting IE potential"

      TempPotential = 0.0
      TempPotential2d = 0.0

      call iemodel_%get_potential(TempPotential2d)
      TempPotential(:, :, 1) = TempPotential2d
      MagnetosphericPotential(iAlt, :, :, iBlock) = TempPotential2d

      if (.not. isOk) then
        call set_error("Error in routine get_potential (getting potential):")
        call report_errors
        call stop_gitm("Stopping in get_potential")
      endif

      nDir = 1

      if (UseDynamo .and. .not. Is1D) then
        dynamo = 0.0
        call get_dynamo_potential( &
          MLongitude(iAlt, -1:nLons + 2, -1:nLats + 2, iBlock), &
          MLatitude(iAlt, -1:nLons + 2, -1:nLats + 2, iBlock), dynamo)
        DynamoPotential(iAlt, :, :, iBlock) = dynamo

        ! Set latitude boundary between region of high lat convection
        ! and region of neutral wind dyanmo based on if SWMF potential
        ! is being used:
        if (DynamoFracPotentialCutoff > 0.0) then
          ! Dynamic boundary: track the dynamo solve boundary so the blend
          ! region matches where the dynamo was actually solved. Otherwise
          ! the gap between the solve boundary and DynamoHighLatBoundary
          ! blends convection toward an unsolved dynamo (=0).
          LatBoundNow = DynamoSolveLatBound
        else if (IsFramework) then
          LatBoundNow = 45.
        else
          LatBoundNow = DynamoHighLatBoundary
        endif

        if (doDynamoLatBlend) then
          ! Latitude blend: linearly ramp from convection to dynamo over a
          ! 20 deg band equatorward of LatBoundNow.
          do iDir = 1, nDir
            do iLat = -1, nLats + 2
              do iLon = -1, nLons + 2
                if (abs(MLatitude(iAlt, iLon, iLat, iBlock)) < LatBoundNow) then
                  dis = (LatBoundNow - &
                         abs(MLatitude(iAlt, iLon, iLat, iBlock)))/20.0
                  if (dis > 1.0) then
                    TempPotential(iLon, iLat, iDir) = dynamo(iLon, iLat)
                  else
                    TempPotential(iLon, iLat, iDir) = &
                      (1.0 - dis)*TempPotential(iLon, iLat, iDir) + &
                      dis*dynamo(iLon, iLat)
                  endif
                endif
              enddo
            enddo
          enddo
        else
          ! No blend: simply add the dynamo potential to the high-latitude
          ! convection potential.
          do iDir = 1, nDir
            TempPotential(:, :, iDir) = TempPotential(:, :, iDir) + dynamo(:, :)
          enddo
        endif

      endif

      Potential(iAlt, :, :, iBlock) = TempPotential(:, :, 1)
      if (UseTwoAMIEPotentials) then
        PotentialY(iAlt, :, :, iBlock) = TempPotential(:, :, 2)
      else
        PotentialY(iAlt, :, :, iBlock) = Potential(iAlt, :, :, iBlock)
      endif

      !----------------------------------------------
      ! Another example of user output

      if (iAlt == 1) then

        UserData2d(1, 1:nLons, 1:nLats, 1, iBlock) = &
          TempPotential(1:nLons, 1:nLats, 1)/1000.0
      endif

    enddo

    IsFirstPotential(iBlock) = .false.

  endif

  ! -----------------------------------------------------
  ! Now get the aurora.
  ! This assumes that the field lines are basically
  ! vertical starting at the bottom of the model.
  ! -----------------------------------------------------

  if (floor((tSimulation - dt)/DtAurora) /= &
      floor((tsimulation)/DtAurora) .or. IsFirstAurora(iBlock)) then

    call report("Getting Aurora", 1)

    ! The aurora is mapped from the magnetic grid at the IE reference
    ! altitude, the same altitude used for the dynamo potential
    iAlt = iAltIERef

    call iemodel_%grid( &
      MLT(iAlt, -1:nLons + 2, -1:nLats + 2, iBlock), &
      MLatitude(iAlt, -1:nLons + 2, -1:nLats + 2, iBlock))

    ElectronEnergyFluxDiffuse(:, :, iBlock) = 0.0
    ElectronEnergyFluxWave(:, :, iBlock) = 0.0
    ElectronEnergyFluxMono(:, :, iBlock) = 0.0
    IonEnergyFlux(:, :, iBlock) = 0.0
    ElectronAverageEnergyWave(:, :, iBlock) = 3.0
    ElectronAverageEnergyDiffuse(:, :, iBlock) = 3.0
    ElectronAverageEnergyMono(:, :, iBlock) = 10.0
    IonAverageEnergy(:, :, iBlock) = 10.0

    IsAuroraRefreshed_B(iBlock) = .true.
    AuroraMax_IB(:, iBlock) = 0.0

    ! The full precipitation spectrum (SWMF), used in aurora
    if (UseSpectrumAurora) then
      call IEModel_%get_aurora_spectrum(eSpectralFlux(:, :, :, iBlock), &
                                        iSpectralFlux(:, :, :, iBlock))
      where (eSpectralFlux(:, :, :, iBlock) < 0.) &
        eSpectralFlux(:, :, :, iBlock) = 0.
      where (iSpectralFlux(:, :, :, iBlock) < 0.) &
        iSpectralFlux(:, :, :, iBlock) = 0.
      ! Checked over all blocks after the last block:
      AuroraMax_IB(5, iBlock) = maxval(eSpectralFlux(:, :, :, iBlock))
    endif

    if (UseDiffuseAurora) then
      ! The diffuse electron aurora (#AURORATYPES UseDiffuseAurora, on by
      ! default; the SWMF spectrum aurora includes it)
      call ieModel_%get_aurora(ElectronEnergyFluxDiffuse(:, :, iBlock), &
                               ElectronAverageEnergyDiffuse(:, :, iBlock))

      if (.not. isOk) then
        call set_error("Error in routine get_potential (getting aurora):")
        call report_errors
        call stop_gitm("Stopping in get_potential")
      endif

      ! Sometimes, in AMIE, things get messed up in the Average energy,
      ! so go through and fix some of these (Also checked in aurora.f90.)
      if (iDebugLevel > 1) then
        do iLat = -1, nLats + 2
          do iLon = -1, nLons + 2
            if (ElectronAverageEnergyDiffuse(iLon, iLat, iBlock) < 0.0) then
              ElectronAverageEnergyDiffuse(iLon, iLat, iBlock) = 0.1
              write(*, *) "ave e i,j Negative : ", iLon, iLat, &
                ElectronAverageEnergyDiffuse(iLon, iLat, iBlock)
            endif
            if (ElectronAverageEnergyDiffuse(iLon, iLat, iBlock) > 100.0) then
              write(*, *) "ave e i,j Positive : ", iLon, iLat, &
                ElectronAverageEnergyDiffuse(iLon, iLat, iBlock)
              ElectronAverageEnergyDiffuse(iLon, iLat, iBlock) = 0.1
            endif
          enddo
        enddo
      endif

      ! Check to see if there is any Diffuse aurora and stop if there is none:
      ! (checked over all blocks after the last block, see below)
      AuroraMax_IB(1, iBlock) = maxval(ElectronEnergyFluxDiffuse(:, :, iBlock))

      ! Adjust the Average Energy of the Diffuse Aurora, if desired:
      if (iDebugLevel > 1) write(*, *) '=> Adjusting average energy of the aurora : ', AveEFactor
      ElectronAverageEnergyDiffuse(:, :, iBlock) = &
        ElectronAverageEnergyDiffuse(:, :, iBlock)*AveEFactor
    endif

    ! -----------------------------
    ! Ion, Wave- & Mono- aurora
    ! -----------------------------

    if (UseWaveAurora) then
      call IEModel_%get_electron_wave_aurora(ElectronEnergyFluxWave(:, :, iBlock), &
                                             ElectronAverageEnergyWave(:, :, iBlock))
      ! Checked over all blocks after the last block:
      AuroraMax_IB(2, iBlock) = maxval(ElectronEnergyFluxWave(:, :, iBlock))
    endif

    if (UseMonoAurora) then
      call IEModel_%get_electron_mono_aurora(ElectronEnergyFluxMono(:, :, iBlock), &
                                             ElectronAverageEnergyMono(:, :, iBlock))
      ! Checked over all blocks after the last block:
      AuroraMax_IB(3, iBlock) = maxval(ElectronEnergyFluxMono(:, :, iBlock))
    endif

    if (UseIonAurora) then
      call IEModel_%get_ion_diffuse_aurora(IonEnergyFlux(:, :, iBlock), &
                                           IonAverageEnergy(:, :, iBlock))
      ! Checked over all blocks after the last block:
      AuroraMax_IB(4, iBlock) = maxval(IonEnergyFlux(:, :, iBlock))
    endif

    ! -----------------------------
    ! Cusp, if desired
    ! -----------------------------

    if (UseCusp) then

      lats = abs(MLatitude(iAlt, -1:nLons + 2, -1:nLats + 2, iBlock))

      if (maxval(lats) > 50) then

        mlts = mod(MLT(iAlt, -1:nLons + 2, -1:nLats + 2, iBlock) + 24.0, 24.0)

        by = iemodel_%needImfBy
        bz = iemodel_%needImfBz

        ! If we are in the southern hemisphere, reverse by:
        if (lats(nLons/2, nLats/2) < 0.0) by = -by

        if (bz > 0) then
          ! Newell et al., 1988:
          CuspLat = 77.2 + 0.11*bz
          ! Asai et al., Earth Planets Space, 2005:
          CuspMlt = 11.755 + 0.169*by
        else
          ! Asai et al., Earth Planets Space, 2005:
          CuspMlt = 11.949 + 0.0826*by
          ! Zhang et al., JGR, 2005:
          if (Bz > -10) then
            CuspLat = 77.2 + 1.1*bz
          else
            CuspLat = 21.7*exp(0.1*bz) + 58.2
          endif
        endif

        ! Typical values are:
        !   - electron average energy = 30-100 eV (< 220 eV)
        !   - electron energy flux = 1-2 ergs/cm2/s
        !   - ion average energy = 300 - 3000 keV
        !   - ion energy flux = ~ 6x less than electrons

        EFlux = CuspEFlux* &
                exp(-abs(lats - CuspLat)/CuspLatHalfWidth)* &
                exp(-abs(mlts - CuspMlt)/CuspMltHalfWidth)

        do iLat = -1, nLats + 2
          do iLon = -1, nLons + 2
            if (EFlux(iLon, iLat) > 0.1) then
              ElectronEnergyFluxDiffuse(iLon, iLat, iBlock) = EFlux(iLon, iLat)
              ElectronAverageEnergyDiffuse(iLon, iLat, iBlock) = CuspAveE
            endif
          enddo
        enddo

      endif

    endif

    if (iDebugLevel > 0) &
      write(*, *) "==> Max, electron_ave_ene : ", &
      maxval(ElectronAverageEnergyDiffuse(:, :, iBlock)), &
      maxval(ElectronEnergyFluxDiffuse(:, :, iBlock))

    IsFirstAurora(iBlock) = .false.

  endif

  ! -----------------------------
  ! Polar Rain, if desired
  ! -----------------------------

  if (UsePolarRain) then

    ! Get the polar cap - this variable is 1 if it is the polar cap and 0 is not
    call IEModel_%get_polarcap(polarCap)

    ! Then, if we are in the polar cap, fill in the energy flux with values
    ! entered by the user in the UAM.in file
    ! Typical values of polar rain are [Newell et al., 1990]:
    ! aveE ~ 80 - 110 eV
    ! eflux ~ 0.01 - 0.1 ergs/cm2/s for nominal events; 1.0 for extreme events
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        if (polarCap(iLon, iLat) > 0 .and. &
            ElectronEnergyFluxDiffuse(iLon, iLat, iBlock) < 0.1) then
          ElectronEnergyFluxDiffuse(iLon, iLat, iBlock) = polarRainEFlux
          ElectronAverageEnergyDiffuse(iLon, iLat, iBlock) = polarRainAveE
        endif
      enddo
    enddo

  endif

  call end_timing("get_potential")

contains
  !==========================================================================
  subroutine stop_no_aurora(NameAurora)
    character(len=*), intent(in) :: NameAurora
    !------------------------------------------------------------------------
    call set_error(NameAurora//" Aurora is zero and it was requested! Must Stop!")
    call report_errors
    call stop_gitm("Stopping in get_potential")
  end subroutine stop_no_aurora
  !==========================================================================
end subroutine get_potential

subroutine get_dynamo_potential(lons, lats, pot)

  use ModGITM
  use ModInputs, only: iDebugLevel, DynamoHighLatBoundary
  use ModElectrodynamics

  implicit none

  real, dimension(-1:nLons + 2, -1:nLats + 2), intent(in) :: lons
  real, dimension(-1:nLons + 2, -1:nLats + 2), intent(in) :: lats
  real, dimension(-1:nLons + 2, -1:nLats + 2), intent(out) :: pot

  integer :: iLon, iLat, iL, iM
  real    :: dM, dL, LatIn, LonIn, iError

  logical :: IsFound

  pot = 0.0

  IsFound = .false.

  do iLat = -1, nLats + 2
    do iLon = -1, nLons + 2

      LatIn = lats(iLon, iLat)
      LonIn = mod(lons(iLon, iLat) + 360.0, 360.0)

      IsFound = .false.

      if (abs(LatIn) <= MagLatMC(nMagLons, nMagLats)) then

        iM = 1
        do while (iM < nMagLons + 1)
          iL = 1
          do while (iL < nMagLats)

            !\
            ! Check to see if the point is within the current cell
            !/

            if (LatIn < MagLatMC(iM, iL + 1) .and. &
                LatIn >= MagLatMC(iM, iL) .and. &
                LonIn < MagLonMC(iM + 1, iL) .and. &
                LonIn >= MagLonMC(iM, iL)) then

              dM = (LonIn - MagLonMC(iM, iL))/ &
                   (MagLonMC(iM + 1, iL) - MagLonMC(iM, iL))

              dL = (LatIn - MagLatMC(iM, iL))/ &
                   (MagLatMC(iM, iL + 1) - MagLatMC(iM, iL))

              pot(iLon, iLat) = &
                (1.0 - dM)*(1.0 - dL)*DynamoPotentialMC(iM, iL) + &
                (1.0 - dM)*(dL)*DynamoPotentialMC(iM, iL + 1) + &
                (dM)*(dL)*DynamoPotentialMC(iM + 1, iL + 1) + &
                (dM)*(1.0 - dL)*DynamoPotentialMC(iM + 1, iL)

              iL = nMagLats
              iM = nMagLons

              IsFound = .true.

            endif

            iL = iL + 1

          enddo

          iM = iM + 1

        enddo

        ! Check for near pole (only reachable if DynamoHighLatBoundary > 88)
        if (.not. IsFound) then

          if (LatIn > 88.0) then
            IsFound = .true.
            pot(iLon, iLat) = sum(DynamoPotentialMC(:, nMagLats))/(nMagLons + 1)
          endif

          if (LatIn < -88.0) then
            IsFound = .true.
            pot(iLon, iLat) = sum(DynamoPotentialMC(:, 1))/(nMagLons + 1)
          endif

        endif

      endif

      if (.not. IsFound) then
        if (abs(LatIn) < MagLatMC(nMagLons, nMagLats)) &
          write(*, *) "=====> get_dynamo_potential: Could not find point : ", &
          LatIn, LonIn, DynamoHighLatBoundary, &
          MagLatMC(nMagLons, nMagLats)
        pot(iLon, iLat) = 0.0
      endif

    enddo

  enddo

end subroutine get_dynamo_potential

! Subroutine to automatically set indices for the given IEModel
! Will need updateing when HPn/s are introduced
subroutine set_ie_indices(IEModel_, TimeIn)

  use ModKind
  use ModIndicesInterfaces
  use ModIEGITM, only: ieModel
  ! use ModElectrodynamics, only: ieModel_
  use ModErrors
  use ModTime, only: EndTime !could pull current time too, but better to be explicit
  use ModInputs, only: TimeDelayHighLat, DoSeparateHPI, UseVariableInputs

  implicit none

  type(ieModel), intent(inout) :: IEModel_
  real, intent(in) :: TimeIn

  integer :: iError = 0
  real    :: val

  if (IEModel_%doReadMHD) then

    ! Values change thru time, this is the default
    if (UseVariableInputs) then

      call read_MHDIMF_Indices_new( &
        iError, &
        TimeIn + TimeDelayHighLat, &
        EndTime + TimeDelayHighLat)

      if (iError /= 0) call set_error("Issue reading IMF file in get_potential")

      call get_IMF_Bz(TimeIn + TimeDelayHighLat, val, iError)
      if (val < -40.0) val = -40.0
      if (val > 40.0) val = 40.0
      call IEModel_%imfBz(val)

      call get_IMF_By(TimeIn, val, iError)
      if (val < -40.0) val = -40.0
      if (val > 40.0) val = 40.0
      call IEModel_%imfBy(val)

      call get_SW_V(TimeIn, val, iError)
      if (val < -1500.0) val = -1500.0
      if (val > 1500.0) val = 1500.0
      call IEModel_%swV(val)

      call get_SW_N(TimeIn, val, iError)
      if (val > 80) val = 50
      call IEModel_%swN(val)

    else ! Indices are single-valued. These are user-provided in input file
      call get_IMF_Bz(val, iError)
      call IEModel_%imfBz(val)

      call get_IMF_By(val, iError)
      call IEModel_%imfBy(val)

      call get_SW_V(val, iError)
      call IEModel_%swV(val)

      call get_SW_N(val, iError)
      call IEModel_%swN(val)

    endif

    if (iError /= 0 .or. .not. isOk) then
      call set_error("IMF values could not be set!")
      return
    endif
  endif

  if (IEModel_%doReadSME) then
    ! read_sme works differently, it reads the entire file, always. So does not
    ! need to be called again.

    call get_AU(TimeIn, val, iError)
    call IEModel_%au(val)
    call get_AL(TimeIn, val, iError)
    call IEModel_%al(val)

    if (iError /= 0 .or. .not. isOk) then
      call set_error("In set_ie_indices SME values could not be set!")
      return
    endif
  endif

  if (IEModel_%doReadHPI) then

    if (.not. ieModel_%useAeForHp) then
      call read_NOAAHPI_Indices_new(iError, &
                                    TimeIn + TimeDelayHighLat, &
                                    EndTime + TimeDelayHighLat, &
                                    DoSeparateHPI)

      if (iError /= 0) call set_error("HPI values could not be read.")

    endif

    if (DoSeparateHPI) then
      call get_HPI_N(TimeIn, val, iError)
      call IEModel_%hpN(val)
      call get_hpi_S(TimeIn, val, iError)
      call IEModel_%hpS(val)
    endif

    call get_HPI(TimeIn, val, iError)
    call IEModel_%hp(val)

    if (iError /= 0 .or. .not. isOk) then
      call set_error("HPI values could not be set!")
      return
    endif
  endif

  if (IEModel_%doReadKP) then
    ! I don't think there's a way to set KP unless you use a single value. No time:
    call get_KP(val, iError)
    call IEModel_%kp(val)

    if (iError /= 0 .or. .not. isOk) then
      call set_error("KP values could not be set!")
      return
    endif
  endif

end subroutine set_ie_indices
