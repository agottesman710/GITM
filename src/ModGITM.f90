! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModGITM

  use ModSizeGitm
  use ModPlanet

  implicit none

  real :: dt = 0.0

  integer :: iCommGITM, iProc, nProcs
  integer :: iCommGlobal
  integer :: iCommSAMI0
  integer :: SamiMaster, numgitm, numsami

  ! The horizontal geometry (positions, lengths) is in ModGitmGeometry
  real, allocatable :: Altitude_GB(:, :, :, :)
  ! The altitude column shared by all blocks (no topography); blocks
  ! created by AMR get their Altitude_GB from it (set_block_geometry)
  real :: AltitudeColumn_G(-1:nAlts + 2) = 0.0
  real, allocatable :: dAlt_GB(:, :, :, :)
  real, allocatable :: RadialDistance_GB(:, :, :, :)
  real, allocatable :: InvRadialDistance_GB(:, :, :, :)
  real, allocatable :: Gravity_GB(:, :, :, :)
  real, allocatable :: CellVolume(:, :, :, :)

  ! RCMR
  real :: f107_est, f107a_est, f107_msis, f107a_msis
  real :: PhotoElectronHeatingEfficiency_est, EDC_est(1, 1)
  integer :: Sat_Loc

  ! Topography
  real, allocatable :: dAltDLon_CB(:, :, :, :)
  real, allocatable :: dAltDLat_CB(:, :, :, :)

  ! 3D grid arrays are (alt, lon, lat, [comp/species,] iBlock).
  ! 2D horizontal arrays are (lon, lat, iBlock). Every grid-shaped module
  ! array carries a trailing block index sized nBlocksMax.
  real, allocatable :: Altzero(:, :, :)

  real, allocatable :: Rho(:, :, :, :)
  real, allocatable :: ColumnIntegralRho(:, :, :, :)
  real, allocatable :: Temperature(:, :, :, :)
  real, allocatable :: Pressure(:, :, :, :)
  real, allocatable :: NDensity(:, :, :, :)
  real, allocatable :: eTemperature(:, :, :, :)
  real, allocatable :: ITemperature(:, :, :, :)
  real, allocatable :: IPressure(:, :, :, :)
  real, allocatable :: ePressure(:, :, :, :)

  real, allocatable :: SpeciesDensity(:, :, :, :, :)
  real, allocatable :: SpeciesDensityOld(:, :, :, :, :)

  real, allocatable :: LogRhoS(:, :, :, :, :)
  real, allocatable :: LogNS(:, :, :, :, :)
  real, allocatable :: VerticalVelocity(:, :, :, :, :)

  real, allocatable :: NDensityS(:, :, :, :, :)

  real, allocatable :: IDensityS(:, :, :, :, :)
  real, allocatable :: IRIDensity(:, :, :, :, :)

  real, allocatable :: VTEC(:, :, :)

  real, allocatable :: Gamma(:, :, :, :)

  real, allocatable :: KappaTemp(:, :, :, :)
  real, allocatable :: Ke(:, :, :, :)
  real, allocatable :: dKe(:, :, :, :)

  ! JMB:  06/24/2016
  real, dimension(nSpecies) :: ThermalDiffCoefS

  real, allocatable, dimension(:, :, :) :: &
    SurfaceAlbedo, SurfaceTemp, SubsurfaceTemp, tinertia, &
    dSubsurfaceTemp, dSurfaceTemp

  real, allocatable :: cp(:, :, :, :)
  real, allocatable :: ViscCoef(:, :, :, :)
  real, allocatable :: ViscCoefS(:, :, :, :, :)

  real, allocatable, dimension(:, :, :, :) :: &
    MeanIonMass, MeanMajorMass

  real, allocatable, dimension(:, :, :, :) :: &
    e_gyro, i_gyro

  real, allocatable :: Collisions(:, :, :, :, :)
  real, allocatable :: IonCollisions(:, :, :, :, :, :)

  real, allocatable :: B0(:, :, :, :, :)
  real, allocatable :: MLatitude(:, :, :, :)
  real, allocatable :: MLT(:, :, :, :)
  real, allocatable :: MLongitude(:, :, :, :)
  real, allocatable :: DipAngle(:, :, :, :)
  real, allocatable :: sinDipAngle(:, :, :, :)
  real, allocatable :: DecAngle(:, :, :, :)

  real, allocatable :: b0_d1(:, :, :, :, :)
  real, allocatable :: b0_d2(:, :, :, :, :)
  real, allocatable :: b0_d3(:, :, :, :, :)
  real, allocatable :: b0_e1(:, :, :, :, :)
  real, allocatable :: b0_e2(:, :, :, :, :)
  real, allocatable :: b0_e3(:, :, :, :, :)
  real, allocatable :: b0_cD(:, :, :, :)
  real, allocatable :: b0_Be3(:, :, :, :)

  real, allocatable :: cMax_GDB(:, :, :, :, :)

  real, allocatable :: IonDrag(:, :, :, :, :)

  ! JMB:  07/13/2017
  ! 2nd Order Viscosity Terms
  real, allocatable :: Viscosity(:, :, :, :, :)
  ! Added this for the Vertical Winds.  Calculated in calc_sources
  ! and used in add_sources
  real, allocatable :: VerticalViscosityS(:, :, :, :, :)

  ! AGB: Added pressure gradient
  real, allocatable :: IonPressureGradient(:, :, :, :, :)

  real, allocatable :: VerticalIonDrag(:, :, :, :, :)

  real, allocatable :: Potential(:, :, :, :), PotentialY(:, :, :, :)
  ! Separate potentials (now with a block index):
  real, allocatable :: MagnetosphericPotential(:, :, :, :), DynamoPotential(:, :, :, :)

  real, allocatable, dimension(:, :, :, :, :) :: &
    ExB, EField

  real, allocatable, dimension(:, :, :) :: &
    ElectronEnergyFluxDiffuse, ElectronAverageEnergyDiffuse, &
    ElectronEnergyFluxMono, ElectronAverageEnergyMono, &
    ElectronEnergyFluxWave, ElectronAverageEnergyWave, &
    IonEnergyFlux, IonAverageEnergy

  real, allocatable :: Velocity(:, :, :, :, :)
  real, allocatable :: IVelocity(:, :, :, :, :)
  real, allocatable :: DivIVelocity(:, :, :, :)
  real, allocatable :: IVelocityPar(:, :, :, :, :), IVelocityPerp(:, :, :, :, :)

  logical            :: isFirstGlow = .True.
  logical            :: isInitialGlow

  real, allocatable :: Emissions(:, :, :, :, :)

  real, allocatable :: vEmissionRate(:, :, :, :, :)

  real, allocatable :: PhotoElectronDensity(:, :, :, :, :)
  real, allocatable :: PhotoElectronRate(:, :, :, :, :)
  real, allocatable :: PhotoEFluxU(:, :, :, :, :)
  real, allocatable :: PhotoEFluxD(:, :, :, :, :)

  real, allocatable :: PhotoEFluxTotal(:, :, :, :, :)

  real, dimension(nPhotoBins)                 :: PhotoEBins
  real, allocatable :: TempUnit(:, :, :, :)

  real, allocatable :: LocalTime(:, :, :)

  real :: SubsolarLatitude, SubsolarLongitude

  integer :: iAltIERef = 1 ! index
  real :: AltIERef = 0.0 ! Altitude, in m
  real :: MagneticPoleColat, MagneticPoleLon
  real :: CPCPn, CPCPs
  real :: HemisphericPowerNorth, HemisphericPowerSouth
  real :: HemisphericPowerNorth_diffuse, HemisphericPowerSouth_diffuse
  real :: HemisphericPowerNorth_wave, HemisphericPowerSouth_wave
  real :: HemisphericPowerNorth_mono, HemisphericPowerSouth_mono
  real :: HemisphericPowerNorth_ion, HemisphericPowerSouth_ion
  real :: SunDeclination

  ! For WP-GITM: horizontal mean values at GITM's lower boundary
  real :: MeanTempBc, MeanVelBc_D(2), LocalMeanTempBc, LocalMeanVelBc_D(2), &
          LocalSumVolume, SumVolume

  integer, parameter :: iEast_ = 1, iNorth_ = 2, iUp_ = 3, iMag_ = 4
  integer, parameter :: iVIN_ = 1, iVEN_ = 2, iVEI_ = 3

contains
  !=========================================================================
  subroutine init_mod_gitm

    if (allocated(Altitude_GB)) RETURN

    ! Block usage and the coordinates are set when the grid is built, so
    ! init_grid calls this routine before it builds the grid
    allocate(Unused_B(nBlocksMax))
    Unused_B = .true.
    allocate(Altitude_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(dAlt_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(RadialDistance_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(InvRadialDistance_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(Gravity_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(CellVolume(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(dAltDLon_CB(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(dAltDLat_CB(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(Rho(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(ColumnIntegralRho(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(Temperature(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(Pressure(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(NDensity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(eTemperature(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(ITemperature(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(IPressure(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(ePressure(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(SpeciesDensity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nSpeciesAll, nBlocksMax), source=0.0)
    allocate(SpeciesDensityOld(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nSpeciesAll, nBlocksMax), source=0.0)
    allocate(LogRhoS(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                     nSpecies, nBlocksMax), source=0.0)
    allocate(LogNS(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                   nSpecies, nBlocksMax), source=0.0)
    allocate(VerticalVelocity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                              nSpecies, nBlocksMax), source=0.0)
    allocate(NDensityS(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                       nSpeciesTotal, nBlocksMax), source=0.0)
    allocate(IDensityS(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                       nIons, nBlocksMax), source=0.0)
    allocate(IRIDensity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                        nIons, nBlocksMax), source=0.0)
    allocate(Gamma(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(KappaTemp(0:nAlts + 1, nLons, nLats, nBlocksMax), source=0.0)
    allocate(Ke(0:nAlts + 1, nLons, nLats, nBlocksMax), source=0.0)
    allocate(dKe(0:nAlts + 1, nLons, nLats, nBlocksMax), source=0.0)
    allocate(cp(-1:nAlts + 2, nLons, nLats, nBlocksMax), source=0.0)
    allocate(B0(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 4, nBlocksMax), source=0.0)
    allocate(MLatitude(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(MLongitude(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(DipAngle(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(sinDipAngle(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(DecAngle(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(b0_d1(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(b0_d2(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(b0_d3(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(b0_e1(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(b0_e2(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(b0_e3(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(b0_cD(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(b0_Be3(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(cMax_GDB(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, 3, nBlocksMax), source=0.0)
    allocate(IonPressureGradient(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(Potential(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(MagnetosphericPotential(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(DynamoPotential(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(PotentialY(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(Velocity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(IVelocity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(DivIVelocity(1:nAlts, 1:nLons, 1:nLats, nBlocksMax), source=0.0)
    allocate(IVelocityPar(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(IVelocityPerp(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(Emissions(nAlts, nLons, nLats, nEmissions, nBlocksMax), source=0.0)
    allocate(vEmissionRate(nAlts, nLons, nLats, nEmissionWavelengths, nBlocksMax), source=0.0)
    allocate(PhotoElectronDensity(nAlts, nLons, nLats, nPhotoBins, nBlocksMax), source=0.0)
    allocate(PhotoElectronRate(nAlts, nLons, nLats, nPhotoBins, nBlocksMax), source=0.0)
    allocate(PhotoEFluxU(nAlts, nLons, nLats, nPhotoBins, nBlocksMax), source=0.0)
    allocate(PhotoEFluxD(nAlts, nLons, nLats, nPhotoBins, nBlocksMax), source=0.0)
    allocate(PhotoEFluxTotal(nAlts, nLons, nLats, 2, nBlocksMax), source=0.0)

    allocate(Altzero(nLons, nLats, nBlocksMax), source=0.0)
    allocate(VTEC(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(SurfaceAlbedo(nLons, nLats, nBlocksMax), source=0.0)
    allocate(SurfaceTemp(nLons, nLats, nBlocksMax), source=0.0)
    allocate(SubsurfaceTemp(nLons, nLats, nBlocksMax), source=0.0)
    allocate(tinertia(nLons, nLats, nBlocksMax), source=0.0)
    allocate(dSubsurfaceTemp(nLons, nLats, nBlocksMax), source=0.0)
    allocate(dSurfaceTemp(nLons, nLats, nBlocksMax), source=0.0)
    allocate(ViscCoef(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax), source=0.0)
    allocate(ViscCoefS(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, 1:nSpecies, nBlocksMax), source=0.0)
    allocate(MeanIonMass(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(MeanMajorMass(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(e_gyro(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(i_gyro(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(Collisions(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(IonCollisions(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                           nIons, nSpecies, nBlocksMax), source=0.0)
    allocate(MLT(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(IonDrag(1:nAlts, 1:nLons, 1:nLats, 3, nBlocksMax), source=0.0)
    allocate(Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, 3, nBlocksMax), source=0.0)
    allocate(VerticalViscosityS(0:nAlts + 1, 1:nLons, 1:nLats, 1:nSpecies, nBlocksMax), source=0.0)
    allocate(VerticalIonDrag(1:nAlts, 1:nLons, 1:nLats, nSpecies, nBlocksMax), source=0.0)
    allocate(ExB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(EField(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax), source=0.0)
    allocate(ElectronEnergyFluxDiffuse(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(ElectronAverageEnergyDiffuse(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(ElectronEnergyFluxMono(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(ElectronAverageEnergyMono(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(ElectronEnergyFluxWave(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(ElectronAverageEnergyWave(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(IonEnergyFlux(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(IonAverageEnergy(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(TempUnit(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)
    allocate(LocalTime(-1:nLons + 2, -1:nLats + 2, nBlocksMax), source=0.0)

  end subroutine init_mod_gitm
  !=========================================================================
  subroutine clean_mod_gitm

    if (.not. allocated(Altitude_GB)) RETURN
    deallocate(Unused_B)
    deallocate(Altitude_GB)
    deallocate(dAlt_GB)
    deallocate(RadialDistance_GB)
    deallocate(InvRadialDistance_GB)
    deallocate(Gravity_GB)
    deallocate(CellVolume)
    deallocate(dAltDLon_CB)
    deallocate(dAltDLat_CB)
    deallocate(Rho)
    deallocate(ColumnIntegralRho)
    deallocate(Temperature)
    deallocate(Pressure)
    deallocate(NDensity)
    deallocate(eTemperature)
    deallocate(ITemperature)
    deallocate(IPressure)
    deallocate(ePressure)
    deallocate(SpeciesDensity)
    deallocate(SpeciesDensityOld)
    deallocate(LogRhoS)
    deallocate(LogNS)
    deallocate(VerticalVelocity)
    deallocate(NDensityS)
    deallocate(IDensityS)
    deallocate(IRIDensity)
    deallocate(Gamma)
    deallocate(KappaTemp)
    deallocate(Ke)
    deallocate(dKe)
    deallocate(cp)
    deallocate(B0)
    deallocate(MLatitude)
    deallocate(MLongitude)
    deallocate(DipAngle)
    deallocate(DecAngle)
    deallocate(b0_d1)
    deallocate(b0_d2)
    deallocate(b0_d3)
    deallocate(b0_e1)
    deallocate(b0_e2)
    deallocate(b0_e3)
    deallocate(b0_cD)
    deallocate(b0_Be3)
    deallocate(cMax_GDB)
    deallocate(IonPressureGradient)
    deallocate(Potential)
    deallocate(PotentialY)
    deallocate(Velocity)
    deallocate(IVelocity)
    deallocate(Emissions)
    deallocate(vEmissionRate)
    deallocate(PhotoElectronDensity)
    deallocate(PhotoElectronRate)
    deallocate(PhotoEFluxU)
    deallocate(PhotoEFluxD)
    deallocate(PhotoEFluxTotal)
    deallocate(sinDipAngle)
    deallocate(MagnetosphericPotential)
    deallocate(DynamoPotential)
    deallocate(DivIVelocity)
    deallocate(IVelocityPar)
    deallocate(IVelocityPerp)
    deallocate(Altzero, VTEC)
    deallocate(SurfaceAlbedo, SurfaceTemp, SubsurfaceTemp, tinertia, &
               dSubsurfaceTemp, dSurfaceTemp)
    deallocate(ViscCoef, ViscCoefS, MeanIonMass, MeanMajorMass, e_gyro, i_gyro)
    deallocate(Collisions, IonCollisions, MLT)
    deallocate(IonDrag, Viscosity, VerticalViscosityS, VerticalIonDrag)
    deallocate(ExB, EField)
    deallocate(ElectronEnergyFluxDiffuse, ElectronAverageEnergyDiffuse, &
               ElectronEnergyFluxMono, ElectronAverageEnergyMono, &
               ElectronEnergyFluxWave, ElectronAverageEnergyWave, &
               IonEnergyFlux, IonAverageEnergy)
    deallocate(TempUnit, LocalTime)
  end subroutine clean_mod_gitm
  !=========================================================================
end module ModGITM
