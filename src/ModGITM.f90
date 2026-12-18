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

  ! Stage A layout: 3D grid arrays are (alt, lon, lat, [comp/species,] iBlock).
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
    allocate(Altitude_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(dAlt_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(RadialDistance_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(InvRadialDistance_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(Gravity_GB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(CellVolume(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(dAltDLon_CB(nAlts, nLons, nLats, nBlocksMax))
    allocate(dAltDLat_CB(nAlts, nLons, nLats, nBlocksMax))
    allocate(Rho(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(ColumnIntegralRho(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(Temperature(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(Pressure(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(NDensity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(eTemperature(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(ITemperature(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(IPressure(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(ePressure(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(SpeciesDensity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nSpeciesAll, nBlocksMax))
    allocate(SpeciesDensityOld(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nSpeciesAll, nBlocksMax))
    allocate(LogRhoS(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                     nSpecies, nBlocksMax))
    allocate(LogNS(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                   nSpecies, nBlocksMax))
    allocate(VerticalVelocity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                              nSpecies, nBlocksMax))
    allocate(NDensityS(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                       nSpeciesTotal, nBlocksMax))
    allocate(IDensityS(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                       nIons, nBlocksMax))
    allocate(IRIDensity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                        nIons, nBlocksMax))
    allocate(Gamma(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(KappaTemp(0:nAlts + 1, nLons, nLats, nBlocksMax))
    allocate(Ke(0:nAlts + 1, nLons, nLats, nBlocksMax))
    allocate(dKe(0:nAlts + 1, nLons, nLats, nBlocksMax))
    allocate(cp(-1:nAlts + 2, nLons, nLats, nBlocksMax))
    allocate(B0(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 4, nBlocksMax))
    B0 = 0.0
    allocate(MLatitude(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(MLongitude(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(DipAngle(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(sinDipAngle(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(DecAngle(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(b0_d1(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(b0_d2(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(b0_d3(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(b0_e1(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(b0_e2(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(b0_e3(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(b0_cD(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(b0_Be3(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(cMax_GDB(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, 3, nBlocksMax))
    allocate(IonPressureGradient(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(Potential(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(MagnetosphericPotential(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(DynamoPotential(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(PotentialY(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    PotentialY = 0.0
    allocate(Velocity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(IVelocity(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(DivIVelocity(1:nAlts, 1:nLons, 1:nLats, nBlocksMax))
    allocate(IVelocityPar(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    IVelocityPar = 0.0
    allocate(IVelocityPerp(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(Emissions(nAlts, nLons, nLats, nEmissions, nBlocksMax))
    allocate(vEmissionRate(nAlts, nLons, nLats, nEmissionWavelengths, nBlocksMax))
    allocate(PhotoElectronDensity(nAlts, nLons, nLats, nPhotoBins, nBlocksMax))
    allocate(PhotoElectronRate(nAlts, nLons, nLats, nPhotoBins, nBlocksMax))
    allocate(PhotoEFluxU(nAlts, nLons, nLats, nPhotoBins, nBlocksMax))
    allocate(PhotoEFluxD(nAlts, nLons, nLats, nPhotoBins, nBlocksMax))
    allocate(PhotoEFluxTotal(nAlts, nLons, nLats, 2, nBlocksMax))

    ! Formerly static arrays (zero-initialized, as static storage was):
    allocate(Altzero(nLons, nLats, nBlocksMax))
    Altzero = 0.0
    allocate(VTEC(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    VTEC = 0.0
    allocate(SurfaceAlbedo(nLons, nLats, nBlocksMax))
    SurfaceAlbedo = 0.0
    allocate(SurfaceTemp(nLons, nLats, nBlocksMax))
    SurfaceTemp = 0.0
    allocate(SubsurfaceTemp(nLons, nLats, nBlocksMax))
    SubsurfaceTemp = 0.0
    allocate(tinertia(nLons, nLats, nBlocksMax))
    tinertia = 0.0
    allocate(dSubsurfaceTemp(nLons, nLats, nBlocksMax))
    dSubsurfaceTemp = 0.0
    allocate(dSurfaceTemp(nLons, nLats, nBlocksMax))
    dSurfaceTemp = 0.0
    allocate(ViscCoef(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax))
    ViscCoef = 0.0
    allocate(ViscCoefS(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, 1:nSpecies, nBlocksMax))
    ViscCoefS = 0.0
    allocate(MeanIonMass(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    MeanIonMass = 0.0
    allocate(MeanMajorMass(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    MeanMajorMass = 0.0
    allocate(e_gyro(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    e_gyro = 0.0
    allocate(i_gyro(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    i_gyro = 0.0
    allocate(Collisions(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    Collisions = 0.0
    allocate(IonCollisions(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                           nIons, nSpecies, nBlocksMax))
    IonCollisions = 0.0
    allocate(MLT(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    MLT = 0.0
    allocate(IonDrag(1:nAlts, 1:nLons, 1:nLats, 3, nBlocksMax))
    IonDrag = 0.0
    allocate(Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, 3, nBlocksMax))
    Viscosity = 0.0
    allocate(VerticalViscosityS(0:nAlts + 1, 1:nLons, 1:nLats, 1:nSpecies, nBlocksMax))
    VerticalViscosityS = 0.0
    allocate(VerticalIonDrag(1:nAlts, 1:nLons, 1:nLats, nSpecies, nBlocksMax))
    VerticalIonDrag = 0.0
    allocate(ExB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    ExB = 0.0
    allocate(EField(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    EField = 0.0
    allocate(ElectronEnergyFluxDiffuse(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    ElectronEnergyFluxDiffuse = 0.0
    allocate(ElectronAverageEnergyDiffuse(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    ElectronAverageEnergyDiffuse = 0.0
    allocate(ElectronEnergyFluxMono(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    ElectronEnergyFluxMono = 0.0
    allocate(ElectronAverageEnergyMono(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    ElectronAverageEnergyMono = 0.0
    allocate(ElectronEnergyFluxWave(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    ElectronEnergyFluxWave = 0.0
    allocate(ElectronAverageEnergyWave(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    ElectronAverageEnergyWave = 0.0
    allocate(IonEnergyFlux(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    IonEnergyFlux = 0.0
    allocate(IonAverageEnergy(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    IonAverageEnergy = 0.0
    allocate(TempUnit(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    TempUnit = 0.0
    allocate(LocalTime(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    LocalTime = 0.0

    ! Zero-initialize every array that has no explicit initial value, so that
    ! unused blocks (iBlock > nBlocks) hold defined values:
    Altitude_GB = 0.0
    dAlt_GB = 0.0
    RadialDistance_GB = 0.0
    InvRadialDistance_GB = 0.0
    Gravity_GB = 0.0
    CellVolume = 0.0
    dAltDLon_CB = 0.0
    dAltDLat_CB = 0.0
    Rho = 0.0
    ColumnIntegralRho = 0.0
    Temperature = 0.0
    Pressure = 0.0
    NDensity = 0.0
    eTemperature = 0.0
    ITemperature = 0.0
    IPressure = 0.0
    ePressure = 0.0
    SpeciesDensity = 0.0
    SpeciesDensityOld = 0.0
    LogRhoS = 0.0
    LogNS = 0.0
    VerticalVelocity = 0.0
    NDensityS = 0.0
    IDensityS = 0.0
    IRIDensity = 0.0
    Gamma = 0.0
    KappaTemp = 0.0
    Ke = 0.0
    dKe = 0.0
    cp = 0.0
    MLatitude = 0.0
    MLongitude = 0.0
    DipAngle = 0.0
    sinDipAngle = 0.0
    DecAngle = 0.0
    b0_d1 = 0.0
    b0_d2 = 0.0
    b0_d3 = 0.0
    b0_e1 = 0.0
    b0_e2 = 0.0
    b0_e3 = 0.0
    b0_cD = 0.0
    b0_Be3 = 0.0
    cMax_GDB = 0.0
    IonPressureGradient = 0.0
    Potential = 0.0
    MagnetosphericPotential = 0.0
    DynamoPotential = 0.0
    Velocity = 0.0
    IVelocity = 0.0
    DivIVelocity = 0.0
    IVelocityPerp = 0.0
    Emissions = 0.0
    vEmissionRate = 0.0
    PhotoElectronDensity = 0.0
    PhotoElectronRate = 0.0
    PhotoEFluxU = 0.0
    PhotoEFluxD = 0.0
    PhotoEFluxTotal = 0.0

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
    ! Missing from the original clean-up list:
    deallocate(sinDipAngle)
    deallocate(MagnetosphericPotential)
    deallocate(DynamoPotential)
    deallocate(DivIVelocity)
    deallocate(IVelocityPar)
    deallocate(IVelocityPerp)
    ! Formerly static arrays:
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
