! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModSources

  use ModSizeGitm
  use ModPlanet, only: nSpecies, nSpeciesTotal, nIons

  !\
  ! Sources for neutral temperature
  !/

  ! Stage A layout: 3D arrays are (alt, lon, lat, [n,] iBlock), 2D arrays are
  ! (lon, lat, iBlock). All are allocated in init_mod_sources with nBlocksMax.

  ! (nAlts, nLons, nLats, nBlocksMax)
  real, allocatable, dimension(:, :, :, :) :: &
    CO2Cooling, NOCooling, OCooling, &
    ElectronHeating, &
    JouleHeating, IonPrecipHeating, &
    EddyCond, EddyCondAdia

  ! (0:nAlts+1, nLons, nLats, nBlocksMax)
  real, allocatable :: MoleConduction(:, :, :, :)

! JMB: 07/13/2017.  Conduction must extend 0:nAlts+1
! for the 2nd order update and 2nd order boundary conditions
  ! (0:nAlts+1, nLons, nLats, nBlocksMax)
  real, allocatable :: Conduction(:, :, :, :)

  ! (nLons, nLats, nBlocksMax)
  real, allocatable, dimension(:, :, :) :: &
    JouleHeating2d, EuvHeating2d, HeatTransfer2d, RadiativeCooling2d, &
    ChemicalHeating2d, PhotoElectronHeating2d, &
    CO2Cooling2d, NOCooling2d, OCooling2d

  real, allocatable :: EuvHeating(:, :, :, :)
  real, allocatable :: eEuvHeating(:, :, :, :)
  real, allocatable :: PhotoElectronHeating(:, :, :, :)
  real, allocatable :: RadCooling(:, :, :, :)
  real, allocatable :: RadCoolingRate(:, :, :, :)
  real, allocatable :: RadCoolingErgs(:, :, :, :)
  real, allocatable :: EuvHeatingErgs(:, :, :, :)
  real, allocatable :: LowAtmosRadRate(:, :, :, :)
  real, allocatable :: UserHeatingRate(:, :, :, :)

  real, allocatable :: QnirTOT(:, :, :, :)
  real, allocatable :: QnirLTE(:, :, :, :)
  real, allocatable :: CirLTE(:, :, :, :)

  ! (0:nAlts+1, 0:nLons+1, 0:nLats+1, nBlocksMax)
  real(kind=8), allocatable :: eHeatingp(:, :, :, :)
  real(kind=8), allocatable :: iHeatingp(:, :, :, :)
  real(kind=8), allocatable :: eHeatingm(:, :, :, :)
  real(kind=8), allocatable :: iHeatingm(:, :, :, :)
  real(kind=8), allocatable :: iHeating(:, :, :, :)
  real(kind=8), allocatable :: lame(:, :, :, :)
  real(kind=8), allocatable :: lami(:, :, :, :)

  ! (nAlts, nLons, nLats, 3, nBlocksMax)
  real, allocatable :: GWAccel(:, :, :, :, :)

! Atheer Alhothali, Jan 2026: Momentum acceleration
! ============ East and North components (3DMOMH) ============
  ! (nAlts, nLons, nLats, 2, nBlocksMax)
  real, allocatable :: HorizAdvection(:, :, :, :, :)      ! East, North
  real, allocatable :: HorizPressureGrad(:, :, :, :, :)   ! East, North
  real, allocatable :: HorizCoriolis(:, :, :, :, :)       ! East, North
  real, allocatable :: Centrifugal(:, :, :, :, :)            ! North only

! ============ Vertical components (3DMOMV) ============
  ! (nAlts, nLons, nLats, nSpecies, nBlocksMax)
  real, allocatable :: VertAdvection(:, :, :, :, :)  ! Per species
  ! (nAlts, nLons, nLats, nBlocksMax)
  real, allocatable :: VertCoriolis(:, :, :, :)              ! Bulk
  real, allocatable :: VertCentrifugal(:, :, :, :)          ! Bulk
  real, allocatable :: EffectiveGravity(:, :, :, :)         ! Bulk

  !BP
  real, dimension(40, 11) :: qIR_table

  !\
  ! Reactions used in chemistry output
  ! i.e. in2p_e -->  n2+ + e
  !      ino_n  -->  no + n
  !/

  integer, parameter :: nReactions = 26
  ! (nAlts, nLons, nLats, nReactions, nBlocksMax)
  real, allocatable :: ChemicalHeatingSpecies(:, :, :, :, :)
  real :: ChemicalHeatingS(nReactions)
  real :: NeutralSourcesTotal(nAlts, nSpeciesTotal)
  real :: NeutralLossesTotal(nAlts, nSpeciesTotal)
  real, allocatable :: ISourcesTotal(:, :, :, :, :)
  real, allocatable :: ILossesTotal(:, :, :, :, :)

  integer, parameter ::    in2p_e = 1
  integer, parameter ::    io2p_e = 2
  integer, parameter ::    in2p_o = 3
  integer, parameter ::    inop_e = 4
  integer, parameter ::    inp_o2 = 5
  integer, parameter ::    ino_n = 6
  integer, parameter ::    iop_o2 = 7
  integer, parameter ::    in_o2 = 8
  integer, parameter ::    io2p_n = 9
  integer, parameter ::    io2p_no = 10
  integer, parameter ::    io2p_n2 = 11
  integer, parameter ::    in2p_o2 = 12
  integer, parameter ::    inp_o = 13
  integer, parameter ::    iop_n2 = 14
  integer, parameter ::    io1d_n2 = 15
  integer, parameter ::    io1d_o2 = 16
  integer, parameter ::    io1d_o = 17
  integer, parameter ::    io1d_e = 18
  integer, parameter ::    in2d_o2 = 19
  integer, parameter ::    iop2d_e = 20
  integer, parameter ::    in2d_o = 21
  integer, parameter ::    in2d_e = 22
  integer, parameter ::    iop2d_n2 = 23
  integer, parameter ::    iop2p_e = 24
  integer, parameter ::    iop2p_o = 25
  integer, parameter ::    iop2p_n2 = 26

  !\
  ! Stuff for auroral energy deposition and ionization
  !/
  real, dimension(:), allocatable :: &
    ED_Energies, ED_delta_energy, ED_EnergyFlux, &
    ED_Ion_EnergyFlux
  integer :: ED_N_Energies = 54
  ! These are only used if we are getting full precip spectra
  ! (-1:nLons+2, -1:nLats+2, ED_N_Energies, nBlocksMax), number flux per bin
  real, dimension(:, :, :, :), allocatable :: eSpectralFlux, iSpectralFlux

  real, allocatable :: AuroralIonRateS(:, :, :, :, :)
  real, allocatable :: IonPrecipIonRateS(:, :, :, :, :)
  ! (nAlts, nLons, nLats, nBlocksMax)
  real, allocatable :: ChemicalHeatingRate(:, :, :, :)
  real, allocatable :: ChemicalHeatingRateIon(:, :, :, :)
  real, allocatable :: ChemicalHeatingRateEle(:, :, :, :)

  !\
  ! Needed for Fang et al, 2010:
  !/
  real, allocatable :: Fang_Ci(:, :)  ! nEnergies, 8
  real, allocatable :: Fang_y(:, :)   ! nEnergies, nAlts
  real, allocatable :: Fang_f(:, :)   ! nEnergies, nAlts
  real, allocatable :: Fang_Pij(:, :)

  !\
  ! Needed for Fang et al, 2013:
  !/
  real, allocatable :: Fang_Ion_Ci(:, :)  ! nEnergies, 8
  real, allocatable :: Fang_Ion_y(:, :)   ! nEnergies, nAlts
  real, allocatable :: Fang_Ion_f(:, :)   ! nEnergies, nAlts
  real, allocatable :: Fang_Ion_Pij(:, :)

  !BP
  real, dimension(40, 11) :: qIR_NLTE_table
  real, dimension(19, 16) :: diurnalHeating, semiDiurnalHeating

  ! (nAlts, nLons, nLats, nBlocksMax)
  real, allocatable :: HorizontalTempSource(:, :, :, :)

  ! (nAlts, nLons, nLats, nSpecies, nBlocksMax)
  real, allocatable :: Diffusion(:, :, :, :, :)
  real, allocatable :: IonNeutralFriction(:, :, :, :, :)

  real, allocatable :: KappaEddyDiffusion(:, :, :, :)

contains
  !=========================================================================
  subroutine init_mod_sources

    if (allocated(EuvHeating)) RETURN
    allocate(EuvHeating(nAlts, nLons, nLats, nBlocksMax))
    allocate(eEuvHeating(nAlts, nLons, nLats, nBlocksMax))
    allocate(PhotoElectronHeating(nAlts, nLons, nLats, nBlocksMax))
    allocate(RadCooling(nAlts, nLons, nLats, nBlocksMax))
    allocate(RadCoolingRate(nAlts, nLons, nLats, nBlocksMax))
    allocate(RadCoolingErgs(nAlts, nLons, nLats, nBlocksMax))
    allocate(EuvHeatingErgs(nAlts, nLons, nLats, nBlocksMax))
    allocate(LowAtmosRadRate(nAlts, nLons, nLats, nBlocksMax))
    allocate(QnirTOT(nAlts, nLons, nLats, nBlocksMax))
    allocate(QnirLTE(nAlts, nLons, nLats, nBlocksMax))
    allocate(CirLTE(nAlts, nLons, nLats, nBlocksMax))
    allocate(UserHeatingRate(nAlts, nLons, nLats, nBlocksMax))
    UserHeatingRate = 0.0
    allocate(ISourcesTotal(nAlts, nLons, nLats, nIons - 1, nBlocksMax))
    allocate(ILossesTotal(nAlts, nLons, nLats, nIons - 1, nBlocksMax))
    allocate(AuroralIonRateS(nAlts, nLons, nLats, nSpecies, nBlocksMax))
    allocate(eSpectralFlux(-1:nLons + 2, -1:nLats + 2, ED_N_Energies, nBlocksMax))
    allocate(iSpectralFlux(-1:nLons + 2, -1:nLats + 2, ED_N_Energies, nBlocksMax))
    eSpectralFlux = 0.0
    iSpectralFlux = 0.0
    allocate(IonPrecipIonRateS(nAlts, nLons, nLats, nSpecies, nBlocksMax))
    IonPrecipIonRateS = 0.0
    allocate(KappaEddyDiffusion(-1:nAlts + 2, nLons, nLats, nBlocksMax))

    allocate(eHeatingp(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax))
    allocate(iHeatingp(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax))
    allocate(eHeatingm(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax))
    allocate(iHeatingm(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax))
    allocate(iHeating(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax))
    allocate(lame(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax))
    allocate(lami(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax))

    ! Formerly static arrays (zero-initialized, as static storage was):
    allocate(CO2Cooling(nAlts, nLons, nLats, nBlocksMax))
    allocate(NOCooling(nAlts, nLons, nLats, nBlocksMax))
    allocate(OCooling(nAlts, nLons, nLats, nBlocksMax))
    allocate(ElectronHeating(nAlts, nLons, nLats, nBlocksMax))
    allocate(JouleHeating(nAlts, nLons, nLats, nBlocksMax))
    allocate(IonPrecipHeating(nAlts, nLons, nLats, nBlocksMax))
    allocate(EddyCond(nAlts, nLons, nLats, nBlocksMax))
    allocate(EddyCondAdia(nAlts, nLons, nLats, nBlocksMax))
    CO2Cooling = 0.0
    NOCooling = 0.0
    OCooling = 0.0
    ElectronHeating = 0.0
    JouleHeating = 0.0
    IonPrecipHeating = 0.0
    EddyCond = 0.0
    EddyCondAdia = 0.0
    allocate(MoleConduction(0:nAlts + 1, nLons, nLats, nBlocksMax))
    MoleConduction = 0.0
    allocate(Conduction(0:nAlts + 1, nLons, nLats, nBlocksMax))
    Conduction = 0.0
    allocate(JouleHeating2d(nLons, nLats, nBlocksMax))
    allocate(EuvHeating2d(nLons, nLats, nBlocksMax))
    allocate(HeatTransfer2d(nLons, nLats, nBlocksMax))
    allocate(RadiativeCooling2d(nLons, nLats, nBlocksMax))
    allocate(ChemicalHeating2d(nLons, nLats, nBlocksMax))
    allocate(PhotoElectronHeating2d(nLons, nLats, nBlocksMax))
    allocate(CO2Cooling2d(nLons, nLats, nBlocksMax))
    allocate(NOCooling2d(nLons, nLats, nBlocksMax))
    allocate(OCooling2d(nLons, nLats, nBlocksMax))
    JouleHeating2d = 0.0
    EuvHeating2d = 0.0
    HeatTransfer2d = 0.0
    RadiativeCooling2d = 0.0
    ChemicalHeating2d = 0.0
    PhotoElectronHeating2d = 0.0
    CO2Cooling2d = 0.0
    NOCooling2d = 0.0
    OCooling2d = 0.0
    allocate(GWAccel(nAlts, nLons, nLats, 3, nBlocksMax))
    GWAccel = 0.0
    allocate(HorizAdvection(nAlts, nLons, nLats, 2, nBlocksMax))
    HorizAdvection = 0.0
    allocate(HorizPressureGrad(nAlts, nLons, nLats, 2, nBlocksMax))
    HorizPressureGrad = 0.0
    allocate(HorizCoriolis(nAlts, nLons, nLats, 2, nBlocksMax))
    HorizCoriolis = 0.0
    allocate(Centrifugal(nAlts, nLons, nLats, 2, nBlocksMax))
    Centrifugal = 0.0
    allocate(VertAdvection(nAlts, nLons, nLats, nSpecies, nBlocksMax))
    VertAdvection = 0.0
    allocate(VertCoriolis(nAlts, nLons, nLats, nBlocksMax))
    VertCoriolis = 0.0
    allocate(VertCentrifugal(nAlts, nLons, nLats, nBlocksMax))
    VertCentrifugal = 0.0
    allocate(EffectiveGravity(nAlts, nLons, nLats, nBlocksMax))
    EffectiveGravity = 0.0
    allocate(ChemicalHeatingSpecies(nAlts, nLons, nLats, nReactions, nBlocksMax))
    ChemicalHeatingSpecies = 0.0
    allocate(ChemicalHeatingRate(nAlts, nLons, nLats, nBlocksMax))
    ChemicalHeatingRate = 0.0
    allocate(ChemicalHeatingRateIon(nAlts, nLons, nLats, nBlocksMax))
    ChemicalHeatingRateIon = 0.0
    allocate(ChemicalHeatingRateEle(nAlts, nLons, nLats, nBlocksMax))
    ChemicalHeatingRateEle = 0.0
    allocate(HorizontalTempSource(nAlts, nLons, nLats, nBlocksMax))
    HorizontalTempSource = 0.0
    allocate(Diffusion(nAlts, nLons, nLats, nSpecies, nBlocksMax))
    Diffusion = 0.0
    allocate(IonNeutralFriction(nAlts, nLons, nLats, nSpecies, nBlocksMax))
    IonNeutralFriction = 0.0

    ! Zero-initialize every array that has no explicit initial value, so that
    ! unused blocks (iBlock > nBlocks) hold defined values:
    EuvHeating = 0.0
    eEuvHeating = 0.0
    PhotoElectronHeating = 0.0
    RadCooling = 0.0
    RadCoolingRate = 0.0
    RadCoolingErgs = 0.0
    EuvHeatingErgs = 0.0
    LowAtmosRadRate = 0.0
    QnirTOT = 0.0
    QnirLTE = 0.0
    CirLTE = 0.0
    ISourcesTotal = 0.0
    ILossesTotal = 0.0
    AuroralIonRateS = 0.0
    KappaEddyDiffusion = 0.0
    eHeatingp = 0.0
    iHeatingp = 0.0
    eHeatingm = 0.0
    iHeatingm = 0.0
    iHeating = 0.0
    lame = 0.0
    lami = 0.0

  end subroutine init_mod_sources
  !=========================================================================
  subroutine clean_mod_sources

    if (.not. allocated(EuvHeating)) RETURN
    deallocate(EuvHeating)
    deallocate(eEuvHeating)
    deallocate(PhotoElectronHeating)
    deallocate(RadCooling)
    deallocate(RadCoolingRate)
    deallocate(RadCoolingErgs)
    deallocate(EuvHeatingErgs)
    deallocate(LowAtmosRadRate)
    deallocate(QnirTOT)
    deallocate(QnirLTE)
    deallocate(CirLTE)
    deallocate(UserHeatingRate)
    deallocate(ISourcesTotal)
    deallocate(ILossesTotal)
    deallocate(AuroralIonRateS)
    deallocate(eSpectralFlux, iSpectralFlux)
    deallocate(IonPrecipIonRateS)
    deallocate(KappaEddyDiffusion)
    ! Missing from the original clean-up list:
    deallocate(eHeatingp, iHeatingp, eHeatingm, iHeatingm, iHeating, lame, lami)
    ! Formerly static arrays:
    deallocate(CO2Cooling, NOCooling, OCooling, ElectronHeating, JouleHeating, &
               IonPrecipHeating, EddyCond, EddyCondAdia, MoleConduction, Conduction)
    deallocate(JouleHeating2d, EuvHeating2d, HeatTransfer2d, RadiativeCooling2d, &
               ChemicalHeating2d, PhotoElectronHeating2d, CO2Cooling2d, &
               NOCooling2d, OCooling2d)
    deallocate(GWAccel, HorizAdvection, HorizPressureGrad, HorizCoriolis, &
               Centrifugal, VertAdvection, VertCoriolis, VertCentrifugal, &
               EffectiveGravity)
    deallocate(ChemicalHeatingSpecies, ChemicalHeatingRate, &
               ChemicalHeatingRateIon, ChemicalHeatingRateEle)
    deallocate(HorizontalTempSource, Diffusion, IonNeutralFriction)
  end subroutine clean_mod_sources
  !=========================================================================
end module ModSources
