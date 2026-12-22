! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModSources

  use ModSizeGitm
  use ModPlanet, only: nSpecies, nSpeciesTotal, nIons

  !\
  ! Sources for neutral temperature
  !/

  ! 3D arrays are (alt, lon, lat, [n,] iBlock), 2D arrays are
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
    allocate(EuvHeating(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(eEuvHeating(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(PhotoElectronHeating(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(RadCooling(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(RadCoolingRate(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(RadCoolingErgs(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(EuvHeatingErgs(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(LowAtmosRadRate(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(QnirTOT(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(QnirLTE(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(CirLTE(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(UserHeatingRate(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(ISourcesTotal(nAlts, nLons, nLats, nIons - 1, nBlocksMax), source=0.0)
    allocate(ILossesTotal(nAlts, nLons, nLats, nIons - 1, nBlocksMax), source=0.0)
    allocate(AuroralIonRateS(nAlts, nLons, nLats, nSpecies, nBlocksMax), source=0.0)
    allocate(eSpectralFlux(-1:nLons + 2, -1:nLats + 2, ED_N_Energies, nBlocksMax), source=0.0)
    allocate(iSpectralFlux(-1:nLons + 2, -1:nLats + 2, ED_N_Energies, nBlocksMax), source=0.0)
    allocate(IonPrecipIonRateS(nAlts, nLons, nLats, nSpecies, nBlocksMax), source=0.0)
    allocate(KappaEddyDiffusion(-1:nAlts + 2, nLons, nLats, nBlocksMax), source=0.0)

    allocate(eHeatingp(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax), source=0.0_8)
    allocate(iHeatingp(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax), source=0.0_8)
    allocate(eHeatingm(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax), source=0.0_8)
    allocate(iHeatingm(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax), source=0.0_8)
    allocate(iHeating(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax), source=0.0_8)
    allocate(lame(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax), source=0.0_8)
    allocate(lami(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1, nBlocksMax), source=0.0_8)

    allocate(CO2Cooling(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(NOCooling(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(OCooling(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(ElectronHeating(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(JouleHeating(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(IonPrecipHeating(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(EddyCond(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(EddyCondAdia(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(MoleConduction(0:nAlts + 1, nLons, nLats, nBlocksMax), source=0.0)
    allocate(Conduction(0:nAlts + 1, nLons, nLats, nBlocksMax), source=0.0)
    allocate(JouleHeating2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(EuvHeating2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(HeatTransfer2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(RadiativeCooling2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(ChemicalHeating2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(PhotoElectronHeating2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(CO2Cooling2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(NOCooling2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(OCooling2d(nLons, nLats, nBlocksMax), source=0.0)
    allocate(GWAccel(nAlts, nLons, nLats, 3, nBlocksMax), source=0.0)
    allocate(HorizAdvection(nAlts, nLons, nLats, 2, nBlocksMax), source=0.0)
    allocate(HorizPressureGrad(nAlts, nLons, nLats, 2, nBlocksMax), source=0.0)
    allocate(HorizCoriolis(nAlts, nLons, nLats, 2, nBlocksMax), source=0.0)
    allocate(Centrifugal(nAlts, nLons, nLats, 2, nBlocksMax), source=0.0)
    allocate(VertAdvection(nAlts, nLons, nLats, nSpecies, nBlocksMax), source=0.0)
    allocate(VertCoriolis(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(VertCentrifugal(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(EffectiveGravity(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(ChemicalHeatingSpecies(nAlts, nLons, nLats, nReactions, nBlocksMax), source=0.0)
    allocate(ChemicalHeatingRate(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(ChemicalHeatingRateIon(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(ChemicalHeatingRateEle(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(HorizontalTempSource(nAlts, nLons, nLats, nBlocksMax), source=0.0)
    allocate(Diffusion(nAlts, nLons, nLats, nSpecies, nBlocksMax), source=0.0)
    allocate(IonNeutralFriction(nAlts, nLons, nLats, nSpecies, nBlocksMax), source=0.0)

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
    deallocate(eHeatingp, iHeatingp, eHeatingm, iHeatingm, iHeating, lame, lami)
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
