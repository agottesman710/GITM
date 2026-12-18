! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine calc_chemistry(iBlock)

!  No override of CO2 densities; explicit calculation

  use ModGITM
  use ModInputs, only: iDebugLevel, UseIonChemistry, UseNeutralChemistry, f107, f107a, &
                       useImplicitChemistry
  use ModConstants
  use ModSources
  use ModChemistry
  use ModGITMImplicit
  use ModTime, only: iStep
  use ModPlanet, only: ialtminiono
  use ModUserGITM

  implicit none

  integer, intent(in) :: iBlock

  real  :: IonSources(nIons), IonLosses(nIons), nSources(nSpeciesTotal), ISources(nIons)
  real  :: NeutralSources(nSpeciesTotal), NeutralLosses(nSpeciesTotal)
  real  :: ChemicalHeatingSub, Emission(nEmissions)

  integer :: iLon, iLat, iAlt, niters, iIon, iNeutral, ivar, nImplicitSourceCalls, iminiono

  real :: dttotal, dtsub, dtMin
  real :: tli(nIons), tsi(nIons), tln(nSpeciesTotal), tsn(nSpeciesTotal)

  real :: EmissionTotals(nEmissions), F

  real :: ionso, ionlo, neuso, neulo

  logical :: doImplicit = .true.
  !---------------------------------------------------------------------------
  UseNeutralConstituent = .true.
  UseIonConstituent = .true.

  nImplicitSourceCalls = nSpeciesAll*2 + 1

  call report("Chemistry", 2)
  call start_timing("calc_chemistry")
  if (iDebugLevel > 3) then
    do iIon = 1, nIons
      write(*, *) "====> start calc_chemistry: Max Ion Density: ", iIon, &
        maxval(IDensityS((nAlts*4)/5, 1:nLons, 1:nLats, iIon, iBlock))
    enddo
  endif

  ChemicalHeatingRate(:, :, :, iBlock) = 0.0
  ChemicalHeatingRateIon(:, :, :, iBlock) = 0.0
  ChemicalHeatingRateEle(:, :, :, iBlock) = 0.0
  ChemicalHeatingSpecies(:, :, :, :, iBlock) = 0.0

  !   if (istep .lt. 10000) then
  !      useimplicitchemistry = .false.
  !   else
  !      useimplicitchemistry = .true.
  !   endif
  !  neutralsourcestotal = 0.0
  !  neutrallossestotal = 0.0

  do iLat = 1, nLats
    do iLon = 1, nLons

      iMinIono = max(iAltMinIono(iLon, iLat, iBlock), 1.0)

      do ialt = iminiono, nAlts

        DtSub = Dt

        Ions = IDensityS(iAlt, iLon, iLat, 1:nIons, iBlock)
        Neutrals = NDensityS(iAlt, iLon, iLat, :, iBlock)

        call calc_reaction_rates(iLon, iLat, iAlt, iBlock)
        call calc_chemical_sources(iLon, iLat, iAlt, iBlock, &
                                   IonSources, IonLosses, &
                                   NeutralSources, NeutralLosses, &
                                   ChemicalHeatingSub, Emission)

        if (.not. UseIonChemistry) then
          IonSources = 0.0
          IonLosses = 0.0
        else
          do iIon = 1, nIons - 1
            if (.not. UseIonConstituent(iIon)) then
              IonSources(iIon) = 0.0
              IonLosses(iIon) = 0.0
            endif
          enddo
        endif

        if (.not. UseNeutralChemistry) then
          NeutralSources = 0.0
          NeutralLosses = 0.0
        else
          do iNeutral = 1, nSpeciesTotal
            if (.not. UseNeutralConstituent(iNeutral)) then
              NeutralSources(iNeutral) = 0.0
              NeutralLosses(iNeutral) = 0.0
            endif
          enddo
        endif

        ! Take Implicit time step
        Ions(ie_) = 0.0
        do iIon = 1, nIons - 1
          ionso = IonSources(iIon)
          ionlo = IonLosses(iIon)/(Ions(iIon) + 1.0e-6)
          Ions(iIon) = (Ions(iIon) + ionso*DtSub)/ &
                       (1 + DtSub*ionlo)
          ! sum for e-
          Ions(ie_) = Ions(ie_) + Ions(iIon)
        enddo

        do iNeutral = 1, nSpeciesTotal

          neuso = NeutralSources(iNeutral)
          neulo = NeutralLosses(iNeutral)/(Neutrals(iNeutral) + 1.0e-6)

          Neutrals(iNeutral) = (Neutrals(iNeutral) + neuso*DtSub)/ &
                               (1 + DtSub*neulo)

        enddo

        NDensityS(iAlt, iLon, iLat, :, iBlock) = Neutrals
        IDensityS(iAlt, iLon, iLat, :, iBlock) = Ions

        userdata1d(ialt, 1, 1, 25) = 0
        userdata1d(ialt, 1, 1, 25) = (NeutralSources(1) - NeutralLosses(1))*DtSub

        ChemicalHeatingRate(iAlt, iLon, iLat, iBlock) = &
          ChemicalHeatingRate(iAlt, iLon, iLat, iBlock) + &
          ChemicalHeatingSub*DtSub

        ChemicalHeatingSpecies(iAlt, iLon, iLat, :, iBlock) = &
          ChemicalHeatingSpecies(iAlt, iLon, iLat, :, iBlock) + &
          ChemicalHeatingS*DtSub

        EmissionTotals = EmissionTotals + Emission*DtSub

      enddo
    enddo
  enddo

  ChemicalHeatingRate(:, :, :, iBlock) = &
    ChemicalHeatingRate(:, :, :, iBlock)*Element_Charge/ &
    TempUnit(1:nAlts, 1:nLons, 1:nLats, iBlock)/cp(1:nAlts, 1:nLons, 1:nLats, iBlock)/ &
    rho(1:nAlts, 1:nLons, 1:nLats, iBlock)

  ChemicalHeatingRateIon(:, :, :, iBlock) = &
    ChemicalHeatingRateIon(:, :, :, iBlock)*Element_Charge

  ChemicalHeatingSpecies(:, :, :, :, iBlock) = ChemicalHeatingSpecies(:, :, :, :, iBlock)*Element_Charge

  if (iDebugLevel > 3) then
    do iIon = 1, nIons
      write(*, *) "====> calc_chemistry: Max Ion Density: ", iIon, &
        maxval(IDensityS((nAlts*4)/5, 1:nLons, 1:nLats, iIon, iBlock))
    enddo
  endif
  call end_timing("calc_chemistry")

end subroutine calc_chemistry

