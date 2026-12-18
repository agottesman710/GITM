! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine add_sources

  use ModGITM
  use ModTime
  use ModSources
  use ModInputs
  use ModUserGITM
  use ModOutputProducers, only: add_usr_output

  implicit none

  integer :: iBlock, iLon, iLat, iAlt, iSpecies
  integer :: iDir, iIon
  logical :: IsFirstTime = .true.

  real :: change(1:nAlts, 1:nLons, 1:nLats)

  call report("add_sources", 2)

  if (floor((tSimulation - dt)/DtPotential) /= &
      floor((tsimulation)/DtPotential) .or. IsFirstTime) then
    if (UseDynamo .and. .not. Is1D) then
      call UA_calc_electrodynamics(iLon, iLat)
    else
      call UA_calc_electrodynamics_1d
    endif
    IsFirstTime = .false.
  endif

  ! The potential and the aurora (get_potential) are computed for all local
  ! blocks before the source terms, so that the reductions over all blocks
  ! (cross polar cap potential, aurora checks) see every block of this step.
  ! calc_physics provides MLT for the current time.
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    call calc_physics(iBlock)
    call get_potential(iBlock)
  enddo
  ! Reductions over all blocks (every processor, with or without blocks)
  call get_potential(0)
  ! Hemispheric power reset and aurora normalization over all blocks
  call prepare_aurora

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle

    ! All the physics is left out or added in in calc_GITM_sources.  If
    ! you want to turn something off, look for the UseWhatever variable
    ! in calc_GITM_sources.  Then fill the source with 0.0, so this routine
    ! does not change.

    call calc_GITM_sources(iBlock)

    call calc_electron_ion_sources(iBlock)

    !-------------------------------------------------------------------------
    ! Neutral Temperature Source Terms
    !-------------------------------------------------------------------------

     !! To turn off EuvHeating, turn UseSolarHeating=.false. in UAM.in
     !! To turn off JouleHeating, turn UseJouleHeating=.false. in UAM.in
     !! To turn off Conduction, turn UseConduction=.false. in UAM.in

    ! JMB:  07/13/2017.
    ! 2nd order conduction update:  Separately add Conduction to this
    ! because Conduction now spans(0:nAlts+1)
    Temperature(1:nAlts, 1:nLons, 1:nLats, iBlock) = &
      Temperature(1:nAlts, 1:nLons, 1:nLats, iBlock) + &
      Dt*(LowAtmosRadRate(1:nAlts, 1:nLons, 1:nLats, iBlock) &
          /TempUnit(1:nAlts, 1:nLons, 1:nLats, iBlock) &
          - RadCooling(1:nAlts, 1:nLons, 1:nLats, iBlock) &
          + EuvHeating(1:nAlts, 1:nLons, 1:nLats, iBlock) &
          + PhotoElectronHeating(1:nAlts, 1:nLons, 1:nLats, iBlock) &
          + JouleHeating(:, :, :, iBlock) &
          + ElectronHeating(:, :, :, iBlock) &
          + QnirTOT(1:nAlts, 1:nLons, 1:nLats, iBlock)) &
      + ChemicalHeatingRate(:, :, :, iBlock) &
      + UserHeatingRate(1:nAlts, 1:nLons, 1:nLats, iBlock)

    Temperature(0:nAlts + 1, 1:nLons, 1:nLats, iBlock) = &
      Temperature(0:nAlts + 1, 1:nLons, 1:nLats, iBlock) &
      + Conduction(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)

    call report("done with temperature (add_sources)", 5)

    !-------------------------------------------
    ! This is an example of a user output:
    ! 'Joule Heating' is pre-registered in init_usr_output_registry (user.f90);
    ! add_usr_output stores it into that slot by name (no slot bookkeeping).
    !-------------------------------------------

    call add_usr_output(JouleHeating(:, :, :, iBlock), 'Joule Heating', 'K/s', &
                        iBlock=iBlock)

    !-------------------------------------------------------------------------
    ! Neutral Velocity Source Terms
    !-------------------------------------------------------------------------

     !! To turn off IonDrag, turn UseIonDrag=.false. in UAM.in
    do iDir = 1, 3
      ! Ion drag + gravity wave acceleration are defined 1 - nAlts
      Velocity(1:nAlts, 1:nLons, 1:nLats, iDir, iBlock) = &
        Velocity(1:nAlts, 1:nLons, 1:nLats, iDir, iBlock) + &
        Dt*IonDrag(:, :, :, iDir, iBlock) + GWAccel(:, :, :, iDir, iBlock)
      ! Viscosity is defined 0 - nAlts + 1
      Velocity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock) = &
        Velocity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock) + &
        Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock)
    enddo

     !! To turn off NeutralFriction, turn UseNeutralFriction=.false. in UAM.in
    do iSpecies = 1, nSpecies
      ! Ion drag + neutral friction are defined 1 - nAlts:
      VerticalVelocity(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock) = &
        VerticalVelocity(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock) + &
        Dt*(VerticalIonDrag(:, :, :, iSpecies, iBlock))
      ! Viscosity is defined 0 - nAlts + 1
      VerticalVelocity(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) = &
        VerticalVelocity(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) + &
        VerticalViscosityS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock)
    enddo

    !-------------------------------------------------------------------------
    ! Electron Temperatures
    !-------------------------------------------------------------------------

    if (DoCheckForNans) call check_for_nans_ions('before e-temp')

    call calc_electron_ion_temperature(iBlock)

    !-------------------------------------------------------------------------
    ! Bulk Quantities (rho, number den, vertical velocity, electron den)
    !-------------------------------------------------------------------------

    IDensityS(:, :, :, ie_, iBlock) = 0.0
    do iIon = 1, nIons - 1
      IDensityS(:, :, :, ie_, iBlock) = &
        IDensityS(:, :, :, ie_, iBlock) + &
        IDensityS(:, :, :, iIon, iBlock)
    enddo

    Rho(1:nAlts, 1:nLons, 1:nLats, iBlock) = 0.0
    NDensity(1:nAlts, 1:nLons, 1:nLats, iBlock) = 0.0
    Velocity(1:nAlts, 1:nLons, 1:nLats, iUp_, iBlock) = 0.0

    do iSpecies = 1, nSpecies
      Rho(1:nAlts, 1:nLons, 1:nLats, iBlock) = &
        Rho(1:nAlts, 1:nLons, 1:nLats, iBlock) + &
        Mass(iSpecies)* &
        NDensityS(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)
      NDensity(1:nAlts, 1:nLons, 1:nLats, iBlock) = &
        NDensity(1:nAlts, 1:nLons, 1:nLats, iBlock) + &
        NDensityS(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)
    enddo

    ! Have to do this separately, since depends on Rho
    do iSpecies = 1, nSpecies
      Velocity(1:nAlts, 1:nLons, 1:nLats, iUp_, iBlock) = &
        Velocity(1:nAlts, 1:nLons, 1:nLats, iUp_, iBlock) + &
        VerticalVelocity(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)* &
        Mass(iSpecies)* &
        NDensityS(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)/ &
        Rho(1:nAlts, 1:nLons, 1:nLats, iBlock)
    enddo

  enddo

  call correct_min_ion_density

  if (DoCheckForNans) then
    call check_for_nans_ions("After Sources")
    call check_for_nans_neutrals("After Sources")
    call check_for_nans_temps("After Sources")
  endif

end subroutine add_sources
