!  Copyright (C) 2002 Regents of the University of Michigan, portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf

subroutine add_sources

  use ModGITM
  use ModTime
  use ModSources
  use ModInputs
  use ModUserGITM

  implicit none

  integer :: iBlock, iLon, iLat, iAlt, iSpecies
  logical :: IsFirstTime = .true.

  call report("add_sources", 2)

  if (UseDynamo .and. .not. Is1D) then
    if (floor((tSimulation - dt)/DtPotential) /= &
        floor((tsimulation)/DtPotential) .or. IsFirstTime) then
      ! The iLon and iLat are dummy variables...
      call UA_calc_electrodynamics(iLon, iLat)
      IsFirstTime = .false.
    endif
  endif

  do iBlock = 1, nBlocks

    ! All the physics is left out or added in in calc_GITM_sources.  If
    ! you want to turn something off, look for the UseWhatever variable
    ! in calc_GITM_sources.  Then fill the source with 0.0, so this routine
    ! does not change.

    call calc_GITM_sources(iBlock)

     !! To turn off EuvHeating, turn UseSolarHeating=.false. in UAM.in
     !! To turn off JouleHeating, turn UseJouleHeating=.false. in UAM.in
     !! To turn off Conduction, turn UseConduction=.false. in UAM.in

    Temperature(1:nAlts, 1:nLons, 1:nLats, iBlock) = &
      Temperature(1:nAlts, 1:nLons, 1:nLats, iBlock) + Dt*( &
      LowAtmosRadRate(1:nAlts, 1:nLons, 1:nLats, iBlock) &
      /TempUnit(1:nAlts, 1:nLons, 1:nLats, iBlock) &
      + EuvHeating(1:nAlts, 1:nLons, 1:nLats, iBlock) &
      - RadCooling(1:nAlts, 1:nLons, 1:nLats, iBlock) &
      + JouleHeating(:, :, :, iBlock)) &
      + ChemicalHeatingRate(:, :, :, iBlock)

!     write(*,*) Temperature(1:nAlts,1,1,1)

    userdata1D(:, 1, 1, 1) = Temperature(1:nAlts, 1, 1, 1)
    userdata1D(:, 1, 1, 6) = Dt*( &
                             LowAtmosRadRate(1:nAlts, 1, 1, iBlock)/ &
                             TempUnit(1:nAlts, 1, 1, iBlock))
    userdata1D(:, 1, 1, 7) = Dt*EuvHeating(1:nAlts, 1, 1, iBlock)
    userdata1D(:, 1, 1, 8) = -Dt*RadCooling(1:nAlts, 1, 1, iBlock)
    userdata1D(:, 1, 1, 9) = Conduction(1:nAlts, 1, 1, iBlock)
    do ialt = 1, nalts
      userdata1D(iAlt, 1, 1, :) = userdata1D(ialt, 1, 1, :)*tempunit(iAlt, 1, 1, iBlock)
    enddo
    !-------------------------------------------
    ! This is an example of a user output:

    UserData3D(:, :, :, 1, iBlock) = 0.0
    UserData3D(1:nAlts, 1:nLons, 1:nLats, 1, iBlock) = JouleHeating(:, :, :, iBlock)

    do while (minval(temperature(1:nAlts, 1:nLons, 1:nLats, iBlock)) < 0.0)
      write(*, *) "Negative Temperature Found!!!  Correcting!!!"
      do iLon = 1, nLons
        do iLat = 1, nLats
          iAlt = 1
          if (temperature(iAlt, iLon, iLat, iBlock) < 0.0) &
            temperature(iAlt, iLon, iLat, iBlock) = &
            temperature(iAlt - 1, iLon, iLat, iBlock)
          do iAlt = 2, nAlts
            if (temperature(iAlt, iLon, iLat, iBlock) < 0.0) then
              temperature(iAlt, iLon, iLat, iBlock) = &
                (temperature(iAlt - 1, iLon, iLat, iBlock) + &
                 temperature(iAlt + 1, iLon, iLat, iBlock))/2.0

              write(*, *) "Sources : ", &
                temperature(iAlt, iLon, iLat, iBlock), &
                EuvHeating(iAlt, iLon, iLat, iBlock)*dt, &
                RadCooling(iAlt, iLon, iLat, iBlock)*dt, &
                JouleHeating(iAlt, iLon, iLat, iBlock)*dt, &
                Conduction(iAlt, iLon, iLat, iBlock), &
                ChemicalHeatingRate(iAlt, iLon, iLat, iBlock)
              call stop_gitm('Negative Temperature Found')

            endif
          enddo
        enddo
      enddo
    enddo

    if (iDebugLevel > 2 .and. Is1D) then
!        do iAlt = 1,nAlts
      iAlt = 10
      write(*, *) "===> Temp Sources : ", iAlt, dt, &
        EuvHeating(iAlt, 1, 1, iBlock)*dt, &
        !                NOCooling(iAlt,1,1,iBlock)*dt, &
        !                OCooling(iAlt,1,1,iBlock)*dt, &
        JouleHeating(iAlt, 1, 1, iBlock)*dt, &
        ChemicalHeatingRate(iAlt, 1, 1, iBlock), &
        Conduction(iAlt, 1, 1, iBlock), temperature(iAlt, 1, 1, iBlock)
!        enddo
    endif

    iAlt = nAlts - 2
    if (iDebugLevel > 2) &
      write(*, *) "===> Sum Temp Sources : ", &
      sum(EuvHeating(iAlt, 1:nLons, 1:nLats, iBlock))*dt, &
      sum(NOCooling(iAlt, :, :, iBlock))*dt, &
      sum(OCooling(iAlt, :, :, iBlock))*dt, &
      sum(JouleHeating(iAlt, :, :, iBlock))*dt, &
      sum(Conduction(iAlt, :, :, iBlock))

     !! To turn off IonDrag, turn UseIonDrag=.false. in UAM.in

    Velocity(1:nAlts, 1:nLons, 1:nLats, :, iBlock) = &
      Velocity(1:nAlts, 1:nLons, 1:nLats, :, iBlock) + Dt*( &
      IonDrag(:, :, :, :, iBlock)) + Viscosity(:, :, :, :, iBlock)

     !! To turn off IonDrag, turn UseIonDrag=.false. in UAM.in
     !! To turn off NeutralFriction, turn UseNeutralFriction=.false. in UAM.in

    do iSpecies = 1, nSpecies
      VerticalVelocity(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock) = &
        VerticalVelocity(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock) + &
        Dt*(VerticalIonDrag(:, :, :, iSpecies, iBlock)) + &
        NeutralFriction(:, :, :, iSpecies)

    enddo

    call planet_limited_fluxes(iBlock)

    call calc_electron_temperature(iBlock)

     !! To turn off Diffusion, turn UseDiffusion=.false. in UAM.in

!     do iSpecies = 1, nSpecies
!        NDensityS(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock) =  &
!             NDensityS(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)+ &
!             Diffusion(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)*Dt
!     enddo

    do iLat = 1, nLats
      do iLon = 1, nLons
        do iAlt = 1, nAlts
          Rho(iAlt, iLon, iLat, iBlock) = &
            sum(Mass(1:nSpecies)* &
                NDensityS(iAlt, iLon, iLat, 1:nSpecies, iBlock))
          NDensity(iAlt, iLon, iLat, iBlock) = &
            sum(NDensityS(iAlt, iLon, iLat, 1:nSpecies, iBlock))
        enddo
      enddo
    enddo

    Velocity(1:nAlts, 1:nLons, 1:nLats, iUp_, iBlock) = 0.0
    do iSpecies = 1, nSpecies
      Velocity(1:nAlts, 1:nLons, 1:nLats, iUp_, iBlock) = &
        Velocity(1:nAlts, 1:nLons, 1:nLats, iUp_, iBlock) + &
        VerticalVelocity(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)* &
        Mass(iSpecies)* &
        NDensityS(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)/ &
        Rho(1:nAlts, 1:nLons, 1:nLats, iBlock)
    enddo

  enddo

end subroutine add_sources
