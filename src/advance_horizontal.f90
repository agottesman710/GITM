! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

!------------------------------------------------------------------------------
! Calculate the horizontal advection terms
!------------------------------------------------------------------------------

subroutine advance_horizontal_all

  use ModInputs
  use ModGitm

  implicit none

  integer :: iBlock

  call report("advance_horizontal_all", 1)
  call start_timing("horizontal_all")

  call exchange_messages_sphere

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle

    call calc_rates(iBlock)
    call calc_physics(iBlock)

    if (.not. IsFullSphere) call set_horizontal_bcs(iBlock)

    call advance_horizontal(iBlock)

  enddo

  ! Sync everything up again.

  call exchange_messages_sphere

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    if (.not. IsFullSphere) call set_horizontal_bcs(iBlock)
  enddo

  call correct_min_ion_density

  if (DoCheckForNans) then
    call check_for_nans_ions("After Horizontal")
    call check_for_nans_neutrals("After Horizontal")
    call check_for_nans_temps("After Horizontal")
  endif

  call end_timing("horizontal_all")

end subroutine advance_horizontal_all

!------------------------------------------------------------------------------
! Advance horizontal for all altitudes
!------------------------------------------------------------------------------

subroutine advance_horizontal(iBlock)

  use ModConstants, only: pi
  use ModSizeGitm
  use ModPlanet, only: nSpecies, nIonsAdvect
  use ModGITM
  use ModInputs
  !use ModSources, only: HorizontalTempSource
  !Atheer Alhothali, Jan, 2026: Add accelerations components
  use ModSources, only: HorizontalTempSource, &
                        HorizAdvection, HorizPressureGrad, &
                        HorizCoriolis, Centrifugal, &
                        VertAdvection

  use ieee_arithmetic
  use ModGitmGeometry, only: CosLatitude_GB, TanLatitude_GB
  use ModGitmHorizOps, only: UAM_Gradient, horiz_rusanov

  implicit none

  integer, intent(in) :: iBlock

  integer :: iAlt, iIon, iLon, iLat, iSpecies, iDir
  logical :: IsFound

  real :: MaxDiff

  real :: DivIVelocityLocal(nAlts, nLons, nLats)
  real :: Vi(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2)
  real :: change(nAlts, nLons, nLats)
  real :: iVelGradient(nAlts, nLons, nLats, 3)
  real :: tanlat

  real :: cp_C(1:nLons, 1:nLats)
  real :: Rho_C(-1:nLons + 2, -1:nLats + 2)
  real :: Temp_C(-1:nLons + 2, -1:nLats + 2)
  real :: gamma_C(-1:nLons + 2, -1:nLats + 2)
  real :: Vel_CD(-1:nLons + 2, -1:nLats + 2, 3)
  real :: IVel_CD(-1:nLons + 2, -1:nLats + 2, 3)
  real :: Num_CV(-1:nLons + 2, -1:nLats + 2, nSpecies)
  real :: VertVel_CV(-1:nLons + 2, -1:nLats + 2, nSpecies)
  real :: INum_CV(-1:nLons + 2, -1:nLats + 2, nIonsAdvect)

  real :: NewRho_C(nLons, nLats)
  real :: NewTemp_C(nLons, nLats)
  real :: NewVel_CD(nLons, nLats, 3)
  real :: NewNum_CV(nLons, nLats, nSpecies)
  real :: NewVertVel_CV(nLons, nLats, nSpecies)
  real :: NewINum_CV(nLons, nLats, nIonsAdvect)

  ! Vertical derivative of current variable (needed for topography only)
  real :: dVarDAlt_C(nLons, nLats)

  ! JMB: 06/2016.
  ! The following Variables enable us to use RK-4 time-stepping
  real :: OrigRho_C(nLons, nLats)
  real :: OrigTemp_C(nLons, nLats)
  real :: OrigVel_CD(nLons, nLats, 3)
  real :: OrigNum_CV(nLons, nLats, nSpecies)
  real :: OrigVertVel_CV(nLons, nLats, nSpecies)
  real :: OrigINum_CV(nLons, nLats, nIonsAdvect)

  real :: UpdatedRho_C(nLons, nLats)
  real :: UpdatedTemp_C(nLons, nLats)
  real :: UpdatedVel_CD(nLons, nLats, 3)
  real :: UpdatedNum_CV(nLons, nLats, nSpecies)
  real :: UpdatedVertVel_CV(nLons, nLats, nSpecies)
  real :: UpdatedINum_CV(nLons, nLats, nIonsAdvect)

  real :: K1Rho_C(nLons, nLats)
  real :: K1Temp_C(nLons, nLats)
  real :: K1Vel_CD(nLons, nLats, 3)
  real :: K1Num_CV(nLons, nLats, nSpecies)
  real :: K1VertVel_CV(nLons, nLats, nSpecies)
  real :: K1INum_CV(nLons, nLats, nIonsAdvect)

  real :: K2Rho_C(nLons, nLats)
  real :: K2Temp_C(nLons, nLats)
  real :: K2Vel_CD(nLons, nLats, 3)
  real :: K2Num_CV(nLons, nLats, nSpecies)
  real :: K2VertVel_CV(nLons, nLats, nSpecies)
  real :: K2INum_CV(nLons, nLats, nIonsAdvect)

  real :: K3Rho_C(nLons, nLats)
  real :: K3Temp_C(nLons, nLats)
  real :: K3Vel_CD(nLons, nLats, 3)
  real :: K3Num_CV(nLons, nLats, nSpecies)
  real :: K3VertVel_CV(nLons, nLats, nSpecies)
  real :: K3INum_CV(nLons, nLats, nIonsAdvect)

  real :: K4Rho_C(nLons, nLats)
  real :: K4Temp_C(nLons, nLats)
  real :: K4Vel_CD(nLons, nLats, 3)
  real :: K4Num_CV(nLons, nLats, nSpecies)
  real :: K4VertVel_CV(nLons, nLats, nSpecies)
  real :: K4INum_CV(nLons, nLats, nIonsAdvect)
  !----------------------------------------------------------------------------
  MaxDiff = 0.0

  call report("advance_horizontal", 2)

  do iAlt = 1, nAlts
    !Atheer Alhothali, Jan, 2026: Initialize accelerations
    HorizAdvection(iAlt, :, :, :, iBlock) = 0.0
    HorizPressureGrad(iAlt, :, :, :, iBlock) = 0.0
    HorizCoriolis(iAlt, :, :, :, iBlock) = 0.0
    Centrifugal(iAlt, :, :, :, iBlock) = 0.0
    VertAdvection(iAlt, :, :, :, iBlock) = 0.0

    cp_c = cp(iAlt, :, :, iBlock)
    Gamma_c = gamma(iAlt, :, :, iBlock)
    Rho_C = Rho(iAlt, :, :, iBlock)
    Vel_CD = Velocity(iAlt, :, :, :, iBlock)
    VertVel_CV = VerticalVelocity(iAlt, :, :, 1:nSpecies, iBlock)
    Num_CV = nDensityS(iAlt, :, :, 1:nSpecies, iBlock)
    Temp_C = Temperature(iAlt, :, :, iBlock)

    IVel_CD = IVelocity(iAlt, :, :, :, iBlock)
    INum_CV = IDensityS(iAlt, :, :, 1:nIonsAdvect, iBlock)

    !------------
    ! BEGIN RK-4
    NewRho_C = Rho_C(1:nLons, 1:nLats)
    NewVel_CD = Vel_CD(1:nLons, 1:nLats, :)
    NewNum_CV = Num_CV(1:nLons, 1:nLats, :)
    NewVertVel_CV = VertVel_CV(1:nLons, 1:nLats, :)
    NewTemp_C = Temp_C(1:nLons, 1:nLats)
    NewINum_CV = INum_CV(1:nLons, 1:nLats, :)

    OrigRho_C = Rho_C(1:nLons, 1:nLats)
    OrigVel_CD = Vel_CD(1:nLons, 1:nLats, :)
    OrigNum_CV = Num_CV(1:nLons, 1:nLats, :)
    OrigVertVel_CV = VertVel_CV(1:nLons, 1:nLats, :)
    OrigTemp_C = Temp_C(1:nLons, 1:nLats)
    OrigINum_CV = INum_CV(1:nLons, 1:nLats, :)

!!! 1st Update Step
    call horizontal_solver

    K1Rho_C = NewRho_C(1:nLons, 1:nLats) - Rho_C(1:nLons, 1:nLats)
    K1Vel_CD = NewVel_CD(1:nLons, 1:nLats, 1:3) - &
               Vel_CD(1:nLons, 1:nLats, 1:3)
    K1Num_CV = NewNum_CV(1:nLons, 1:nLats, 1:nSpecies) - &
               Num_CV(1:nLons, 1:nLats, 1:nSpecies)
    K1VertVel_CV = NewVertVel_CV(1:nLons, 1:nLats, 1:nSpecies) - &
                   VertVel_CV(1:nLons, 1:nLats, 1:nSpecies)
    K1Temp_C = NewTemp_C(1:nLons, 1:nLats) - Temp_C(1:nLons, 1:nLats)
    K1INum_CV = NewINum_CV(1:nLons, 1:nLats, 1:nIonsAdvect) - &
                INum_CV(1:nLons, 1:nLats, 1:nIonsAdvect)

    UpdatedRho_C = 0.5*K1Rho_C(1:nLons, 1:nLats) + &
                   OrigRho_C(1:nLons, 1:nLats)
    UpdatedVel_CD = 0.5*K1Vel_CD(1:nLons, 1:nLats, 1:3) + &
                    OrigVel_CD(1:nLons, 1:nLats, 1:3)
    UpdatedNum_CV = 0.5*K1Num_CV(1:nLons, 1:nLats, 1:nSpecies) + &
                    OrigNum_CV(1:nLons, 1:nLats, 1:nSpecies)
    UpdatedVertVel_CV = 0.5*K1VertVel_CV(1:nLons, 1:nLats, 1:nSpecies) + &
                        OrigVertVel_CV(1:nLons, 1:nLats, 1:nSpecies)
    UpdatedTemp_C = 0.5*K1Temp_C(1:nLons, 1:nLats) + &
                    OrigTemp_C(1:nLons, 1:nLats)
    UpdatedINum_CV = 0.5*K1INum_CV(1:nLons, 1:nLats, 1:nIonsAdvect) + &
                     OrigINum_CV(1:nLons, 1:nLats, 1:nIonsAdvect)

    Rho_C(1:nLons, 1:nLats) = UpdatedRho_C
    Vel_CD(1:nLons, 1:nLats, :) = UpdatedVel_CD
    Num_CV(1:nLons, 1:nLats, :) = UpdatedNum_CV
    VertVel_CV(1:nLons, 1:nLats, :) = UpdatedVertVel_CV
    Temp_C(1:nLons, 1:nLats) = UpdatedTemp_C
    INum_CV(1:nLons, 1:nLats, :) = UpdatedINum_CV

    NewRho_C = UpdatedRho_C
    NewVel_CD = UpdatedVel_CD
    NewNum_CV = UpdatedNum_CV
    NewVertVel_CV = UpdatedVertVel_CV
    NewTemp_C = UpdatedTemp_C
    NewINum_CV = UpdatedINum_CV

!!! 2nd Update Step
    call horizontal_solver

    K2Rho_C = NewRho_C(1:nLons, 1:nLats) - Rho_C(1:nLons, 1:nLats)
    K2Vel_CD = NewVel_CD(1:nLons, 1:nLats, 1:3) - &
               Vel_CD(1:nLons, 1:nLats, 1:3)
    K2Num_CV = NewNum_CV(1:nLons, 1:nLats, 1:nSpecies) - &
               Num_CV(1:nLons, 1:nLats, 1:nSpecies)
    K2VertVel_CV = NewVertVel_CV(1:nLons, 1:nLats, 1:nSpecies) - &
                   VertVel_CV(1:nLons, 1:nLats, 1:nSpecies)
    K2Temp_C = NewTemp_C(1:nLons, 1:nLats) - Temp_C(1:nLons, 1:nLats)
    K2INum_CV = NewINum_CV(1:nLons, 1:nLats, 1:nIonsAdvect) - &
                INum_CV(1:nLons, 1:nLats, 1:nIonsAdvect)

    UpdatedRho_C = 0.5*K2Rho_C(1:nLons, 1:nLats) + &
                   OrigRho_C(1:nLons, 1:nLats)
    UpdatedVel_CD = 0.5*K2Vel_CD(1:nLons, 1:nLats, 1:3) + &
                    OrigVel_CD(1:nLons, 1:nLats, 1:3)
    UpdatedNum_CV = 0.5*K2Num_CV(1:nLons, 1:nLats, 1:nSpecies) + &
                    OrigNum_CV(1:nLons, 1:nLats, 1:nSpecies)
    UpdatedVertVel_CV = 0.5*K2VertVel_CV(1:nLons, 1:nLats, 1:nSpecies) + &
                        OrigVertVel_CV(1:nLons, 1:nLats, 1:nSpecies)
    UpdatedTemp_C = 0.5*K2Temp_C(1:nLons, 1:nLats) + &
                    OrigTemp_C(1:nLons, 1:nLats)
    UpdatedINum_CV = 0.5*K2INum_CV(1:nLons, 1:nLats, 1:nIonsAdvect) + &
                     OrigINum_CV(1:nLons, 1:nLats, 1:nIonsAdvect)

    Rho_C(1:nLons, 1:nLats) = UpdatedRho_C
    Vel_CD(1:nLons, 1:nLats, :) = UpdatedVel_CD
    Num_CV(1:nLons, 1:nLats, :) = UpdatedNum_CV
    VertVel_CV(1:nLons, 1:nLats, :) = UpdatedVertVel_CV
    Temp_C(1:nLons, 1:nLats) = UpdatedTemp_C
    INum_CV(1:nLons, 1:nLats, :) = UpdatedINum_CV

    NewRho_C = UpdatedRho_C
    NewVel_CD = UpdatedVel_CD
    NewNum_CV = UpdatedNum_CV
    NewVertVel_CV = UpdatedVertVel_CV
    NewTemp_C = UpdatedTemp_C
    NewINum_CV = UpdatedINum_CV

!!! 3rd Update Step
    call horizontal_solver

    K3Rho_C = NewRho_C(1:nLons, 1:nLats) - Rho_C(1:nLons, 1:nLats)
    K3Vel_CD = NewVel_CD(1:nLons, 1:nLats, 1:3) - &
               Vel_CD(1:nLons, 1:nLats, 1:3)
    K3Num_CV = NewNum_CV(1:nLons, 1:nLats, 1:nSpecies) - &
               Num_CV(1:nLons, 1:nLats, 1:nSpecies)
    K3VertVel_CV = NewVertVel_CV(1:nLons, 1:nLats, 1:nSpecies) - &
                   VertVel_CV(1:nLons, 1:nLats, 1:nSpecies)
    K3Temp_C = NewTemp_C(1:nLons, 1:nLats) - Temp_C(1:nLons, 1:nLats)
    K3INum_CV = NewINum_CV(1:nLons, 1:nLats, 1:nIonsAdvect) - &
                INum_CV(1:nLons, 1:nLats, 1:nIonsAdvect)

    UpdatedRho_C = K3Rho_C(1:nLons, 1:nLats) + &
                   OrigRho_C(1:nLons, 1:nLats)
    UpdatedVel_CD = K3Vel_CD(1:nLons, 1:nLats, 1:3) + &
                    OrigVel_CD(1:nLons, 1:nLats, 1:3)
    UpdatedNum_CV = K3Num_CV(1:nLons, 1:nLats, 1:nSpecies) + &
                    OrigNum_CV(1:nLons, 1:nLats, 1:nSpecies)
    UpdatedVertVel_CV = K3VertVel_CV(1:nLons, 1:nLats, 1:nSpecies) + &
                        OrigVertVel_CV(1:nLons, 1:nLats, 1:nSpecies)
    UpdatedTemp_C = K3Temp_C(1:nLons, 1:nLats) + &
                    OrigTemp_C(1:nLons, 1:nLats)
    UpdatedINum_CV = K3INum_CV(1:nLons, 1:nLats, 1:nIonsAdvect) + &
                     OrigINum_CV(1:nLons, 1:nLats, 1:nIonsAdvect)

    Rho_C(1:nLons, 1:nLats) = UpdatedRho_C
    Vel_CD(1:nLons, 1:nLats, :) = UpdatedVel_CD
    Num_CV(1:nLons, 1:nLats, :) = UpdatedNum_CV
    VertVel_CV(1:nLons, 1:nLats, :) = UpdatedVertVel_CV
    Temp_C(1:nLons, 1:nLats) = UpdatedTemp_C
    INum_CV(1:nLons, 1:nLats, :) = UpdatedINum_CV

    NewRho_C = UpdatedRho_C
    NewVel_CD = UpdatedVel_CD
    NewNum_CV = UpdatedNum_CV
    NewVertVel_CV = UpdatedVertVel_CV
    NewTemp_C = UpdatedTemp_C
    NewINum_CV = UpdatedINum_CV

!!! 4th (Final) Update Step
    call horizontal_solver

    K4Rho_C = NewRho_C(1:nLons, 1:nLats) - Rho_C(1:nLons, 1:nLats)
    K4Vel_CD = NewVel_CD(1:nLons, 1:nLats, 1:3) - &
               Vel_CD(1:nLons, 1:nLats, 1:3)
    K4Num_CV = NewNum_CV(1:nLons, 1:nLats, 1:nSpecies) - &
               Num_CV(1:nLons, 1:nLats, 1:nSpecies)
    K4VertVel_CV = NewVertVel_CV(1:nLons, 1:nLats, 1:nSpecies) - &
                   VertVel_CV(1:nLons, 1:nLats, 1:nSpecies)
    K4Temp_C = NewTemp_C(1:nLons, 1:nLats) - Temp_C(1:nLons, 1:nLats)
    K4INum_CV = NewINum_CV(1:nLons, 1:nLats, 1:nIonsAdvect) - &
                INum_CV(1:nLons, 1:nLats, 1:nIonsAdvect)

    UpdatedRho_C = OrigRho_C + (1.0/6.0)* &
                   (K1Rho_C + 2.0*K2Rho_C + 2.0*K3Rho_C + K4Rho_C)

    UpdatedVel_CD = OrigVel_CD + (1.0/6.0)* &
                    (K1Vel_CD + 2.0*K2Vel_CD + 2.0*K3Vel_CD + K4Vel_CD)

    UpdatedNum_CV = OrigNum_CV + (1.0/6.0)* &
                    (K1Num_CV + 2.0*K2Num_CV + 2.0*K3Num_CV + K4Num_CV)

    UpdatedVertVel_CV = OrigVertVel_CV + (1.0/6.0)* &
                        (K1VertVel_CV + 2.0*K2VertVel_CV + 2.0*K3VertVel_CV + K4VertVel_CV)

    UpdatedTemp_C = OrigTemp_C + (1.0/6.0)* &
                    (K1Temp_C + 2.0*K2Temp_C + 2.0*K3Temp_C + K4Temp_C)

    UpdatedINum_CV = OrigINum_CV + (1.0/6.0)* &
                     (K1INum_CV + 2.0*K2INum_CV + 2.0*K3INum_CV + K4INum_CV)

    NewRho_C = UpdatedRho_C
    NewVel_CD = UpdatedVel_CD
    NewNum_CV = UpdatedNum_CV
    NewVertVel_CV = UpdatedVertVel_CV
    NewTemp_C = UpdatedTemp_C
    NewINum_CV = UpdatedINum_CV

    ! END RK-4
    ! ---------
    ! JMB:  06/2016
    ! After the RK-4 Update, we update the state variables
    Rho(iAlt, 1:nLons, 1:nLats, iBlock) = NewRho_C
    Velocity(iAlt, 1:nLons, 1:nLats, :, iBlock) = NewVel_CD

    HorizontalTempSource(iAlt, 1:nLons, 1:nLats, iBlock) = &
      NewTemp_C - Temperature(iAlt, 1:nLons, 1:nLats, iBlock)

    Temperature(iAlt, 1:nLons, 1:nLats, iBlock) = NewTemp_C
    VerticalVelocity(iAlt, 1:nLons, 1:nLats, 1:nSpecies, iBlock) = &
      NewVertVel_CV

    if (minval(NewNum_CV) < 0.0) then
      write(*, *) "Negative Density after horizontal advection!!"
      write(*, *) "Correcting...."
      do iLat = 1, nLats
        do iLon = 1, nLons
          IsFound = .false.
          do iSpecies = 1, nSpecies
            if (NewNum_CV(iLon, iLat, iSpecies) < 0.0) then
              write(*, *) "Species : ", iLon, iLat, iAlt, iSpecies, iBlock
              ! call stop_gitm("neg ion density! stopping in advance_horizontal")
              if (iSpecies <= nSpecies) then
                NewNum_CV(iLon, iLat, iSpecies) = MinNeutralDensityAdvect
              else
                NewNum_CV(iLon, iLat, iSpecies) = MinNeutralDensity
              endif

              IsFound = .true.
            endif
          enddo
          If (IsFound) then
            Rho(iAlt, iLon, iLat, iBlock) = 0.0
            do iSpecies = 1, nSpecies
              Rho(iAlt, iLon, iLat, iBlock) = &
                Rho(iAlt, iLon, iLat, iBlock) + &
                NewNum_CV(iLon, iLat, iSpecies)*Mass(iSpecies)
            enddo
          endif
        enddo
      enddo
    endif

    NDensityS(iAlt, 1:nLons, 1:nLats, 1:nSpecies, iBlock) = NewNum_CV

    if (DoCheckForNans) then
      do iLat = 1, nLats
        do iLon = 1, nLons
          do iDir = 1, 3
            if (ieee_is_nan(Velocity(iAlt, iLon, iLat, iDir, 1))) &
              write(*, *) 'Velocity is nan : ', iLon, iLat, iAlt, iDir
          enddo
        enddo
      enddo
    endif

    if (UseIonAdvection) then

      if (minval(NewINum_CV) < 1.0e2) then
!           write(*,*) "Negative Ion Density after horizontal advection!!"
!           write(*,*) "Correcting...."
        do iLat = 1, nLats
          do iLon = 1, nLons
            do iIon = 1, nIonsAdvect
              if (NewINum_CV(iLon, iLat, iIon) < 1.0e2) then
!                       write(*,*) "Location : ", &
!                            Longitude(iLon,iBlock)*180/pi, &
!                            Latitude(iLat,iBlock)*180/pi, &
!                            Altitude(iAlt)/1000.0, iIon
                NewINum_CV(iLon, iLat, iIon) = 1.0e2
              endif
            enddo
          enddo
        enddo
      endif

      IDensityS(iAlt, 1:nLons, 1:nLats, 1:nIonsAdvect, iBlock) = NewINum_CV
      !\
      ! New Electron Density
      !/
      IDensityS(iAlt, 1:nLons, 1:nLats, ie_, iBlock) = 0.0
      do iIon = 1, nIons - 1
        IDensityS(iAlt, 1:nLons, 1:nLats, ie_, iBlock) = &
          IDensityS(iAlt, 1:nLons, 1:nLats, ie_, iBlock) + &
          IDensityS(iAlt, 1:nLons, 1:nLats, iIon, iBlock)
      enddo
    endif

  enddo

  if (UseIonAdvection .and. UseImprovedIonAdvection) then

    ! This is put here because the ion (parallel) velocity has
    ! been message passed

    ! Let's calculate the divergence of the parallel flow here:

    DivIVelocityLocal = 0.0
    do iDir = 1, 3

      if (NonMagnetic) then
        Vi = iVelocity(:, :, :, iDir, iBlock)
      else
        Vi = iVelocityPar(:, :, :, iDir, iBlock)
      endif

      ! Calculate Gradient First:
      call UAM_Gradient(Vi, IVelGradient, iBlock)

      ! Add to divergence:
      DivIVelocityLocal = &
        DivIVelocityLocal + &
        IVelGradient(1:nAlts, 1:nLons, 1:nLats, iDir)

      !if (iProc == 23 .and. iDir == 3) then
      !   write(*,*) "vi-: ", iDir, Vi(44, 4, :)
      !   write(*,*) "vi : ", iDir, Vi(45, 4, :)
      !   write(*,*) "vi+: ", iDir, Vi(46, 4, :)
      !   write(*,*) "ivelgrad : ", IVelGradient(45,4,:,iDir)
      !endif

      if (iDir == 2) then
        ! Add to divergence for latitude:
        do iLat = 1, nLats
          do iLon = 1, nLons
            TanLat = TanLatitude_GB(iLon, iLat, iBlock)
            if (TanLat > 5.0) TanLat = 5.0
            if (TanLat < -5.0) TanLat = -5.0
            do iAlt = 1, nAlts
              DivIVelocityLocal(iAlt, iLon, iLat) = &
                DivIVelocityLocal(iAlt, iLon, iLat) - &
                TanLat*Vi(iAlt, iLon, iLat)* &
                InvRadialDistance_GB(iAlt, iLon, iLat, iBlock)
            enddo
          enddo
        enddo
      endif

      if (iDir == 3) then
        ! Add to divergence for radial:

        do iLat = 1, nLats
          do iLon = 1, nLons
            do iAlt = 1, nAlts
              DivIVelocityLocal(iAlt, iLon, iLat) = &
                DivIVelocityLocal(iAlt, iLon, iLat) + &
                2*Vi(iAlt, iLon, iLat)* &
                InvRadialDistance_GB(iAlt, iLon, iLat, iBlock)

            enddo
          enddo
        enddo
      endif

    enddo

    ! supress near the poles:
    do iLat = 1, nLats
      do iLon = 1, nLons
        DivIVelocityLocal(1:nAlts, iLon, iLat) = &
          DivIVelocityLocal(1:nAlts, iLon, iLat)* &
          CosLatitude_GB(iLon, iLat, iBlock)
      enddo
    enddo

    ! New Source Term for the ion density:

    do iIon = 1, nIonsAdvect
      change = dt*DivIVelocityLocal
      IDensityS(1:nAlts, 1:nLons, 1:nLats, iIon, iBlock) = &
        IDensityS(1:nAlts, 1:nLons, 1:nLats, iIon, iBlock)/(1 + change)
    enddo

    IDensityS(:, :, :, ie_, iBlock) = 0.0
    do iIon = 1, nIons - 1
      IDensityS(:, :, :, ie_, iBlock) = &
        IDensityS(:, :, :, ie_, iBlock) + IDensityS(:, :, :, iIon, iBlock)
    enddo

    if (DoCheckForNans) call check_for_nans_ions('After divergence')

  endif

  if (iDebugLevel > 2) &
    write(*, *) "===> advance_horizontal, MaxDiff, IVel, IDens, Dt : ", &
    MaxDiff, maxval(abs(IVel_CD)), &
    maxval(IDensityS(1:nAlts, 1:nLons, 1:nLats, 1:nIonsAdvect, iBlock)), dt

contains

  subroutine horizontal_solver

    !use ModInputs, only: UseCoriolis
    use ModInputs, only: UseCoriolis
    use ModGitmGeometry, only: SinLatitude_GB, CosLatitude_GB, &
                               TanLatitude_GB

    ! Solve horizontal equations for a single block

    integer :: iDim, iSpc

    real, dimension(-1:nLons + 2, -1:nLats + 2):: &
      Quantity
    real, dimension(nLons, nLats)          :: &
      GradEastQuantity, GradNorthQuantity, DiffQuantity
    real, dimension(nLons, nLats)          :: &
      GradEastRho_C, GradNorthRho_C, &
      DiffJRho_C, DiffKRho_C
!    real, dimension(nLons,nLats)          :: &
!         GradEastTemp_C, GradNorthTemp_C, &
!         DiffJTemp_C, DiffKTemp_C, DivVel_C
    real, dimension(nLons, nLats)          :: &
      GradEastTemp_C, GradNorthTemp_C, &
      DiffJTemp_C, DiffKTemp_C, DivVel_C, DivIVel_C
    real, dimension(nLons, nLats, 3)        :: &
      GradEastVel_CD, GradNorthVel_CD, &
      DiffJVel_CD, DiffKVel_CD
    real, dimension(nLons, nLats, 3)        :: &
      GradEastIVel_CD, GradNorthIVel_CD, &
      DiffJIVel_CD, DiffKIVel_CD
    real, dimension(nLons, nLats, nSpecies) :: &
      GradEastVertVel_CV, GradNorthVertVel_CV, &
      DiffJVertVel_CV, DiffKVertVel_CV
    real, dimension(nLons, nLats, nSpecies) :: &
      GradEastNum_CV, GradNorthNum_CV, &
      DiffJNum_CV, DiffKNum_CV
    real, dimension(nLons, nLats, nIonsAdvect) :: &
      GradEastINum_CV, GradNorthINum_CV, &
      DiffJINum_CV, DiffKINum_CV

    real :: CoriolisSin, CoriolisCos, CentrifugalParameter

    real :: RhoTest, CosLat, SinLat

    real :: HalfInvDAlt_C(nLons, nLats)

    integer :: iLon, iLat
    !--------------------------------------------------------------------------
    if (UseTopography) then
      HalfInvDAlt_C = 0.5/dAlt_GB(iAlt, 1:nLons, 1:nLats, iBlock)

      dVarDAlt_C = HalfInvDAlt_C* &
                   (Rho(iAlt + 1, 1:nLons, 1:nLats, iBlock) &
                    - Rho(iAlt - 1, 1:nLons, 1:nLats, iBlock))
    endif
    call horiz_rusanov(iAlt, iBlock, Rho_C, dVarDAlt_C, &
                       GradEastRho_C, GradNorthRho_C, &
                       DiffJRho_C, DiffKRho_C)

    if (UseTopography) dVarDAlt_C = HalfInvDAlt_C* &
                                    (Temperature(iAlt + 1, 1:nLons, 1:nLats, iBlock) &
                                     - Temperature(iAlt - 1, 1:nLons, 1:nLats, iBlock))
    call horiz_rusanov(iAlt, iBlock, Temp_C, dVarDAlt_C, &
                       GradEastTemp_C, GradNorthTemp_C, &
                       DiffJTemp_C, DiffKTemp_C)

    do iDim = 1, 3
      if (UseTopography) dVarDAlt_C = HalfInvDAlt_C* &
                                      (Velocity(iAlt + 1, 1:nLons, 1:nLats, iDim, iBlock) &
                                       - Velocity(iAlt - 1, 1:nLons, 1:nLats, iDim, iBlock))
      call horiz_rusanov(iAlt, iBlock, Vel_CD(:, :, iDim), dVarDAlt_C, &
                         GradEastVel_CD(:, :, iDim), GradNorthVel_CD(:, :, iDim), &
                         DiffJVel_CD(:, :, iDim), DiffKVel_CD(:, :, iDim))

      !GradNorthIVel_C and DiffKIVel_CD did not be used. -Chen
      call horiz_rusanov(iAlt, iBlock, IVel_CD(:, :, iDim), dVarDAlt_C, &
                         GradEastIVel_CD(:, :, iDim), GradNorthIVel_CD(:, :, iDim), &
                         DiffJIVel_CD(:, :, iDim), DiffKIVel_CD(:, :, iDim))
    enddo

    do iLat = 1, nLats
      DivVel_C(:, iLat) = &
        GradNorthVel_CD(:, iLat, iNorth_) + GradEastVel_CD(:, iLat, iEast_) &
        - TanLatitude_GB(1:nLons, iLat, iBlock)*Vel_CD(1:nLons, iLat, iNorth_)* &
        InvRadialDistance_GB(iAlt, 1:nLons, iLat, iBlock)

!.......add DivIVel_C
!        DivIVel_C(:,iLat) = &
!            DivIonVelCoef * ( &
!            GradNorthIVel_CD(:,iLat,iNorth_) + GradEastIVel_CD(:,iLat,iEast_) &
!            - TanLatitude(iLat,iBlock) * IVel_CD(1:nLons,iLat,iNorth_) * &
!            InvRadialDistance_GB(iAlt,1:nLons,iLat,iBlock))
!
!       ! Let's simply zero out the divergence of the horizontal ion velocity
!       ! at latitudes > 75 deg
!       if (abs(Latitude(iLat,iBlock)) >= 1.31) then
!          DivIVel_C(:,iLat) = 0.0
!       endif

    enddo

    do iSpc = 1, nSpecies
      if (UseTopography) dVarDAlt_C = HalfInvDAlt_C* &
                                      (nDensityS(iAlt + 1, 1:nLons, 1:nLats, iSpc, iBlock) &
                                       - nDensityS(iAlt - 1, 1:nLons, 1:nLats, iSpc, iBlock))
      call horiz_rusanov(iAlt, iBlock, Num_CV(:, :, iSpc), dVarDAlt_C, &
                         GradEastNum_CV(:, :, iSpc), GradNorthNum_CV(:, :, iSpc), &
                         DiffJNum_CV(:, :, iSpc), DiffKNum_CV(:, :, iSpc))

      if (UseTopography) dVarDAlt_C = HalfInvDAlt_C* &
                                      (VerticalVelocity(iAlt + 1, 1:nLons, 1:nLats, iSpc, iBlock) &
                                       - VerticalVelocity(iAlt - 1, 1:nLons, 1:nLats, iSpc, iBlock))
      call horiz_rusanov(iAlt, iBlock, VertVel_CV(:, :, iSpc), dVarDAlt_C, &
                         GradEastVertVel_CV(:, :, iSpc), GradNorthVertVel_CV(:, :, iSpc), &
                         DiffJVertVel_CV(:, :, iSpc), DiffKVertVel_CV(:, :, iSpc))

    enddo

    do iSpc = 1, nIonsAdvect
      if (UseTopography) dVarDAlt_C = HalfInvDAlt_C* &
                                      (IDensityS(iAlt + 1, 1:nLons, 1:nLats, iSpc, iBlock) &
                                       - IDensityS(iAlt - 1, 1:nLons, 1:nLats, iSpc, iBlock))
      call horiz_rusanov(iAlt, iBlock, INum_CV(:, :, iSpc), dVarDAlt_C, &
                         GradEastINum_CV(:, :, iSpc), GradNorthINum_CV(:, :, iSpc), &
                         DiffJINum_CV(:, :, iSpc), DiffKINum_CV(:, :, iSpc))
    enddo

    do iLat = 1, nLats
      do iLon = 1, nLons

        SinLat = SinLatitude_GB(iLon, iLat, iBlock)
        CosLat = CosLatitude_GB(iLon, iLat, iBlock)

        CoriolisSin = SinLat*2*OmegaBodyInput
        CoriolisCos = CosLat*2*OmegaBodyInput

        CentrifugalParameter = OmegaBodyInput**2*CosLat*SinLat

        ! drho/dt = -(rho*div V + grad rho * V)
        !         = -[rho*(dv/dLat - v*tan(Lat) + (du/dLon)/cos(Lat))
        !             drho/dLat * vLat + drho/dLon * vLon/cos(Lat)]
        !            / r

        NewRho_C(iLon, iLat) = NewRho_C(iLon, iLat) - Dt*( &
                               Rho_C(iLon, iLat)*DivVel_C(iLon, iLat) &
                               + GradNorthRho_C(iLon, iLat)*Vel_CD(iLon, iLat, iNorth_) &
                               + GradEastRho_C(iLon, iLat)*Vel_CD(iLon, iLat, iEast_)) &
                               + Dt*(DiffJRho_C(iLon, iLat) + DiffKRho_C(iLon, iLat))

        do iSpc = 1, nSpecies
          NewNum_CV(iLon, iLat, iSpc) = NewNum_CV(iLon, iLat, iSpc) - Dt*( &
                                        Num_CV(iLon, iLat, iSpc)*DivVel_C(iLon, iLat) &
                                        + GradNorthNum_CV(iLon, iLat, iSpc)*Vel_CD(iLon, iLat, iNorth_) &
                                        + GradEastNum_CV(iLon, iLat, iSpc)*Vel_CD(iLon, iLat, iEast_)) &
                                        + Dt*( &
                                        DiffJNum_CV(iLon, iLat, iSpc) + DiffKNum_CV(iLon, iLat, iSpc))
        enddo

!...........add divergence term to the horizontal solver of the IONS...........
!...........below is the original codes -chen

!          do iSpc = 1, nIonsAdvect
!             NewINum_CV(iLon,iLat,iSpc) = NewINum_CV(iLon,iLat,iSpc) - Dt * ( &
!!                  INum_CV(iLon,iLat,iSpc) * DivVel_C(iLon,iLat) &
!                  + GradNorthINum_CV(iLon,iLat,iSpc)*IVel_CD(iLon,iLat,iNorth_) &
!                  + GradEastINum_CV(iLon,iLat,iSpc)*IVel_CD(iLon,iLat,iEast_)) &
!                  + Dt * (&
!                  DiffJINum_CV(iLon,iLat,iSpc)+&
!                  DiffKINum_CV(iLon,iLat,iSpc))
!          enddo

        do iSpc = 1, nIonsAdvect
!             if (UseImprovedIonAdvection) then
!                 NewINum_CV(iLon,iLat,iSpc) = NewINum_CV(iLon,iLat,iSpc) - Dt * ( &
!                     INum_CV(iLon,iLat,iSpc) * DivIVel_C(iLon,iLat) &
!                     + GradNorthINum_CV(iLon,iLat,iSpc)*IVel_CD(iLon,iLat,iNorth_) &
!                     + GradEastINum_CV(iLon,iLat,iSpc)*IVel_CD(iLon,iLat,iEast_)) &
!                     + Dt * (&
!                     DiffJINum_CV(iLon,iLat,iSpc)+&
!                     DiffKINum_CV(iLon,iLat,iSpc))
!             else
          NewINum_CV(iLon, iLat, iSpc) = NewINum_CV(iLon, iLat, iSpc) - Dt*( &
                                         +GradNorthINum_CV(iLon, iLat, iSpc)*IVel_CD(iLon, iLat, iNorth_) &
                                         + GradEastINum_CV(iLon, iLat, iSpc)*IVel_CD(iLon, iLat, iEast_)) &
                                         + Dt*( &
                                         DiffJINum_CV(iLon, iLat, iSpc) + &
                                         DiffKINum_CV(iLon, iLat, iSpc))
!             endif
        enddo

        RhoTest = sum(Mass(1:nSpecies)*NewNum_CV(iLon, iLat, 1:nSpecies))

!          if (abs(RhoTest - NewRho_C(iLon,iLat))/RhoTest > 0.1) then
!             write(*,*) "Problem!! ", RhoTest, NewRho_C(iLon,iLat)
!!             call stop_gitm("Have to stop")
!          endif

        ! dv_phi/dt = -(V grad V + (1/rho) grad P)_phi
        ! (1/rho) grad p = grad T + T/rho grad rho

        !NewVel_CD(iLon, iLat, iEast_) = &
        !NewVel_CD(iLon, iLat, iEast_) &
        !- Dt*(Vel_CD(iLon, iLat, iNorth_)*GradNorthVel_CD(iLon, iLat, iEast_) + &
        !Vel_CD(iLon, iLat, iEast_)*GradEastVel_CD(iLon, iLat, iEast_) + &
        !Vel_CD(iLon, iLat, iEast_)*(Vel_CD(iLon, iLat, iUp_) &
        !- TanLatitude_GB(iLon, iLat, iBlock)*Vel_CD(iLon, iLat, iNorth_)) &
        !*InvRadialDistance_GB(iAlt, iLon, iLat, iBlock) + &
        !GradEastTemp_C(iLon, iLat) + &
        !GradEastRho_C(iLon, iLat)*Temp_C(iLon, iLat)/Rho_C(iLon, iLat)) &
        !+ Dt*( &
        !DiffJVel_CD(iLon, iLat, iEast_) + DiffKVel_CD(iLon, iLat, iEast_))

        ! Atheer Alhothali, Jan, 2026: Calculate EAST advection
        HorizAdvection(iAlt, iLon, iLat, iEast_, iBlock) = -( &
                                                   Vel_CD(iLon, iLat, iNorth_)*GradNorthVel_CD(iLon, iLat, iEast_) + &
                                                   Vel_CD(iLon, iLat, iEast_)*GradEastVel_CD(iLon, iLat, iEast_) + &
                                                   Vel_CD(iLon, iLat, iEast_)*(Vel_CD(iLon, iLat, iUp_) &
                                                              - TanLatitude_GB(iLon, iLat, iBlock)*Vel_CD(iLon, iLat, iNorth_)) &
                                                   *InvRadialDistance_GB(iAlt, iLon, iLat, iBlock))

        ! Atheer Alhothali, Jan, 2026: Calculate EAST pressure gradient
        HorizPressureGrad(iAlt, iLon, iLat, iEast_, iBlock) = -( &
                                                      GradEastTemp_C(iLon, iLat) + &
                                                      GradEastRho_C(iLon, iLat)*Temp_C(iLon, iLat)/Rho_C(iLon, iLat))

        ! Atheer Alhothali, Jan, 2026: Apply to velocity (unchanged physics)
        NewVel_CD(iLon, iLat, iEast_) = &
          NewVel_CD(iLon, iLat, iEast_) &
          + Dt*(HorizAdvection(iAlt, iLon, iLat, iEast_, iBlock) + &
                HorizPressureGrad(iAlt, iLon, iLat, iEast_, iBlock)) &
          + Dt*(DiffJVel_CD(iLon, iLat, iEast_) + DiffKVel_CD(iLon, iLat, iEast_))

        ! dv_theta/dt = -(V grad V + (1/rho) grad P)_theta
        ! (1/rho) grad p = grad T + T/rho grad rho

        !NewVel_CD(iLon, iLat, iNorth_) = &
        !NewVel_CD(iLon, iLat, iNorth_) &
        !- Dt*(Vel_CD(iLon, iLat, iNorth_)*GradNorthVel_CD(iLon, iLat, iNorth_) + &
        !Vel_CD(iLon, iLat, iEast_)*GradEastVel_CD(iLon, iLat, iNorth_) + &
        !(Vel_CD(iLon, iLat, iNorth_)*Vel_CD(iLon, iLat, iUp_) &
        !+ TanLatitude_GB(iLon, iLat, iBlock)*Vel_CD(iLon, iLat, iEast_)**2 &
        !)*InvRadialDistance_GB(iAlt, iLon, iLat, iBlock) + &
        !GradNorthTemp_C(iLon, iLat) + &
        !GradNorthRho_C(iLon, iLat)*Temp_C(iLon, iLat)/Rho_C(iLon, iLat)) &
        !+ Dt*( &
        !DiffJVel_CD(iLon, iLat, iNorth_) + &
        !DiffKVel_CD(iLon, iLat, iNorth_))

        ! Atheer Alhothali, Jan, 2026: Calculate NORTH advection
        HorizAdvection(iAlt, iLon, iLat, iNorth_, iBlock) = -( &
                                                    Vel_CD(iLon, iLat, iNorth_)*GradNorthVel_CD(iLon, iLat, iNorth_) + &
                                                    Vel_CD(iLon, iLat, iEast_)*GradEastVel_CD(iLon, iLat, iNorth_) + &
                                                    (Vel_CD(iLon, iLat, iNorth_)*Vel_CD(iLon, iLat, iUp_) &
                                                     + TanLatitude_GB(iLon, iLat, iBlock)*Vel_CD(iLon, iLat, iEast_)**2 &
                                                     )*InvRadialDistance_GB(iAlt, iLon, iLat, iBlock))

        ! Atheer Alhothali, Jan, 2026: Calculate NORTH pressure gradient
        HorizPressureGrad(iAlt, iLon, iLat, iNorth_, iBlock) = -( &
                                                       GradNorthTemp_C(iLon, iLat) + &
                                                       GradNorthRho_C(iLon, iLat)*Temp_C(iLon, iLat)/Rho_C(iLon, iLat))

        ! Atheer Alhothali, Jan, 2026: Apply to velocity (unchanged physics)
        NewVel_CD(iLon, iLat, iNorth_) = &
          NewVel_CD(iLon, iLat, iNorth_) &
          + Dt*(HorizAdvection(iAlt, iLon, iLat, iNorth_, iBlock) + &
                HorizPressureGrad(iAlt, iLon, iLat, iNorth_, iBlock)) &
          + Dt*(DiffJVel_CD(iLon, iLat, iNorth_) + &
                DiffKVel_CD(iLon, iLat, iNorth_))

!          if (iLon == 1) then
!             write(*,*) "vel before cor : ",NewVel_CD(iLon,iLat,iNorth_)
!          endif

        ! dv_r/dt = -(V grad V)_r

        NewVel_CD(iLon, iLat, iUp_) = NewVel_CD(iLon, iLat, iUp_) &
                                      - Dt*( &
                                      Vel_CD(iLon, iLat, iNorth_)*GradNorthVel_CD(iLon, iLat, iUp_) + &
                                      Vel_CD(iLon, iLat, iEast_)*GradEastVel_CD(iLon, iLat, iUp_)) &
                                      + Dt*( &
                                      DiffJVel_CD(iLon, iLat, iUp_) + DiffKVel_CD(iLon, iLat, iUp_))

        ! Same as bulk vertical velocity (above) but for each species

        !do iSpc = 1, nSpecies
        !NewVertVel_CV(iLon, iLat, iSpc) = &
        !NewVertVel_CV(iLon, iLat, iSpc) &
        !- Dt*( &
        !Vel_CD(iLon, iLat, iNorth_)*GradNorthVertVel_CV(iLon, iLat, iSpc) + &
        !Vel_CD(iLon, iLat, iEast_)*GradEastVertVel_CV(iLon, iLat, iSpc)) &
        !+ Dt*( &
        !DiffKVertVel_CV(iLon, iLat, iSpc) + &
        !DiffJVertVel_CV(iLon, iLat, iSpc))
        !enddo

        !Atheer Alhothali, Jan, 2026: Per-species horizontal advection of vertical wind
        do iSpc = 1, nSpecies
          VertAdvection(iAlt, iLon, iLat, iSpc, iBlock) = -( &
                                                  Vel_CD(iLon, iLat, iNorth_)*GradNorthVertVel_CV(iLon, iLat, iSpc) + &
                                                  Vel_CD(iLon, iLat, iEast_)*GradEastVertVel_CV(iLon, iLat, iSpc))

          NewVertVel_CV(iLon, iLat, iSpc) = &
            NewVertVel_CV(iLon, iLat, iSpc) &
            + Dt*VertAdvection(iAlt, iLon, iLat, iSpc, iBlock) &
            + Dt*(DiffKVertVel_CV(iLon, iLat, iSpc) + &
                  DiffJVertVel_CV(iLon, iLat, iSpc))
        enddo

        if (UseCoriolis) then

          !NewVel_CD(iLon, iLat, iEast_) = NewVel_CD(iLon, iLat, iEast_) + Dt*( &
          !+CoriolisSin*Vel_CD(iLon, iLat, iNorth_) &
          !- CoriolisCos*Vel_CD(iLon, iLat, iUp_))

          !NewVel_CD(iLon, iLat, iNorth_) = NewVel_CD(iLon, iLat, iNorth_) - &
          !Dt*( &
          !CentrifugalParameter &
          !*RadialDistance_GB(iAlt, iLon, iLat, iBlock) &
          !+ CoriolisSin*Vel_CD(iLon, iLat, iEast_))

          ! Atheer Alhothali, Jan, 2026: Calculate East and North Coriolis
          HorizCoriolis(iAlt, iLon, iLat, iEast_, iBlock) = &
            +CoriolisSin*Vel_CD(iLon, iLat, iNorth_) &
            - CoriolisCos*Vel_CD(iLon, iLat, iUp_)

          HorizCoriolis(iAlt, iLon, iLat, iNorth_, iBlock) = &
            -CoriolisSin*Vel_CD(iLon, iLat, iEast_)

          ! Atheer Alhothali, Jan, 2026: Calculate North Centrifugal
          Centrifugal(iAlt, iLon, iLat, iNorth_, iBlock) = &
            -CentrifugalParameter*RadialDistance_GB(iAlt, iLon, iLat, iBlock)

          ! Atheer Alhothali, Jan, 2026: Apply to velocity (unchanged physics)
          NewVel_CD(iLon, iLat, iEast_) = NewVel_CD(iLon, iLat, iEast_) + &
                                          Dt*HorizCoriolis(iAlt, iLon, iLat, iEast_, iBlock)

          NewVel_CD(iLon, iLat, iNorth_) = NewVel_CD(iLon, iLat, iNorth_) + &
                                           Dt*(HorizCoriolis(iAlt, iLon, iLat, iNorth_, iBlock) + &
                                               Centrifugal(iAlt, iLon, iLat, iNorth_, iBlock))

        endif

        ! dT/dt = -(V.grad T + (gamma - 1) T div V

        NewTemp_C(iLon, iLat) = &
          NewTemp_C(iLon, iLat) - Dt*( &
          (gamma_c(iLon, iLat) - 1)*Temp_C(iLon, iLat) &
          *DivVel_C(iLon, iLat) &
          + GradNorthTemp_C(iLon, iLat)*Vel_CD(iLon, iLat, iNorth_) &
          + GradEastTemp_C(iLon, iLat)*Vel_CD(iLon, iLat, iEast_)) &
          + Dt*(DiffJTemp_C(iLon, iLat) + DiffKTemp_C(iLon, iLat))

      enddo
    enddo

  end subroutine horizontal_solver


end subroutine advance_horizontal
