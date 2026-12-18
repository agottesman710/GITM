! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine calc_rates(iBlock)

  use ModGITM
  use ModRates
  use ModConstants
  use ModPlanet
  use ModInputs
  use ModSources, only: KappaEddyDiffusion

  implicit none

  integer, intent(in) :: iBlock

  integer :: iAlt, iIon, iSpecies, iError, iiAlt, iLat, iLon

  real, dimension(nAlts, nLons, nLats) :: &
    Tn, Ti, TWork1, TWork2, TWork3, NO2

  real :: ScaleHeight(nLons, nLats)

  call report("calc_rates", 2)
  call start_timing("calc_rates")

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iDebugLevel > 4) write(*, *) "=====> mean major mass", iblock

  ! We add 1 because this is in the denominator a lot, and the corners
  ! don't have anything.

  MeanIonMass(:, :, :, iBlock) = 0.0
  MeanMajorMass(:, :, :, iBlock) = 0.0
  do iSpecies = 1, nSpecies
    MeanMajorMass(:, :, :, iBlock) = MeanMajorMass(:, :, :, iBlock) + &
                    Mass(iSpecies)* &
                    NDensityS(:, :, :, iSpecies, iBlock)/(NDensity(:, :, :, iBlock) + 1.0)
  enddo

  ! Once again, in the corners, the meanmajormass is 0.
  where (MeanMajorMass(:, :, :, iBlock) == 0) MeanMajorMass(:, :, :, iBlock) = Mass(1)

  do iIon = 1, nIons - 1
    MeanIonMass(:, :, :, iBlock) = MeanIonMass(:, :, :, iBlock) + &
                  MassI(iIon)*IDensityS(:, :, :, iIon, iBlock)/ &
                  IDensityS(:, :, :, ie_, iBlock)
  enddo

  TempUnit(:, :, :, iBlock) = MeanMajorMass(:, :, :, iBlock)/Boltzmanns_Constant

  !\
  ! These are needed for the Euv Heating and other thermodynamics:
  !/

  if (iDebugLevel > 4) write(*, *) "=====> kappatemp", iblock

  do iLat = 1, nLats
    do iLon = 1, nLons
      do iAlt = 0, nAlts + 1

        ! JMB: 06/24/2016:  Added He Conduction contribution
        ! kT = 3.736e-03 and s = 0.648

        KappaTemp(iAlt, iLon, iLat, iBlock) = &
          (NDensityS(iAlt, iLon, iLat, iO2_, iBlock)/ &
           NDensity(iAlt, iLon, iLat, iBlock) + &
           NDensityS(iAlt, iLon, iLat, iN2_, iBlock)/ &
           NDensity(iAlt, iLon, iLat, iBlock))*ThermalConduction_AO2* &
          (Temperature(iAlt, iLon, iLat, iBlock)* &
           TempUnit(iAlt, iLon, iLat, iBlock))**ThermalConduction_s + &
          (NDensityS(iAlt, iLon, iLat, iO_3P_, iBlock)/ &
           NDensity(iAlt, iLon, iLat, iBlock)*ThermalConduction_AO)* &
          (Temperature(iAlt, iLon, iLat, iBlock)* &
           TempUnit(iAlt, iLon, iLat, iBlock))**ThermalConduction_s + &
          (NDensityS(iAlt, iLon, iLat, iHe_, iBlock)/ &
           NDensity(iAlt, iLon, iLat, iBlock)*(3.736e-03))* &
          (Temperature(iAlt, iLon, iLat, iBlock)* &
           TempUnit(iAlt, iLon, iLat, iBlock))**0.648

      enddo
    enddo
  enddo

  ! Thermal Diffusion is zero for all but the lightest species
  ! Banks and Kockarts suggest Alpha_T = -0.38 for He
  ThermalDiffCoefS(1:nSpecies) = 0.0
  ThermalDiffCoefS(iHe_) = -0.38

  call end_timing("calc_rates")

end subroutine calc_rates

subroutine calc_collisions(iBlock)

  use ModGITM
  use ModRates
  use ModConstants
  use ModPlanet
  use ModInputs

  implicit none

  integer, intent(in) :: iBlock

  integer :: iError, iSpecies, iLon, iLat, iAlt, iIon

  real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2) :: &
    Ne, mnd, Te, tmp, Tn, Ti, Tr, &
    NeMajor, Frac, ODensity, NitroDensity

  call start_timing("calc_rates")

  !\
  ! Need to get the neutral, ion, and electron temperature
  !/

  Tn = Temperature(:, :, :, iBlock)*TempUnit(:, :, :, iBlock)
  Ti = ITemperature(:, :, :, iBlock)

  Tr = (Tn + Ti)/2
  ! Set a floor on Tr:
  where (Tr < 200) Tr = 200.0

  mnd = NDensity(:, :, :, iBlock) + 1.0
  Ne = IDensityS(:, :, :, ie_, iBlock)

  ODensity = &
    NDensityS(:, :, :, iO_3P_, iBlock) + &
    NDensityS(:, :, :, iO_1D_, iBlock)

  NitroDensity = &
    NDensityS(:, :, :, iN_4S_, iBlock) + &
    NDensityS(:, :, :, iN_2P_, iBlock) + &
    NDensityS(:, :, :, iN_2D_, iBlock)

  ! We include all species below
  NeMajor = 0.0
  do iIon = 1, nIons
    NeMajor = NeMajor + IDensityS(:, :, :, iIon, iBlock)
  enddo

  !\
  ! -----------------------------------------------------------
  ! Collision Frequencies
  ! -----------------------------------------------------------
  !/

  e_gyro(:, :, :, iBlock) = &
    Element_Charge*B0(:, :, :, iMag_, iBlock)/Mass_Electron

  !
  ! Ion Neutral Collision Frequency (From Kelley, 1989, pp 460):
  ! This is the old-school method, and should not be used.
  !

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iDebugLevel > 4) write(*, *) "=====> vin", iblock

  Collisions(:, :, :, iVIN_, iBlock) = 2.6e-15*(mnd + Ne)/sqrt(MeanMajorMass(:, :, :, iBlock)/AMU)

  IonCollisions(:, :, :, :, :, iBlock) = 0.0

  !
  ! From Schunk and Nagy table 4.4 & 4.5
  !

  ! O+ (with O, O2, N2, N, NO)

  if (iDebugLevel > 5) write(*, *) "======> o+ ", iblock

  where (Tr > 235.0) IonCollisions(:, :, :, iO_4SP_, iO_3P_, iBlock) = &
    3.67e-17*ODensity*sqrt(Tr)*(1.0 - 0.064*log10(Tr))**2
  where (tr <= 235) IonCollisions(:, :, :, iO_4SP_, iO_3P_, iBlock) = 8.6e-16*ODensity

  IonCollisions(:, :, :, iO_4SP_, iO2_, iBlock) = 6.64e-16*NDensityS(:, :, :, iO2_, iBlock)
  IonCollisions(:, :, :, iO_4SP_, iN2_, iBlock) = 6.82e-16*NDensityS(:, :, :, iN2_, iBlock)
  IonCollisions(:, :, :, iO_4SP_, iN_4S_, iBlock) = 4.62e-16*NDensityS(:, :, :, iN_4S_, iBlock)
  ! This is an average of O2 and N2, since NO doesn't exist
  IonCollisions(:, :, :, iO_4SP_, iNO_, iBlock) = 6.73e-16*NDensityS(:, :, :, iNO_, iBlock)

  IonCollisions(:, :, :, iO_2DP_, iO_3P_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iO_3P_, iBlock)
  IonCollisions(:, :, :, iO_2DP_, iO2_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iO2_, iBlock)
  IonCollisions(:, :, :, iO_2DP_, iN2_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iN2_, iBlock)
  IonCollisions(:, :, :, iO_2DP_, iN_4S_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iN_4S_, iBlock)
  IonCollisions(:, :, :, iO_2DP_, iNO_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iNO_, iBlock)

  IonCollisions(:, :, :, iO_2PP_, iO_3P_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iO_3P_, iBlock)
  IonCollisions(:, :, :, iO_2PP_, iO2_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iO2_, iBlock)
  IonCollisions(:, :, :, iO_2PP_, iN2_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iN2_, iBlock)
  IonCollisions(:, :, :, iO_2PP_, iN_4S_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iN_4S_, iBlock)
  IonCollisions(:, :, :, iO_2PP_, iNO_, iBlock) = IonCollisions(:, :, :, iO_4SP_, iNO_, iBlock)

  ! O2+ (with O2, O, N2, N, NO)

  if (iDebugLevel > 5) write(*, *) "======> o2+ ", iblock

  where (tr > 800.) IonCollisions(:, :, :, iO2P_, iO2_, iBlock) = &
    2.59e-17*NDensityS(:, :, :, iO2_, iBlock)*tr**0.5*(1 - 0.073*log10(tr))**2
  where (tr <= 800) IonCollisions(:, :, :, iO2P_, iO2_, iBlock) = 8.2e-16*NDensityS(:, :, :, iO2_, iBlock)

  IonCollisions(:, :, :, iO2P_, iO_3P_, iBlock) = 2.31e-16*ODensity
  IonCollisions(:, :, :, iO2P_, iN2_, iBlock) = 4.13e-16*NDensityS(:, :, :, iN2_, iBlock)
  IonCollisions(:, :, :, iO2P_, iN_4S_, iBlock) = 2.64e-16*NDensityS(:, :, :, iN_4S_, iBlock)
  ! This is just N2, since NO doesn't exist (ave CO and N2)
  IonCollisions(:, :, :, iO2P_, iNO_, iBlock) = 4.25e-16*NDensityS(:, :, :, iNO_, iBlock)

  ! NO+ (with NO, O, N2, N, O2)

  if (iDebugLevel > 5) write(*, *) "======> no+ ", iblock

  ! This resonant ion-neutral is made up, since NO-NO+ doesn't exist
  where (tr > 800.) IonCollisions(:, :, :, iNOP_, iNO_, iBlock) = &
    2.59e-17*NDensityS(:, :, :, iNO_, iBlock)*tr**0.5*(1 - 0.073*log10(tr))**2
  where (tr <= 800) IonCollisions(:, :, :, iNOP_, iNO_, iBlock) = 8.2e-16*NDensityS(:, :, :, iNO_, iBlock)

  IonCollisions(:, :, :, iNOP_, iO_3P_, iBlock) = 2.44e-16*ODensity
  IonCollisions(:, :, :, iNOP_, iN2_, iBlock) = 4.34e-16*NDensityS(:, :, :, iN2_, iBlock)
  IonCollisions(:, :, :, iNOP_, iN_4S_, iBlock) = 2.79e-16*NDensityS(:, :, :, iN_4S_, iBlock)
  IonCollisions(:, :, :, iNOP_, iO2_, iBlock) = 4.27e-16*NDensityS(:, :, :, iO2_, iBlock)

  ! N2+ (with N2, O2, O, N, NO)

  if (iDebugLevel > 5) write(*, *) "======> n2+ ", iblock

  IonCollisions(:, :, :, iN2P_, iN2_, iBlock) = &
    5.14e-17*NDensityS(:, :, :, iN2_, iBlock)*tr**0.5*(1 - 0.069*log10(tr))**2

  IonCollisions(:, :, :, iN2P_, iO2_, iBlock) = 4.49e-16*NDensityS(:, :, :, iO2_, iBlock)
  IonCollisions(:, :, :, iN2P_, iO_3P_, iBlock) = 2.58e-16*ODensity
  IonCollisions(:, :, :, iN2P_, iN_4S_, iBlock) = 2.95e-16*NDensityS(:, :, :, iN_4S_, iBlock)
  ! This is just N2, since NO doesn't exist (ave CO and O2)
  IonCollisions(:, :, :, iN2P_, iNO_, iBlock) = 4.66e-16*NDensityS(:, :, :, iNO_, iBlock)

  ! N+ (with N, O2, N2, O, NO)

  if (iDebugLevel > 5) write(*, *) "======> n+ ", iblock

  ! where (Tr > 275.0)
  IonCollisions(:, :, :, iNP_, iN_4S_, iBlock) = &
    3.83e-17*NitroDensity*sqrt(Tr)*(1.0 - 0.063*log10(Tr))**2
  ! where (tr <= 275) IonCollisions(:,:,:,iO_4SP_,iO_3P_) = 8.6e-16 * ODensity

  IonCollisions(:, :, :, iNP_, iO2_, iBlock) = 7.25e-16*NDensityS(:, :, :, iO2_, iBlock)
  IonCollisions(:, :, :, iNP_, iN2_, iBlock) = 7.47e-16*NDensityS(:, :, :, iN2_, iBlock)
  IonCollisions(:, :, :, iNP_, iO_3P_, iBlock) = 4.42e-16*NDensityS(:, :, :, iO_3P_, iBlock)
  ! This is an average of O2 and N2, since NO doesn't exist
  IonCollisions(:, :, :, iNP_, iNO_, iBlock) = 7.36e-16*NDensityS(:, :, :, iNO_, iBlock)

  !! I don't think that this method is right, but here we go:
  !
  !Collisions(:,:,:,iVIN_) = 0.0
  !
  !do iIon = 1, nIons
  !   Frac = IDensityS(:,:,:,iIon,iBlock) / NeMajor
  !   do iSpecies = 1, nSpecies
  !      Collisions(:,:,:,iVIN_) = &
  !           Collisions(:,:,:,iVIN_) + &
  !           IonCollisions(:,:,:,iIon,iSpecies) * Frac
  !   enddo
  !enddo

  !! O+
  !do iSpecies = 1, nSpecies
  !   Frac = IDensityS(:,:,:,iO_4SP_,iBlock) / NeMajor
  !   Collisions(:,:,:,iVIN_) = &
  !        Collisions(:,:,:,iVIN_) + &
  !        IonCollisions(:,:,:,iO_4SP_,iSpecies) * Frac
  !enddo
  !
  !! O2+
  !do iSpecies = 1, nSpecies
  !   Frac = IDensityS(:,:,:,iO2P_,iBlock) / NeMajor
  !   Collisions(:,:,:,iVIN_) = &
  !        Collisions(:,:,:,iVIN_) + &
  !        IonCollisions(:,:,:,iO2P_,iSpecies) * Frac
  !enddo
  !
  !! NO+
  !do iSpecies = 1, nSpecies
  !   Frac = IDensityS(:,:,:,iNOP_,iBlock) / NeMajor
  !   Collisions(:,:,:,iVIN_) = &
  !        Collisions(:,:,:,iVIN_) + &
  !        IonCollisions(:,:,:,iNOP_,iSpecies) * Frac
  !enddo

!
! Electron Neutral Collision Frequency
!

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iDebugLevel > 4) write(*, *) "=====> ven", iblock

  Te = eTemperature(:, :, :, iBlock)
  where (Te <= 0.0) Te = 1000.0

  Collisions(:, :, :, iVEN_, iBlock) = 5.4e-16*mnd*sqrt(Te)

!
! Electron Ion Collision Frequency
!

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iDebugLevel > 4) write(*, *) "=====> vei", iblock

  tmp = (34.0 + 4.18*log((TE**3.0)/(Ne*1.0e-6)))
  Collisions(:, :, :, iVEI_, iBlock) = tmp*Ne*TE**(-3.0/2.0)*1.0e-6

  i_gyro(:, :, :, iBlock) = Element_Charge*B0(:, :, :, iMag_, iBlock)/MeanIonMass(:, :, :, iBlock)

  call end_timing("calc_rates")

end subroutine calc_collisions

subroutine calc_viscosity_coef(iBlock)

  use ModGITM
  use ModInputs, only: TestViscosityFactor
  implicit none

  integer, intent(in) :: iBlock

  integer :: iSpecies

  ! TempUnit is mmm/boltzman
  ! visc should be sqrt(Tn * mmm / Boltz) * constant
  ! The constant sets the viscosity to roughly 3.5 times the old
  ! viscosity for March 2-5, 2013. Not sure if this is ideal, so it
  ! should be tested a bit.

  ViscCoef(0:nAlts + 1, 1:nLons, 1:nLats, iBlock) = TestViscosityFactor* &
                                            0.00013*sqrt(Temperature(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)* &
                                                         TempUnit(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)* &
                                                         TempUnit(0:nAlts + 1, 1:nLons, 1:nLats, iBlock))

  do iSpecies = 1, nSpecies
    ViscCoefS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) = &
      ViscCoef(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)* &
      sqrt(Mass(iSpecies)/MeanMajorMass(0:nAlts + 1, 1:nLons, 1:nLats, iBlock))
  enddo

end subroutine calc_viscosity_coef

