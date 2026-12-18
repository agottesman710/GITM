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

  MeanIonMass(:, :, :, iBlock) = 0.0
  MeanMajorMass(:, :, :, iBlock) = 0.0
  do iSpecies = 1, nSpecies
    MeanMajorMass(:, :, :, iBlock) = MeanMajorMass(:, :, :, iBlock) + &
                    Mass(iSpecies)* &
                    NDensityS(:, :, :, iSpecies, iBlock)/(NDensity(:, :, :, iBlock) + 1.0)
  enddo

  ! Once again, in the corners, the meanmajormass is 0.
  where (MeanMajorMass(:, :, :, iBlock) == 0) &
    MeanMajorMass(:, :, :, iBlock) = Mass(1)

  do iIon = 1, nIons - 1
    MeanIonMass(:, :, :, iBlock) = MeanIonMass(:, :, :, iBlock) + &
                  MassI(iIon)*IDensityS(:, :, :, iIon, iBlock)/ &
                  IDensityS(:, :, :, ie_, iBlock)
  enddo

  TempUnit(:, :, :, iBlock) = MeanMajorMass(:, :, :, iBlock)/Boltzmanns_Constant

  !\
  ! These are needed for the Euv Heating and other thermodynamics:
  !/

  if (iDebugLevel > 4) write(*, *) "=====> cp and kappatemp", iblock

  do iLat = 1, nLats
    do iLon = 1, nLons
      do iAlt = 0, nAlts + 1

        KappaTemp(iAlt, iLon, iLat, iBlock) = &
          KappaTemp0* &
          (Temperature(iAlt, iLon, iLat, iBlock)* &
           TempUnit(iAlt, iLon, iLat, iBlock))**0.69

        ViscCoef(iAlt, iLon, iLat, iBlock) = 4.5e-5* &
                                    (Temperature(iAlt, iLon, iLat, iBlock)* &
                                     TempUnit(iAlt, iLon, iLat, iBlock)/1000.)**(-0.71)

      enddo
    enddo
  enddo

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

  integer :: iError, iSpecies

  real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2) :: &
    Ne, mnd, Te, tmp, Tn, Ti, Tr, TrAltered

  call start_timing("calc_rates")

  !\
  ! Need to get the neutral, ion, and electron temperature
  !/

  Tn = Temperature(:, :, :, iBlock)*TempUnit(:, :, :, iBlock)
  Ti = ITemperature(:, :, :, iBlock)

  Tr = (Tn + Ti)/2

  mnd = NDensity(:, :, :, iBlock) + 1.0
  Ne = IDensityS(:, :, :, ie_, iBlock)

  !\
  ! -----------------------------------------------------------
  ! Collision Frequencies
  ! -----------------------------------------------------------
  !/

  e_gyro(:, :, :, iBlock) = &
    Element_Charge*B0(:, :, :, iMag_, iBlock)/Mass_Electron

!
! Ion Neutral Collision Frequency (From Kelley, 1989, pp 460):
!

  Collisions(:, :, :, iVIN_, iBlock) = &
    2.6e-15*(mnd + Ne)/sqrt(MeanMajorMass(:, :, :, iBlock)/AMU)

  Te = eTemperature(:, :, :, iBlock)
  where (te == 0.0) te = 1000.0
  Collisions(:, :, :, iVEN_, iBlock) = 5.4e-16*(mnd)*sqrt(Te)

!
! Electron Ion Collision Frequency
!

  tmp = (34.0 + 4.18*log((TE**3.0)/(Ne*1.0e-6)))
  Collisions(:, :, :, iVEI_, iBlock) = tmp*Ne*TE**(-3.0/2.0)*1.0e-6

  i_gyro(:, :, :, iBlock) = &
    Element_Charge*B0(:, :, :, iMag_, iBlock)/MeanIonMass(:, :, :, iBlock)

  call end_timing("calc_rates")

end subroutine calc_collisions

subroutine calc_viscosity_coef(iBlock)

  use ModGITM

  implicit none

  integer, intent(in) :: iBlock

  ! This is Earth-based, and
  ViscCoef(0:nAlts + 1, 1:nLons, 1:nLats, iBlock) = 4.5e-5* &
    (Temperature(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)* &
     TempUnit(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)/1000.)**(-0.71)

end subroutine calc_viscosity_coef

