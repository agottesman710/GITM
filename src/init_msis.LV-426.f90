! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine get_msis_temperature(lon, lat, alt, t, h)

  use ModIndicesInterfaces
  use ModTime
  use ModInputs
  use ModPlanet
  use ModGITM

  use EUA_ModMsis90, only: meter6, gtd6

  implicit none

  real, intent(in) :: lon, lat, alt
  real, intent(out) :: t, h

  real :: m, r, g

  !-------------------------------------------------------

  t = 100.0

  m = Mass(iH2_)

  r = RBody + alt
  g = Gravitational_Constant*(RBody/r)**2

  h = Boltzmanns_Constant*t/(m*g)

end subroutine get_msis_temperature

!--------------------------------------------------------------
!
!--------------------------------------------------------------

subroutine init_msis

  use ModGITM
  use ModInputs
  use ModConstants
  use ModPlanet
  use ModTime

  implicit none

  integer :: iBlock, iAlt, iLat, iLon, iSpecies, iyd
  real :: geo_lat, geo_lon, geo_alt

  if (DoRestart) return

  ! Initialize data

  do iBlock = 1, nBlocks
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        do iAlt = -1, nAlts + 2

          NDensityS(iAlt, iLon, iLat, iH2_, iBlock) = 0.0

          MeanMajorMass(iAlt, iLon, iLat, iBlock) = Mass(iH2_)

          TempUnit(iAlt, iLon, iLat, iBlock) = &
            MeanMajorMass(iAlt, iLon, iLat, iBlock)/Boltzmanns_Constant

          Temperature(iAlt, iLon, iLat, iBlock) = 100.0

          Rho(iAlt, iLon, iLat, iBlock) = &
            MeanMajorMass(iAlt, iLon, iLat, iBlock)* &
            NDensityS(iAlt, iLon, iLat, iH2_, iBlock)

          LogNS(iAlt, iLon, iLat, :, iBlock) = &
            log(NDensityS(iAlt, iLon, iLat, :, iBlock))

          NDensity(iAlt, iLon, iLat, iBlock) = &
            sum(NDensityS(iAlt, iLon, iLat, 1:nSpecies, iBlock))

          Velocity(iAlt, iLon, iLat, :, iBlock) = 0.0

        enddo
      enddo
    enddo

    Rho(:, :, :, iBlock) = 0.0
    NDensity(:, :, :, iBlock) = 0.0

    do iSpecies = 1, nSpecies

      NDensity(:, :, :, iBlock) = NDensity(:, :, :, iBlock) + &
                                  NDensityS(:, :, :, iSpecies, iBlock)

      Rho(:, :, :, iBlock) = Rho(:, :, :, iBlock) + &
                             Mass(iSpecies)*NDensityS(:, :, :, iSpecies, iBlock)

    enddo

  enddo

end subroutine init_msis

!--------------------------------------------------------------
!
!--------------------------------------------------------------

subroutine msis_bcs(iJulianDay, UTime, Alt, Lat, Lon, Lst, &
                    F107A, F107, AP, LogNS, Temp, LogRho, v)

  use ModTime, only: iTimeArray
  use ModPlanet

  implicit none

  integer, intent(in) :: iJulianDay
  real, intent(in) :: uTime, Alt, Lat, Lon, LST, f107a, f107
  real, intent(in):: ap
  real, intent(out) :: LogNS(nSpecies), Temp, LogRho, v(2)
  real :: h2

  h2 = 1.0e10
  LogNS(iH2_) = alog(h2)

  Temp = 100.0
  LogRho = alog(h2*mass(iH2_))

  V(1) = 0.0
  V(2) = 0.0

end subroutine msis_bcs

