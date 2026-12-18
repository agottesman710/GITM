! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine get_glow(iLon, iLat, iBlock)

  use ModPlanet, only: nEmissionWavelengths, nPhotoBins
  use ModTime
  use ModGITM
  use ModEUV, only: WAVES, WAVEL, Num_WaveLengths_High, Flux_of_EUV
  use ModGitmGeometry, only: Longitude_GB, Latitude_GB

  implicit none

  integer, intent(in)    :: iLon, iLat, iBlock
  real, dimension(nAlts) :: ZRHO, ZO, ZN2, ZO2, ZNO, ZNS, ZND
  real, dimension(nAlts) :: ZTN, ZTI, ZTE, ZE, Zo4sp, Zo2p, Znop, Zn2p, Znp
  real, dimension(nEmissionWavelengths, nAlts) :: emissionrates
  real, dimension(nPhotoBins, nAlts) :: peup, pedown, pespec
  integer :: iAlt, iError, iBin

  integer, parameter :: iO3P = 1
  integer, parameter :: iO2 = 2
  integer, parameter :: iN2 = 3
  integer, parameter :: iN4S = 4
  integer, parameter :: iNO = 5
  integer, parameter :: iN2D = 6
  integer, parameter  :: iO4SP = 1
  integer, parameter  :: iO2P = 2
  integer, parameter  :: iN2P = 3
  integer, parameter  :: iNP = 4
  integer, parameter  :: iNOP = 5
  integer, parameter  :: iO2DP = 6
  integer, parameter  :: ie = 10

  call GL_settime(iTimeArray, utime)
  call GL_setloc(Altitude_GB(1:nAlts, iLon, iLat, iBlock), nAlts, Latitude_GB(iLon, iLat, iBlock), &
                 Longitude_GB(iLon, iLat, iBlock), nPhotoBins, iError)
  if (iError .gt. 0) then
    write(*, *) "nAlts too large for glow!.. in get_glow"
    call stop_GITM
  endif

  if (isFirstGlow) then
    call GL_init
    isFirstGlow = .False.
  endif

  if (isInitialGlow) then
    call GL_interp_flux(WaveS, WaveL, Flux_of_EUV, Num_WaveLengths_High)
    isInitialGlow = .False.
  endif

  ZRHO(1:nAlts) = Rho(1:nAlts, iLon, iLat, iBlock)*0.000001*1000.0
  ZO(1:nAlts) = NDensityS(1:nAlts, iLon, iLat, iO3P, iBlock)*0.000001
  ZN2(1:nAlts) = NDensityS(1:nAlts, iLon, iLat, iN2, iBlock)*0.000001
  ZO2(1:nAlts) = NDensityS(1:nAlts, iLon, iLat, iO2, iBlock)*0.000001
  ZNO(1:nAlts) = NDensityS(1:nAlts, iLon, iLat, iNO, iBlock)*0.000001
  ZNS(1:nAlts) = NDensityS(1:nAlts, iLon, iLat, iN4S, iBlock)*0.000001
  ZND(1:nAlts) = NDensityS(1:nAlts, iLon, iLat, iN2D, iBlock)*0.000001

  call GL_setND(ZRHO, ZO, ZN2, ZO2, ZNO, ZNS, ZND)

  ZTN(1:nAlts) = Temperature(1:nAlts, iLon, iLat, iBlock)* &
                 TempUnit(1:nAlts, iLon, iLat, iBlock)
  ZTI(1:nAlts) = iTemperature(1:nAlts, iLon, iLat, iBlock)
  ZTE(1:nAlts) = eTemperature(1:nAlts, iLon, iLat, iBlock)

  call GL_settemp(ZTN, ZTI, ZTE)

  Zo4sp = IDensityS(1:nAlts, iLon, iLat, iO4SP, iBlock)*0.000001
  Zo2p = IDensityS(1:nAlts, iLon, iLat, iO2P, iBlock)*0.000001
  Znop = IDensityS(1:nAlts, iLon, iLat, iNOP, iBlock)*0.000001
  ZE = IDensityS(1:nAlts, iLon, iLat, ie, iBlock)*0.000001
  Zn2p = IDensityS(1:nAlts, iLon, iLat, iN2P, iBlock)*0.000001
  Znp = IDensityS(1:nAlts, iLon, iLat, iNP, iBlock)*0.000001

  call GL_setID(Zo4sp, Zo2p, Znop, Zn2p, Znp, ZE)

  call GL_getvals(iProc, emissionrates, peup, pedown, pespec, PhotoEBins)

  do iAlt = 1, nAlts
    vEmissionRate(iAlt, iLon, iLat, :, iBlock) = emissionrates(:, iAlt)*100000.0
    PhotoEFluxU(iAlt, iLon, iLat, :, iBlock) = peup(:, iAlt)*1000000.0
    PhotoEFluxD(iAlt, iLon, iLat, :, iBlock) = pedown(:, iAlt)*1000000.0
    PhotoElectronRate(iAlt, iLon, iLat, :, iBlock) = pespec(:, iAlt)*1000000.0
  enddo

  PhotoEFluxTotal(:, :, :, :, iBlock) = 0

  !Sum over all Energy Bins...
  do iBin = 1, nPhotoBins
    PhotoEFluxTotal(:, :, :, 1, iBlock) = PhotoEFluxTotal(:, :, :, 1, iBlock) + &
                                          PhotoEFluxU(:, :, :, ibin, iBlock)
    PhotoEFluxTotal(:, :, :, 2, iBlock) = PhotoEFluxTotal(:, :, :, 2, iBlock) + &
                                          PhotoEFluxD(:, :, :, iBin, iBlock)
  enddo

end subroutine get_glow
