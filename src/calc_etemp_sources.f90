! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine calc_etemp_sources(Heating, Cooling, iBlock)

  use ModSizeGitm
  use ModGITM
  use ModPlanet
  use ModRates
  use ModEUV
  use ModSources, only: eEuvHeating
  use ModConstants

  implicit none

  integer, external :: jday

  integer, intent(in) :: iBlock
  real, intent(out)::Heating(nAlts, nLons, nLats)
  real, intent(out)::Cooling(nAlts, nLons, nLats)

  integer :: iLon, iLat, iAlt, N, CLAWIter

  real, dimension(1:2) :: msis_temp
  real, dimension(1:8) :: msis_dens

  real :: R, NA, ddalt, c, h, kbc, omega
  real :: c1, c2, c3, E1, E2, E3, AA1, AA2, AA3, B1, B2, B3

  integer, dimension(7) :: iTime

  integer :: nSteps, isteps
  real :: DtSub

  integer :: iError, DoY

  real, dimension(1:nAlts, &
                  nLons, &
                  nLats) :: TOld, &
              SolarHeating, eJouleHeating, expansion, &
              f, g, hh, T0, T1, &
              ZZ, Dx1, Dx2, Dx3, Ex1, Ex2, Ex3, ABT, d, Ki2, Ke2, &
              lnA, Lrot_E_N2, Lrot_E_O2, Lvib_e_N2, &
              Lvib_e_O2, Lf_e_O, L_e_O1D, L_e_i, Temp_T

  real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                  nSpeciesTotal) :: Temp_NDensity

  real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                  nIons) :: Temp_IDensity

!!!!!!!!!!!!!!!!!!!!!!!!!!

!  call report("Heating Terms",1)

  c = 2.998e8
  h = 6.626e-34
  kbc = 1.381e-23
  NA = 6.0221e23
  R = 8.3145

  Temp_NDensity(:, :, :, :) = NDensityS(:, :, :, :, iBlock)*1e-6
  Temp_IDensity(:, :, :, :) = IDensityS(:, :, :, :, iBlock)*1e-6

!!$ Ke(i,j,k,iBlock) = 7.7e5 * eTemperature(i,j,k,iBlock)**2.5

!!!!!! change the units eV cm-1 s-1 deg-1 to Joule m-1 s-1 deg-1 !!!!!!!!!1

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  do iLat = 1, nLats
    do iLon = 1, nLons
      do iAlt = 1, nAlts
!     write(*,*)'It is Ok----------1'

        Lrot_E_N2(iAlt, iLon, iLat) = 2.9e-14*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                             Temp_NDensity(iAlt, iLon, iLat, iN2_)* &
                             (eTemperature(iAlt, iLon, iLat, iBlock) - &
                              (Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock)))/ &
                             sqrt(eTemperature(iAlt, iLon, iLat, iBlock))

        Lrot_E_O2(iAlt, iLon, iLat) = 6.9e-14*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                             Temp_NDensity(iAlt, iLon, iLat, iO2_)* &
                             (eTemperature(iAlt, iLon, iLat, iBlock) - &
                              (Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock)))/ &
                             sqrt(eTemperature(iAlt, iLon, iLat, iBlock))

        f(iAlt, iLon, iLat) = 1.06e4 + 7.51e3*tanh(1.10e-3* &
                                          (eTemperature(iAlt, iLon, iLat, iBlock) - 1800.))

        g(iAlt, iLon, iLat) = 3300.+1.233*(eTemperature(iAlt, iLon, iLat, iBlock) - 1000.) - &
                     2.056e-4*(eTemperature(iAlt, iLon, iLat, iBlock) - 1000.)* &
                     (eTemperature(iAlt, iLon, iLat, iBlock) - 4000.)

        hh(iAlt, iLon, iLat) = 3300.-839.*sin(1.91e-4* &
                                     (eTemperature(iAlt, iLon, iLat, iBlock) - 2700.))

        Lvib_e_N2(iAlt, iLon, iLat) = -2.99e-12*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                             Temp_NDensity(iAlt, iLon, iLat, iN2_)* &
                             exp(f(iAlt, iLon, iLat)*(eTemperature(iAlt, iLon, iLat, iBlock) - 2000)/ &
                                 (2000.*eTemperature(iAlt, iLon, iLat, iBlock)))* &
                             (exp(-g(iAlt, iLon, iLat)*(eTemperature(iAlt, iLon, iLat, iBlock) - &
                                               Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock))/ &
                                  (eTemperature(iAlt, iLon, iLat, iBlock)* &
                                   Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock))) - 1)

!     write(*,*)'It is Ok----------1bb'

        Lvib_e_O2(iAlt, iLon, iLat) = -5.196e-13*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                             Temp_NDensity(iAlt, iLon, iLat, iO2_)* &
                             exp(hh(iAlt, iLon, iLat)*(eTemperature(iAlt, iLon, iLat, iBlock) - 700)/ &
                                 (700.*eTemperature(iAlt, iLon, iLat, iBlock)))* &
                             (exp(-2770*(eTemperature(iAlt, iLon, iLat, iBlock) - &
                                         (Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock)))/ &
                                  (eTemperature(iAlt, iLon, iLat, iBlock)* &
                                   (Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock)))) - 1)
!     write(*,*)'It is Ok----------1b'
        T0(iAlt, iLon, iLat) = Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock)
        T1(iAlt, iLon, iLat) = Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock)
        ZZ(iAlt, iLon, iLat) = 5.+3.*exp(-228./T1(iAlt, iLon, iLat)) + exp(-326./T0(iAlt, iLon, iLat))
        c1 = 0.02
        c2 = 0.028
        c3 = 0.008
        Dx1(iAlt, iLon, iLat) = exp(-228./T1(iAlt, iLon, iLat))
        Dx2(iAlt, iLon, iLat) = exp(-326./T0(iAlt, iLon, iLat))
        Dx3(iAlt, iLon, iLat) = exp(-326./T0(iAlt, iLon, iLat))
        Ex1(iAlt, iLon, iLat) = exp(-228./eTemperature(iAlt, iLon, iLat, iBlock))
        Ex2(iAlt, iLon, iLat) = exp(-326./eTemperature(iAlt, iLon, iLat, iBlock))
        Ex3(iAlt, iLon, iLat) = exp(-98./eTemperature(iAlt, iLon, iLat, iBlock) - 228./T1(iAlt, iLon, iLat))
        E1 = 228.
        E2 = 326.
        E3 = 98.
        AA1 = 8.58e-6
        AA2 = 7.201e-6
        AA3 = 2.463e-7
        B1 = 1.008
        B2 = 0.9617
        B3 = 1.1448

        ABT(iAlt, iLon, iLat) = &
          AA1*B1*eTemperature(iAlt, iLon, iLat, iBlock)**(B1 - 0.5) &
          *(c1*(Dx1(iAlt, iLon, iLat) - Ex1(iAlt, iLon, iLat)) &
            + 5.91e-9*(TempUnit(iAlt, iLon, iLat, iBlock)* &
                       Temperature(iAlt, iLon, iLat, iBlock) - &
                       eTemperature(iAlt, iLon, iLat, iBlock)) &
            *((1 + B1)*Dx1(iAlt, iLon, iLat) + &
              (E1/eTemperature(iAlt, iLon, iLat, iBlock) + 1 + B1)*Ex1(iAlt, iLon, iLat)))

        ABT(iAlt, iLon, iLat) = &
          ABT(iAlt, iLon, iLat) + AA2*B2*eTemperature(iAlt, iLon, iLat, iBlock)**(B2 - 0.5) &
          *(c2*(Dx2(iAlt, iLon, iLat) - Ex2(iAlt, iLon, iLat)) &
            + 5.91e-9*(TempUnit(iAlt, iLon, iLat, iBlock)* &
                       Temperature(iAlt, iLon, iLat, iBlock) - &
                       eTemperature(iAlt, iLon, iLat, iBlock)) &
            *((1 + B2)*Dx2(iAlt, iLon, iLat) + &
              (E2/eTemperature(iAlt, iLon, iLat, iBlock) + 1 + B2)*Ex2(iAlt, iLon, iLat)))

        ABT(iAlt, iLon, iLat) = ABT(iAlt, iLon, iLat) + AA3*B3*eTemperature(iAlt, iLon, iLat, iBlock)**(B3 - 0.5) &
                       *(c3*(Dx3(iAlt, iLon, iLat) - Ex3(iAlt, iLon, iLat)) &
                         + 5.91e-9*(TempUnit(iAlt, iLon, iLat, iBlock)*Temperature(iAlt, iLon, iLat, iBlock) - &
                                    eTemperature(iAlt, iLon, iLat, iBlock)) &
                         *((1 + B3)*Dx3(iAlt, iLon, iLat) + &
                           (E3/eTemperature(iAlt, iLon, iLat, iBlock) + 1 + B3)*Ex3(iAlt, iLon, iLat)))

        Lf_e_O(iAlt, iLon, iLat) = -8.629e-6*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                          Temp_NDensity(iAlt, iLon, iLat, iO_3P_)* &
                          ABT(iAlt, iLon, iLat)/ZZ(iAlt, iLon, iLat)

        Lf_e_O(iAlt, iLon, iLat) = 3.4e-12*(1 - 7e-5*eTemperature(iAlt, iLon, iLat, iBlock))* &
                          Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                          Temp_NDensity(iAlt, iLon, iLat, iO_3P_)* &
                          (150./eTemperature(iAlt, iLon, iLat, iBlock) + 0.4)* &
                          (eTemperature(iAlt, iLon, iLat, iBlock) - &
                           Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock))/ &
                          (Temperature(iAlt, iLon, iLat, iBlock)*TempUnit(iAlt, iLon, iLat, iBlock))

!     write(*,*)'It is Ok----------1c'

        d(iAlt, iLon, iLat) = 2.4e4 + 0.3*(eTemperature(iAlt, iLon, iLat, iBlock) - 1500.) - &
                     1.947e-5*(eTemperature(iAlt, iLon, iLat, iBlock) - 1500.)* &
                     (eTemperature(iAlt, iLon, iLat, iBlock) - 4000.)

        L_e_O1D(iAlt, iLon, iLat) = -1.57e-12*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                           Temp_NDensity(iAlt, iLon, iLat, iO_3P_)* &
                           exp(d(iAlt, iLon, iLat)*(eTemperature(iAlt, iLon, iLat, iBlock) - 3000)/ &
                               (3000.*eTemperature(iAlt, iLon, iLat, iBlock)))* &
                           (exp(-22713*(eTemperature(iAlt, iLon, iLat, iBlock) - &
                                        TempUnit(iAlt, iLon, iLat, iBlock)*Temperature(iAlt, iLon, iLat, iBlock))/ &
                                (eTemperature(iAlt, iLon, iLat, iBlock)* &
                                 TempUnit(iAlt, iLon, iLat, iBlock)*Temperature(iAlt, iLon, iLat, iBlock))) - 1)
!     write(*,*)'It is Ok----------1d'

        Ki2(iAlt, iLon, iLat) = 4*3.14159*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                       (1.602e-19)**2/(kbc*ITemperature(iAlt, iLon, iLat, iBlock))
        Ke2(iAlt, iLon, iLat) = 4*3.14159*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                       (1.602e-19)**2/(kbc*eTemperature(iAlt, iLon, iLat, iBlock))

        lnA(iAlt, iLon, iLat) = LOG(4.*kbc*eTemperature(iAlt, iLon, iLat, iBlock)/ &
                           ((1.602e-19)**2*sqrt(Ke2(iAlt, iLon, iLat)))) - 2*0.577 - &
                       (Ki2(iAlt, iLon, iLat) + Ke2(iAlt, iLon, iLat))/Ki2(iAlt, iLon, iLat)* &
                       LOG(sqrt((Ki2(iAlt, iLon, iLat) + Ke2(iAlt, iLon, iLat))/Ke2(iAlt, iLon, iLat)))

        lnA(iAlt, iLon, iLat) = 15

        L_e_i(iAlt, iLon, iLat) = 3.2e-8/3.*Temp_IDensity(iAlt, iLon, iLat, ie_)* &
                         (eTemperature(iAlt, iLon, iLat, iBlock) - &
                          iTemperature(iAlt, iLon, iLat, iBlock))/ &
                         (eTemperature(iAlt, iLon, iLat, iBlock))**1.5* &
                         lnA(iAlt, iLon, iLat)*(Temp_IDensity(iAlt, iLon, iLat, iO_4SP_) + &
                                       !                          4.* Temp_IDensity(i,j,k,iHeP_)+                    &
                                       !                          16.*Temp_IDensity(i,j,k,iHP_) +                    &
                                       0.5*Temp_IDensity(iAlt, iLon, iLat, iO2P_) + &
                                       0.53*Temp_IDensity(iAlt, iLon, iLat, iNOP_))
!     write(*,*)'It is Ok----------1e'

        TOld(iAlt, iLon, iLat) = eTemperature(iAlt, iLon, iLat, iBlock)

!     write(*,*)'It is Ok----------2'

!!!!  Heating !!!!!!!!!!!!!!!!!

        SolarHeating(iAlt, iLon, iLat) = eEuvHeating(iAlt, iLon, iLat, iBlock)
        eJouleHeating(iAlt, iLon, iLat) = 0.0
        heating(iAlt, iLon, iLat) = SolarHeating(iAlt, iLon, iLat) + &
                           eJouleHeating(iAlt, iLon, iLat)
        heating(iAlt, iLon, iLat) = heating(iAlt, iLon, iLat)*0.5
!     write(*,*)'It is Ok----------3'

!!!!  cooling !!!!!!!!!!!!!!!!

        cooling(iAlt, iLon, iLat) = Lvib_E_O2(iAlt, iLon, iLat) &
                           + Lvib_E_N2(iAlt, iLon, iLat) &
                           + L_e_O1D(iAlt, iLon, iLat) &
                           !                           +  L_e_i(i,j,k)              &
                           + Lrot_e_N2(iAlt, iLon, iLat) &
                           + Lrot_e_O2(iAlt, iLon, iLat)!           &
!                           + Lf_e_O(i,j,k)

        cooling(iAlt, iLon, iLat) = cooling(iAlt, iLon, iLat)*1.602e-19*1e6*0.5
!!!!!! change the units eV cm-3 s-1  to Joule m-3 s-1 !!!!!!!!!

        if (altitude(iAlt)/1000. < 250.) then
          cooling(iAlt, iLon, iLat) = 0.99*Heating(iAlt, iLon, iLat)
        endif

      enddo

      do iAlt = 1, nAlts

        if (cooling(iAlt, iLon, iLat) > 1.5*Heating(iAlt, iLon, iLat)) &
          cooling(iAlt, iLon, iLat) = 1.5*Heating(iAlt, iLon, iLat)
        if (cooling(iAlt, iLon, iLat) < 0.6*Heating(iAlt, iLon, iLat)) &
          cooling(iAlt, iLon, iLat) = 0.6*Heating(iAlt, iLon, iLat)

      enddo

    enddo
  enddo

end subroutine calc_etemp_sources

