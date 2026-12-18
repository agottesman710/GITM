!  Copyright (C) 2002 Regents of the University of Michigan, portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf
subroutine chapman_integrals(iBlock)

  use ModGITM
  use ModEUV
  use ModPlanet
  use ModConstants
  use ModInputs, only: iDebugLevel
  implicit none

  integer, intent(in) :: iBlock

  integer :: iLon, iLat, iAlt, iSpecies, iiAlt
  real :: ScaleHeightS

  real, dimension(nAlts, nLons, nLats, nSpecies) :: &
    integrals, xp, erfcy, Hp

  real, dimension(nSpecies) :: MaxCh

  real :: a, b, c, d, f, g, y
  real :: LocalLogNS, GradLogNS
  real :: LocalLogIntS, GradLogIntS, Intg, Intp
  real :: GradHs, Hg, GradXp, Xg
  real :: HpUp, HpDown

  Chapman(:, :, :, :, iBlock) = 1.0e26
  Integrals = 0.0
  ColumnIntegralRho(:, :, :, iBlock) = 0.0

  call report("chapman", 2)
  call start_timing("chapman_integrals")

  !
  ! This is all from Smith and Smith, JGR 1972, vol. 77, page 3592
  ! "Numerical evaluation of chapman's grazing incidence integral ch(X,x)"
  ! Xp is supposed to be R/H
  ! JMB Update: 05/2017.  Corrected a small error in the y-calc for
  ! erfc(y)
  !
  ! Also Updated the Grazing Integral for SZA > 90.0
  ! We now do log-linear interpolation for smoother transitions

  a = 1.06069630
  b = 0.55643831
  c = 1.06198960
  d = 1.72456090
  f = 0.56498823
  g = 0.06651874

  do iSpecies = 1, nSpecies
    MaxCh(iSpecies) = 0.0
    do iLat = 1, nLats
      do iLon = 1, nLons
        do iAlt = nAlts, 1, -1

          if (iAlt < nAlts) then
            Integrals(iAlt, iLon, iLat, iSpecies) = &
              Integrals(iAlt + 1, iLon, iLat, iSpecies) + &
              NDensityS(iAlt, iLon, iLat, iSpecies, iBlock) &
              *dAlt_GB(iAlt, iLon, iLat, iBlock)
          else
            ScaleHeightS = &
              Temperature(iAlt, iLon, iLat, iBlock) &
              *TempUnit(iAlt, iLon, iLat, iBlock)*Boltzmanns_Constant &
              /(-Gravity_GB(iAlt, iLon, iLat, iBlock)*Mass(iSpecies))

            Integrals(iAlt, iLon, iLat, iSpecies) = &
              NDensityS(iAlt, iLon, iLat, iSpecies, iBlock)*ScaleHeightS
          endif
          ScaleHeightS = &
            Temperature(iAlt, iLon, iLat, iBlock) &
            *TempUnit(iAlt, iLon, iLat, iBlock)*Boltzmanns_Constant &
            /(-Gravity_GB(iAlt, iLon, iLat, iBlock)*Mass(iSpecies))

          ! JMB Update
          xp(iAlt, iLon, iLat, iSpecies) = &
            RadialDistance_GB(iAlt, iLon, iLat, iBlock)/ScaleHeightS

          ! Eqn (10) Smith & Smith
          y = sqrt(0.5*xp(iAlt, iLon, iLat, iSpecies))* &
              abs(cos(SZA(iLon, iLat, iBlock)))

          ! Eqn (12) Smith and Smith
          if (y < 8) then
            erfcy(iAlt, iLon, iLat, iSpecies) = (a + b*y)/(c + d*y + y**2)
          else
            erfcy(iAlt, iLon, iLat, iSpecies) = f/(g + y)
          endif
        enddo
      enddo
    enddo

    ColumnIntegralRho(1:nAlts, 1:nLons, 1:nLats, iBlock) = &
      ColumnIntegralRho(1:nAlts, 1:nLons, 1:nLats, iBlock) + &
      Integrals(1:nAlts, 1:nLons, 1:nLats, iSpecies)*Mass(iSpecies)

    do iLat = 1, nLats
      do iLon = 1, nLons
        do iAlt = 1, nAlts

          if (SZA(iLon, iLat, iBlock) < TwoPi/4 .or. &
              SZA(iLon, iLat, iBlock) > 3*TwoPi/4) then
            ! Eqn (13) Smith & Smith
            chapman(iAlt, iLon, iLat, iSpecies, iBlock) = &
              Integrals(iAlt, iLon, iLat, iSpecies)* &
              sqrt(0.5*pi*xp(iAlt, iLon, iLat, iSpecies))* &
              erfcy(iAlt, iLon, iLat, iSpecies)
            if (chapman(iAlt, iLon, iLat, iSpecies, iBlock) > &
                MaxCh(iSpecies)) then
              MaxCh(iSpecies) = chapman(iAlt, iLon, iLat, iSpecies, iBlock)
            endif

          else
            ! Determine if the grazing angle (X = 90 deg) lies
            ! within our modeling domain.
            ! This y is a projection of the r-vector at point P
            ! onto the terminator/grazing angle
            y = RadialDistance_GB(iAlt, iLon, iLat, iBlock) &
                *abs(cos(SZA(iLon, iLat, iBlock) - pi/2))

            if (y > RadialDistance_GB(1, iLon, iLat, iBlock)) then
              iiAlt = iAlt
              do while (RadialDistance_GB(iiAlt - 1, iLon, iLat, iBlock) > y)
                iiAlt = iiAlt - 1
              enddo
              iiAlt = iiAlt - 1

              ! Variables for Linear Interpolation:
              HpUp = (Temperature(iiAlt + 1, iLon, iLat, iBlock) &
                      *TempUnit(iiAlt + 1, iLon, iLat, iBlock)*Boltzmanns_Constant &
                      /(-Gravity_GB(iiAlt + 1, iLon, iLat, iBlock)*Mass(iSpecies)))

              HpDown = (Temperature(iiAlt, iLon, iLat, iBlock) &
                        *TempUnit(iiAlt, iLon, iLat, iBlock)*Boltzmanns_Constant &
                        /(-Gravity_GB(iiAlt, iLon, iLat, iBlock)*Mass(iSpecies)))

              GradHs = (HpUp - HpDown)/ &
                       dAlt_GB(iiAlt + 1, iLon, iLat, iBlock)

              GradXp = (xp(iiAlt + 1, iLon, iLat, iSpecies) - &
                        xp(iiAlt, iLon, iLat, iSpecies))/ &
                       dAlt_GB(iiAlt + 1, iLon, iLat, iBlock)

              Hg = HpDown + &
                   (y - RadialDistance_GB(iiAlt, iLon, iLat, iBlock))* &
                   GradHs

              Xg = xp(iiAlt, iLon, iLAt, iSpecies) + &
                   (y - RadialDistance_GB(iiAlt, iLon, iLat, iBlock))* &
                   GradXp

              GradLogIntS = &
                (alog(Integrals(iiAlt + 1, iLon, iLat, iSpecies)) - &
                 alog(Integrals(iiAlt, iLon, iLat, iSpecies)))/ &
                (dAlt_GB(iiAlt + 1, iLon, iLat, iBlock))

              LocalLogIntS = alog(Integrals(iiAlt, iLon, iLat, iSpecies)) + &
                             (y - RadialDistance_GB(iiAlt, iLon, iLat, iBlock))* &
                             GradLogIntS

              Intg = exp(LocalLogIntS)
              Intp = Integrals(iAlt, iLon, iLat, iSpecies)
              ! JMB Update.  Equation (19) Smith & Smith
              chapman(iAlt, iLon, iLat, iSpecies, iBlock) = &
                sqrt(0.5*pi*Xg)* &
                (2.0*Intg - Intp* &
                 erfcy(iAlt, iLon, iLat, iSpecies))

              if (chapman(iAlt, iLon, iLat, iSpecies, iBlock) > &
                  MaxCh(iSpecies)) then
                MaxCh(iSpecies) = chapman(iAlt, iLon, iLat, iSpecies, iBlock)
              endif

              ! you're within the "shadow" and so make champan huge
            else
              chapman(iAlt, iLon, iLat, iSpecies, iBlock) = 1.0e26

            endif

          endif

        enddo
      enddo
    enddo

    if (MaxCh(iSpecies) == 0.0) &
      MaxCh(iSpecies) = maxval(chapman(:, :, :, iSpecies, iBlock))
    if (iDebugLevel > 3) &
      write(*, *) "====> MaxChapman : ", iSpecies, MaxCh(iSpecies)

  enddo

  call end_timing("chapman_integrals")

end subroutine chapman_integrals
