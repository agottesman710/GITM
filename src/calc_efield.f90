! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine calc_efield(iBlock)

  use ModGITM
  use ModInputs
  use ModGitmGeometry, only: iDirJ_, iDirK_, CoordJ_GB, CosLatitude_GB, &
                             CellLength_GDB, InvCellLength_GDB, &
                             UseGenericOps, DirToEN_DDGB

  implicit none

  integer, intent(in) :: iBlock

  integer :: iLon, iLat, iAlt, iLonMax, iLatMax, iAltMax, iAltU, iAltD
  real :: maxi, edotb
  real :: altu, alt, altd, dAltUp, dAltDown, r, r2, pUp, p, pDown, dpda
  real :: bdir(3)

  ! Generic operators: derivatives of Potential and PotentialY along J, K
  real :: dPotDsJ, dPotDsK, dPotYDsJ, dPotYDsK

  call report("Electric Field", 2)
  call start_timing("calc_efield")

  EField(:, :, :, :, iBlock) = 0.0
  ExB(:, :, :, :, iBlock) = 0.0

  maxi = 0.0

  !!! This is only first order accurate for stretched grids ???
  do iLat = 0, nLats + 1
    do iLon = 0, nLons + 1
      do iAlt = 0, nAlts + 1

        if (UseGenericOps) then
          ! Derivatives along the J and K grid lines, then east and north.
          ! East comes from Potential, north from PotentialY (they differ
          ! only with UseTwoAMIEPotentials).
          dPotDsJ = (Potential(iAlt, iLon + 1, iLat, iBlock) &
                     - Potential(iAlt, iLon - 1, iLat, iBlock)) &
                    *0.5*InvCellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)
          dPotDsK = (Potential(iAlt, iLon, iLat + 1, iBlock) &
                     - Potential(iAlt, iLon, iLat - 1, iBlock)) &
                    *0.5*InvCellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock)
          dPotYDsJ = (PotentialY(iAlt, iLon + 1, iLat, iBlock) &
                      - PotentialY(iAlt, iLon - 1, iLat, iBlock)) &
                     *0.5*InvCellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)
          dPotYDsK = (PotentialY(iAlt, iLon, iLat + 1, iBlock) &
                      - PotentialY(iAlt, iLon, iLat - 1, iBlock)) &
                     *0.5*InvCellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock)
          EField(iAlt, iLon, iLat, iEast_, iBlock) = &
            -(DirToEN_DDGB(1, iDirJ_, iLon, iLat, iBlock)*dPotDsJ &
              + DirToEN_DDGB(1, iDirK_, iLon, iLat, iBlock)*dPotDsK)
          EField(iAlt, iLon, iLat, iNorth_, iBlock) = &
            -(DirToEN_DDGB(2, iDirJ_, iLon, iLat, iBlock)*dPotYDsJ &
              + DirToEN_DDGB(2, iDirK_, iLon, iLat, iBlock)*dPotYDsK)
        else
          EField(iAlt, iLon, iLat, iEast_, iBlock) = &
            -(Potential(iAlt, iLon + 1, iLat, iBlock) - Potential(iAlt, iLon - 1, iLat, iBlock))/ &
            ((CoordJ_GB(iLon + 1, iBlock) - CoordJ_GB(iLon - 1, iBlock))* &
             0.5*(RadialDistance_GB(iAlt, iLon + 1, iLat, iBlock) &
                  + RadialDistance_GB(iAlt, iLon - 1, iLat, iBlock)) &
             *max(abs(CosLatitude_GB(iLon, iLat, iBlock)), 0.17)) ! 0.17 is 80 degrees.

          EField(iAlt, iLon, iLat, iNorth_, iBlock) = &
            -(PotentialY(iAlt, iLon, iLat + 1, iBlock) - PotentialY(iAlt, iLon, iLat - 1, iBlock)) &
            *0.5*InvCellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock)
        endif

        ! vertical direction, take a larger stencil:
        iAltU = iAlt + 7
        iAltD = iAlt - 7

        if (iAltU > nAlts + 2) iAltU = nAlts + 2
        if (iAltD < -1) iAltD = -1

        altu = Altitude_GB(iAltU, iLon, iLat, iBlock)
        alt = Altitude_GB(iAlt, iLon, iLat, iBlock)
        altd = Altitude_GB(iAltD, iLon, iLat, iBlock)
        dAltUp = altu - alt
        dAltDown = alt - altd

        r = dAltUp/dAltDown
        r2 = r**2

        pUp = potential(iAltU, iLon, iLat, iBlock)
        p = potential(iAlt, iLon, iLat, iBlock)
        pDown = potential(iAltD, iLon, iLat, iBlock)

        dpda = (pUp - r2*pDown - (1 - r2)*p)/(dAltUp + r2*dAltDown)

        EField(iAlt, iLon, iLat, iUp_, iBlock) = -dpda

!           ! the electric field in the vertical direction should not be very
!           ! large.  Let's limit it, since it seems to blow up:
!
!           if (EField(iAlt,iLon,iLat,iUp_,iBlock) >  MaxEField) EField(iAlt,iLon,iLat,iUp_,iBlock) =  MaxEField
!           if (EField(iAlt,iLon,iLat,iUp_,iBlock) < -MaxEField) EField(iAlt,iLon,iLat,iUp_,iBlock) = -MaxEField

        bdir = B0(iAlt, iLon, iLat, 1:3, iBlock)/B0(iAlt, iLon, iLat, iMag_, iBlock)

        edotb = &
          efield(iAlt, iLon, iLat, iEast_, iBlock)*bdir(iEast_) + &
          efield(iAlt, iLon, iLat, iNorth_, iBlock)*bdir(iNorth_) + &
          efield(iAlt, iLon, iLat, iUp_, iBlock)*bdir(iUp_)

        efield(iAlt, iLon, iLat, iEast_, iBlock) = &
          efield(iAlt, iLon, iLat, iEast_, iBlock) - edotb*bdir(iEast_)
        efield(iAlt, iLon, iLat, iNorth_, iBlock) = &
          efield(iAlt, iLon, iLat, iNorth_, iBlock) - edotb*bdir(iNorth_)
        efield(iAlt, iLon, iLat, iUp_, iBlock) = &
          efield(iAlt, iLon, iLat, iUp_, iBlock) - edotb*bdir(iUp_)

      enddo
    enddo
  enddo

  ExB(:, :, :, iEast_, iBlock) = &
    EField(:, :, :, iNorth_, iBlock)*B0(:, :, :, iUp_, iBlock) - &
    EField(:, :, :, iUp_, iBlock)*B0(:, :, :, iNorth_, iBlock)

  ExB(:, :, :, iNorth_, iBlock) = &
    -(EField(:, :, :, iEast_, iBlock)*B0(:, :, :, iUp_, iBlock) - &
      EField(:, :, :, iUp_, iBlock)*B0(:, :, :, iEast_, iBlock))

  ExB(:, :, :, iUp_, iBlock) = &
    EField(:, :, :, iEast_, iBlock)*B0(:, :, :, iNorth_, iBlock) - &
    EField(:, :, :, iNorth_, iBlock)*B0(:, :, :, iEast_, iBlock)

  ExB(:, :, :, iEast_, iBlock) = ExB(:, :, :, iEast_, iBlock)/(B0(:, :, :, iMag_, iBlock)**2)
  ExB(:, :, :, iNorth_, iBlock) = ExB(:, :, :, iNorth_, iBlock)/(B0(:, :, :, iMag_, iBlock)**2)
  ExB(:, :, :, iUp_, iBlock) = ExB(:, :, :, iUp_, iBlock)/(B0(:, :, :, iMag_, iBlock)**2)

  if (iDebugLevel > 5) then

    iAltMax = 1
    iLonMax = 1
    iLatMax = 1
    maxi = 0.0

    ! Running-maximum search that prints every new maximum: keep the original
    ! (alt, lat, lon) nesting so the printed sequence is unchanged.
    do iAlt = 0, nAlts + 1
      do iLat = 0, nLats + 1
        do iLon = 0, nLons + 1

          if (abs(ExB(iAlt, iLon, iLat, iNorth_, iBlock)) > maxi) then
            write(*, *) "======> efield : ", iLat, iLon, iAlt, &
              EField(iAlt, iLon, iLat, iEast_, iBlock)*1000.0, &
              Potential(iAlt, iLon + 1, iLat, iBlock)/1000.0, &
              Potential(iAlt, iLon - 1, iLat, iBlock)/1000.0, &
              CellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock), &
              ExB(iAlt, iLon, iLat, iNorth_, iBlock), B0(iAlt, iLon, iLat, iMag_, iBlock)
            maxi = abs(ExB(iAlt, iLon, iLat, iNorth_, iBlock))
          endif

        enddo
      enddo
    enddo

  endif

  if (iDebugLevel > 3) then

    write(*, *) "====> Min ExB : ", minval(ExB(:, :, :, iEast_, iBlock)), &
      minval(ExB(:, :, :, iNorth_, iBlock)), minval(ExB(:, :, :, iUp_, iBlock))
    write(*, *) "====> Max ExB : ", maxval(ExB(:, :, :, iEast_, iBlock)), &
      maxval(ExB(:, :, :, iNorth_, iBlock)), maxval(ExB(:, :, :, iUp_, iBlock))

  endif

  call end_timing("calc_efield")

end subroutine calc_efield
