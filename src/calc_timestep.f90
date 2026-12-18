! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

!\
! ------------------------------------------------------------
! calc_timestep
! ------------------------------------------------------------
!/

subroutine calc_timestep_horizontal

  use ModGITM
  use ModInputs
  use ModTime
  use ModMpi
  use ModGitmGeometry, only: iDirJ_, iDirK_, CellLength_GDB, &
                             UseGenericOps, FaceNormal_DDGB
  implicit none

  logical :: DoWarning = .true.

  real :: DtCond, DtLocal, DtHorizontal, DtEnd

  real :: cSound_H, cIonJ, cIonK

  integer :: iBlock, iError, iLat, iLon, iAlt

  call report("calc_timestep_horizontal", 2)

  DtLocal = 1.0e32

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle

    do iLat = 0, nLats + 1
      do iLon = 0, nLons + 1
        do iAlt = 1, nAlts

          ! Calculate maximum propagation speeds for the horizontal directions
          cSound_H = sqrt(Gamma(iAlt, iLon, iLat, iBlock)* &
                          Temperature(iAlt, iLon, iLat, iBlock))

          if (UseGenericOps) then
            ! Speed normal to the faces of direction J and K
            cMax_GDB(iAlt, iLon, iLat, iDirJ_, iBlock) = abs( &
              FaceNormal_DDGB(1, iDirJ_, iLon, iLat, iBlock) &
              *Velocity(iAlt, iLon, iLat, iEast_, iBlock) &
              + FaceNormal_DDGB(2, iDirJ_, iLon, iLat, iBlock) &
              *Velocity(iAlt, iLon, iLat, iNorth_, iBlock)) + cSound_H
            cMax_GDB(iAlt, iLon, iLat, iDirK_, iBlock) = abs( &
              FaceNormal_DDGB(1, iDirK_, iLon, iLat, iBlock) &
              *Velocity(iAlt, iLon, iLat, iEast_, iBlock) &
              + FaceNormal_DDGB(2, iDirK_, iLon, iLat, iBlock) &
              *Velocity(iAlt, iLon, iLat, iNorth_, iBlock)) + cSound_H
          else
            ! cMax_GDB's direction index: iEast_ = iDirJ_, iNorth_ = iDirK_
            cMax_GDB(iAlt, iLon, iLat, iNorth_, iBlock) = &
              abs(Velocity(iAlt, iLon, iLat, iNorth_, iBlock)) + cSound_H

            cMax_GDB(iAlt, iLon, iLat, iEast_, iBlock) = &
              abs(Velocity(iAlt, iLon, iLat, iEast_, iBlock)) + cSound_H
          endif

          ! Find stability limit on the time step (physical cells only)
          if (iLon < 1 .or. iLon > nLons .or. &
              iLat < 1 .or. iLat > nLats) cycle

          DtLocal = min(DtLocal, Cfl/( &
                        cMax_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)/ &
                        CellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock) + &
                        cMax_GDB(iAlt, iLon, iLat, iDirK_, iBlock)/ &
                        CellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock)))

          if (UseIonAdvection .and. UseGenericOps) then
            cIonJ = abs(FaceNormal_DDGB(1, iDirJ_, iLon, iLat, iBlock) &
                        *IVelocity(iAlt, iLon, iLat, iEast_, iBlock) &
                        + FaceNormal_DDGB(2, iDirJ_, iLon, iLat, iBlock) &
                        *IVelocity(iAlt, iLon, iLat, iNorth_, iBlock)) + cSound_H
            cIonK = abs(FaceNormal_DDGB(1, iDirK_, iLon, iLat, iBlock) &
                        *IVelocity(iAlt, iLon, iLat, iEast_, iBlock) &
                        + FaceNormal_DDGB(2, iDirK_, iLon, iLat, iBlock) &
                        *IVelocity(iAlt, iLon, iLat, iNorth_, iBlock)) + cSound_H
            DtLocal = min(DtLocal, Cfl/( &
                          cIonJ/CellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock) &
                          + cIonK/CellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock))/2.0)
          elseif (UseIonAdvection) then
            DtLocal = min(DtLocal, Cfl/( &
                          (abs(IVelocity(iAlt, iLon, iLat, iEast_, iBlock)) + &
                           cSound_H)/ &
                          CellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock) + &
                          (abs(IVelocity(iAlt, iLon, iLat, iNorth_, iBlock)) + &
                           cSound_H)/ &
                          CellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock))/2.0)
          endif

        enddo
      enddo
    enddo

  enddo

  DtEnd = EndTime - CurrentTime
  DtLocal = min(DtLocal, DtEnd)

  call MPI_AllREDUCE(DtLocal, DtHorizontal, 1, MPI_REAL, MPI_MIN, &
                     iCommGITM, iError)

  if (iDebugLevel > 2) &
    write(*, *) "===> DtVertical, DtHorizontal : ", Dt, DtHorizontal

  Dt = min(Dt, DtHorizontal)

end subroutine calc_timestep_horizontal

!==========================================================================

subroutine calc_timestep_vertical

  use ModGITM
  use ModInputs
  use ModTime
  use ModMpi
  implicit none

  logical :: DoWarning = .true.

  real :: DtCond, DtLocal, DtVertical, DtEnd

  real :: cm(1:nAlts)

  integer :: iBlock, iError, iLat, iLon, iAlt
  integer :: iLatSave, iLonSave

  call report("calc_timestep_vertical", 2)

  DtLocal = 1.0e32

  iLatSave = 0
  iLonSave = 0

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle

    do iLat = 1, nLats
      do iLon = 1, nLons

        do iAlt = 0, nAlts + 1
          cMax_GDB(iAlt, iLon, iLat, iUp_, iBlock) = &
            maxval(abs(VerticalVelocity(iAlt, iLon, iLat, :, iBlock))) + &
            sqrt(Gamma(iAlt, iLon, iLat, iBlock)*Temperature(iAlt, iLon, iLat, iBlock))
        enddo

        DtLocal = min(DtLocal, &
                      Cfl/ &
                      maxval(cMax_GDB(1:nAlts, iLon, iLat, iUp_, iBlock) &
                             /dAlt_GB(1:nAlts, iLon, iLat, iBlock)))

        if (UseIonAdvection) then

          cm = abs(IVelocity(1:nAlts, iLon, iLat, iUp_, iBlock)) + &
               sqrt(Gamma(1:nAlts, iLon, iLat, iBlock)*Temperature(1:nAlts, iLon, iLat, iBlock))

          DtLocal = min(DtLocal, &
                        Cfl/ &
                        maxval(cm/dAlt_GB(1:nAlts, iLon, iLat, iBlock)))

        endif

      enddo
    enddo

  enddo

  DtEnd = EndTime - CurrentTime
  dTLocal = min(DtLocal, DtEnd)

  call MPI_AllREDUCE(dTLocal, DtVertical, 1, MPI_REAL, MPI_MIN, &
                     iCommGITM, iError)

  Dt = min(Dt, DtVertical)

  if (iDebugLevel > 2) &
    write(*, *) "===> DtVertical : ", Dt

  if (dt < cfl/100.0 .and. dt < 0.99*DtEnd) then
    write(*, *) "Dt too slow!!!", dt
    call stop_gitm("Stopping in calc_timestep_vertical")
  endif

end subroutine calc_timestep_vertical

