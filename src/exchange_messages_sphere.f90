!  Copyright (C) 2002 Regents of the University of Michigan, portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf

subroutine exchange_messages_sphere

  use ModGitmBatl, only: gitm_message_pass
  use ModGITM
  use ModInputs, only: UseIonAdvection
  use ModPlanet, only: NonMagnetic
  use ModConstants, only: pi
  use ModGitmGeometry, only: iMinK_, iMaxK_, has_pole

  implicit none

  integer :: iBlock

  call report("Exchange Messages", 2)
  call start_timing("Message Pass")

  call gitm_message_pass

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle

    call report("Starting to check a new block", 3)

    if (has_pole(iBlock, iMinK_)) then

      Velocity(:, :, -1:0, iNorth_, iBlock) = &
        -Velocity(:, :, -1:0, iNorth_, iBlock)
      Velocity(:, :, -1:0, iEast_, iBlock) = &
        -Velocity(:, :, -1:0, iEast_, iBlock)

      if (NonMagnetic) then
        IVelocity(:, :, -1:0, iNorth_, iBlock) = &
          -IVelocity(:, :, -1:0, iNorth_, iBlock)
        IVelocity(:, :, -1:0, iEast_, iBlock) = &
          -IVelocity(:, :, -1:0, iEast_, iBlock)
      else
        IVelocityPar(:, :, -1:0, iNorth_, iBlock) = &
          -IVelocityPar(:, :, -1:0, iNorth_, iBlock)
        IVelocityPar(:, :, -1:0, iEast_, iBlock) = &
          -IVelocityPar(:, :, -1:0, iEast_, iBlock)
      endif

    endif

    if (has_pole(iBlock, iMaxK_)) then

      Velocity(:, :, nLats + 1:nLats + 2, iNorth_, iBlock) = &
        -Velocity(:, :, nLats + 1:nLats + 2, iNorth_, iBlock)
      Velocity(:, :, nLats + 1:nLats + 2, iEast_, iBlock) = &
        -Velocity(:, :, nLats + 1:nLats + 2, iEast_, iBlock)

      if (NonMagnetic) then
        IVelocity(:, :, nLats + 1:nLats + 2, iNorth_, iBlock) = &
          -IVelocity(:, :, nLats + 1:nLats + 2, iNorth_, iBlock)
        IVelocity(:, :, nLats + 1:nLats + 2, iEast_, iBlock) = &
          -IVelocity(:, :, nLats + 1:nLats + 2, iEast_, iBlock)
      else
        IVelocityPar(:, :, nLats + 1:nLats + 2, iNorth_, iBlock) = &
          -IVelocityPar(:, :, nLats + 1:nLats + 2, iNorth_, iBlock)
        IVelocityPar(:, :, nLats + 1:nLats + 2, iEast_, iBlock) = &
          -IVelocityPar(:, :, nLats + 1:nLats + 2, iEast_, iBlock)
      endif

    endif

    if (minval(temperature(1:nAlts, 1:nLons, 1:nLats, iBlock)) < 100.0) then
      write(*, *) "Low Temperature : ", iBlock, &
        minval(temperature(1:nAlts, 1:nLons, 1:nLats, iBlock))
      call stop_gitm("Temperature < 100.0")
    endif

    if (minval(rho(1:nAlts, 1:nLons, 1:nLats, iBlock)) < 0.0) then
      write(*, *) "Low mass density : ", iBlock, &
        minval(rho(1:nAlts, 1:nLons, 1:nLats, iBlock))
      call stop_gitm("mass density < 0.0")
    endif

  enddo

  call end_timing("Message Pass")

end subroutine exchange_messages_sphere
