!  Copyright (C) 2002 Regents of the University of Michigan, portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf

subroutine exchange_messages_sphere

  use ModGitmBatl, only: gitm_message_pass
  use ModGITM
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

    ! Past a pole the local east and north directions are reversed
    if (has_pole(iBlock, iMinK_)) call flip_horizontal_vectors(-1, 0)
    if (has_pole(iBlock, iMaxK_)) call flip_horizontal_vectors(nLats + 1, nLats + 2)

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

contains
  !============================================================================
  subroutine flip_horizontal_vectors(iLatMin, iLatMax)
    ! Reverse the horizontal components in the ghost cells iLatMin:iLatMax

    integer, intent(in) :: iLatMin, iLatMax
    !--------------------------------------------------------------------------
    Velocity(:, :, iLatMin:iLatMax, iEast_:iNorth_, iBlock) = &
      -Velocity(:, :, iLatMin:iLatMax, iEast_:iNorth_, iBlock)
    if (NonMagnetic) then
      IVelocity(:, :, iLatMin:iLatMax, iEast_:iNorth_, iBlock) = &
        -IVelocity(:, :, iLatMin:iLatMax, iEast_:iNorth_, iBlock)
    else
      IVelocityPar(:, :, iLatMin:iLatMax, iEast_:iNorth_, iBlock) = &
        -IVelocityPar(:, :, iLatMin:iLatMax, iEast_:iNorth_, iBlock)
    endif

  end subroutine flip_horizontal_vectors
  !============================================================================
end subroutine exchange_messages_sphere
