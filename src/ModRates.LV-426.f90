! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModRates

  use ModGITM, only: nLons, nLats, nAlts, nBlocksMax

  implicit none

!    Temperature Independent (i.e. Static) Reaction Rates

  integer, parameter  :: nRrTempInd = 1

  real :: RrTempInd(nRrTempInd)

!    Temperature Depenedent

  integer, parameter  :: nRrTempDep = 1

  ! Stage A: (nAlts, nLons, nLats, nRrTempInd, nBlocksMax), see init_mod_rates
  real, allocatable :: RrTempDep(:, :, :, :, :)

!    Collision Frequencies

  integer, parameter  :: iCfIN_ = 1
  integer, parameter  :: iCfEN_ = 2
  integer, parameter  :: iCfEI_ = 3

  integer, parameter  :: nCf = 3

  ! Stage A: (nAlts, nLons, nLats, nCf, nBlocksMax), see init_mod_rates
  real, allocatable :: Cf(:, :, :, :, :)

contains

  subroutine set_RrTempInd

    ! Do nothing yet!

    return

  end subroutine set_RrTempInd

  !=========================================================================
  subroutine init_mod_rates

    ! Allocate the grid arrays (zero-initialized, as the former static
    ! storage was). Called from init_grid.

    if (allocated(RrTempDep)) RETURN
    allocate(RrTempDep(nAlts, nLons, nLats, nRrTempInd, nBlocksMax))
    RrTempDep = 0.0
    allocate(Cf(nAlts, nLons, nLats, nCf, nBlocksMax))
    Cf = 0.0

  end subroutine init_mod_rates
  !=========================================================================
  subroutine clean_mod_rates

    if (.not. allocated(RrTempDep)) RETURN
    deallocate(RrTempDep, Cf)

  end subroutine clean_mod_rates
  !=========================================================================
end module ModRates
