! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModUserGITM

  use ModGITM, only: nBlocksmax, nLons, nLats, nAlts

  implicit none

  integer, parameter :: nUserOutputs = 100

  ! Stage A layout (allocated in init_mod_user, called from init_grid):
  ! UserData3D(-1:nAlts+2, -1:nLons+2, -1:nLats+2, nUserOutputs, nBlocksMax)
  ! UserData2D(1, -1:nLons+2, -1:nLats+2, nUserOutputs, nBlocksMax)
  !            (the size-1 dummy altitude slot is now FIRST)
  ! UserData1D(1:nAlts, 1, 1, nUserOutputs)  (1D-mode column, no block index)
  real, allocatable :: UserData3D(:, :, :, :, :)
  real, allocatable :: UserData2D(:, :, :, :, :)
  real, allocatable :: UserData1D(:, :, :, :)

  integer :: nVarsUser3d = 0
  integer :: nVarsUser1d = 0
  integer :: nVarsUser2d = 0
  integer :: nVarsUser0d = 0

contains
  !=========================================================================
  subroutine init_mod_user

    if (allocated(UserData3D)) RETURN

    allocate(UserData3D(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, &
                        nUserOutputs, nBlocksMax))
    UserData3D = 0.0
    allocate(UserData2D(1, -1:nLons + 2, -1:nLats + 2, nUserOutputs, nBlocksMax))
    UserData2D = 0.0
    allocate(UserData1D(1:nAlts, 1, 1, nUserOutputs))
    UserData1D = 0.0

  end subroutine init_mod_user
  !=========================================================================
  subroutine clean_mod_user

    if (.not. allocated(UserData3D)) RETURN
    deallocate(UserData3D, UserData2D, UserData1D)

  end subroutine clean_mod_user
  !=========================================================================
end module ModUserGITM
