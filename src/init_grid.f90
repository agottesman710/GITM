! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine init_grid

  use ModGITM
  use ModInputs
  use ModConstants
  use ModPlanet
  use ModGitmBatl, only: init_gitm_batl
  use ModGitmAmr, only: DoAmr
  use ModGitmGeometry, only: init_mod_geometry, IsLonLatGrid, nRootPanel
  use UABATL_lib, only: nInitialAmrLevel
  use ModTime
  use ModEUV, only: init_mod_euv
  use ModSources, only: init_mod_sources
  use ModElectrodynamics, only: init_mod_electrodynamics
  use ModUserGITM, only: init_mod_user
  use ModTides, only: init_mod_tides
  use ModRates, only: init_mod_rates
  implicit none

  integer :: nRootBlock
  !---------------------------------------------------------------------------
  call report("init_grid", 0)

  ! The number of blocks per processor is set at run time only, by
  ! #GRIDBLOCK or #GRIDBLOCKALL. Without them a grid that is not refined
  ! gets the blocks of the root grid; a refined grid needs one of them
  ! (how many blocks the refinement needs is not known in advance).
  if (nBlocksMax < 1) then
    if (DoAmr .or. nInitialAmrLevel > 0) call stop_gitm('init_grid: '// &
      'grid refinement (#DOAMR, #GRIDLEVEL, #AMRREGION) needs #GRIDBLOCK '// &
      'or #GRIDBLOCKALL (the maximum number of blocks)')
    if (Is1D) then
      nRootBlock = 1
    elseif (IsLonLatGrid) then
      nRootBlock = nBlocksLon*nBlocksLat
    else
      nRootBlock = 6*nRootPanel**2
    endif
    nBlocksMax = 1 + (nRootBlock - 1)/nProcs
    if (iProc == 0) write(*, *) 'init_grid: no #GRIDBLOCK, blocks per '// &
      'processor (root grid) nBlocksMax =', nBlocksMax
  endif

  ! The block arrays (also the block usage and the coordinates that the grid
  ! sets) are allocated first; their size is nBlocksMax (#GRIDBLOCK)
  call init_mod_gitm
  call init_mod_geometry

  ! Refined blocks have uniform latitude cells, so a stretched grid
  ! (#STRETCH / #NEWSTRETCH) cannot be adapted dynamically (#DOAMR).
  if (DoAmr .and. (StretchingPercentage > 0.0 .or. NewStretchedGrid)) &
    call stop_gitm('init_grid: #STRETCH cannot be used with #DOAMR (dynamic AMR)')

  ! The grid (also the 1D column: one BATL block)
  call init_gitm_batl

  ! Allocate all module-level grid arrays (Stage A: every grid array is
  ! (alt, lon, lat, ..., iBlock) and sized with nBlocksMax).
  call init_mod_euv
  call init_mod_sources
  call init_mod_electrodynamics
  call init_mod_user
  call init_mod_tides
  call init_mod_rates

end subroutine init_grid
