! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine init_grid

  use ModGITM
  use ModInputs
  use ModConstants
  use ModPlanet
  use ModGitmBatl, only: init_gitm_batl
  use ModGitmAmr, only: DoAmr
  use ModGitmGeometry, only: init_mod_geometry
  use ModTime
  use ModEUV, only: init_mod_euv
  use ModSources, only: init_mod_sources
  use ModElectrodynamics, only: init_mod_electrodynamics
  use ModUserGITM, only: init_mod_user
  use ModTides, only: init_mod_tides
  use ModRates, only: init_mod_rates
  implicit none

  call report("init_grid", 0)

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
