! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

Module ModTides

  !============================================================================
  ! GSWM variables that are necessary for interpolation on the GITM grid.
  ! T, u, and v are neutral temperature, zonal and meridional winds.
  !
  ! EYigit: 16June09
  ! HME's were added at some point
  ! Adding general files - 2026/07/16
  !============================================================================

  use ModSizeGITM, only: nLons, nLats, nBlocksMax

  implicit none

  ! Stage A layout: the "2" dimension is the two bottom ghost altitude cells
  ! (iAlt = -1, 0 stored as 1, 2) and is now FIRST (alt-like):
  !   Tides*(2, -1:nLons+2, -1:nLats+2, nBlocksMax)
  ! Allocated in init_mod_tides (called from init_grid).

  ! These are the main variables that we will fill and then
  ! use is set_vertical_bcs:
  real, allocatable, dimension(:, :, :, :) :: &
    TidesNorth, TidesEast, TidesTemp, TidesRhoRat

  ! These are all outdated and we shouldn't use them anymore:
  real, allocatable :: u_gswm(:, :, :, :)
  real, allocatable :: v_gswm(:, :, :, :)
  real, allocatable :: T_gswm(:, :, :, :)
  real, allocatable :: lon_gswm(:)
  real, allocatable :: lat_gswm(:)

  integer :: nLatsGSWM, nLonsGSWM, nAltsGswm
  integer :: nLatsWaccm, nLonsWaccm, nAltsWaccm

  character(len=40), dimension(4) :: GSWM_name           ! EYigit: 18May09
  character(len=40), dimension(4) :: GSWM_file_name      ! EYigit: 18May09

  ! (2, -1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable, dimension(:, :, :, :) :: &
    TidesOmega, TidesVertical, rAlt_Waccm

  ! (2, -1:nLons+2, -1:nLats+2, nBlocksMax)
  integer, allocatable, dimension(:, :, :, :) :: iAlt_waccm

  ! (-1:nLons + 2, nBlocksMax) and (-1:nLats + 2, nBlocksMax)
  real, allocatable    :: rLon_Waccm(:, :, :)
  integer, allocatable :: iLon_Waccm(:, :, :)

  real, allocatable    :: rLat_Waccm(:, :, :)
  integer, allocatable :: iLat_Waccm(:, :, :)

  real :: dLonGswm, dLatGswm

  real, allocatable :: t_waccm(:, :, :)
  real, allocatable :: t0_waccm(:, :, :)
  real, allocatable :: ta1_waccm(:, :, :)
  real, allocatable :: ta2_waccm(:, :, :)
  real, allocatable :: tp1_waccm(:, :, :)
  real, allocatable :: tp2_waccm(:, :, :)

  real, allocatable :: u_waccm(:, :, :)
  real, allocatable :: u0_waccm(:, :, :)
  real, allocatable :: ua1_waccm(:, :, :)
  real, allocatable :: ua2_waccm(:, :, :)
  real, allocatable :: up1_waccm(:, :, :)
  real, allocatable :: up2_waccm(:, :, :)

  real, allocatable :: v_waccm(:, :, :)
  real, allocatable :: v0_waccm(:, :, :)
  real, allocatable :: va1_waccm(:, :, :)
  real, allocatable :: va2_waccm(:, :, :)
  real, allocatable :: vp1_waccm(:, :, :)
  real, allocatable :: vp2_waccm(:, :, :)

  real, allocatable :: w_waccm(:, :, :)
  real, allocatable :: omega_waccm(:, :, :)
  real, allocatable :: omega0_waccm(:, :, :)
  real, allocatable :: omegaa1_waccm(:, :, :)
  real, allocatable :: omegaa2_waccm(:, :, :)
  real, allocatable :: omegap1_waccm(:, :, :)
  real, allocatable :: omegap2_waccm(:, :, :)

  real, allocatable :: lon_waccm(:)
  real, allocatable :: lat_waccm(:)
  real, allocatable :: alt_waccm(:, :, :)
  real, allocatable :: pressure_waccm(:)
  ! Allocated in tides.f90 (owned there); Stage A layout:
  ! (nAltsWaccm, -1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable :: Alt_waccm_GitmGrid(:, :, :, :)

!  Vars= ['Longitude','Latitude','Altitude', 'Pressure', $
!       'T','T_24_COS','T_24_SIN','T_12_COS','T_12_SIN', $
!       'U','U_24_COS','U_24_SIN','U_12_COS','U_12_SIN', $
!       'V','V_24_COS','V_24_SIN','V_12_COS','V_12_SIN', $
!       'OMEGA','OMEGA_24_COS','OMEGA_24_SIN','OMEGA_12_COS','OMEGA_12_SIN']

contains
  !=========================================================================
  subroutine init_mod_tides

    ! Allocate (zero-initialized, as the former static storage was)

    if (allocated(TidesNorth)) RETURN
    ! Per cell: (-1:nLons+2, -1:nLats+2, nBlocksMax)
    allocate(rLon_Waccm(-1:nLons + 2, -1:nLats + 2, nBlocksMax), &
             iLon_Waccm(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(rLat_Waccm(-1:nLons + 2, -1:nLats + 2, nBlocksMax), &
             iLat_Waccm(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    rLon_Waccm = 0.0; iLon_Waccm = 0
    rLat_Waccm = 0.0; iLat_Waccm = 0

    allocate(TidesNorth(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(TidesEast(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(TidesTemp(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(TidesRhoRat(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(TidesOmega(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(TidesVertical(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(rAlt_Waccm(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(iAlt_waccm(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    TidesNorth = 0.0
    TidesEast = 0.0
    TidesTemp = 0.0
    TidesRhoRat = 0.0
    TidesOmega = 0.0
    TidesVertical = 0.0
    rAlt_Waccm = 0.0
    iAlt_waccm = 0

  end subroutine init_mod_tides
  !=========================================================================
  subroutine clean_mod_tides

    if (.not. allocated(TidesNorth)) RETURN
    deallocate(rLon_Waccm, iLon_Waccm, rLat_Waccm, iLat_Waccm)
    deallocate(TidesNorth, TidesEast, TidesTemp, TidesRhoRat, &
               TidesOmega, TidesVertical, rAlt_Waccm, iAlt_waccm)

  end subroutine clean_mod_tides
  !=========================================================================
end Module ModTides

