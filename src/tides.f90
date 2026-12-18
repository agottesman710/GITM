! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine set_tidal_flags

  use ModInputs
  implicit none

  !write(*, *) 'MSIS_NONE - use MSIS with NO tides'
  !write(*, *) 'MSIS_ALL - use MSIS diurnal, semi-diurnal, and terdiurnal tides (Earth default)'
  !write(*, *) 'MSIS_D - use MSIS diurnal only'
  !write(*, *) 'MSIS_S - use MSIS semi-diurnal only'
  !write(*, *) 'MSIS_T - use MSIS terdiurnal only'
  !write(*, *) 'MSIS_DS - use MSIS diurnal and semi-diurnal only'
  !write(*, *) 'MSIS_DST - use MSIS diurnal, semi-diurnal, and terdiurnal tides'
  !write(*, *) 'HME - Use TIDI Hough Mode Extension tides'
  !write(*, *) 'FILE - Use GITM-style 3D files to specify tides'

  character(len=iCharLen_) :: cTidal
  integer :: i

  ! Match on upper-case (a copy)
  ! cTidalModel itself is left alone -- logfile.f90 writes it out verbatim.
  cTidal = cTidalModel
  do i = 1, len_trim(cTidal)
    if (cTidal(i:i) >= 'a' .and. cTidal(i:i) <= 'z') &
      cTidal(i:i) = achar(iachar(cTidal(i:i)) - 32)
  enddo

  if (cTidal(1:3) == 'HME') then
    UseHmeTides = .true.
    UseMsis = .true.
    UseMSISDiurnal = .false.
    UseMSISSemidiurnal = .false.
    UseMSISTerdiurnal = .false.
    call report('Using HME tides', 0)

  elseif (cTidal(1:4) == 'FILE') then
    UseFileTides = .true.
    UseMsis = .true.
    UseMSISDiurnal = .false.
    UseMSISSemidiurnal = .false.
    UseMSISTerdiurnal = .false.
    call report('Using File tides', 0)

  elseif (cTidal(1:4) == 'MSIS') then
    UseMsis = .true.
    call report('Using MSIS tides', 0)
    ! set everything to false to begin with
    UseMSISDiurnal = .false.
    UseMSISSemidiurnal = .false.
    UseMSISTerdiurnal = .false.

    ! Turn on only the requested tidal model
    select case (trim(cTidal(6:)))
    case ('NONE')
      ! all three are already false
    case ('ALL', 'DST')
      UseMSISDiurnal = .true.
      UseMSISSemidiurnal = .true.
      UseMSISTerdiurnal = .true.
    case ('DS')
      UseMSISDiurnal = .true.
      UseMSISSemidiurnal = .true.
    case ('D')
      UseMSISDiurnal = .true.
    case ('S')
      UseMSISSemidiurnal = .true.
    case ('T')
      UseMSISTerdiurnal = .true.
    case default
      call bad_tidal_model
    end select

    if (UseMSISDiurnal) call report(' -> Diurnal is True', 0)
    if (UseMSISSemidiurnal) call report(' -> Semiurnal is True', 0)
    if (UseMSISTerdiurnal) call report(' -> Terdiurnal is True', 0)

  elseif (trim(cTidal) /= 'ZERO') then
    ! 'zero' is the default and used on every planet other than Earth
    call bad_tidal_model

  endif

contains

  subroutine bad_tidal_model

    write(*, *) 'Unrecognised #TIDALMODEL setting: "'//trim(cTidalModel)//'"'
    write(*, *) 'Valid settings (case-insensitive):'
    write(*, *) '  MSIS_NONE  MSIS_ALL  MSIS_DST  MSIS_DS  MSIS_D  MSIS_S  MSIS_T'
    write(*, *) '  HME  FILE'
    call stop_gitm('Bad #TIDALMODEL setting (set_tidal_flags)')

  end subroutine bad_tidal_model

end subroutine set_tidal_flags

subroutine modify_initial_after_tides

  use ModGitm
  use ModTides

  implicit none

  integer :: iBlock, iAlt, iSpecies

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iAlt = -1, 0

      ! Eastward Wind:
      Velocity(iAlt, :, :, 1, iBlock) = TidesEast(iAlt + 2, :, :, iBlock)
      ! Northward Wind:
      Velocity(iAlt, :, :, 2, iBlock) = TidesNorth(iAlt + 2, :, :, iBlock)
      ! Temperature:
      Temperature(iAlt, :, :, iBlock) = &
        Temperature(iAlt, :, :, iBlock) + &
        TidesTemp(iAlt + 2, :, :, iBlock)/TempUnit(iAlt, :, :, iBlock)
      ! Species
      do iSpecies = 1, nSpecies
        NDensityS(iAlt, :, :, iSpecies, iBlock) = &
          NDensityS(iAlt, :, :, iSpecies, iBlock)* &
          TidesRhoRat(iAlt + 2, :, :, iBlock)
      enddo
    enddo
  enddo

end subroutine modify_initial_after_tides

subroutine read_waccm_tides

  use ModGitm
  use ModTime
  use ModInputs
  use ModTides
  use ModConstants, only: pi
  use ModGitmGeometry, only: Longitude_GB, Latitude_GB

  implicit none

  logical :: IsFirstTime = .true.
  character(len=40)              :: Waccm_File_Name
  real                           :: version
  integer                        :: nAlts_gswm, nVars, iVar, iHour
  character(len=40), allocatable :: varName(:)
  integer                        :: iTime(7)
  real, allocatable              :: param(:, :, :, :)
  real, dimension(:, :, :), allocatable :: v24c, v24s, v12c, v12s
  integer :: iError, iBlock, iLon, iLat, iAlt, iLonW, iLatW, i, j
  real :: lon, lat, ri, rj, a
  integer :: iAltW

  call report("read_waccm_tides", 1)
  call start_timing("read_waccm_tides")

  if (IsFirstTime) then
    WACCM_file_name = "UA/DataIn/waccm_tides_2000_03.bin"
    IsFirstTime = .false.
  endif

  iError = 0

  if (iDebugLevel > 2) &
    write(*, *) "===> Reading File : ", WACCM_file_name
  open(iInputUnit_, file=WACCM_file_name, &
       status="old", form="unformatted")

  read(iInputUnit_) version
  read(iInputUnit_) nLonsWaccm, nLatsWaccm, nAltsWaccm
  read(iInputUnit_) nVars

  if (.not. allocated(varname)) allocate(varname(nvars))

  do ivar = 1, nvars
    read(iInputUnit_) varname(ivar)
  enddo

  read(iInputUnit_) iTime

  if (.not. allocated(param)) &
    allocate(param(nLonsWaccm, nLatsWaccm, nAltsWaccm, nvars))

  if (.not. allocated(t_waccm)) then
    allocate( &
      t_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      t0_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      ta1_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      ta2_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      tp1_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      tp2_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      u_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      u0_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      ua1_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      ua2_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      up1_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      up2_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      v_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      v0_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      va1_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      va2_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      vp1_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      vp2_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      w_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      omega_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      omega0_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      omegaa1_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      omegaa2_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      omegap1_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      omegap2_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      v24c(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      v24s(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      v12c(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      v12s(nLonsWaccm, nLatsWaccm, nAltsWaccm), &
      Alt_Waccm_GitmGrid(nAltsWaccm, -1:nLons + 2, -1:nLats + 2, nBlocksMax))

    v24c = 0.0
    v24s = 0.0
    v12c = 0.0
    v12s = 0.0
    t_waccm = 0.0
    t0_waccm = 0.0
    ta1_waccm = 0.0
    ta2_waccm = 0.0
    tp1_waccm = 0.0
    tp2_waccm = 0.0
    u_waccm = 0.0
    u0_waccm = 0.0
    ua1_waccm = 0.0
    ua2_waccm = 0.0
    up1_waccm = 0.0
    up2_waccm = 0.0
    v_waccm = 0.0
    v0_waccm = 0.0
    va1_waccm = 0.0
    va2_waccm = 0.0
    vp1_waccm = 0.0
    vp2_waccm = 0.0
    w_waccm = 0.0
    omega_waccm = 0.0
    omega0_waccm = 0.0
    omegaa1_waccm = 0.0
    omegaa2_waccm = 0.0
    omegap1_waccm = 0.0
    omegap2_waccm = 0.0
    Alt_Waccm_GitmGrid = 0.0

    if (.not. allocated(lon_Waccm)) allocate(lon_waccm(nLonsWaccm))
    if (.not. allocated(lat_waccm)) allocate(lat_waccm(nLatsWaccm))
    if (.not. allocated(alt_waccm)) &
      allocate(alt_waccm(nLonsWaccm, nLatsWaccm, nAltsWaccm))
    if (.not. allocated(pressure_waccm)) allocate(pressure_waccm(nAltsWaccm))

    do ivar = 1, nvars
      read(iInputUnit_) param(:, :, :, ivar)
    enddo

    lon_waccm = param(:, 1, 1, 1)
    lat_waccm = param(1, :, 1, 2)
    alt_waccm = param(:, :, :, 3)
    pressure_waccm = param(1, 1, :, 4)

    t0_waccm = param(:, :, :, 5)
    v24c = param(:, :, :, 6)
    v24s = param(:, :, :, 7)
    v12c = param(:, :, :, 8)
    v12s = param(:, :, :, 9)
    call convert_waccm_fields(v24c, v24s, v12c, v12s, &
                              ta1_waccm, ta2_waccm, tp1_waccm, tp2_waccm)

    u0_waccm = param(:, :, :, 10)
    v24c = param(:, :, :, 11)
    v24s = param(:, :, :, 12)
    v12c = param(:, :, :, 13)
    v12s = param(:, :, :, 14)
    call convert_waccm_fields(v24c, v24s, v12c, v12s, &
                              ua1_waccm, ua2_waccm, up1_waccm, up2_waccm)

    v0_waccm = param(:, :, :, 15)
    v24c = param(:, :, :, 16)
    v24s = param(:, :, :, 17)
    v12c = param(:, :, :, 18)
    v12s = param(:, :, :, 19)
    call convert_waccm_fields(v24c, v24s, v12c, v12s, &
                              va1_waccm, va2_waccm, vp1_waccm, vp2_waccm)

    omega0_waccm = param(:, :, :, 20)
    v24c = param(:, :, :, 21)
    v24s = param(:, :, :, 22)
    v12c = param(:, :, :, 23)
    v12s = param(:, :, :, 24)
    call convert_waccm_fields(v24c, v24s, v12c, v12s, &
                              omegaa1_waccm, omegaa2_waccm, omegap1_waccm, omegap2_waccm)

  endif

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle

    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        lon = mod(Longitude_GB(iLon, iLat, iBlock) + 2*pi, 2*pi)
        iLon_Waccm(iLon, iLat, iBlock) = 1
        do iLonW = 2, nLonsWaccm - 1
          if (lon_waccm(iLonW) <= lon) iLon_Waccm(iLon, iLat, iBlock) = iLonW
        enddo
        rLon_Waccm(iLon, iLat, iBlock) = &
          (lon - lon_waccm(iLon_Waccm(iLon, iLat, iBlock)))/ &
          (lon_waccm(iLon_Waccm(iLon, iLat, iBlock) + 1) - &
           lon_waccm(iLon_Waccm(iLon, iLat, iBlock)))

        lat = Latitude_GB(iLon, iLat, iBlock)
        if (lat > pi) lat = 2*pi - lat
        if (lat < -pi) lat = -2*pi - lat
        iLat_Waccm(iLon, iLat, iBlock) = 1
        do iLatW = 2, nLatsWaccm - 1
          if (lat_waccm(iLatW) <= lat) iLat_Waccm(iLon, iLat, iBlock) = iLatW
        enddo
        rLat_Waccm(iLon, iLat, iBlock) = &
          (lat - lat_waccm(iLat_Waccm(iLon, iLat, iBlock)))/ &
          (lat_waccm(iLat_Waccm(iLon, iLat, iBlock) + 1) - &
           lat_waccm(iLat_Waccm(iLon, iLat, iBlock)))
      enddo
    enddo

! This is for testing the linear interpolation
!     do iLon = 1, nLonsWaccm
!        do iLat = 1, nLatsWaccm
!           do iAlt = 1, nAltsWaccm
!              Alt_waccm(iLon,iLat,iAlt) = lat_waccm(iLat)
!           enddo
!        enddo
!     enddo

    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        i = iLat_Waccm(iLon, iLat, iBlock)
        ri = rLat_Waccm(iLon, iLat, iBlock)
        j = iLon_Waccm(iLon, iLat, iBlock)
        rj = rLon_Waccm(iLon, iLat, iBlock)
        do iAlt = 1, nAltsWaccm
          ! This interpolates and reverses the altitudes.
          Alt_Waccm_GitmGrid(nAltsWaccm - iAlt + 1, iLon, iLat, iBlock) = &
            (1 - rj)*(1 - ri)*Alt_waccm(j, i, iAlt) + &
            (1 - rj)*(ri)*Alt_waccm(j, i + 1, iAlt) + &
            (rj)*(1 - ri)*Alt_waccm(j + 1, i, iAlt) + &
            (rj)*(ri)*Alt_waccm(j + 1, i + 1, iAlt)
        enddo
      enddo
    enddo

    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        do iAlt = -1, 0
          a = Altitude_gb(iAlt, iLon, iLat, iBlock)
          do iAltW = 2, nAltsWaccm - 1
            if (Alt_Waccm_GitmGrid(iAltW, iLon, iLat, iBlock) <= a) &
              iAlt_Waccm(iAlt + 2, iLon, iLat, iBlock) = iAltW
          enddo
          i = iAlt_Waccm(iAlt + 2, iLon, iLat, iBlock)
          rAlt_Waccm(iAlt + 2, iLon, iLat, iBlock) = &
            (a - Alt_waccm_GitmGrid(i, iLon, iLat, iBlock))/ &
            (Alt_waccm_GitmGrid(i + 1, iLon, iLat, iBlock) - &
             Alt_waccm_GitmGrid(i, iLon, iLat, iBlock))
        enddo
      enddo
    enddo

  enddo

  call end_timing("read_waccm_tides")

end subroutine read_waccm_tides

subroutine convert_waccm_fields(v24c, v24s, v12c, v12s, a1, a2, p1, p2)

  use ModTides

  implicit none

  real, dimension(nLonsWaccm, nLatsWaccm, nAltsWaccm), intent(in) :: &
    v24c, v24s, v12c, v12s

  real, dimension(nLonsWaccm, nLatsWaccm, nAltsWaccm), intent(out) :: &
    a1, a2, p1, p2

  a1 = sqrt(v24c**2 + v24s**2)
  a2 = sqrt(v12c**2 + v12s**2)

  p1 = atan2(v24s, v24c)
  p2 = atan2(v12s, v12c)

end subroutine convert_waccm_fields

!-----------------------------------------------------------------------

subroutine update_waccm_tides

  use ModSizeGITM
  use ModTime, only: uTime
  use ModInputs, only: RotationPeriodInput
  use ModTides
  use ModConstants, only: pi

  implicit none

  real :: ut1, ut2
  integer :: iLon, iLat, iAlt, i, j, k, iBlock
  real :: ri, rj, rk

  call report("update_waccm_tides", 1)

  ut1 = utime/RotationPeriodInput*2.0*Pi
  ut2 = utime/RotationPeriodInput*4.0*Pi

  t_waccm = t0_waccm + &
            ta1_waccm*cos(ut1 - tp1_waccm) + &
            ta2_waccm*cos(ut2 - tp2_waccm)

  u_waccm = u0_waccm + &
            ua1_waccm*cos(ut1 - up1_waccm) + &
            ua2_waccm*cos(ut2 - up2_waccm)

  v_waccm = v0_waccm + &
            va1_waccm*cos(ut1 - vp1_waccm) + &
            va2_waccm*cos(ut2 - vp2_waccm)

  omega_waccm = omega0_waccm + &
                omegaa1_waccm*cos(ut1 - omegap1_waccm) + &
                omegaa2_waccm*cos(ut2 - omegap2_waccm)

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        j = iLat_Waccm(iLon, iLat, iBlock)
        rj = rLat_Waccm(iLon, iLat, iBlock)
        i = iLon_Waccm(iLon, iLat, iBlock)
        ri = rLon_Waccm(iLon, iLat, iBlock)
        do iAlt = -1, 0
          k = iAlt_Waccm(iAlt + 2, iLon, iLat, iBlock)
          rk = rAlt_Waccm(iAlt + 2, iLon, iLat, iBlock)

          TidesTemp(iAlt + 2, iLon, iLat, iBlock) = &
            (1 - ri)*(1 - rj)*(1 - rk)*t_waccm(i, j, k) + &
            (ri)*(1 - rj)*(1 - rk)*t_waccm(i + 1, j, k) + &
            (1 - ri)*(rj)*(1 - rk)*t_waccm(i, j + 1, k) + &
            (ri)*(rj)*(1 - rk)*t_waccm(i + 1, j + 1, k) + &
            (1 - ri)*(1 - rj)*(rk)*t_waccm(i, j, k + 1) + &
            (ri)*(1 - rj)*(rk)*t_waccm(i + 1, j, k + 1) + &
            (1 - ri)*(rj)*(rk)*t_waccm(i, j + 1, k + 1) + &
            (ri)*(rj)*(rk)*t_waccm(i + 1, j + 1, k + 1)

          TidesEast(iAlt + 2, iLon, iLat, iBlock) = &
            (1 - ri)*(1 - rj)*(1 - rk)*u_waccm(i, j, k) + &
            (ri)*(1 - rj)*(1 - rk)*u_waccm(i + 1, j, k) + &
            (1 - ri)*(rj)*(1 - rk)*u_waccm(i, j + 1, k) + &
            (ri)*(rj)*(1 - rk)*u_waccm(i + 1, j + 1, k) + &
            (1 - ri)*(1 - rj)*(rk)*u_waccm(i, j, k + 1) + &
            (ri)*(1 - rj)*(rk)*u_waccm(i + 1, j, k + 1) + &
            (1 - ri)*(rj)*(rk)*u_waccm(i, j + 1, k + 1) + &
            (ri)*(rj)*(rk)*u_waccm(i + 1, j + 1, k + 1)

          TidesNorth(iAlt + 2, iLon, iLat, iBlock) = &
            (1 - ri)*(1 - rj)*(1 - rk)*v_waccm(i, j, k) + &
            (ri)*(1 - rj)*(1 - rk)*v_waccm(i + 1, j, k) + &
            (1 - ri)*(rj)*(1 - rk)*v_waccm(i, j + 1, k) + &
            (ri)*(rj)*(1 - rk)*v_waccm(i + 1, j + 1, k) + &
            (1 - ri)*(1 - rj)*(rk)*v_waccm(i, j, k + 1) + &
            (ri)*(1 - rj)*(rk)*v_waccm(i + 1, j, k + 1) + &
            (1 - ri)*(rj)*(rk)*v_waccm(i, j + 1, k + 1) + &
            (ri)*(rj)*(rk)*v_waccm(i + 1, j + 1, k + 1)

          TidesOmega(iAlt + 2, iLon, iLat, iBlock) = &
            (1 - ri)*(1 - rj)*(1 - rk)*omega_waccm(i, j, k) + &
            (ri)*(1 - rj)*(1 - rk)*omega_waccm(i + 1, j, k) + &
            (1 - ri)*(rj)*(1 - rk)*omega_waccm(i, j + 1, k) + &
            (ri)*(rj)*(1 - rk)*omega_waccm(i + 1, j + 1, k) + &
            (1 - ri)*(1 - rj)*(rk)*omega_waccm(i, j, k + 1) + &
            (ri)*(1 - rj)*(rk)*omega_waccm(i + 1, j, k + 1) + &
            (1 - ri)*(rj)*(rk)*omega_waccm(i, j + 1, k + 1) + &
            (ri)*(rj)*(rk)*omega_waccm(i + 1, j + 1, k + 1)

        enddo
      enddo
    enddo
  enddo

end subroutine update_waccm_tides

!-----------------------------------------------------------------------
! Initialize File-based Tides
!-----------------------------------------------------------------------

subroutine init_file_tides

  use ModTime
  use ModTides
  use ModInputs
  use ModReadGITM3d

  implicit none

  character(len=nGitmVarCharLength), allocatable :: vars(:)
  integer :: nVars, iVar
  integer :: iError

  iError = 0

  call report('Setting File BCs for tides', 0)

  call GitmSetDir(GitmBCsDir)
  call GetGitmFileList(iError)
  if (iError /= 0) then
    call stop_gitm("Error in trying to read GITM 3D Filelist in horizontal bcs")
  endif

  call GetGitmGeneralHeaderInfo(iError)
  if (iError /= 0) then
    call stop_gitm("Error in reading gitm header information in horizontal bcs")
  endif

  call GitmGetnVars(nVars)
  if (iError /= 0) then
    call stop_gitm("Error in getting number of variables in horizontal bcs")
  endif

  allocate(vars(nVars))
  call GitmGetVars(vars)
  iTn_ = -1
  iRho_ = -1
  iVn_ = -1
  iVe_ = -1
  do iVar = 1, nVars
    if (trim(vars(iVar)) == 'Tpert') then
      call report(' -> Found Tpert!', 0)
      iTn_ = iVar
    endif
    if (trim(vars(iVar)) == 'Ve') then
      call report(' -> Found Ve!', 0)
      iVe_ = iVar
    endif
    if (trim(vars(iVar)) == 'Vn') then
      call report(' -> Found Vn!', 0)
      iVn_ = iVar
    endif
    if (trim(vars(iVar)) == 'Npert') then
      call report(' -> Found Npert!', 0)
      iRho_ = iVar
    endif
  enddo

  if (iTn_ < 0) call report(' -> Tpert not found in tide file!', 0)
  if (iRho_ < 0) call report(' -> Npert not found in tide file!', 0)
  if (iVn_ < 0) call report(' -> Vn not found in tide file!', 0)
  if (iVe_ < 0) call report(' -> Ve not found in tide file!', 0)

  deallocate(vars)

  call set_file_tides_grid

end subroutine init_file_tides

!-----------------------------------------------------------------------
! The points of the used blocks where the tide files are interpolated
! (also after AMR changed the blocks)
!-----------------------------------------------------------------------

subroutine set_file_tides_grid

  use ModGITM, only: Altitude_GB, nBlocks
  use ModTime
  use ModTides
  use ModInputs
  use ModReadGITM3d
  use ModSizeGitm, only: Unused_B
  use ModGitmGeometry, only: Longitude_GB, Latitude_GB

  implicit none

  real, allocatable :: lonsBCs(:), latsBCs(:), altsBCs(:)
  integer :: nPoints, iPoint, nVars
  integer :: iError, iBlock, iLon, iLat, iAlt
  !--------------------------------------------------------------------------
  iError = 0
  call GitmGetnVars(nVars)

  ! Need to calculate the number of boundary points.

  nPoints = (2)*(nLats + 4)*(nLons + 4)*nBlocks
  call GitmSetnPointsToGet(nPoints)

  if (allocated(GitmFileData)) deallocate(GitmFileData)
  allocate(GitmFileData(nPoints, nVars))
  allocate(lonsBCs(nPoints))
  allocate(latsBCs(nPoints))
  allocate(altsBCs(nPoints))

  ! Point list: block by block, each block in the original (alt, lat, lon)
  ! enumeration order; update_file_tides consumes it in the same order.
  iPoint = 1
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iAlt = -1, 0
      do iLat = -1, nLats + 2
        do iLon = -1, nLons + 2
          lonsBCs(iPoint) = Longitude_GB(iLon, iLat, iBlock)
          latsBCs(iPoint) = Latitude_GB(iLon, iLat, iBlock)
          altsBCs(iPoint) = Altitude_GB(iAlt, iLon, iLat, iBlock)
          iPoint = iPoint + 1
        enddo
      enddo
    enddo
  enddo

  ! Convert to degrees and km
  lonsBCs = lonsBCs*360.0/twopi
  latsBCs = latsBCs*360.0/twopi
  altsBCs = altsBCs/1000.0

  call GitmSetGrid(lonsBCs, latsBCs, altsBCs)

  call GitmUpdateTime(CurrentTime, iError)
  if (iError == 0) then
    call GitmGetData(GitmFileData)
  else
    write(*, *) 'Error in getting GITM data in initialize!'
    call stop_gitm('Must Stop!')
  endif

  deallocate(lonsBCs, latsBCs, altsBCs)
  !call GitmShutDown

end subroutine set_file_tides_grid

!-----------------------------------------------------------------------
! After AMR changed the blocks: the interpolation of the tides to the new
! blocks (MSIS tides need nothing: MSIS is evaluated at every cell)
!-----------------------------------------------------------------------

subroutine tides_after_regrid

  use ModInputs, only: UseHmeTides, UseFileTides

  implicit none
  !--------------------------------------------------------------------------
  if (UseHmeTides) then
    call set_hme_lat_index
    call update_hme_tides
  endif
  if (UseFileTides) then
    call set_file_tides_grid
    call update_file_tides
  endif

end subroutine tides_after_regrid

!-----------------------------------------------------------------------
! Update the files, then put the values in the right place
!-----------------------------------------------------------------------

subroutine update_file_tides

  use ModGITM, only: nBlocks
  use ModTime
  use ModTides
  use ModReadGITM3d
  use ModSizeGitm, only: Unused_B

  implicit none

  integer :: nPoints, iPoint, nVars
  integer :: iError, iBlock, iLon, iLat, iAlt

  iError = 0

  call GitmUpdateTime(CurrentTime, iError)
  if (iError == 0) then
    call GitmGetData(GitmFileData)
  else
    write(*, *) 'Error in getting GITM data in initialize!'
    call stop_gitm('Must Stop!')
  endif

  iPoint = 1
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iAlt = -1, 0
      do iLat = -1, nLats + 2
        do iLon = -1, nLons + 2
          TidesEast(iAlt + 2, iLon, iLat, iBlock) = &
            GitmFileData(iPoint, iVe_)
          TidesNorth(iAlt + 2, iLon, iLat, iBlock) = &
            GitmFileData(iPoint, iVn_)
          TidesTemp(iAlt + 2, iLon, iLat, iBlock) = &
            GitmFileData(iPoint, iTn_)
          ! turn this into a multiplicative ratio, so 1 + r
          TidesRhoRat(iAlt + 2, iLon, iLat, iBlock) = 1.0 + &
                                                      GitmFileData(iPoint, iRho_)
          iPoint = iPoint + 1
        enddo
      enddo
    enddo
  enddo

end subroutine update_file_tides

!-----------------------------------------------------------------------
! Hough Mode Extension Tides
!-----------------------------------------------------------------------

subroutine init_hme

  use ModHmeModel
  use ModGITM, only: Altitude_GB, nBlocks, AltitudeColumn_G
  use ModSizeGitm, only: Unused_B
  use ModGitmGeometry, only: Longitude_GB

  implicit none

  character(len=iCharLenFile_) :: NameOfInputFile

  integer :: iAlt, iLat, iLatH, iBlock
  real :: galt, glat, tLat

  real, dimension(nLatsHme) :: u_a, u_p, v_a, v_p, &
                               geopt_a, geopt_p, temp_a, temp_p, dr_rho_a, dr_rho_p

  character(len=iCharLenFile_) :: hmeFile

  if (.not. allocated(iLat_Hme)) &
    allocate(iLat_Hme(-1:nLats + 2, nBlocksMax), rLat_Hme(-1:nLats + 2, nBlocksMax))
  iLat_Hme = 1
  rLat_Hme = 0.0

  ! HME is evaluated on the longitudes of a grid row (rlonlat only)
  call set_hme_longitudes(Longitude_GB(:, 1, 1))

  ! NameOfInputFile = 'UA/DataIn/Hme/tidi_hme_arr_DW1.txt'
  NameOfInputFile = 'UA/DataIn/Hme/tidi_hme_arr.txt'
  call read_HmeInputs(NameOfInputFile)

  hmeAlts(1) = 95.0
  hmeAlts(2) = 97.5
  hmeAlts(3) = 100.0
  altn = (/'0950', '0975', '1000'/)

  ! HWM Tides are prescribed at 95.0, 97.5, and 100.0 km altitude.
  ! Calculate interpolation coefficients for GITM grid:

  ! assume 1 block per processor
  ! first two altitudes, assuming a uniform grid in lat/lon:

  do iAlt = -1, 0
    galt = AltitudeColumn_G(iAlt)/1000.0

    if (galt < hmeAlts(1)) then
      write(*, *) "Well, shoot.  One of the GITM Alts is below HME!!!"
      call stop_gitm("I am unsure of what to do now! Stopping!")
    endif
    if (galt > hmeAlts(3)) then
      write(*, *) "Well, shoot.  One of the GITM Alts is above HME!!!"
      call stop_gitm("I am unsure of what to do now! Stopping!")
    endif

    if ((galt >= hmeAlts(1)) .and. (galt < hmeAlts(2))) then
      iAlt_Hme(iAlt) = 1
    else
      iAlt_Hme(iAlt) = 2
    endif
    rAlt_Hme(iAlt) = &
      (gAlt - hmeAlts(iAlt_Hme(iAlt)))/ &
      (hmeAlts(iAlt_Hme(iAlt) + 1) - hmeAlts(iAlt_Hme(iAlt)))

  enddo

  ! We need to get the latitudes, which is in each of the HME files. So,
  ! let's just read in one of the files and store the latitudes:

  hmeFile = (trim(hmeDir)//'HME_3alt/'// &
             'HME_D0_1_'//trim(altn(1))//trim('00m-F75.txt'))
  call read_hme_file(hmeFile, &
                     u_a, u_p, v_a, v_p, geopt_a, geopt_p, &
                     temp_a, temp_p, dr_rho_a, dr_rho_p)

  call set_hme_lat_index

end subroutine init_hme

!-----------------------------------------------------------------------
! The HME latitude interpolation of every used block (also after AMR)
!-----------------------------------------------------------------------

subroutine set_hme_lat_index

  use ModHmeModel
  use ModGITM, only: nBlocks
  use ModSizeGitm, only: Unused_B
  use ModGitmGeometry, only: Latitude_GB

  implicit none

  integer :: iLat, iLatH, iBlock
  real :: glat
  !--------------------------------------------------------------------------
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iLat = -1, nLats + 2

      glat = Latitude_GB(1, iLat, iBlock)*180.0/pi

      if (glat > 90) glat = 180 - glat
      if (glat < -90) glat = -180 - glat

      if (glat < hmeLats(1)) then
        iLat_Hme(iLat, iBlock) = 1
        rLat_Hme(iLat, iBlock) = 0.0
      elseif (glat >= hmeLats(nLatsHme)) then
        iLat_Hme(iLat, iBlock) = nLatsHme - 1
        rLat_Hme(iLat, iBlock) = 1.0
      else
        do iLatH = 1, nLatsHme - 1
          if (hmeLats(iLatH) <= glat) iLat_Hme(iLat, iBlock) = iLatH
        enddo
        rLat_Hme(iLat, iBlock) = &
          (glat - hmeLats(iLat_Hme(iLat, iBlock)))/ &
          (hmeLats(iLat_Hme(iLat, iBlock) + 1) - hmeLats(iLat_Hme(iLat, iBlock)))
      endif

    enddo
  enddo

end subroutine set_hme_lat_index

! flow:
! calc_1tide
!   -> read_coef_file, files are every 10 days
!   -> calc_1tide_1day
!        -> get_ns - sets n and s (not sure what they are)
!        -> hme_3alt -> read in files for the different tides and altitudes
!   -> interpolates to the day

subroutine update_hme_tides

  use ModHmeModel
  use ModTime, only: utime, iJulianDay, iTimeArray
  use ModTides
  use ModGITM, only: iProc, nBlocks
  use ModSizeGitm, only: Unused_B
  use ModGitmGeometry, only: Longitude_GB

  implicit none

  logical, dimension(nDayHme)  :: lp_day

  integer, allocatable :: tmp1(:), tmp2(:)

  integer :: iLon, iLat, iAlt, j, k, iBlock
  real :: rj, rk

  ! The day whose coefficient files this processor has read (a processor
  ! may have had no blocks when the day changed, or get its first blocks
  ! from AMR)
  integer, save :: iDayRead = -1

  if (iJulianDay > iDay) then
    iDay = iJulianDay
    ReadFiles = .true.
  else
    ReadFiles = .false.
  endif
  iYear = iTimeArray(1)

  ut = utime/3600.0

  ! The HME fields are evaluated on the GITM longitudes of one block
  ! (set_hme_longitudes), so evaluate them block by block. Coefficient files
  ! are read once per day (for the first used block); the other blocks reuse
  ! the stored values.
  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    call set_hme_longitudes(Longitude_GB(:, 1, iBlock))
    ReadFiles = iDayRead /= iDay
    iDayRead = iDay
    lp_day = daysTidi == iday
    if (count(lp_day) == 1) then   ! no intepolation needed
      call calc_1tide_iday()
    else if (iday > 361) then
      stop 'Day larger than 361, stop'
    else                           ! two days are found for interpolation
      tmp1 = pack(daysTidi, daysTidi < iday)
      tmp2 = pack(daysTidi, daysTidi > iday)
      call calc_1tide(tmp1(size(tmp1)), tmp2(1))
    endif

    do iLat = -1, nLats + 2
      j = iLat_Hme(iLat, iBlock)
      rj = rLat_Hme(iLat, iBlock)
      ! The HME fields are on the GITM longitudes -1:nLons+2 of the block,
      ! stored at 1:nLons+4 (set_hme_longitudes)
      do iLon = -1, nLons + 2
        do iAlt = -1, 0
          k = iAlt_Hme(iAlt)
          rk = rAlt_Hme(iAlt)
          TidesEast(iAlt + 2, iLon, iLat, iBlock) = &
            (1 - rj)*(1 - rk)*u_3d(iLon + 2, j, k) + &
            (rj)*(1 - rk)*u_3d(iLon + 2, j + 1, k) + &
            (1 - rj)*(rk)*u_3d(iLon + 2, j, k + 1) + &
            (rj)*(rk)*u_3d(iLon + 2, j + 1, k + 1)
          TidesNorth(iAlt + 2, iLon, iLat, iBlock) = &
            (1 - rj)*(1 - rk)*v_3d(iLon + 2, j, k) + &
            (rj)*(1 - rk)*v_3d(iLon + 2, j + 1, k) + &
            (1 - rj)*(rk)*v_3d(iLon + 2, j, k + 1) + &
            (rj)*(rk)*v_3d(iLon + 2, j + 1, k + 1)
          TidesTemp(iAlt + 2, iLon, iLat, iBlock) = &
            (1 - rj)*(1 - rk)*temp_3d(iLon + 2, j, k) + &
            (rj)*(1 - rk)*temp_3d(iLon + 2, j + 1, k) + &
            (1 - rj)*(rk)*temp_3d(iLon + 2, j, k + 1) + &
            (rj)*(rk)*temp_3d(iLon + 2, j + 1, k + 1)
          ! turn this into a multiplicative ratio, so 1 + r
          TidesRhoRat(iAlt + 2, iLon, iLat, iBlock) = 1.0 + &
                                                      (1 - rj)*(1 - rk)*dr_rho_3d(iLon + 2, j, k) + &
                                                      (rj)*(1 - rk)*dr_rho_3d(iLon + 2, j + 1, k) + &
                                                      (1 - rj)*(rk)*dr_rho_3d(iLon + 2, j, k + 1) + &
                                                      (rj)*(rk)*dr_rho_3d(iLon + 2, j + 1, k + 1)
        enddo
      enddo
    enddo
  enddo

end subroutine update_hme_tides

!-----------------------------------------------------------------------
! GSWM Tides
!-----------------------------------------------------------------------

subroutine read_tides

  use ModGitm
  use ModTime
  use ModInputs
  use ModTides

  implicit none

  integer :: iComp
  logical :: IsFirstTime = .true.
  real                           :: version
  integer                        :: nAlts_gswm, nVars, iVar, iHour
  character(len=40), allocatable :: varName(:)
  character(len=2)               :: cMonth
  integer                        :: time(7)
  real, allocatable              :: param(:, :, :, :, :)
  integer :: iError

  call report("read_tides", 1)
  call start_timing("read_tides")

  if (IsFirstTime) then
    call i2s(iTimeArray(2), cMonth, 2)
    GSWM_file_name(1) = "UA/DataIn/diur_mig_99km_"//cMonth//".bin"
    GSWM_file_name(2) = "UA/DataIn/diur_nonmig_99km_"//cMonth//".bin"
    GSWM_file_name(3) = "UA/DataIn/semidiur_mig_99km_"//cMonth//".bin"
    GSWM_file_name(4) = "UA/DataIn/semidiur_nonmig_99km_"//cMonth//".bin"
    IsFirstTime = .false.
  endif

  iError = 0

  do iComp = 1, 4

    if (UseGswmComp(iComp)) then

      if (iDebugLevel > 0) &
        write(*, *) "=> Reading File : ", gswm_file_name(iComp)
      open(iInputUnit_, file=gswm_file_name(iComp), &
           status="old", form="unformatted")

      read(iInputUnit_) version
      read(iInputUnit_) nLonsGswm, nLatsGswm, nAltsGswm, nvars

      if (.not. allocated(varname)) allocate(varname(nvars))

      do ivar = 1, nvars
        read(iInputUnit_) varname(ivar)
      enddo

      read(iInputUnit_) time

      if (.not. allocated(param)) &
        allocate(param(nLonsGswm, nLatsGswm, nAltsGswm, nvars, 24))
      if (.not. allocated(u_gswm)) then
        allocate(u_gswm(nLonsGswm, nLatsGswm, nAltsGswm, 24))
        u_gswm(:, :, :, :) = 0.
      endif

      if (.not. allocated(v_gswm)) then
        allocate(v_gswm(nLonsGswm, nLatsGswm, nAltsGswm, 24))
        v_gswm(:, :, :, :) = 0.
      endif

      if (.not. allocated(t_gswm)) then
        allocate(t_gswm(nLonsGswm, nLatsGswm, nAltsGswm, 24))
        t_gswm(:, :, :, :) = 0.
      endif

      if (.not. allocated(lon_gswm)) allocate(lon_gswm(nLonsGswm))
      if (.not. allocated(lat_gswm)) allocate(lat_gswm(nLatsGswm))

      do ihour = 1, 24
        do ivar = 1, nvars
          read(iInputUnit_) param(:, :, :, ivar, ihour)
        enddo
      enddo

      lon_gswm(:) = param(:, 1, 1, 1, 1)
      lat_gswm(:) = param(1, :, 1, 2, 1)
      ! The GSWM grid is uniform, so let's just assume this!
      dLatGswm = lat_gswm(2) - lat_gswm(1)
      dLonGswm = lon_gswm(2) - lon_gswm(1)
      t_gswm(:, :, :, :) = t_gswm(:, :, :, :) + param(:, :, :, 4, :)
      u_gswm(:, :, :, :) = u_gswm(:, :, :, :) + param(:, :, :, 5, :)
      v_gswm(:, :, :, :) = v_gswm(:, :, :, :) + param(:, :, :, 6, :)

      close(iInputUnit_)

      deallocate(varname)
      deallocate(param)

    endif

  enddo

  call end_timing("read_tides")

end subroutine read_tides

subroutine update_tides

  use ModGitm
  use ModTime, only: iTimeArray
  use ModInputs, only: iDebugLevel
  use ModTides
  use ModGitmGeometry, only: Longitude_GB, Latitude_GB

  implicit none

  integer :: iLonHalf, iBlock, iLon, iLat, iAlt
  integer :: iLonGSWM, iLatGSWM, iFac1, iFac2
  real :: rfac

  iLonHalf = pi/dLonGswm

  rfac = float(iTimeArray(5))/60.0 + float(iTimeArray(6))/3600.0

  iFac1 = iTimeArray(4) + 1            ! this will go from 1-24
  iFac2 = mod(iTimeArray(4) + 1, 24) + 1  ! this will go from 2-25 -> 2-24 back to 1

  do iBlock = 1, nBlocks
    if (Unused_B(iBlock)) cycle
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        do iAlt = 1, 2

          iLonGSWM = floor(Longitude_GB(iLon, iLat, iBlock)/dLonGSWM)
          iLonGSWM = mod(iLonGSWM + iLonHalf + nLonsGSWM, nLonsGswm) + 1
          iLatGSWM = floor((Latitude_GB(iLon, iLat, iBlock) + Pi/2)/dLatGswm) + 1

          iLatGSWM = max(1, iLatGSWM)
          iLatGSWM = min(nLatsGSWM, iLatGSWM)

          if (iDebugLevel > 5) then
            write(*, *) "iLon, iLat : ", iLonGSWM, iLatGSWM
            write(*, *) "lat/lon : ", Latitude_GB(iLon, iLat, iBlock)*180/pi, &
              Longitude_GB(iLon, iLat, iBlock)*180/pi
            write(*, *) "gswm lat/lon : ", &
              lat_gswm(iLatGSWM)*180/pi, lon_gswm(iLonGSWM)*180/pi
          endif

          TidesTemp(iAlt, iLon, iLat, iBlock) = &
            (1 - rfac)*t_gswm(iLonGSWM, iLatGSWM, 1, iFac1) + &
            (rfac)*t_gswm(iLonGSWM, iLatGSWM, 1, iFac2)
          TidesEast(iAlt, iLon, iLat, iBlock) = &
            (1 - rfac)*u_gswm(iLonGSWM, iLatGSWM, 1, iFac1) + &
            (rfac)*u_gswm(iLonGSWM, iLatGSWM, 1, iFac2)
          TidesNorth(iAlt, iLon, iLat, iBlock) = &
            (1 - rfac)*v_gswm(iLonGSWM, iLatGSWM, 1, iFac1) + &
            (rfac)*v_gswm(iLonGSWM, iLatGSWM, 1, iFac2)

        enddo
      enddo
    enddo
  enddo

end subroutine update_tides
