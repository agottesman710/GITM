! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

!----------------------------------------------------------------------------
! $Id: output_common.f90,v 1.63 2017/10/24 14:23:20 ridley Exp $
!
! Author: Aaron Ridley, UMichigan
!
! Comments: Routines to output binary files
!
! AGB 3/31/13: Added 1D routine to output data at a specific altitude
! AJR 8/28/13: The code was outputting data on all processors for satellite
!              files.  I corrected this to make it so that if the linear
!              interpolation routine returns -1, the processor returns.
! AGB 10/18/13: Added gravity, collision frequency, and pressure gradient
!               to 3DION output
! AGB 12/20/13: Removed gravity from 3DION output
! AJR 06/30/17: Added in 3DLST - A list of variables
!
! The variables of every output type are defined and filled by the
! producers in ModOutputProducers (define_schema_<type>, fill_<type>), and
! written by the backend selected with #OUTPUTBACKEND (ModOutputBackend:
! legacy, mpiio or netcdf).
!
! Blocks are BATL blocks: the legacy per-block files are named by the
! global block number (ModGitmBatl iblock_global, bNNNN), the combined
! mpiio file holds the blocks in Morton order (iblock_file_order), and the
! headers list the blocks (GRID and BLOCKLIST sections, write_head_grid).
!----------------------------------------------------------------------------

integer function bad_outputtype()

  use ModInputs, only: OutputType, nOutputTypes
  use ModOutputProducers, only: is_known_output_type

  implicit none

  integer :: iOutputType

  do iOutputType = 1, nOutputTypes
    if (.not. is_known_output_type(OutputType(iOutputType))) then
      bad_outputtype = iOutputType
      return
    endif
  enddo

  bad_outputtype = 0
  return

end function bad_outputtype

!----------------------------------------------------------------
! Comments: Asad added data to allow output from RCAC
!----------------------------------------------------------------

subroutine output(dir, iBlock, iOutputType)

  use ModGitmBatl, only: iblock_global, iblock_file_order, &
                         set_block_file_name, iProcFirst
  use ModSatellites, only: CurrentSatellitePosition, CurrentSatelliteName, &
                           CurrSat, SatAltDat
  use ModGITM
  use ModTime
  use ModInputs
  use ModRCMR, only: RCMRFlag
  use ModConstants, only: pi
  use ModGitmGeometry, only: Longitude_GB, Latitude_GB
  use ModOutputBackend, only: ActiveBackend, legacy_write_container, &
                              legacy_write_header
  use ModOutputContainer, only: GRID_HIME, GRID_MAG_2D
  use ModOutputProducers
  use ModGITMVersion, only: GitmVersion

  implicit none

  character(len=*), intent(in) :: dir
  integer, intent(in) :: iBlock
  integer, intent(in) :: iOutputType

  character(len=5) :: cType
  character(len=7) :: cBlock
  character(len=24) :: cTime = '', cTimeSave = ''
  integer :: iiLat, iiLon, iiAlt, nGCs, cL = 0
  integer :: iLon, iLat, iBLK, iContIdx, iFileOrder
  logical :: IsFirstTime = .true., IsThere, DoSaveHIMEPlot, IsSatellite
  logical :: DoWrite

  real :: LatFind, LonFind, AltFind
  real :: rLon, rLat, rAlt

  character(len=2) :: cYear, cMonth, cDay, cHour, cMinute, cSecond
  character(len=4) :: cYearL

  !! construct naming strings

  IsSatellite = iOutputType <= -1

  if (iOutputType == -1) then
    cType = "1DALL"
  else if (iOutputType == -2) then
    cType = "0DALL"
  else if (iOutputType == -3) then
    cType = "1DUSR"
  else if (iOutputType == -4) then
    cType = "0DUSR"
  else
    cType = OutputType(iOutputType)
    if (cType(1:2) == "3D" .and. Is1D) then
      cType(1:2) = "1D"
    endif
  endif

  if (Is1D) then
    iiLat = 1
    iiLon = 1
    rLon = 1.0
    rLat = 1.0
  endif

  ! If there are satellites, initialize the current satellite so that
  ! the maximum from all processors will contain the real value.  This is
  ! done by setting the current value to something rediculously small for
  ! all currently known satellite input data types.

  if (CurrSat > 0 .and. RCMRFlag) then
    SatAltDat(CurrSat) = -1.0e32
  endif

  if (IsSatellite) then
    LatFind = CurrentSatellitePosition(iNorth_)
    LonFind = CurrentSatellitePosition(iEast_)
    call BlockLocationIndex(LonFind, LatFind, iBlock, iiLon, iiLat, rLon, rLat)

    if (iOutputType == -2 .or. iOutputType == -4) then
      AltFind = CurrentSatellitePosition(iUp_)
      call BlockAltIndex(AltFind, iBlock, iiLon, iiLat, iiAlt, rAlt)

      if (iiAlt < 0) return
    endif

    if (iDebugLevel > 2) then
      write(*, *) 'For BlockLocationIndex:'
      write(*, *) 'LonFind, LatFind = ', LonFind, LatFind
      write(*, *) 'Found iBlock, iiLon, iiLat, rLon, rLat =', &
        iBlock, iiLon, iiLat, rLon, rLat
    endif

    if (iiLon < 0 .or. iiLat < 0) return
  endif

  call init_output_containers()
  iContIdx = get_container_idx(cType)
  if (iContIdx < 0) then
    if (iProc == iProcFirst .and. iBlock == 1) &
      write(*, *) "WARNING: no output defined for type ", cType
    return
  endif

  ! Xing Meng 2020-03-16: HIME type output, save output for user-defined
  ! region only. Save the current block if any cell of this block falls
  ! into the user-defined region. Other processors return early if outside
  ! the region; iProcFirst continues to write the header file.
  DoSaveHIMEPlot = .false.
  if (containers(iContIdx)%gridKind == GRID_HIME) then
    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        if (Longitude_GB(iLon, iLat, iBlock) >= HIMEPlotLonStart*pi/180. &
            .and. Longitude_GB(iLon, iLat, iBlock) <= HIMEPlotLonEnd*pi/180. &
            .and. Latitude_GB(iLon, iLat, iBlock) >= HIMEPlotLatStart*pi/180. &
            .and. Latitude_GB(iLon, iLat, iBlock) <= HIMEPlotLatEnd*pi/180.) then
          DoSaveHIMEPlot = .true.
          EXIT
        endif
      enddo
    enddo
    if (iProc /= iProcFirst .and. .not. DoSaveHIMEPlot) return
  endif

  if ((iProc == iProcFirst .and. iBlock == 1) .and. .not. IsSatellite) &
    write(*, '(a,i7,i5,5i3)') &
    "Writing Output files ("//cType//") at iStep : ", &
    iStep, iTimeArray(1:6)

  if (IsSatellite) &
    write(*, '(a,i7,i5,5i3)') &
    "Writing satellite file ("//trim(CurrentSatelliteName)//") at iStep : ", &
    iStep, iTimeArray(1:6)

  call calc_physics(iBlock)
  call calc_rates(iBlock)
  call calc_collisions(iBlock)

  call set_horizontal_bcs(iBlock)
  if (.not. Is1D) call calc_efield(iBlock)

  ! The magnetic grid is one array: file b0001 / mpiio slot 1
  if (containers(iContIdx)%gridKind == GRID_MAG_2D) then
    iBLK = 1
    iFileOrder = 1
  else
    iBLK = iblock_global(iBlock)
    iFileOrder = iblock_file_order(iBlock)
  endif

  call set_block_file_name(iBLK, cBlock)

  call i2s(mod(iTimeArray(1), 100), cYear, 2)
  call i2s(iTimeArray(1), cYearL, 4)
  call i2s(iTimeArray(2), cMonth, 2)
  call i2s(iTimeArray(3), cDay, 2)
  call i2s(iTimeArray(4), cHour, 2)
  call i2s(iTimeArray(5), cMinute, 2)
  call i2s(iTimeArray(6), cSecond, 2)

  if (.not. UseSecondsInFilename) cSecond = '00'  !xianjing

  !-----------
  ! New feature - we want to be able to write to the same file over and
  ! over and over again, so we don't get 100,000,000 satellite files.
  ! So, here we are going to name the file the first time, then open
  ! that same file over and over again with an append.
  !-----------

  if (IsFirstTime .or. &
      .not. DoAppendFiles .or. &
      (.not. IsSatellite .and. .not. Is1D)) then
    if (UseCCMCFileName) then
      cTime = "GITM_"//cYearL//"-"//cMonth//"-"//cDay//"T" &
              //cHour//"-"//cMinute//"-"//cSecond
      cL = 24
    else
      cTime = "t"//cYear//cMonth//cDay//"_"//cHour//cMinute//cSecond
      cL = 14
    endif

    if (IsFirstTime) cTimeSave = cTime
  else
    cTime = cTimeSave
  endif

  ! Which blocks write: the magnetic grid (2DMEL) and the 1D magnetic-kind
  ! types are one array that every processor has, written once, by the
  ! first used block of iProcFirst (the block with global number 1 can be
  ! a refined, unused node). HIME types only in the region.
  if (containers(iContIdx)%gridKind == GRID_MAG_2D) then
    DoWrite = iProc == iProcFirst .and. iBlock == first_used_block()
  elseif (containers(iContIdx)%gridKind == GRID_HIME) then
    DoWrite = DoSaveHIMEPlot
  else
    DoWrite = .true.
  endif

  !! ---------------------------------------------
  !! Write the binary data files
  !! ---------------------------------------------

  if (IsSatellite) then
    ! Satellite output: always the sequential legacy format, whatever the
    ! backend of the other output types
    inquire(file=trim(dir)//"/"//trim(CurrentSatelliteName)//"_"//cTime(1:cL)//".sat", &
            EXIST=IsThere)
    if (.not. DoAppendFiles .or. tSimulation < 0.1 .or. .not. IsThere) then
      open(unit=iOutputUnit_, form="unformatted", &
           file=trim(dir)//"/"//trim(CurrentSatelliteName)//"_"//cTime(1:cL)//".sat", &
           status="unknown")
    else
      open(unit=iOutputUnit_, form="unformatted", &
           file=trim(dir)//"/"//trim(CurrentSatelliteName)//"_"//cTime(1:cL)//".sat", &
           status="unknown", position='append')
    endif
  elseif (ActiveBackend%uses_external_file .and. DoWrite) then
    ! Legacy backend: one file per block
    inquire(file=trim(dir)//"/"//cType//"_"//cTime(1:cL)//"."//trim(cBlock), &
            EXIST=IsThere)
    if (.not. DoAppendFiles .or. tSimulation < 0.1 .or. .not. IsThere) then
      open(unit=iOutputUnit_, form="unformatted", &
           file=trim(dir)//"/"//cType//"_"//cTime(1:cL)//"."//trim(cBlock), &
           status="unknown")
    else
      open(unit=iOutputUnit_, form="unformatted", &
           file=trim(dir)//"/"//cType//"_"//cTime(1:cL)//"."//trim(cBlock), &
           status="unknown", position='append')
    endif
  else
    ! Collective backends (mpiio, netcdf): the shared output file is opened
    ! collectively in write_output() around the block loop.
  endif

  nGCs = containers(iContIdx)%nGhostCells

  if (DoWrite .and. containers(iContIdx)%nVars > 0) then
    call fill_container(containers(iContIdx))
    if (IsSatellite) then
      call legacy_write_container(containers(iContIdx), iBlock, iTimeArray)
    elseif (associated(ActiveBackend%write_container)) then
      call ActiveBackend%write_container(containers(iContIdx), &
                                         iFileOrder, iTimeArray)
    endif
    call containers(iContIdx)%reset()
  endif

  if (IsSatellite .or. (ActiveBackend%uses_external_file .and. DoWrite)) &
    close(unit=iOutputUnit_)

  !! Now write the header file (iProcFirst: the lowest ranked processor with
  !! blocks; processors can have no blocks). Skipped for backends that keep
  !! the metadata in the data file (netcdf).

  if (IsSatellite .or. &
      (ActiveBackend%writes_header .and. iProc == iProcFirst .and. &
       iBlock == nBlocks)) then

    if (IsSatellite) then
      inquire(file=trim(dir)//"/"//trim(CurrentSatelliteName)//"_"//cTime(1:cL)//".header", EXIST=IsThere)
      if (.not. DoAppendFiles .or. tSimulation < 0.1 .or. .not. IsThere) then
        open(unit=iOutputUnit_, &
             file=trim(dir)//"/"//trim(CurrentSatelliteName)//"_"//cTime(1:cL)//".header", &
             status="unknown")
      else
        open(unit=iOutputUnit_, &
             file=trim(dir)//"/"//trim(CurrentSatelliteName)//"_"//cTime(1:cL)//".header", &
             status="unknown", position='append')
      endif
    else
      inquire(file=trim(dir)//"/"//cType//"_"//cTime(1:cL)//".header", &
              EXIST=IsThere)
      if (.not. DoAppendFiles .or. tSimulation < 0.1 .or. .not. IsThere) then
        open(unit=iOutputUnit_, &
             file=trim(dir)//"/"//cType//"_"//cTime(1:cL)//".header", &
             status="unknown")
      else
        open(unit=iOutputUnit_, &
             file=trim(dir)//"/"//cType//"_"//cTime(1:cL)//".header", &
             status="unknown", position='append')
      endif
    endif

    if (IsSatellite) then
      call legacy_write_header(iOutputUnit_, containers(iContIdx), cType, &
                               nAlts, nLats, nLons, nGCs, nBlocksLat, &
                               nBlocksLon, iTimeArray, GitmVersion)
    else
      call ActiveBackend%write_header(iOutputUnit_, containers(iContIdx), &
                                      cType, nAlts, nLats, nLons, nGCs, &
                                      nBlocksLat, nBlocksLon, iTimeArray, &
                                      GitmVersion)
    endif

    close(unit=iOutputUnit_)

  endif

  IsFirstTime = .false.

contains

  !----------------------------------------------------------------

  integer function first_used_block()

    integer :: i

    first_used_block = 0
    do i = 1, nBlocks
      if (.not. Unused_B(i)) then
        first_used_block = i
        RETURN
      endif
    enddo

  end function first_used_block

  !----------------------------------------------------------------

  subroutine fill_container(c)

    ! Call the producer of cType for this block (satellite types at the
    ! interpolation point found above)

    use ModOutputContainer, only: OutputContainer

    type(OutputContainer), intent(inout) :: c

    select case (cType)
    case ('2DMEL'); call fill_2dmel(c, iBlock)
    case ('2DTEC'); call fill_2dtec(c, iBlock)
    case ('2DGEL'); call fill_2dgel(c, iBlock)
    case ('2DANC'); call fill_2danc(c, iBlock)
    case ('2DHME'); call fill_2dhme(c, iBlock)
    case ('2DUSR'); call fill_2dusr(c, iBlock)
    case ('3DNEU'); call fill_3dneu(c, iBlock)
    case ('3DALL'); call fill_3dall(c, iBlock)
    case ('3DION'); call fill_3dion(c, iBlock)
    case ('3DTHM'); call fill_3dthm(c, iBlock)
    case ('3DCHM'); call fill_3dchm(c, iBlock)
    case ('3DLST'); call fill_3dlst(c, iBlock)
    case ('3DGLO'); call fill_3dglo(c, iBlock)
    case ('3DMAG'); call fill_3dmag(c, iBlock)
    case ('3DHME'); call fill_3dhme(c, iBlock)
    case ('3DMOH'); call fill_3dmoh(c, iBlock)
    case ('3DMOV'); call fill_3dmov(c, iBlock)
    case ('3DEMI'); call fill_3demi(c, iBlock)
    case ('3DUSR'); call fill_3dusr(c, iBlock)
    case ('1DGLO'); call fill_1dglo(c, iBlock)
    case ('1DTHM'); call fill_1dthm(c, iBlock)
    case ('1DCHM'); call fill_1dchm(c, iBlock)
    case ('1DEMI'); call fill_1demi(c, iBlock)
    case ('1DALL'); call fill_1dall(c, iBlock, iiLon, iiLat, rLon, rLat)
    case ('1DNEW'); call fill_1dnew(c, iBlock, iiLon, iiLat, rLon, rLat)
    case ('1DUSR'); call fill_1dusr(c, iBlock, iiLon, iiLat, rLon, rLat)
    case ('0DALL')
      call fill_0dall(c, iBlock, iiLon, iiLat, iiAlt, rLon, rLat, rAlt)
    case ('0DUSR')
      call fill_0dusr(c, iBlock, iiLon, iiLat, iiAlt, rLon, rLat, rAlt)
    end select

  end subroutine fill_container

end subroutine output
