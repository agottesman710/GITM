!  Copyright (C) 2002 Regents of the University of Michigan,
!  portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf

module ModGitmBatl

  ! Interface between GITM and BATL (the Block Adaptive Tree Library,
  ! vendored in srcUABATL with module names UABATL_*).
  !
  ! GITM's grid arrays are (alt, lon, lat, [component], iBlock), which is
  ! BATL's (i, j, k, iBlock) order in the 'rlonlat' geometry:
  !   nI = nAlts, nJ = nLons, nK = nLats, nG = 2,
  ! so GITM's -1:nAlts+2, -1:nLons+2, -1:nLats+2 bounds are BATL's
  ! MinI:MaxI, MinJ:MaxJ, MinK:MaxK. There is one root block in altitude
  ! and it is never refined (iRatio = 1 in BATL_size).
  !
  ! Always use BATL through "use UABATL_lib, ONLY: ...": several BATL
  ! public names (nI, nG, MaxI, iProc, ...) clash with GITM locals.

  use ModSizeGitm, only: nLons, nLats, nAlts, nBlocksMax

  implicit none

  private

  public :: init_gitm_batl      ! create the BATL grid, set block coordinates
  public :: gitm_message_pass   ! fill horizontal ghost cells of the state
  public :: iblock_global       ! global block number (output/restart names)
  public :: sum_all_blocks      ! decomposition-independent sum over blocks
  public :: sync_block_info     ! copy BATL block usage, set block coordinates
  public :: set_block_file_name ! b0001-style name of a block file
  public :: write_restart_tree  ! save the block tree for restart
  public :: clean_gitm_batl
  public :: fix_cube_ghost      ! cubed sphere: ghost cells past panel edges
  public :: write_head_grid     ! GRID and BLOCKLIST sections of output headers
  public :: iblock_file_order   ! position of a block in a combined output file
  public :: write_grid_summary  ! one line: blocks, blocks per level and rank
  public :: sync_subsolar       ! subsolar point of the processors with blocks

  ! The lowest ranked processor that has a used block. It writes the output
  ! headers, and it provides the values that all blocks share to the
  ! processors without blocks. BATL gives the extra blocks to the last
  ! processors, so with fewer blocks than processors this is not 0.
  integer, public :: iProcFirst = 0

  ! Physical extent of the used blocks: longitude and latitude of the
  ! low (1) and high (2) faces (radians); the edge blocks of the domain
  ! extend to -huge/+huge. Every point belongs to one block (low face
  ! included, high face excluded); the faces of neighbors are bitwise equal
  ! at any refinement level. On the cubed sphere these are the faces in the
  ! generalized coordinates J and K (ModGitmGeometry) instead.
  real, allocatable, public :: LonFace_IB(:, :), LatFace_IB(:, :) ! (2, nBlocksMax)

  ! Latitude range of the domain (radians), set by init_gitm_batl
  real :: LatMin = 0.0, LatMax = 0.0

  ! Packed state for message passing (allocated on first use)
  integer :: nVarPass = 0
  real, allocatable :: State_VGB(:, :, :, :, :)

contains

  !============================================================================
  subroutine init_gitm_batl

    use UABATL_lib, only: init_mpi, init_batl, init_grid_batl, &
                          set_amr_criteria, nInitialAmrLevel, nNodeUsed, &
                          read_tree_file, nDim, nLevelMax
    use ModInputs, only: Is1D
    use ModInputs, only: DoRestart, restartInDir, UseTopography
    use ModGITM, only: iCommGITM, iProc, nProcs
    use ModInputs, only: nBlocksLon, nBlocksLat, IsFullSphere, &
                         LatStart, LatEnd
    use ModPlanet, only: RBody
    use ModInputs, only: AltMin, StretchingPercentage, NewStretchedGrid
    use ModInputs, only: UseHmeTides
    use ModConstants, only: pi
    use ModGitmGeometry, only: IsLonLatGrid, UseGenericOps, nRootPanel

    logical :: DoTouchNorth, DoTouchSouth, IsThere
    integer :: iLevel
    real :: CoordMin_D(3), CoordMax_D(3)
    logical :: IsPeriodic_D(3)
    integer :: nRoot_D(3)
    character(len=*), parameter :: NameSub = 'init_gitm_batl'
    !--------------------------------------------------------------------------

    if (.not. IsLonLatGrid) then
      ! Cubed sphere (#GRIDCUBE): what is written only for rows of constant
      ! latitude cannot run
      if (Is1D) call stop_gitm(NameSub//': #GRIDCUBE needs a 3D grid')
      if (nLons /= nLats) call stop_gitm(NameSub// &
        ': #GRIDCUBE needs square blocks, nLons = nLats (Config.pl -g)')
      if (.not. UseGenericOps) call stop_gitm(NameSub// &
        ': #GRIDCUBE needs #GEOMETRYOPS generic')
      if (StretchingPercentage > 0.0 .or. NewStretchedGrid) &
        call stop_gitm(NameSub//': #STRETCH cannot be used with #GRIDCUBE')
      if (UseHmeTides) call stop_gitm(NameSub// &
        ': the HME tides cannot be used with #GRIDCUBE')
    endif

    if (.not. IsLonLatGrid) then
      ! The panel angle Eta is the latitude-like coordinate of the blocks
      LatMin = -pi/4.0
      LatMax = pi/4.0
    elseif (Is1D) then
      ! One column: BATL is 1D along altitude (nJ = nK = 1) with one root
      ! block. set_block_coord puts the column at LatStart, LonStart; the
      ! BATL longitude and latitude ranges below are only placeholders.
      LatMin = -pi/2.0
      LatMax = pi/2.0
    elseif (IsFullSphere) then
      LatMin = -pi/2.0
      LatMax = pi/2.0
    else
      LatMin = LatStart
      LatMax = LatEnd
      DoTouchSouth = .false.
      DoTouchNorth = .false.
      if (LatMax >= pi/2) then
        LatMax = pi/2
        DoTouchNorth = .true.
      endif
      if (LatMin <= -pi/2) then
        LatMin = -pi/2
        DoTouchSouth = .true.
      endif
      ! BATL's rlonlat axis needs both poles in the domain
      if (DoTouchNorth .neqv. DoTouchSouth) call stop_gitm(NameSub// &
        ": a domain that touches only one pole is not supported")
      ! keep the (possibly clipped) range for the rest of GITM
      LatStart = LatMin
      LatEnd = LatMax
    endif

    if (nBlocksLon*nBlocksLat > nProcs*nBlocksMax) then
      if (iProc == 0) then
        write(*, *) "--> nBlocksLon, nBlocksLat : ", nBlocksLon, nBlocksLat
        write(*, *) "--> nProcs, nBlocksMax : ", nProcs, nBlocksMax
        write(*, *) "--> need nProcs*nBlocksMax >= ", nBlocksLon*nBlocksLat
        write(*, *) "--> use more processors or a larger #GRIDBLOCK"
      endif
      call stop_gitm("Error in trying to create grid: not enough blocks"// &
        " (nProcs*nBlocksMax < nBlocksLon*nBlocksLat): use more"// &
        " processors or a larger #GRIDBLOCK")
    endif

    call init_mpi(iCommGITM)

    ! BATL's radial coordinate only places the single altitude block;
    ! GITM computes its own altitude grid and metrics. In 1D (nDim = 1) only
    ! the first (altitude) element of each array is used.
    CoordMin_D = [RBody + AltMin, 0.0, LatMin]
    CoordMax_D = [RBody + AltMin + 5000.0, 2*pi, LatMax]
    IsPeriodic_D = [.false., .true., .false.]
    nRoot_D = [1, nBlocksLon, nBlocksLat]
    if (IsLonLatGrid) then
      call init_batl( &
        CoordMinIn_D=CoordMin_D(1:nDim), &
        CoordMaxIn_D=CoordMax_D(1:nDim), &
        MaxBlockIn=nBlocksMax, &
        TypeGeometryIn='rlonlat', &
        IsPeriodicIn_D=IsPeriodic_D(1:nDim), &
        nRootIn_D=nRoot_D(1:nDim), &
        UseDegreeIn=.false., &
        UseUniformAxisIn=.true.)
    else
      ! The 6 panels side by side along J (BATL's srcUABATL/cube patch):
      ! nRootPanel x nRootPanel root blocks per panel. The panel edges
      ! connect inside BATL, so no direction is periodic.
      CoordMax_D(2) = 3*pi
      IsPeriodic_D = .false.
      nRoot_D = [1, 6*nRootPanel, nRootPanel]
      call init_batl( &
        CoordMinIn_D=CoordMin_D, &
        CoordMaxIn_D=CoordMax_D, &
        MaxBlockIn=nBlocksMax, &
        TypeGeometryIn='cubedsphere6', &
        IsPeriodicIn_D=IsPeriodic_D, &
        nRootIn_D=nRoot_D, &
        UseDegreeIn=.false.)
    endif

    ! A restart continues on the grid that was saved with it (tree.rst,
    ! written by write_restart). Restart files without a tree (develop and
    ! unrefined runs) are read on the root grid.
    IsThere = .false.
    if (DoRestart) inquire(file=trim(restartInDir)//'/tree.rst', exist=IsThere)
    if (IsThere) then
      call read_tree_file(trim(restartInDir)//'/tree.rst')
      if (nNodeUsed > nProcs*nBlocksMax) then
        if (iProc == 0) write(*, *) NameSub, ': blocks in tree.rst =', &
          nNodeUsed, ' nProcs*nBlocksMax =', nProcs*nBlocksMax
        call stop_gitm(NameSub//': not enough blocks for the restart grid'// &
                       ' (use more processors or a larger #GRIDBLOCK)')
      endif
      call init_grid_batl
      if (iProc == 0) write(*, *) NameSub, ': grid read from tree.rst, ', &
        'blocks used =', nNodeUsed
    else
      ! Initial geometric refinement on the empty grid, one level per pass,
      ! as in BATSRUS (#GRIDLEVEL / #GRIDRESOLUTION / #AMRREGION areas and
      ! '#GRIDLEVEL n initial'). The state is initialized afterwards.
      ! Refined blocks have uniform latitude cells (set_block_coord), so a
      ! stretched grid (#STRETCH) cannot be refined consistently.
      if (nInitialAmrLevel > 0 .and. &
          (StretchingPercentage > 0.0 .or. NewStretchedGrid)) &
        call stop_gitm(NameSub//': #STRETCH cannot be used with grid refinement')

      do iLevel = 1, nInitialAmrLevel
        call set_amr_criteria(1, TypeAmrIn='geo')
        call init_grid_batl
      enddo
      if (iProc == 0 .and. nInitialAmrLevel > 0) &
        write(*, *) NameSub, ': initial refinement levels, blocks used =', &
        nInitialAmrLevel, nNodeUsed
    endif

    ! Any refined tree (initial refinement or a refined restart tree) has
    ! uniform latitude cells in its refined blocks: refuse #STRETCH.
    if (nLevelMax > 0 .and. (StretchingPercentage > 0.0 .or. NewStretchedGrid)) &
      call stop_gitm(NameSub//': #STRETCH cannot be used with a refined grid')

    ! BATL refines a block into halves: an odd block size cannot be refined
    if ((mod(nLons, 2) /= 0 .or. mod(nLats, 2) /= 0) .and. &
        nNodeUsed /= nBlocksLon*nBlocksLat) call stop_gitm(NameSub// &
        ': the grid is refined, but nLons or nLats is odd (Config.pl -g)')

    ! Processors can have no blocks (fewer blocks than processors), except
    ! with topography, which averages the surface altitude of the local blocks
    if (nNodeUsed < nProcs .and. UseTopography) then
      if (iProc == 0) write(*, *) NameSub, ': blocks used, nProcs =', &
        nNodeUsed, nProcs
      call stop_gitm(NameSub//': #TOPOGRAPHY needs a block on every '// &
                     'processor; use fewer processors')
    endif

    call sync_block_info

    call write_grid_summary('initial grid')

  end subroutine init_gitm_batl
  !============================================================================
  subroutine write_grid_summary(NameWhen, StringExtra)

    ! Processor 0 writes one line, tagged "GITM AMR:" so it can be found in
    ! the SWMF runlog: the number of blocks used, the blocks on each
    ! refinement level and the fewest and most blocks on a processor.
    ! StringExtra (gitm_amr: the largest criteria values) is appended.

    use UABATL_lib, only: iTree_IA, Status_, Used_, Level_, nNode, &
                          nNodeUsed, nLevelMax
    use ModSizeGitm, only: nBlocks, Unused_B
    use ModGITM, only: iCommGITM, iProc
    use ModMpi

    character(len=*), intent(in) :: NameWhen
    character(len=*), optional, intent(in) :: StringExtra

    integer :: iNode, iLevel, nBlockProc, nBlockMin, nBlockMax, iError
    integer :: nBlockLevel_I(0:nLevelMax)
    character(len=20) :: String
    character(len=500) :: StringLine
    !--------------------------------------------------------------------------
    ! Fewest and most blocks on a processor
    nBlockProc = count(.not. Unused_B(1:nBlocks))
    call MPI_REDUCE(nBlockProc, nBlockMin, 1, MPI_INTEGER, MPI_MIN, 0, &
                    iCommGITM, iError)
    call MPI_REDUCE(nBlockProc, nBlockMax, 1, MPI_INTEGER, MPI_MAX, 0, &
                    iCommGITM, iError)
    if (iProc /= 0) RETURN

    ! Blocks on each level (the tree is known on every processor)
    nBlockLevel_I = 0
    do iNode = 1, nNode
      if (iTree_IA(Status_, iNode) /= Used_) cycle
      iLevel = iTree_IA(Level_, iNode)
      if (iLevel >= 0 .and. iLevel <= nLevelMax) &
        nBlockLevel_I(iLevel) = nBlockLevel_I(iLevel) + 1
    enddo

    write(String, '(i7)') nNodeUsed
    StringLine = 'GITM AMR: '//trim(NameWhen)//': blocks='// &
      trim(adjustl(String))//' per level='
    do iLevel = 0, nLevelMax
      write(String, '(i7)') nBlockLevel_I(iLevel)
      StringLine = trim(StringLine)//' '//adjustl(String)
    enddo
    write(String, '(i7)') nBlockMin
    StringLine = trim(StringLine)//'; per proc min,max='//adjustl(String)
    write(String, '(i7)') nBlockMax
    StringLine = trim(StringLine)//','//adjustl(String)
    if (present(StringExtra)) StringLine = trim(StringLine)//'; '//StringExtra
    write(*, '(a)') trim(StringLine)

  end subroutine write_grid_summary
  !============================================================================
  subroutine sync_block_info

    ! Copy BATL's block usage to GITM (nBlocks, Unused_B) and set the
    ! coordinates of the used blocks. Call after every grid change.

    use UABATL_lib, only: nBlock, UnusedBatl_B => Unused_B
    use ModSizeGitm, only: nBlocks, Unused_B
    use ModGITM, only: iCommGITM, iProc, nProcs
    use ModMpi

    integer :: iBlock, iError
    !--------------------------------------------------------------------------
    nBlocks = nBlock
    Unused_B = .true.
    Unused_B(1:nBlock) = UnusedBatl_B(1:nBlock)

    if (.not. allocated(LonFace_IB)) &
      allocate(LonFace_IB(2, nBlocksMax), LatFace_IB(2, nBlocksMax))
    LonFace_IB = 0.0
    LatFace_IB = 0.0

    ! Lowest ranked processor with a used block (every processor calls this)
    iProcFirst = nProcs
    if (any(.not. Unused_B(1:nBlocks))) iProcFirst = iProc
    call MPI_ALLREDUCE(MPI_IN_PLACE, iProcFirst, 1, MPI_INTEGER, MPI_MIN, &
                       iCommGITM, iError)
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      call set_block_coord(iBlock, LatMin, LatMax)
      call set_block_faces(iBlock)
    enddo

  end subroutine sync_block_info
  !============================================================================
  subroutine sync_subsolar

    ! Give every processor the subsolar point of the processors with blocks.
    ! calc_physics(iBlock) updates SubsolarLatitude and SubsolarLongitude,
    ! so a processor without blocks keeps the value of the last step it had
    ! blocks (or of initialize). The collective users of the subsolar point
    ! (the dynamo's magnetic local times, the IE grid node positions) would
    ! then differ between processors, for example on a processor that gets
    ! blocks at an AMR step before its next calc_physics. All processors with
    ! blocks hold the same value, so they are not changed.

    use ModGITM, only: iCommGITM, SubsolarLatitude, SubsolarLongitude
    use ModMpi

    real :: Subsolar_I(2)
    integer :: iError
    !--------------------------------------------------------------------------
    Subsolar_I = [SubsolarLatitude, SubsolarLongitude]
    call MPI_BCAST(Subsolar_I, 2, MPI_REAL, iProcFirst, iCommGITM, iError)
    SubsolarLatitude = Subsolar_I(1)
    SubsolarLongitude = Subsolar_I(2)

  end subroutine sync_subsolar
  !============================================================================
  subroutine set_block_faces(iBlock)

    ! LonFace_IB and LatFace_IB of block iBlock from its integer tree
    ! position. k*Width/n gives bitwise the same face for (k, n) and
    ! (2k, 2n), so neighbors at different levels agree exactly.

    use UABATL_lib, only: iTree_IA, iNode_B, Level_, Coord2_, Coord3_
    use ModInputs, only: nBlocksLon, nBlocksLat, Is1D, LonStart, LonEnd, &
                         StretchingPercentage, NewStretchedGrid
    use ModConstants, only: pi
    use ModGitmGeometry, only: IsLonLatGrid

    integer, intent(in) :: iBlock

    integer :: iNode, iLon, iLat, nLonAll, nLatAll
    real :: Lout
    !--------------------------------------------------------------------------
    LonFace_IB(:, iBlock) = [-huge(1.0), huge(1.0)]
    LatFace_IB(:, iBlock) = [-huge(1.0), huge(1.0)]
    if (Is1D) RETURN

    iNode = iNode_B(iBlock)
    iLon = iTree_IA(Coord2_, iNode)
    iLat = iTree_IA(Coord3_, iNode)
    nLonAll = nBlocksLon*2**iTree_IA(Level_, iNode)
    nLatAll = nBlocksLat*2**iTree_IA(Level_, iNode)

    if (.not. IsLonLatGrid) then
      ! Cubed sphere: faces in the generalized coordinate J (6 panels of
      ! width pi/2). lonlat_to_coord keeps points strictly inside their
      ! panel, so a face on a panel edge is never ambiguous.
      if (iLon > 1) LonFace_IB(1, iBlock) = real(iLon - 1)*(3*pi)/real(nLonAll)
      if (iLon < nLonAll) LonFace_IB(2, iBlock) = real(iLon)*(3*pi)/real(nLonAll)
    elseif (LonStart /= LonEnd) then
      if (iLon > 1) LonFace_IB(1, iBlock) = &
        LonStart + real(iLon - 1)*(LonEnd - LonStart)/real(nLonAll)
      if (iLon < nLonAll) LonFace_IB(2, iBlock) = &
        LonStart + real(iLon)*(LonEnd - LonStart)/real(nLonAll)
    else
      if (iLon > 1) LonFace_IB(1, iBlock) = real(iLon - 1)*(2*pi)/real(nLonAll)
      if (iLon < nLonAll) LonFace_IB(2, iBlock) = real(iLon)*(2*pi)/real(nLonAll)
    endif

    if (StretchingPercentage > 0.0 .or. NewStretchedGrid) then
      ! Stretched root blocks (never refined, see init_gitm_batl)
      if (iLat > 1) then
        call stretch_grid(real(iLat - 1)/real(nLatAll), Lout)
        LatFace_IB(1, iBlock) = Lout*(LatMax - LatMin) + LatMin
      endif
      if (iLat < nLatAll) then
        call stretch_grid(real(iLat)/real(nLatAll), Lout)
        LatFace_IB(2, iBlock) = Lout*(LatMax - LatMin) + LatMin
      endif
    else
      if (iLat > 1) LatFace_IB(1, iBlock) = &
        LatMin + real(iLat - 1)*(LatMax - LatMin)/real(nLatAll)
      if (iLat < nLatAll) LatFace_IB(2, iBlock) = &
        LatMin + real(iLat)*(LatMax - LatMin)/real(nLatAll)
    endif

  end subroutine set_block_faces
  !============================================================================
  subroutine set_block_coord(iBlock, LatMin, LatMax)

    ! The generalized coordinates CoordJ_GB(-1:nLons+2, iBlock) (longitude)
    ! and CoordK_GB(-1:nLats+2, iBlock) (latitude) of the cell centers, ghost
    ! cells included, then the position of every cell (set_cell_coord).
    ! For root blocks this repeats the arithmetic of the old srcSphereAB grid
    ! (AB_SPH_get_xyztp) operation by operation, so an unrefined BATL grid
    ! has bit-identical coordinates.

    use UABATL_lib, only: iTree_IA, iNode_B, Level_, Coord2_, Coord3_
    use UABATL_tree, only: cube_node_panel
    use ModGitmGeometry, only: CoordJ_GB, CoordK_GB, set_cell_coord, &
                               IsLonLatGrid, iPanel_B, cube_coord_j
    use ModInputs, only: nBlocksLon, nBlocksLat, Is1D, LonStart, LonEnd, &
                         LatStart
    use ModConstants, only: pi

    integer, intent(in) :: iBlock
    real, intent(in) :: LatMin, LatMax

    ! same value as the private pi of srcSphereAB/AB_SPH_module.f90
    real, parameter :: PiAB = 3.141592653589793
    integer, parameter :: nGc = 2

    integer :: iNode, iLonRoot, iLatRoot, i, j, iCell, nCellLon, nCellLat
    real :: PhiBlkWidth, PhiCellWidth, PhiGcWidth
    real :: LatBlkWidth, LatCellWidth, LatGcWidth
    real :: ThetaRange, Lgp, Lout, Ph
    real :: LonRange, dLonFull, dLonPart
    integer :: iPoint_I(-1:nLons + 2)
    integer :: iPanel, jOffset, kOffset, nCellPanel
    real :: dAngle
    !--------------------------------------------------------------------------
    if (.not. IsLonLatGrid) then
      ! Cubed sphere: uniform panel angles; the ghost cells continue on the
      ! extended panel of the block
      call cube_node_panel(iNode_B(iBlock), iPanel, jOffset, kOffset, &
                           nCellPanel)
      iPanel_B(iBlock) = iPanel
      dAngle = (pi/2)/nCellPanel
      do j = 1 - nGc, nLons + nGc
        CoordJ_GB(j, iBlock) = &
          cube_coord_j(iPanel, -pi/4 + (jOffset + j - 0.5)*dAngle)
      enddo
      do i = 1 - nGc, nLats + nGc
        CoordK_GB(i, iBlock) = -pi/4 + (kOffset + i - 0.5)*dAngle
      enddo
      call set_cell_coord(iBlock)
      RETURN
    endif

    if (Is1D) then
      ! The column, with virtual ghost cells 1 and 2 degrees away
      CoordK_GB(:, iBlock) = LatStart
      CoordJ_GB(:, iBlock) = LonStart
      CoordK_GB(0, iBlock) = CoordK_GB(1, iBlock) - 1.0*pi/180.0
      CoordK_GB(-1, iBlock) = CoordK_GB(0, iBlock) - 1.0*pi/180.0
      CoordK_GB(2, iBlock) = CoordK_GB(1, iBlock) + 1.0*pi/180.0
      CoordK_GB(3, iBlock) = CoordK_GB(2, iBlock) + 1.0*pi/180.0

      CoordJ_GB(0, iBlock) = CoordJ_GB(1, iBlock) - 1.0*pi/180.0
      CoordJ_GB(-1, iBlock) = CoordJ_GB(0, iBlock) - 1.0*pi/180.0
      CoordJ_GB(2, iBlock) = CoordJ_GB(1, iBlock) + 1.0*pi/180.0
      CoordJ_GB(3, iBlock) = CoordJ_GB(2, iBlock) + 1.0*pi/180.0
      call set_cell_coord(iBlock)
      RETURN
    endif

    iNode = iNode_B(iBlock)

    if (iTree_IA(Level_, iNode) == 0) then

      iLonRoot = iTree_IA(Coord2_, iNode)
      iLatRoot = iTree_IA(Coord3_, iNode)

      PhiBlkWidth = 2*PiAB/nBlocksLon
      PhiCellWidth = PhiBlkWidth/nLons
      PhiGcWidth = nGc*PhiCellWidth
      LatBlkWidth = 1.0/nBlocksLat
      LatCellWidth = LatBlkWidth/nLats
      LatGcWidth = nGc*LatCellWidth
      ThetaRange = LatMax - LatMin

      Lgp = real(iLatRoot - 1)*LatBlkWidth + 0.5*LatCellWidth - LatGcWidth
      do i = 1 - nGc, nLats + nGc
        call stretch_grid(Lgp, Lout)
        CoordK_GB(i, iBlock) = (Lout*ThetaRange) + LatMin
        Lgp = Lgp + LatCellWidth
      enddo

      Ph = real(iLonRoot - 1)*PhiBlkWidth + 0.5*PhiCellWidth - PhiGcWidth
      do j = 1 - nGc, nLons + nGc
        CoordJ_GB(j, iBlock) = Ph
        Ph = Ph + PhiCellWidth
      enddo

    else

      ! Refined blocks: uniform cells (no stretching). The position comes
      ! from the global integer cell index at the block's level, so the same
      ! cell gets the same bits whatever root grid and refinement produced
      ! it (e.g. 4x4 roots vs 2x2 roots refined once).
      nCellLon = nBlocksLon*nLons*2**iTree_IA(Level_, iNode)
      nCellLat = nBlocksLat*nLats*2**iTree_IA(Level_, iNode)
      PhiCellWidth = 2*PiAB/nCellLon
      LatCellWidth = (LatMax - LatMin)/nCellLat
      do j = 1 - nGc, nLons + nGc
        iCell = (iTree_IA(Coord2_, iNode) - 1)*nLons + j
        CoordJ_GB(j, iBlock) = (iCell - 0.5)*PhiCellWidth
      enddo
      do i = 1 - nGc, nLats + nGc
        iCell = (iTree_IA(Coord3_, iNode) - 1)*nLats + i
        CoordK_GB(i, iBlock) = LatMin + (iCell - 0.5)*LatCellWidth
      enddo

    endif

    if (LonStart /= LonEnd) then
      ! Only the part LonStart:LonEnd of the circle: map the cells of the
      ! full circle onto it (also for the blocks that AMR creates)
      LonRange = LonEnd - LonStart
      dLonFull = CoordJ_GB(2, iBlock) - CoordJ_GB(1, iBlock)
      dLonPart = dLonFull/(2*pi)*LonRange
      iPoint_I = int((CoordJ_GB(:, iBlock) + 3*dLonFull/2)/dLonFull + 0.5) - 1
      CoordJ_GB(:, iBlock) = LonStart + iPoint_I*dLonPart + dLonPart/2.0
    endif

    call set_cell_coord(iBlock)

  end subroutine set_block_coord
  !============================================================================
  integer function iblock_global(iBlock)

    ! Global block number used in output and restart file names.
    ! For the root blocks this equals the old srcSphereAB numbering
    ! (longitude index fastest, 1-based).

    use UABATL_lib, only: iNode_B

    integer, intent(in) :: iBlock
    !--------------------------------------------------------------------------
    iblock_global = iNode_B(iBlock)

  end function iblock_global
  !============================================================================
  subroutine gitm_message_pass

    ! Fill the horizontal ghost cells of the state variables that the old
    ! srcSphereAB exchange passed (altitudes 1:nAlts only), using BATL.
    ! Pole vector flips and sanity checks stay in exchange_messages_sphere.

    use UABATL_lib, only: message_pass_cell, MaxBlock, &
                          MinI, MaxI, MinJ, MaxJ, MinK, MaxK
    use ModSizeGitm, only: nBlocks, Unused_B
    use ModPlanet, only: nSpecies, nIons
    use ModInputs, only: UseIonAdvection, iDebugLevel
    use ModPlanet, only: NonMagnetic
    use ModGITM, only: iCommGITM, iProc
    use ModMpi

    integer :: iBlock, nVar, iVar, j, k, nFix, iError
    logical :: IsFixNeeded

    ! Positive variables (densities, temperatures) of the packed state
    logical, allocatable, save :: IsPositive_V(:)

    ! The state passed with first order prolongation (only if needed)
    real, allocatable :: State1_VGB(:, :, :, :, :)
    !--------------------------------------------------------------------------
    nVar = 1 + 3 + 2*nSpecies + 3
    if (UseIonAdvection) nVar = nVar + nIons + 3

    if (nVar /= nVarPass) then
      if (allocated(State_VGB)) deallocate(State_VGB)
      allocate(State_VGB(nVar, MinI:MaxI, MinJ:MaxJ, MinK:MaxK, MaxBlock))
      State_VGB = 0.0
      nVarPass = nVar

      ! Same order as in pack_block: Rho, Velocity(3),
      ! VerticalVelocity(nSpecies), NDensityS(nSpecies), T, Ti, Te,
      ! then with ion advection IDensityS(nIons) and the ion velocity(3)
      if (allocated(IsPositive_V)) deallocate(IsPositive_V)
      allocate(IsPositive_V(nVar))
      IsPositive_V = .false.
      IsPositive_V(1) = .true.
      IsPositive_V(5 + nSpecies:7 + 2*nSpecies) = .true.
      if (UseIonAdvection) &
        IsPositive_V(8 + 2*nSpecies:7 + 2*nSpecies + nIons) = .true.
    endif

    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      call pack_block(iBlock)
    enddo

    ! Second order (linear) prolongation at resolution changes. It is
    ! unlimited in BATL, so a density or temperature in a fine ghost cell
    ! next to a sharp gradient can come out negative (or zero for a
    ! temperature). Such cells take the first order (coarse cell) value,
    ! which is positive. Only the ghost cells of altitudes 1:nAlts are used.
    call message_pass_cell(nVarPass, State_VGB, nProlongOrderIn=2)

    IsFixNeeded = .false.
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      if (is_bad_block(State_VGB(:, :, :, :, iBlock))) IsFixNeeded = .true.
    enddo
    ! Every processor must take part in the extra message pass
    call MPI_ALLREDUCE(MPI_IN_PLACE, IsFixNeeded, 1, MPI_LOGICAL, MPI_LOR, &
                       iCommGITM, iError)

    if (IsFixNeeded) then
      ! The physical cells are unchanged by the message pass, so a copy can
      ! be passed again with first order prolongation
      allocate(State1_VGB, source=State_VGB)
      call message_pass_cell(nVarPass, State1_VGB, nProlongOrderIn=1)
      nFix = 0
      do iBlock = 1, nBlocks
        if (Unused_B(iBlock)) cycle
        do k = MinK, MaxK; do j = MinJ, MaxJ
          if (j >= 1 .and. j <= nLons .and. k >= 1 .and. k <= nLats) cycle
          do iVar = 1, nVarPass
            if (.not. IsPositive_V(iVar)) cycle
            nFix = nFix + count(State_VGB(iVar, 1:nAlts, j, k, iBlock) <= 0.0)
            where (State_VGB(iVar, 1:nAlts, j, k, iBlock) <= 0.0)
              State_VGB(iVar, 1:nAlts, j, k, iBlock) = &
                State1_VGB(iVar, 1:nAlts, j, k, iBlock)
            end where
          enddo
        enddo; enddo
      enddo
      deallocate(State1_VGB)
      if (iDebugLevel > 1) write(*, *) 'gitm_message_pass: iProc =', iProc, &
        ' first order ghost cells (second order was not positive):', nFix
    endif

    call fix_cube_ghost(nVarPass, State_VGB)

    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      call unpack_block(iBlock)
    enddo

  contains
    !==========================================================================
    logical function is_bad_block(State_VG)

      ! True if a positive variable is not positive in a horizontal ghost
      ! cell of altitudes 1:nAlts

      real, intent(in) :: State_VG(nVarPass, MinI:MaxI, MinJ:MaxJ, MinK:MaxK)

      integer :: iVar, j, k
      !------------------------------------------------------------------------
      is_bad_block = .false.
      do k = MinK, MaxK; do j = MinJ, MaxJ
        if (j >= 1 .and. j <= nLons .and. k >= 1 .and. k <= nLats) cycle
        do iVar = 1, nVarPass
          if (.not. IsPositive_V(iVar)) cycle
          if (any(State_VG(iVar, 1:nAlts, j, k) <= 0.0)) then
            is_bad_block = .true.
            RETURN
          endif
        enddo
      enddo; enddo

    end function is_bad_block
    !==========================================================================
    subroutine pack_block(iBlock)

      use ModGITM, only: Rho, Velocity, VerticalVelocity, NDensityS, &
                         Temperature, ITemperature, eTemperature, &
                         IDensityS, IVelocity, IVelocityPar

      integer, intent(in) :: iBlock
      integer :: i, j, k, iVar, iSpecies
      !------------------------------------------------------------------------
      do k = MinK, MaxK; do j = MinJ, MaxJ; do i = MinI, MaxI
        iVar = 1
        State_VGB(iVar, i, j, k, iBlock) = Rho(i, j, k, iBlock)
        State_VGB(iVar + 1:iVar + 3, i, j, k, iBlock) = &
          Velocity(i, j, k, 1:3, iBlock)
        iVar = iVar + 3
        do iSpecies = 1, nSpecies
          State_VGB(iVar + iSpecies, i, j, k, iBlock) = &
            VerticalVelocity(i, j, k, iSpecies, iBlock)
        enddo
        iVar = iVar + nSpecies
        do iSpecies = 1, nSpecies
          State_VGB(iVar + iSpecies, i, j, k, iBlock) = &
            NDensityS(i, j, k, iSpecies, iBlock)
        enddo
        iVar = iVar + nSpecies
        State_VGB(iVar + 1, i, j, k, iBlock) = Temperature(i, j, k, iBlock)
        State_VGB(iVar + 2, i, j, k, iBlock) = ITemperature(i, j, k, iBlock)
        State_VGB(iVar + 3, i, j, k, iBlock) = eTemperature(i, j, k, iBlock)
        iVar = iVar + 3
        if (UseIonAdvection) then
          do iSpecies = 1, nIons
            State_VGB(iVar + iSpecies, i, j, k, iBlock) = &
              IDensityS(i, j, k, iSpecies, iBlock)
          enddo
          iVar = iVar + nIons
          if (NonMagnetic) then
            State_VGB(iVar + 1:iVar + 3, i, j, k, iBlock) = &
              IVelocity(i, j, k, 1:3, iBlock)
          else
            State_VGB(iVar + 1:iVar + 3, i, j, k, iBlock) = &
              IVelocityPar(i, j, k, 1:3, iBlock)
          endif
        endif
      enddo; enddo; enddo

    end subroutine pack_block
    !==========================================================================
    subroutine unpack_block(iBlock)

      ! Copy back the horizontal ghost cells (and the corners) for
      ! altitudes 1:nAlts, as the srcSphereAB exchange did.

      use ModGITM, only: Rho, Velocity, VerticalVelocity, NDensityS, &
                         Temperature, ITemperature, eTemperature, &
                         IDensityS, IVelocity, IVelocityPar

      integer, intent(in) :: iBlock
      integer :: i, j, k, iVar, iSpecies
      !------------------------------------------------------------------------
      do k = MinK, MaxK; do j = MinJ, MaxJ
        ! physical cells are unchanged by the message pass
        if (j >= 1 .and. j <= nLons .and. k >= 1 .and. k <= nLats) cycle
        do i = 1, nAlts
          iVar = 1
          Rho(i, j, k, iBlock) = State_VGB(iVar, i, j, k, iBlock)
          Velocity(i, j, k, 1:3, iBlock) = &
            State_VGB(iVar + 1:iVar + 3, i, j, k, iBlock)
          iVar = iVar + 3
          do iSpecies = 1, nSpecies
            VerticalVelocity(i, j, k, iSpecies, iBlock) = &
              State_VGB(iVar + iSpecies, i, j, k, iBlock)
          enddo
          iVar = iVar + nSpecies
          do iSpecies = 1, nSpecies
            NDensityS(i, j, k, iSpecies, iBlock) = &
              State_VGB(iVar + iSpecies, i, j, k, iBlock)
          enddo
          iVar = iVar + nSpecies
          Temperature(i, j, k, iBlock) = State_VGB(iVar + 1, i, j, k, iBlock)
          ITemperature(i, j, k, iBlock) = State_VGB(iVar + 2, i, j, k, iBlock)
          eTemperature(i, j, k, iBlock) = State_VGB(iVar + 3, i, j, k, iBlock)
          iVar = iVar + 3
          if (UseIonAdvection) then
            do iSpecies = 1, nIons
              IDensityS(i, j, k, iSpecies, iBlock) = &
                State_VGB(iVar + iSpecies, i, j, k, iBlock)
            enddo
            iVar = iVar + nIons
            if (NonMagnetic) then
              IVelocity(i, j, k, 1:3, iBlock) = &
                State_VGB(iVar + 1:iVar + 3, i, j, k, iBlock)
            else
              IVelocityPar(i, j, k, 1:3, iBlock) = &
                State_VGB(iVar + 1:iVar + 3, i, j, k, iBlock)
            endif
          endif
        enddo
      enddo; enddo

    end subroutine unpack_block
    !==========================================================================
  end subroutine gitm_message_pass
  !============================================================================
  subroutine fix_cube_ghost(nVar, State_VGB)

    ! Cubed sphere: complete the ghost cells past the panel edges after a
    ! BATL message pass (nothing to do on rlonlat).
    !
    ! BATL copies into the ghost cells past a panel edge the cells of the
    ! neighbor panel with the same integer position (srcUABATL/cube). The
    ! ghost cells are on the extended panel of the block. The equiangular
    ! grid lines of the two panels that are parallel to the edge coincide,
    ! so a ghost cell at depth o lies on the neighbor's cell line at depth o,
    ! but along the edge it is closer to the middle of the edge: with Normal
    ! the panel angle across the edge (|Normal| > pi/4) and Along the angle
    ! along it, the neighbor panel sees the point at the angle
    !   atan(tan(Along)/|tan(Normal)|)
    ! along the edge (in the block's orientation). The values are
    ! interpolated linearly along the ghost row to that angle. The vector
    ! components are east, north, up, the same on both panels.
    !
    ! The values of a ghost row past the end of the block along the edge
    ! come from the diagonal neighbor. They are not used where there is none
    ! (a cube corner, 3 panels meet) or where BATL skipped it (a diagonal
    ! neighbor on the other panel at another level): there the interpolation
    ! is limited to the values available. The ghost cells past a cube corner
    ! are the mean of the two ghost cells next to them along the edges.

    use UABATL_lib, only: MinI, MaxI, MinJ, MaxJ, MinK, MaxK, MaxBlock, &
                          iNode_B, DiLevelNei_IIIB
    use UABATL_tree, only: cube_node_panel
    use ModSizeGitm, only: nBlocks, Unused_B
    use ModGitmGeometry, only: IsLonLatGrid, CoordJ_GB, CoordK_GB, &
                               iPanel_B, cube_xi

    integer, intent(in) :: nVar
    real, intent(inout) :: State_VGB(nVar, MinI:MaxI, MinJ:MaxJ, MinK:MaxK, &
                                     MaxBlock)

    integer :: iBlock, iPanel, jOffset, kOffset, nCellPanel
    integer :: iSide, iDepth, iDepthK, iDir, j, k, jIn, kIn, iLo, iHi, iLeft
    integer :: iCorner
    logical :: IsEdge_S(4)
    real :: TanNormal, Along, dAlong, x, Weight
    real :: Row_VII(nVar, MinI:MaxI, -1:max(nLons, nLats) + 2)
    !--------------------------------------------------------------------------
    if (IsLonLatGrid) RETURN

    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      call cube_node_panel(iNode_B(iBlock), iPanel, jOffset, kOffset, &
                           nCellPanel)
      ! The sides of the block on a panel edge: -J, +J, -K, +K
      IsEdge_S = [jOffset == 0, jOffset + nLons == nCellPanel, &
                  kOffset == 0, kOffset + nLats == nCellPanel]

      do iSide = 1, 4
        if (.not. IsEdge_S(iSide)) cycle
        iDir = (iSide + 1)/2 ! 1: the edge is across J, 2: across K
        do iDepth = 1, 2
          if (iDir == 1) then
            ! Ghost column j, along K
            j = merge(1 - iDepth, nLons + iDepth, iSide == 1)
            TanNormal = abs(tan(cube_xi(iPanel, CoordJ_GB(j, iBlock))))
            dAlong = CoordK_GB(2, iBlock) - CoordK_GB(1, iBlock)
            ! Usable range of the copied values along the edge
            iLo = MinK
            iHi = MaxK
            if (IsEdge_S(3) .or. &
                DiLevelNei_IIIB(0, 2*iSide - 3, -1, iBlock) /= 0) iLo = 1
            if (IsEdge_S(4) .or. &
                DiLevelNei_IIIB(0, 2*iSide - 3, 1, iBlock) /= 0) iHi = nLats
            Row_VII(:, :, MinK:MaxK) = State_VGB(:, :, j, MinK:MaxK, iBlock)
            do k = MinK, MaxK
              ! Past a cube corner: done below
              if (k < 1 .and. IsEdge_S(3)) cycle
              if (k > nLats .and. IsEdge_S(4)) cycle
              Along = CoordK_GB(k, iBlock)
              x = k + (atan(tan(Along)/TanNormal) - Along)/dAlong
              x = max(real(iLo), min(real(iHi), x))
              iLeft = min(floor(x), iHi - 1)
              Weight = x - iLeft
              State_VGB(:, :, j, k, iBlock) = &
                (1 - Weight)*Row_VII(:, :, iLeft) + Weight*Row_VII(:, :, iLeft + 1)
            enddo
          else
            ! Ghost row k, along J
            k = merge(1 - iDepth, nLats + iDepth, iSide == 3)
            TanNormal = abs(tan(CoordK_GB(k, iBlock)))
            dAlong = CoordJ_GB(2, iBlock) - CoordJ_GB(1, iBlock)
            iLo = MinJ
            iHi = MaxJ
            if (IsEdge_S(1) .or. &
                DiLevelNei_IIIB(0, -1, 2*iSide - 7, iBlock) /= 0) iLo = 1
            if (IsEdge_S(2) .or. &
                DiLevelNei_IIIB(0, 1, 2*iSide - 7, iBlock) /= 0) iHi = nLons
            Row_VII(:, :, MinJ:MaxJ) = State_VGB(:, :, MinJ:MaxJ, k, iBlock)
            do j = MinJ, MaxJ
              if (j < 1 .and. IsEdge_S(1)) cycle
              if (j > nLons .and. IsEdge_S(2)) cycle
              Along = cube_xi(iPanel, CoordJ_GB(j, iBlock))
              x = j + (atan(tan(Along)/TanNormal) - Along)/dAlong
              x = max(real(iLo), min(real(iHi), x))
              iLeft = min(floor(x), iHi - 1)
              Weight = x - iLeft
              State_VGB(:, :, j, k, iBlock) = &
                (1 - Weight)*Row_VII(:, :, iLeft) + Weight*Row_VII(:, :, iLeft + 1)
            enddo
          endif
        enddo
      enddo

      ! Cube corners: the mean of the edge ghost cells next to them
      do iSide = 1, 2
        if (.not. IsEdge_S(iSide)) cycle
        jIn = merge(1, nLons, iSide == 1)
        do iCorner = 1, 2
          ! The low (1) and high (nLats) end of the edge along K
          kIn = merge(1, nLats, iCorner == 1)
          if (.not. IsEdge_S(2 + iCorner)) cycle
          do iDepth = 1, 2
            j = merge(1 - iDepth, nLons + iDepth, iSide == 1)
            do iDepthK = 1, 2
              k = merge(1 - iDepthK, nLats + iDepthK, kIn == 1)
              State_VGB(:, :, j, k, iBlock) = 0.5* &
                (State_VGB(:, :, j, kIn, iBlock) + State_VGB(:, :, jIn, k, iBlock))
            enddo
          enddo
        enddo
      enddo
    enddo

  end subroutine fix_cube_ghost
  !============================================================================
  subroutine sum_all_blocks(nVar, Value_VB, Sum_V)

    ! Sum per-block values over all used blocks of all processors in Morton
    ! order, so the result does not depend on how the blocks are distributed
    ! over the processors. Collective: every processor must call it (also
    ! with no used block), and every processor gets the same Sum_V.
    ! The MPI_SUM adds exactly one nonzero contribution per entry, so it is
    ! exact; the only rounding is the ordered sum below.

    use UABATL_lib, only: iNode_B, iMortonNode_A, nNodeUsed
    use ModSizeGitm, only: nBlocks, Unused_B
    use ModGITM, only: iCommGITM
    use ModMpi

    integer, intent(in) :: nVar
    real, intent(in) :: Value_VB(nVar, nBlocksMax)
    real, intent(out) :: Sum_V(nVar)

    real, allocatable :: Value_VI(:, :)
    integer :: iBlock, iMorton, iError
    !--------------------------------------------------------------------------
    Sum_V = 0.0
    allocate(Value_VI(nVar, nNodeUsed))
    Value_VI = 0.0
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      Value_VI(:, iMortonNode_A(iNode_B(iBlock))) = Value_VB(:, iBlock)
    enddo
    call MPI_ALLREDUCE(MPI_IN_PLACE, Value_VI, nVar*nNodeUsed, MPI_REAL, &
                       MPI_SUM, iCommGITM, iError)
    do iMorton = 1, nNodeUsed
      Sum_V = Sum_V + Value_VI(:, iMorton)
    enddo
    deallocate(Value_VI)

  end subroutine sum_all_blocks
  !============================================================================
  integer function iblock_file_order(iBlock)

    ! Position of block iBlock in the files that hold all blocks (mpiio):
    ! the Morton index of its node, 1 ... nNodeUsed. Without refinement this
    ! equals iblock_global (the root nodes are in Morton order).

    use UABATL_lib, only: iNode_B, iMortonNode_A

    integer, intent(in) :: iBlock
    !--------------------------------------------------------------------------
    iblock_file_order = iMortonNode_A(iNode_B(iBlock))

  end function iblock_file_order
  !============================================================================
  subroutine write_head_grid(iUnit)

    ! The GRID and BLOCKLIST sections of an output header: the geometry,
    ! the root block counts, the refinement and, for every used block in
    ! the order of the combined (mpiio) file, its global block number (the
    ! bNNNN of the legacy file name), level and position. Block (iLon, iLat)
    ! at level L covers cells (iLon-1)*nLons+1 ... iLon*nLons (and the same
    ! for latitude) of the grid that is 2**L times finer than the root grid
    ! (nRootLon*nLons x nRootLat*nLats cells). On the cubed sphere the
    ! longitude direction runs over the 6 panels, nRootLon/6 blocks each.

    use UABATL_lib, only: iTree_IA, iNodeMorton_I, nNodeUsed, nRoot_D, &
                          Level_, Coord2_, Coord3_
    use ModGitmGeometry, only: IsLonLatGrid

    integer, intent(in) :: iUnit

    integer :: iMorton, iNode
    !--------------------------------------------------------------------------
    write(iUnit, *) "GRID"
    if (IsLonLatGrid) then
      write(iUnit, "(A,A)") "rlonlat", " TypeGeometry"
    else
      write(iUnit, "(A,A)") "cubedsphere6", " TypeGeometry"
    endif
    write(iUnit, "(I7,A)") nRoot_D(2), " nRootLon"
    write(iUnit, "(I7,A)") nRoot_D(3), " nRootLat"
    write(iUnit, "(I7,A)") maxval(iTree_IA(Level_, iNodeMorton_I(1:nNodeUsed))), &
      " nLevel"
    write(iUnit, "(I7,A)") nNodeUsed, " nBlocksUsed"
    write(iUnit, *) ""

    write(iUnit, *) "BLOCKLIST"
    write(iUnit, *) "iFile iBlockGlobal iLevel iLon iLat"
    do iMorton = 1, nNodeUsed
      iNode = iNodeMorton_I(iMorton)
      write(iUnit, "(5I8)") iMorton, iNode, iTree_IA(Level_, iNode), &
        iTree_IA(Coord2_, iNode), iTree_IA(Coord3_, iNode)
    enddo
    write(iUnit, *) ""

  end subroutine write_head_grid
  !============================================================================
  subroutine set_block_file_name(iBlockGlobal, NameBlock)

    ! Block files (restart, output) are named by the global block number:
    ! b0001 ... b9999, then b010000 ...

    integer, intent(in) :: iBlockGlobal
    character(len=*), intent(out) :: NameBlock
    !--------------------------------------------------------------------------
    if (iBlockGlobal <= 9999) then
      write(NameBlock, '(a1,i4.4)') "b", iBlockGlobal
    else
      write(NameBlock, '(a1,i6.6)') "b", iBlockGlobal
    endif

  end subroutine set_block_file_name
  !============================================================================
  subroutine write_restart_tree(NameDir)

    ! Save BATL's tree in NameDir/tree.rst. All processors must call it.
    ! write_tree_file compacts the tree, which can renumber the nodes, so
    ! call it before writing the block files.

    use UABATL_lib, only: write_tree_file

    character(len=*), intent(in) :: NameDir
    !--------------------------------------------------------------------------
    call write_tree_file(trim(NameDir)//'/tree.rst')

  end subroutine write_restart_tree
  !============================================================================
  subroutine clean_gitm_batl

    use UABATL_lib, only: clean_batl

    if (allocated(State_VGB)) deallocate(State_VGB)
    nVarPass = 0
    call clean_batl

  end subroutine clean_gitm_batl
  !============================================================================
end module ModGitmBatl
