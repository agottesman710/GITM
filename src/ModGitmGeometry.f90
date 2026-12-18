! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModGitmGeometry

  ! The horizontal geometry of the blocks, per cell.
  !
  ! The two horizontal index directions of a block are called J (the
  ! second array index, iLon) and K (the third, iLat). On the BATL
  ! 'rlonlat' grid J is east and K is north; on a cubed sphere panel they
  ! are the two panel coordinates. Only this module and the horizontal
  ! operators know how the directions relate to longitude and latitude.
  ! Everything else uses:
  !   * the geographic position of each cell (Longitude_GB, Latitude_GB),
  !   * the physical lengths along each direction (CellLength_GDB,
  !     FaceDist_GDB),
  !   * CellVolume (ModGITM).
  ! Vectors stay in the local east, north, up basis everywhere.
  !
  ! rlonlat: beyond a pole the ghost cells sit at virtual latitudes past
  ! +-90 degrees (where BATL puts their data); the consumers that need a
  ! true position fold them.

  use ModSizeGitm, only: nAlts, nLons, nLats, nBlocksMax

  implicit none

  private ! except

  public :: init_mod_geometry, clean_mod_geometry
  public :: set_cell_coord, set_block_geometry, lonlat_to_coord
  public :: is_domain_edge, has_pole
  public :: cube_coord_j, cube_xi

  ! The horizontal index directions
  integer, parameter, public :: iDirJ_ = 1, iDirK_ = 2

  ! The four sides of a block: lower and upper end along J and K
  integer, parameter, public :: iMinJ_ = 1, iMaxJ_ = 2, iMinK_ = 3, iMaxK_ = 4

  ! True on the BATL 'rlonlat' grid: J is east, K is north, and the grid
  ! lines are the meridians and parallels. A grid without that property
  ! (the cubed sphere) sets it to .false.; code that still assumes rows of
  ! constant latitude (HME tides, the SAMI3 coupling, the electron
  ! temperature's perpendicular conduction) has to refuse to run then.
  logical, public :: IsLonLatGrid = .true.

  ! Cubed sphere (#GRIDCUBE, BATL geometry 'cubedsphere6'): the number of
  ! root blocks along a panel side (0 on rlonlat) and the panel of every
  ! block. Panel iPanel covers CoordJ in [(iPanel-1)*pi/2, iPanel*pi/2]:
  ! CoordJ = cube_coord_j(iPanel, Xi) with the equiangular panel angle Xi,
  ! and CoordK = Eta, both in [-pi/4, pi/4] on the panel. Ghost cells past
  ! a panel edge are on the extended panel (|Xi| or |Eta| > pi/4).
  integer, public :: nRootPanel = 0
  integer, allocatable, public :: iPanel_B(:)

  ! The horizontal operators (ModGitmHorizOps): .false. = GITM's original
  ! lon-lat formulas (with their pole limits, bit-identical to before),
  ! .true. = the general formulas written only in terms of the arrays below
  ! (what a cubed sphere runs). #GEOMETRYOPS selects it.
  logical, public :: UseGenericOps = .false.

  ! Generalized coordinates of the cell centers along J and K, ghost
  ! cells included: (-1:nLons+2, nBlocksMax) and (-1:nLats+2, nBlocksMax).
  ! rlonlat: longitude and (virtual) latitude in radians.
  real, allocatable, public :: CoordJ_GB(:, :), CoordK_GB(:, :)

  ! Geographic position of every cell center and its latitude functions:
  ! (-1:nLons+2, -1:nLats+2, nBlocksMax). TanLatitude_GB is limited to 100.
  real, allocatable, public :: Longitude_GB(:, :, :), Latitude_GB(:, :, :)
  real, allocatable, public :: SinLatitude_GB(:, :, :), CosLatitude_GB(:, :, :)
  real, allocatable, public :: TanLatitude_GB(:, :, :)

  ! Physical lengths along direction iDir:
  ! (-1:nAlts+2, -1:nLons+2, -1:nLats+2, iDirJ_:iDirK_, nBlocksMax).
  ! CellLength_GDB is the size of the cell (half the distance between its
  ! two neighbors), FaceDist_GDB the distance between the cell and its
  ! lower neighbor along iDir (face i is between cells i-1 and i).
  real, allocatable, public :: CellLength_GDB(:, :, :, :, :)
  real, allocatable, public :: InvCellLength_GDB(:, :, :, :, :)
  real, allocatable, public :: FaceDist_GDB(:, :, :, :, :)
  real, allocatable, public :: InvFaceDist_GDB(:, :, :, :, :)

  ! Per cell (iDir, -1:nLons+2, -1:nLats+2, nBlocksMax): the length on the
  ! unit sphere per unit generalized coordinate along the grid line of
  ! direction iDir (always positive). rlonlat: |cos(latitude)| along J, 1
  ! along K. Physical derivative along a grid line:
  ! dA/ds = dA/dq / (r*AngularScale).
  real, allocatable, public :: AngularScale_DGB(:, :, :, :)

  ! The same metric on the faces, of the grid line along the face:
  ! FaceScaleJ_GB(j, k, iBlock) is AngularScale along K on the face between
  ! cells j-1 and j (j = 0:nLons+2, k = -1:nLats+2), FaceScaleK_GB(j, k,
  ! iBlock) AngularScale along J on the face between cells k-1 and k
  ! (j = -1:nLons+2, k = 0:nLats+2). Face lengths come from these, not from
  ! averages of the cells: at a pole the face length is 0 (rlonlat).
  real, allocatable, public :: FaceScaleJ_GB(:, :, :), FaceScaleK_GB(:, :, :)

  ! Per cell (iEN, iDir, -1:nLons+2, -1:nLats+2, nBlocksMax), iEN = iEast_,
  ! iNorth_:
  ! DirToEN_DDGB maps the physical derivatives along the grid lines of J
  ! and K to the east and north gradient: grad_EN = DirToEN . (dA/ds_J,
  ! dA/ds_K). It is the inverse transpose of the matrix of the unit tangents
  ! of the grid lines. FaceNormal_DDGB is the unit normal of the faces of
  ! direction iDir (normal speed V . n). rlonlat: both are the identity.
  real, allocatable, public :: DirToEN_DDGB(:, :, :, :, :)
  real, allocatable, public :: FaceNormal_DDGB(:, :, :, :, :)

  ! Weights of the 3 point derivative with respect to the generalized
  ! coordinate (a nonuniform grid is allowed):
  ! dA/dq(j) = sum_m GradCoefJ_IGB(m, j, iBlock)*A(j+m), m = -1, 0, 1,
  ! for j = 0:nLons+1, and the same along K.
  real, allocatable, public :: GradCoefJ_IGB(:, :, :), GradCoefK_IGB(:, :, :)

contains
  !============================================================================
  subroutine init_mod_geometry

    if (allocated(CoordJ_GB)) RETURN

    allocate(CoordJ_GB(-1:nLons + 2, nBlocksMax))
    allocate(iPanel_B(nBlocksMax))
    iPanel_B = 0
    allocate(CoordK_GB(-1:nLats + 2, nBlocksMax))
    CoordJ_GB = 0.0
    CoordK_GB = 0.0

    allocate(Longitude_GB(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(Latitude_GB(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(SinLatitude_GB(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(CosLatitude_GB(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(TanLatitude_GB(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    Longitude_GB = 0.0
    Latitude_GB = 0.0
    SinLatitude_GB = 0.0
    CosLatitude_GB = 0.0
    TanLatitude_GB = 0.0

    allocate(CellLength_GDB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 2, &
                            nBlocksMax))
    allocate(InvCellLength_GDB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 2, &
                               nBlocksMax))
    allocate(FaceDist_GDB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 2, &
                          nBlocksMax))
    allocate(InvFaceDist_GDB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 2, &
                             nBlocksMax))
    ! Defined values in the unused blocks (set_block_geometry fills a block)
    CellLength_GDB = 0.0
    InvCellLength_GDB = 0.0
    FaceDist_GDB = 0.0
    InvFaceDist_GDB = 0.0

    allocate(AngularScale_DGB(2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(DirToEN_DDGB(2, 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(FaceNormal_DDGB(2, 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    AngularScale_DGB = 0.0
    allocate(FaceScaleJ_GB(0:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(FaceScaleK_GB(-1:nLons + 2, 0:nLats + 2, nBlocksMax))
    FaceScaleJ_GB = 0.0
    FaceScaleK_GB = 0.0
    DirToEN_DDGB = 0.0
    FaceNormal_DDGB = 0.0

    allocate(GradCoefJ_IGB(-1:1, 0:nLons + 1, nBlocksMax))
    allocate(GradCoefK_IGB(-1:1, 0:nLats + 1, nBlocksMax))
    GradCoefJ_IGB = 0.0
    GradCoefK_IGB = 0.0

  end subroutine init_mod_geometry
  !============================================================================
  subroutine clean_mod_geometry

    if (.not. allocated(CoordJ_GB)) RETURN
    deallocate(CoordJ_GB, CoordK_GB, iPanel_B)
    deallocate(Longitude_GB, Latitude_GB, SinLatitude_GB, CosLatitude_GB, &
               TanLatitude_GB)
    deallocate(CellLength_GDB, InvCellLength_GDB, FaceDist_GDB, &
               InvFaceDist_GDB)
    deallocate(AngularScale_DGB, DirToEN_DDGB, FaceNormal_DDGB)
    deallocate(FaceScaleJ_GB, FaceScaleK_GB)
    deallocate(GradCoefJ_IGB, GradCoefK_IGB)

  end subroutine clean_mod_geometry
  !============================================================================
  subroutine set_cell_coord(iBlock)

    ! Geographic position of the cells of block iBlock from its generalized
    ! coordinates (CoordJ_GB, CoordK_GB, set by ModGitmBatl).
    ! rlonlat: J is longitude, K is latitude.

    integer, intent(in) :: iBlock

    integer :: iLon, iLat
    !--------------------------------------------------------------------------
    if (.not. IsLonLatGrid) then
      call set_cube_cell_coord(iBlock)
      RETURN
    endif

    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        Longitude_GB(iLon, iLat, iBlock) = CoordJ_GB(iLon, iBlock)
        Latitude_GB(iLon, iLat, iBlock) = CoordK_GB(iLat, iBlock)
      enddo
    enddo

    ! The sine, the cosine and the limited tangent of the latitude
    SinLatitude_GB(:, :, iBlock) = sin(Latitude_GB(:, :, iBlock))
    TanLatitude_GB(:, :, iBlock) = &
      min(abs(tan(Latitude_GB(:, :, iBlock))), 100.0)* &
      sign(1.0, Latitude_GB(:, :, iBlock))

    CosLatitude_GB(:, :, iBlock) = cos(Latitude_GB(:, :, iBlock))

    ! The metric of the grid lines: on rlonlat the grid lines are the
    ! parallels (J) and meridians (K), orthogonal and along east and north
    AngularScale_DGB(iDirJ_, :, :, iBlock) = abs(CosLatitude_GB(:, :, iBlock))
    AngularScale_DGB(iDirK_, :, :, iBlock) = 1.0
    DirToEN_DDGB(:, :, :, :, iBlock) = 0.0
    ! Past a pole (the ghost cells at virtual latitudes beyond +-90 degrees)
    ! the vectors are in the block's continued frame (exchange_messages_sphere
    ! flips them, has_pole), in which the J grid line points to minus east:
    ! the sign of cos(latitude), as in the legacy operators
    DirToEN_DDGB(1, iDirJ_, :, :, iBlock) = sign(1.0, CosLatitude_GB(:, :, iBlock))
    DirToEN_DDGB(2, iDirK_, :, :, iBlock) = 1.0
    FaceNormal_DDGB(:, :, :, :, iBlock) = DirToEN_DDGB(:, :, :, :, iBlock)

    ! Faces: along K the metric is 1, along J |cos| of the face latitude
    FaceScaleJ_GB(:, :, iBlock) = 1.0
    do iLat = 0, nLats + 2
      FaceScaleK_GB(:, iLat, iBlock) = abs(cos(0.5*(CoordK_GB(iLat - 1, iBlock) &
                                                    + CoordK_GB(iLat, iBlock))))
    enddo

  end subroutine set_cell_coord
  !============================================================================
  subroutine set_cube_cell_coord(iBlock)

    ! Cubed sphere: the position of every cell of block iBlock (ghost cells
    ! on the extended panel) and the metric of its grid lines. The point of
    ! panel angles (Xi, Eta) is the direction of
    !   P = Center + tan(Xi)*AxisXi + tan(Eta)*AxisEta,
    ! so d(P/|P|)/dXi = (1 + tan(Xi)**2)*(AxisXi - u (u.AxisXi))/|P|, u = P/|P|.

    use UABATL_geometry, only: PanelFrame_DDI
    use ModConstants, only: pi

    integer, intent(in) :: iBlock

    integer :: iLon, iLat, iPanel, iDir
    real :: Xi, Eta, TanXi, TanEta, InvNorm, Lon, Lat, Det
    real :: Unit_D(3), East_D(3), North_D(3), Tangent_DD(3, 2)
    real :: Center_D(3), AxisXi_D(3), AxisEta_D(3), Tan_DD(2, 2)
    !--------------------------------------------------------------------------
    iPanel = iPanel_B(iBlock)
    Center_D = PanelFrame_DDI(:, 1, iPanel)
    AxisXi_D = PanelFrame_DDI(:, 2, iPanel)
    AxisEta_D = PanelFrame_DDI(:, 3, iPanel)

    do iLat = -1, nLats + 2
      do iLon = -1, nLons + 2
        Xi = cube_xi(iPanel, CoordJ_GB(iLon, iBlock))
        Eta = CoordK_GB(iLat, iBlock)
        TanXi = tan(Xi)
        TanEta = tan(Eta)
        Unit_D = Center_D + TanXi*AxisXi_D + TanEta*AxisEta_D
        InvNorm = 1.0/norm2(Unit_D)
        Unit_D = Unit_D*InvNorm

        Lat = asin(max(-1.0, min(1.0, Unit_D(3))))
        if (Unit_D(1)**2 + Unit_D(2)**2 > 0.0) then
          Lon = modulo(atan2(Unit_D(2), Unit_D(1)), 2*pi)
        else
          Lon = 0.0
        endif
        Longitude_GB(iLon, iLat, iBlock) = Lon
        Latitude_GB(iLon, iLat, iBlock) = Lat

        ! Tangents of the grid lines of J (Xi) and K (Eta) per unit angle
        Tangent_DD(:, iDirJ_) = (1 + TanXi**2)*InvNorm* &
                                (AxisXi_D - Unit_D*sum(Unit_D*AxisXi_D))
        Tangent_DD(:, iDirK_) = (1 + TanEta**2)*InvNorm* &
                                (AxisEta_D - Unit_D*sum(Unit_D*AxisEta_D))

        East_D = [-sin(Lon), cos(Lon), 0.0]
        North_D = [-sin(Lat)*cos(Lon), -sin(Lat)*sin(Lon), cos(Lat)]

        ! Unit tangents in east, north components: Tan_DD(iDir, iEN)
        do iDir = iDirJ_, iDirK_
          AngularScale_DGB(iDir, iLon, iLat, iBlock) = norm2(Tangent_DD(:, iDir))
          Tan_DD(iDir, 1) = sum(Tangent_DD(:, iDir)*East_D) &
                            /AngularScale_DGB(iDir, iLon, iLat, iBlock)
          Tan_DD(iDir, 2) = sum(Tangent_DD(:, iDir)*North_D) &
                            /AngularScale_DGB(iDir, iLon, iLat, iBlock)
        enddo

        ! DirToEN is the inverse of Tan_DD; its columns are the normals of
        ! the faces (scaled so that normal(iDir) . tangent(iDir) = 1)
        Det = Tan_DD(1, 1)*Tan_DD(2, 2) - Tan_DD(1, 2)*Tan_DD(2, 1)
        DirToEN_DDGB(1, 1, iLon, iLat, iBlock) = Tan_DD(2, 2)/Det
        DirToEN_DDGB(1, 2, iLon, iLat, iBlock) = -Tan_DD(1, 2)/Det
        DirToEN_DDGB(2, 1, iLon, iLat, iBlock) = -Tan_DD(2, 1)/Det
        DirToEN_DDGB(2, 2, iLon, iLat, iBlock) = Tan_DD(1, 1)/Det
        do iDir = iDirJ_, iDirK_
          FaceNormal_DDGB(:, iDir, iLon, iLat, iBlock) = &
            DirToEN_DDGB(:, iDir, iLon, iLat, iBlock) &
            /norm2(DirToEN_DDGB(:, iDir, iLon, iLat, iBlock))
        enddo
      enddo
    enddo

    SinLatitude_GB(:, :, iBlock) = sin(Latitude_GB(:, :, iBlock))
    TanLatitude_GB(:, :, iBlock) = &
      min(abs(tan(Latitude_GB(:, :, iBlock))), 100.0)* &
      sign(1.0, Latitude_GB(:, :, iBlock))
    CosLatitude_GB(:, :, iBlock) = cos(Latitude_GB(:, :, iBlock))

    ! The metric on the faces: |d(P/|P|)/dEta| at the J faces and
    ! |d(P/|P|)/dXi| at the K faces
    do iLat = -1, nLats + 2
      do iLon = 0, nLons + 2
        Xi = 0.5*(cube_xi(iPanel, CoordJ_GB(iLon - 1, iBlock)) &
                  + cube_xi(iPanel, CoordJ_GB(iLon, iBlock)))
        FaceScaleJ_GB(iLon, iLat, iBlock) = &
          cube_scale(Xi, CoordK_GB(iLat, iBlock), iDirK_)
      enddo
    enddo
    do iLat = 0, nLats + 2
      do iLon = -1, nLons + 2
        Eta = 0.5*(CoordK_GB(iLat - 1, iBlock) + CoordK_GB(iLat, iBlock))
        FaceScaleK_GB(iLon, iLat, iBlock) = &
          cube_scale(cube_xi(iPanel, CoordJ_GB(iLon, iBlock)), Eta, iDirJ_)
      enddo
    enddo

  contains
    !==========================================================================
    real function cube_scale(Xi, Eta, iDir)

      ! |d(P/|P|)/dq| for q = Xi (iDir = iDirJ_) or Eta (iDirK_): with
      ! P = Center + tan(Xi) AxisXi + tan(Eta) AxisEta (orthonormal axes),
      ! |dP/dq x P|/|P|^2 = sec^2(q) sqrt(1 + tan^2(other))/|P|^2

      real, intent(in) :: Xi, Eta
      integer, intent(in) :: iDir

      real :: TanQ, TanOther
      !------------------------------------------------------------------------
      if (iDir == iDirJ_) then
        TanQ = tan(Xi)
        TanOther = tan(Eta)
      else
        TanQ = tan(Eta)
        TanOther = tan(Xi)
      endif
      cube_scale = (1 + TanQ**2)*sqrt(1 + TanOther**2) &
                   /(1 + TanQ**2 + TanOther**2)

    end function cube_scale
    !==========================================================================
  end subroutine set_cube_cell_coord
  !============================================================================
  real function cube_coord_j(iPanel, Xi)

    ! The generalized coordinate J of panel angle Xi on panel iPanel

    use ModConstants, only: pi

    integer, intent(in) :: iPanel
    real, intent(in) :: Xi
    !--------------------------------------------------------------------------
    cube_coord_j = (iPanel - 1)*(pi/2) + pi/4 + Xi

  end function cube_coord_j
  !============================================================================
  real function cube_xi(iPanel, CoordJ)

    ! The panel angle Xi of the generalized coordinate CoordJ on (the
    ! extension of) panel iPanel

    use ModConstants, only: pi

    integer, intent(in) :: iPanel
    real, intent(in) :: CoordJ
    !--------------------------------------------------------------------------
    cube_xi = CoordJ - ((iPanel - 1)*(pi/2) + pi/4)

  end function cube_xi
  !============================================================================
  subroutine lonlat_to_coord(Lon, Lat, CoordJ, CoordK)

    ! The generalized coordinates of the geographic point (Lon, Lat), for
    ! the point searches along the grid lines (CoordJ_GB, CoordK_GB).
    ! rlonlat: the longitude and the latitude themselves.

    use UABATL_geometry, only: cube_xyz_to_panel
    use ModConstants, only: pi

    real, intent(in) :: Lon, Lat
    real, intent(out) :: CoordJ, CoordK

    integer :: iPanel
    real :: Xi, Eta
    ! Points are kept this far inside their panel, so that a point on a panel
    ! edge gets the coordinates of one panel without rounding ambiguity
    real, parameter :: EdgeMargin = 1e-12
    !--------------------------------------------------------------------------
    if (.not. IsLonLatGrid) then
      ! Cubed sphere: the panel and the panel angles of the point
      call cube_xyz_to_panel([cos(Lat)*cos(Lon), cos(Lat)*sin(Lon), sin(Lat)], &
                             iPanel, Xi, Eta)
      Xi = max(-pi/4 + EdgeMargin, min(pi/4 - EdgeMargin, Xi))
      Eta = max(-pi/4 + EdgeMargin, min(pi/4 - EdgeMargin, Eta))
      CoordJ = cube_coord_j(iPanel, Xi)
      CoordK = Eta
      RETURN
    endif

    CoordJ = Lon
    CoordK = Lat

  end subroutine lonlat_to_coord
  !============================================================================
  logical function is_domain_edge(iBlock, iSide)

    ! True if side iSide of block iBlock is on the edge of a regional
    ! domain (#GRID with a part of the sphere), where the horizontal
    ! boundary conditions fill the ghost cells.
    ! rlonlat: a longitude range LonStart:LonEnd (LonStart /= LonEnd), and
    ! latitude ends away from the poles.

    use ModInputs, only: LonStart, LonEnd, LatStart, LatEnd
    use ModConstants, only: pi

    integer, intent(in) :: iBlock, iSide
    !--------------------------------------------------------------------------
    ! The cubed sphere is the full sphere
    is_domain_edge = .false.
    if (.not. IsLonLatGrid) RETURN

    select case (iSide)
    case (iMinJ_)
      is_domain_edge = LonStart /= LonEnd .and. &
                       minval(CoordJ_GB(:, iBlock)) < LonStart
    case (iMaxJ_)
      is_domain_edge = LonStart /= LonEnd .and. &
                       maxval(CoordJ_GB(:, iBlock)) > LonEnd
    case (iMinK_)
      is_domain_edge = LatStart > -pi/2.0 .and. &
                       minval(CoordK_GB(:, iBlock)) < LatStart
    case (iMaxK_)
      is_domain_edge = LatEnd < pi/2.0 .and. &
                       maxval(CoordK_GB(:, iBlock)) > LatEnd
    case default
      call stop_gitm('is_domain_edge: wrong side index')
    end select

  end function is_domain_edge
  !============================================================================
  logical function has_pole(iBlock, iSide)

    ! True if the ghost cells on side iSide (iMinK_ or iMaxK_) of block
    ! iBlock lie beyond a pole. rlonlat: they sit at virtual latitudes past
    ! +-90 degrees, where the local east and north directions are reversed,
    ! so the horizontal vector components there change sign. Never on a
    ! cubed sphere.

    use ModConstants, only: pi

    integer, intent(in) :: iBlock, iSide
    !--------------------------------------------------------------------------
    has_pole = .false.
    if (.not. IsLonLatGrid) RETURN

    select case (iSide)
    case (iMinK_)
      has_pole = CoordK_GB(0, iBlock) < -pi/2.0
    case (iMaxK_)
      has_pole = CoordK_GB(nLats + 1, iBlock) > pi/2.0
    case default
      has_pole = .false.
    end select

  end function has_pole
  !============================================================================
  subroutine set_block_geometry(iBlock)

    ! Fill the static geometry of one block from its coordinates and its
    ! altitude grid (Altitude_GB(:,:,:,iBlock)): vertical and horizontal
    ! cell sizes, radial distance, gravity, cell volume and the gradient
    ! coefficients. It depends on no state, so it is called for every
    ! block of the initial grid (initialize_gitm) and again for every block
    ! that AMR creates.
    !
    ! rlonlat: the arithmetic is the one of GITM's original grid, operation
    ! by operation (including the 0.01 limit of cos(latitude) in the
    ! lengths along J).

    use ModGITM, only: Altitude_GB, dAlt_GB, RadialDistance_GB, &
                       InvRadialDistance_GB, Gravity_GB, CellVolume, &
                       Gravitational_Constant
    use ModInputs, only: UseStretchedAltitude
    use ModPlanet, only: rBody

    integer, intent(in) :: iBlock

    integer :: iAlt, iLon, iLat, iDir
    real :: DistM, DistP, Ratio2, InvDenom
    !--------------------------------------------------------------------------

    ! Calculate vertical cell sizes
    do iAlt = 0, nAlts + 1
      ! Cell interface is taken to be half way between cell centers
      ! so the cell size is half of the cell center distance
      ! between cells i-1 and i+1:
      dAlt_GB(iAlt, :, :, iBlock) = 0.5* &
                                    (Altitude_GB(iAlt + 1, :, :, iBlock) &
                                     - Altitude_GB(iAlt - 1, :, :, iBlock))
    enddo
    dAlt_GB(-1, :, :, iBlock) = dAlt_GB(0, :, :, iBlock)
    dAlt_GB(nAlts + 2, :, :, iBlock) = dAlt_GB(nAlts + 1, :, :, iBlock)

    RadialDistance_GB(:, :, :, iBlock) = rBody + Altitude_GB(:, :, :, iBlock)
    InvRadialDistance_GB(:, :, :, iBlock) = 1/RadialDistance_GB(:, :, :, iBlock)

    Gravity_GB(:, :, :, iBlock) = -Gravitational_Constant &
                                  *(rBody*InvRadialDistance_GB(:, :, :, iBlock))**2

    if (UseStretchedAltitude) then
      do iAlt = 1, nAlts
        Gravity_GB(iAlt, :, :, iBlock) = -Gravitational_Constant &
                                         *(rBody/RadialDistance_GB(iAlt, :, :, iBlock))**2
      enddo
    endif

    ! This is done so we don't get a /0 below.
    CellLength_GDB(:, :, :, :, iBlock) = 1.0
    FaceDist_GDB(:, :, :, :, iBlock) = 1.0

    ! Precalculate the physical size of cells in the J and K directions
    do iLat = 0, nLats + 1
      do iLon = 0, nLons + 1
        do iAlt = -1, nAlts + 2
          ! This is the cell size assuming that cell interface is half way
          CellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock) = 0.5* &
            (CoordK_GB(iLat + 1, iBlock) - CoordK_GB(iLat - 1, iBlock))* &
            RadialDistance_GB(iAlt, iLon, iLat, iBlock)

          ! This is the distance between neighboring cells
          ! Note that face(i) is between cells i and i-1 (like in BATSRUS)
          FaceDist_GDB(iAlt, iLon, iLat, iDirK_, iBlock) = &
            (CoordK_GB(iLat, iBlock) - CoordK_GB(iLat - 1, iBlock))* &
            0.5*(RadialDistance_GB(iAlt, iLon, iLat, iBlock) &
                 + RadialDistance_GB(iAlt, iLon, iLat - 1, iBlock))

          if (UseGenericOps) then
            ! The cell size and the distance between neighboring cells
            ! from the metric of the grid lines (no limit near the poles).
            ! Along K the metric is 1 on rlonlat (no change there).
            CellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock) = &
              CellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock)* &
              AngularScale_DGB(iDirK_, iLon, iLat, iBlock)
            FaceDist_GDB(iAlt, iLon, iLat, iDirK_, iBlock) = &
              FaceDist_GDB(iAlt, iLon, iLat, iDirK_, iBlock) &
              *0.5*(AngularScale_DGB(iDirK_, iLon, iLat, iBlock) &
                    + AngularScale_DGB(iDirK_, iLon, iLat - 1, iBlock))
            CellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock) = 0.5* &
              (CoordJ_GB(iLon + 1, iBlock) - CoordJ_GB(iLon - 1, iBlock))* &
              RadialDistance_GB(iAlt, iLon, iLat, iBlock)* &
              AngularScale_DGB(iDirJ_, iLon, iLat, iBlock)
            FaceDist_GDB(iAlt, iLon, iLat, iDirJ_, iBlock) = &
              (CoordJ_GB(iLon, iBlock) - CoordJ_GB(iLon - 1, iBlock))* &
              0.5*(RadialDistance_GB(iAlt, iLon, iLat, iBlock) &
                   + RadialDistance_GB(iAlt, iLon - 1, iLat, iBlock)) &
              *0.5*(AngularScale_DGB(iDirJ_, iLon, iLat, iBlock) &
                    + AngularScale_DGB(iDirJ_, iLon - 1, iLat, iBlock))
          else
            ! This is the cell size assuming that cell interface is half way
            CellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock) = 0.5* &
              (CoordJ_GB(iLon + 1, iBlock) - CoordJ_GB(iLon - 1, iBlock))* &
              RadialDistance_GB(iAlt, iLon, iLat, iBlock)* &
              max(abs(CosLatitude_GB(iLon, iLat, iBlock)), 0.01)

            ! This is the distance between neighboring cells
            FaceDist_GDB(iAlt, iLon, iLat, iDirJ_, iBlock) = &
              (CoordJ_GB(iLon, iBlock) - CoordJ_GB(iLon - 1, iBlock))* &
              0.5*(RadialDistance_GB(iAlt, iLon, iLat, iBlock) &
                   + RadialDistance_GB(iAlt, iLon - 1, iLat, iBlock)) &
              *max(abs(CosLatitude_GB(iLon, iLat, iBlock)), 0.01)
          endif

          CellVolume(iAlt, iLon, iLat, iBlock) = &
            CellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)* &
            CellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock)* &
            dAlt_GB(iAlt, iLon, iLat, iBlock)

          ! Non-orthogonal grid lines (cubed sphere): the area is the product
          ! of the lengths times the sine of the angle between the lines,
          ! 1/|det DirToEN|
          if (.not. IsLonLatGrid) CellVolume(iAlt, iLon, iLat, iBlock) = &
            CellVolume(iAlt, iLon, iLat, iBlock) &
            /abs(DirToEN_DDGB(1, 1, iLon, iLat, iBlock)* &
                 DirToEN_DDGB(2, 2, iLon, iLat, iBlock) &
                 - DirToEN_DDGB(1, 2, iLon, iLat, iBlock)* &
                 DirToEN_DDGB(2, 1, iLon, iLat, iBlock))

        enddo
      enddo

      ! Fill in the ghost cells along J
      FaceDist_GDB(:, -1, iLat, :, iBlock) = FaceDist_GDB(:, 0, iLat, :, iBlock)
      FaceDist_GDB(:, nLons + 2, iLat, :, iBlock) = &
        FaceDist_GDB(:, nLons + 1, iLat, :, iBlock)
    enddo
    ! Fill in the ghost cells along K (after those along J, so the corners
    ! are filled as before)
    FaceDist_GDB(:, :, -1, :, iBlock) = FaceDist_GDB(:, :, 0, :, iBlock)
    FaceDist_GDB(:, :, nLats + 2, :, iBlock) = &
      FaceDist_GDB(:, :, nLats + 1, :, iBlock)

    do iDir = iDirJ_, iDirK_
      InvCellLength_GDB(:, :, :, iDir, iBlock) = &
        1.0/CellLength_GDB(:, :, :, iDir, iBlock)
      InvFaceDist_GDB(:, :, :, iDir, iBlock) = &
        1.0/FaceDist_GDB(:, :, :, iDir, iBlock)
    enddo

    ! The coefficients of the gradient along J and K (ghost cells 0 and n+1
    ! included, for the gradients that fill ghost cells)
    do iLon = 0, nLons + 1
      DistM = CoordJ_GB(iLon, iBlock) - CoordJ_GB(iLon - 1, iBlock)
      DistP = CoordJ_GB(iLon + 1, iBlock) - CoordJ_GB(iLon, iBlock)
      Ratio2 = (DistM/DistP)**2
      InvDenom = 1.0/(Ratio2*DistP + DistM)

      GradCoefJ_IGB(1, iLon, iBlock) = InvDenom*Ratio2
      GradCoefJ_IGB(0, iLon, iBlock) = InvDenom*(1 - Ratio2)
      GradCoefJ_IGB(-1, iLon, iBlock) = -InvDenom
    enddo

    do iLat = 0, nLats + 1
      DistM = CoordK_GB(iLat, iBlock) - CoordK_GB(iLat - 1, iBlock)
      DistP = CoordK_GB(iLat + 1, iBlock) - CoordK_GB(iLat, iBlock)
      Ratio2 = (DistM/DistP)**2
      InvDenom = 1.0/(Ratio2*DistP + DistM)

      GradCoefK_IGB(1, iLat, iBlock) = InvDenom*Ratio2
      GradCoefK_IGB(0, iLat, iBlock) = InvDenom*(1 - Ratio2)
      GradCoefK_IGB(-1, iLat, iBlock) = -InvDenom
    enddo

  end subroutine set_block_geometry
  !============================================================================
end module ModGitmGeometry
