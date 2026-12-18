!  Copyright (C) 2002 Regents of the University of Michigan,
!  portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf

module UA_domain_decomposition

  ! The SWMF (CON) description of GITM's grid: the UABATL block tree.
  ! Port of BATSRUS' MH_domain_decomposition (GM/BATSRUS/srcInterface/
  ! ModGridDescriptor.f90) to GITM's copy of BATL (srcUABATL, modules
  ! UABATL_*). The dimensions are BATL's: 1 = altitude (one root block),
  ! 2 = longitude (rlonlat) or the 6 cube panels side by side
  ! (cubedsphere6), 3 = latitude (rlonlat) or the panel coordinate Eta.
  ! Every block of the tree, refined or not, is a node of the CON tree,
  ! with its processor (rank in GITM's communicator) and its local block
  ! index.

  use CON_grid_storage
  use CON_domain_decomposition, ONLY: ProcToolkit_ => Pe_, &
       BLK_, Parent_, MyNumberAsAChild_, &
       FirstChild_, None_, check_octree_allocation, complete

  implicit none

  SAVE

  private ! except

  public:: UA_get_root_decomposition
  public:: UA_update_local_decomposition

  ! The local decomposition (on the UA processors)
  type(DomainType), public:: UA_Domain

  ! Grid version (ModSizeGitm iNewGrid) of the last update
  integer:: iLastGrid = -1

  ! Position of children relative to the parent block
  ! in the Morton ordering
  integer, parameter:: iShiftMorton_DI(3,8) = reshape([ &
       0,0,0, &
       1,0,0, &
       0,1,0, &
       1,1,0, &
       0,0,1, &
       1,0,1, &
       0,1,1, &
       1,1,1], [3,8])

contains
  !============================================================================
  subroutine get_batl_tree(Domain)

    ! Avoid name conflict with Parent_ in the SWMF coupling toolkit
    use UABATL_tree, ParentBatl_ => Parent_

    type(DomainType), intent(inout):: Domain

    ! i,j,k indexes of the root node on root map
    integer:: iRoot, jRoot, kRoot
    ! enumerating root nodes in order of ijk nested loop
    integer:: iRootNumber
    ! enumerating root node in dd
    integer:: iRootNodeDd
    ! Global node number for dd.
    integer:: iNodeDd
    !--------------------------------------------------------------------------
    ! Allocate arrays for nNode sized tree
    Domain%nTreeNode = nNode
    call check_octree_allocation(Domain)
    Domain%iDD_II = None_
    iNodeDd = 0; iRootNumber = 0
    do kRoot = 1, nRoot_D(3)
       do jRoot = 1, nRoot_D(2)
          do iRoot = 1, nRoot_D(1)
             ! Root nodes in BATL are the first ones
             iRootNumber = iRootNumber + 1
             iRootNodeDd = iNodeDd + 1
             iNodeDd = iNodeDd + 1
             ! Parent number for root node is the root number
             Domain%iDD_II(Parent_,iNodeDd) = iRootNumber
             call order_root(iRootNodeBatl=iRootNumber, &
                  iRootNodeDd=iRootNodeDd)
          end do
       end do
    end do

  contains
    !==========================================================================
    subroutine order_root(iRootNodeBatl, iRootNodeDd)

      integer, intent(in):: iRootNodeBatl, iRootNodeDd
      integer:: iChild
      !------------------------------------------------------------------------
      Domain%iDD_II(MyNumberAsAChild_,iRootNodeDd) = 0
      if(iTree_IA(Status_,iRootNodeBatl) == Used_)then
         Domain%iDD_II(FirstChild_,iRootNodeDd)  = None_
         Domain%iDD_II(ProcToolkit_,iRootNodeDd) = &
              iTree_IA(Proc_,iRootNodeBatl)
         Domain%iDD_II(BLK_,iRootNodeDd) = iTree_IA(Block_,iRootNodeBatl)
      else
         do iChild = 1, nChild
            call order_children( &
                 iNodeBatlIn=iTree_IA(Child0_+iChild,iRootNodeBatl), &
                 iParentDdIn=iRootNodeDd, iChildIn=iChild)
         end do
      end if
    end subroutine order_root
    !==========================================================================
    recursive subroutine order_children(iNodeBatlIn, iParentDdIn, iChildIn)

      integer, intent(in):: iNodeBatlIn, iParentDdIn, iChildIn
      integer:: iChild, iParentNodeDd
      !------------------------------------------------------------------------
      ! Create new DD child node
      iNodeDd = iNodeDd + 1
      Domain%iDD_II(Parent_,iNodeDd) = iParentDdIn
      Domain%iDD_II(MyNumberAsAChild_,iNodeDd) = iChildIn
      Domain%iDD_II(iChildIn,iParentDdIn) = iNodeDd
      if(iTree_IA(Status_,iNodeBatlIn) == Used_)then
         Domain%iDD_II(FirstChild_,iNodeDd)  = None_
         Domain%iDD_II(ProcToolkit_,iNodeDd) = iTree_IA(Proc_,iNodeBatlIn)
         Domain%iDD_II(BLK_,iNodeDd)         = iTree_IA(Block_,iNodeBatlIn)
      else
         iParentNodeDd = iNodeDd
         do iChild = 1, nChild
            call order_children( &
                 iNodeBatlIn=iTree_IA(Child0_+iChild,iNodeBatlIn), &
                 iParentDdIn=iParentNodeDd, iChildIn=iChild)
         end do
      end if
    end subroutine order_children
    !==========================================================================
  end subroutine get_batl_tree
  !============================================================================
  subroutine glue_parameters(DoGlueMargins, iDirMinusGlue, iDirPlusGlue, &
       iDirCycle)

    ! Margins glued across the poles of a lon-lat grid that covers them
    ! (the root blocks beyond a pole are the ones 180 degrees away)

    use UABATL_geometry, ONLY: IsAnyAxis, Theta_, Phi_

    logical, intent(out):: DoGlueMargins
    integer, intent(out):: iDirMinusGlue, iDirPlusGlue, iDirCycle
    !--------------------------------------------------------------------------
    DoGlueMargins = IsAnyAxis
    iDirMinusGlue = 0; iDirPlusGlue = 0; iDirCycle = 0
    if(IsAnyAxis)then
       ! rlonlat: r_ = 1; Phi_ = Lon_ = 2; Theta_ = Lat_ = 3
       iDirCycle = Phi_
       iDirMinusGlue = Theta_; iDirPlusGlue = Theta_
    end if

  end subroutine glue_parameters
  !============================================================================
  subroutine UA_get_root_decomposition(GridID_)

    ! The root blocks of the global (CON) decomposition of the grid GridID_

    use UABATL_lib, ONLY: nIJK_D, IsPeriodic_D, nRoot_D, CoordMin_D, &
         CoordMax_D

    integer, intent(in):: GridID_

    logical:: DoGlueMargins
    integer:: iDirMinusGlue, iDirPlusGlue, iDirCycle
    !--------------------------------------------------------------------------
    call glue_parameters(DoGlueMargins, iDirMinusGlue, iDirPlusGlue, &
         iDirCycle)
    call get_root_decomposition_id( &
         GridID_, &
         nRoot_D, &
         CoordMin_D, &
         CoordMax_D, &
         nIJK_D, &
         IsPeriodic_D=IsPeriodic_D, &
         iShift_DI=iShiftMorton_DI, &
         DoGlueMargins=DoGlueMargins, &
         iDirMinusGlue=iDirMinusGlue, &
         iDirPlusGlue=iDirPlusGlue, &
         iDirCycle=iDirCycle)

  end subroutine UA_get_root_decomposition
  !============================================================================
  subroutine UA_get_root_decomposition_dd(Domain)

    ! The root blocks of the local decomposition Domain

    use UABATL_lib, ONLY: nIJK_D, IsPeriodic_D, nRoot_D, CoordMin_D, &
         CoordMax_D

    type(DomainType), intent(inout):: Domain

    logical:: DoGlueMargins
    integer:: iDirMinusGlue, iDirPlusGlue, iDirCycle
    !--------------------------------------------------------------------------
    call glue_parameters(DoGlueMargins, iDirMinusGlue, iDirPlusGlue, &
         iDirCycle)
    call get_root_decomposition_dd( &
         Domain, &
         nRoot_D, &
         CoordMin_D, &
         CoordMax_D, &
         nIJK_D, &
         IsPeriodic_D=IsPeriodic_D, &
         iShift_DI=iShiftMorton_DI, &
         DoGlueMargins=DoGlueMargins, &
         iDirMinusGlue=iDirMinusGlue, &
         iDirPlusGlue=iDirPlusGlue, &
         iDirCycle=iDirCycle)

  end subroutine UA_get_root_decomposition_dd
  !============================================================================
  subroutine UA_update_local_decomposition(DoInit)

    ! Bring the local decomposition UA_Domain up to date with the tree
    ! (after GITM's AMR, #DOAMR). DoInit: also set its root blocks.

    use ModSizeGitm, ONLY: iNewGrid

    logical, intent(in), optional:: DoInit
    !--------------------------------------------------------------------------
    if(present(DoInit))then
       if(DoInit) call UA_get_root_decomposition_dd(UA_Domain)
    end if

    if(iNewGrid == iLastGrid .and. UA_Domain%iRealization /= 0) RETURN

    call get_batl_tree(UA_Domain)

    UA_Domain%iRealization = mod(UA_Domain%iRealization + 1, 1000)
    iLastGrid = iNewGrid
    call complete(UA_Domain)

  end subroutine UA_update_local_decomposition
  !============================================================================
end module UA_domain_decomposition
!==============================================================================
