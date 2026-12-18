!  GITM patch to BATL: test of the six-panel cubed sphere ('cubedsphere6').
!  Stand-alone; see README.md for how to build and run it.
program test_cube

  ! 1. The edge table (printed by processor 0).
  ! 2. Neighbors: every face and edge neighbor exists, except past a cube
  !    corner, has the same level, and lists the block back as a neighbor.
  ! 3. Ghost cells: a message pass of the cell-centre unit vectors. Each
  !    ghost cell must hold the vector of the cell cube_edge_map_int names
  !    (the topological copy; GITM interpolates afterwards).
  ! 2 and 3 are done on 4 grids: stage 0 the root grid, 1 one root block
  ! at a panel corner refined (with what it forces across the panel edges),
  ! 2 every block refined, 3 one more block at a panel edge refined.

  use UABATL_lib, ONLY: init_mpi, init_batl, clean_batl, message_pass_cell, &
       regrid_batl, nBlock, Unused_B, iNode_B, MaxBlock, nI, nJ, nK, &
       MinI, MaxI, MinJ, MaxJ, MinK, MaxK, iProc, nProc, iComm, &
       iStatusNew_A, Refine_, Unset_
  use UABATL_tree, ONLY: iNodeNei_IIIB, DiLevelNei_IIIB, cube_node_panel, &
       cube_neighbor, nNodeUsed
  use UABATL_geometry, ONLY: cube_panel_to_xyz, cube_edge_map_int, &
       iEdgeNei_III
  use ModNumConst, ONLY: cHalfPi
  use ModMpi

  implicit none

  integer, parameter:: nRootPanel = 2
  real, allocatable:: State_VGB(:,:,:,:,:)
  integer:: iError, iPanel, iSide, nError, nErrorAll, iLevel, iBlock

  !----------------------------------------------------------------------------
  call MPI_init(iError)
  call init_mpi(MPI_COMM_WORLD)

  call init_batl(CoordMinIn_D=[1.0, 0.0, -0.5*cHalfPi], &
       CoordMaxIn_D=[2.0, 6*cHalfPi, 0.5*cHalfPi], &
       MaxBlockIn=8*6*nRootPanel**2, TypeGeometryIn='cubedsphere6', &
       IsPeriodicIn_D=[.false., .false., .false.], &
       nRootIn_D=[1, 6*nRootPanel, nRootPanel], UseDegreeIn=.false.)

  if(iProc == 0)then
     write(*,'(a,i3,a,i3)') 'test_cube: nProc =', nProc, ' nRootPanel =', &
          nRootPanel
     write(*,'(a)') 'edge table: panel side -> panel side reversed'
     do iPanel = 1, 6
        do iSide = 1, 4
           write(*,'(2i4,a,3i4)') iPanel, iSide, ' ->', &
                iEdgeNei_III(:,iSide,iPanel)
        end do
     end do
  end if

  allocate(State_VGB(3,MinI:MaxI,MinJ:MaxJ,MinK:MaxK,MaxBlock))

  do iLevel = 0, 3
     if(iLevel == 1)then
        ! Refine one root block at the max-Xi edge of panel 1: level 0
        ! blocks are checked too (the neighbors across both panel edges of
        ! this panel corner block have to be refined with it)
        call refine_one_edge_block
     elseif(iLevel == 2)then
        ! Refine every block (keeps equal levels across panel edges)
        iStatusNew_A = Unset_
        do iBlock = 1, nBlock
           if(.not.Unused_B(iBlock)) iStatusNew_A(iNode_B(iBlock)) = Refine_
        end do
        call regrid_batl(3, State_VGB)
     elseif(iLevel == 3)then
        ! Refine one block at the max-Xi edge of panel 1 (not at a panel
        ! corner): its neighbor on panel 2 has to be refined with it
        call refine_one_edge_block
     end if
     nError = 0
     call check_neighbors
     call check_pass
     call MPI_allreduce(nError, nErrorAll, 1, MPI_INTEGER, MPI_SUM, iComm, &
          iError)
     if(iProc == 0) write(*,'(a,i2,a,i6,a,i8)') 'stage', iLevel, &
          ' blocks', nNodeUsed, ' errors', nErrorAll
  end do

  call clean_batl
  call MPI_finalize(iError)

contains
  !============================================================================
  subroutine refine_one_edge_block

    integer:: iBlock, iPanel, jOff, kOff, n
    !--------------------------------------------------------------------------
    iStatusNew_A = Unset_
    do iBlock = 1, nBlock
       if(Unused_B(iBlock)) CYCLE
       call cube_node_panel(iNode_B(iBlock), iPanel, jOff, kOff, n)
       if(iPanel == 1 .and. jOff + nJ == n .and. kOff == nK) &
            iStatusNew_A(iNode_B(iBlock)) = Refine_
    end do
    call regrid_batl(3, State_VGB)

  end subroutine refine_one_edge_block
  !============================================================================
  subroutine check_neighbors

    integer:: iBlock, iNode, j, k, jNode, Dj, Dk, iPanel, jOff, kOff, n
    integer:: jPanel, jOffNei, kOffNei, nNei
    integer:: iNodeNei_III(0:3,0:3,0:3)
    logical:: IsCorner
    !--------------------------------------------------------------------------
    do iBlock = 1, nBlock
       if(Unused_B(iBlock)) CYCLE
       iNode = iNode_B(iBlock)
       call cube_node_panel(iNode, iPanel, jOff, kOff, n)
       do Dk = -1, 1; do Dj = -1, 1
          if(Dj == 0 .and. Dk == 0) CYCLE
          ! Past a cube corner: the block is at a panel corner and the
          ! direction is diagonal out of it
          IsCorner = Dj /= 0 .and. Dk /= 0 .and. &
               (Dj == -1 .and. jOff == 0 .or. Dj == 1 .and. jOff + nJ == n) &
               .and. &
               (Dk == -1 .and. kOff == 0 .or. Dk == 1 .and. kOff + nK == n)
          if(IsCorner)then
             if(DiLevelNei_IIIB(0,Dj,Dk,iBlock) /= -100) call error( &
                  'neighbor past a cube corner')
             CYCLE
          end if
          if(abs(DiLevelNei_IIIB(0,Dj,Dk,iBlock)) > 1)then
             call error('missing neighbor or level jump > 1')
             CYCLE
          end if
          j = (3*Dj + 3)/2; k = (3*Dk + 3)/2
          jNode = iNodeNei_IIIB(1,j,k,iBlock)
          call cube_node_panel(jNode, jPanel, jOffNei, kOffNei, nNei)
          if(jPanel /= iPanel .and. (Dj == 0 .or. Dk == 0) .and. &
               DiLevelNei_IIIB(0,Dj,Dk,iBlock) /= 0) &
               call error('level change across a panel edge (face)')
          if(DiLevelNei_IIIB(0,Dj,Dk,iBlock) /= 0) CYCLE
          ! The neighbor must list this node back (in some direction)
          call neighbors_of(jNode, iNodeNei_III)
          if(.not.any(iNodeNei_III == iNode)) &
               call error('neighbor relation is not symmetric')
       end do; end do
    end do

  end subroutine check_neighbors
  !============================================================================
  subroutine neighbors_of(iNode, iNodeNei_III)

    ! All neighbor nodes of any node (local or not), from the tree

    integer, intent(in):: iNode
    integer, intent(out):: iNodeNei_III(0:3,0:3,0:3)

    integer:: DiLevelNei_III(-1:1,-1:1,-1:1)
    !--------------------------------------------------------------------------
    DiLevelNei_III = 0
    iNodeNei_III = -1
    call cube_neighbor(iNode, iNodeNei_III, DiLevelNei_III)

  end subroutine neighbors_of
  !============================================================================
  subroutine check_pass

    integer:: iBlock, i, j, k, iPanel, jOff, kOff, n, jPanel, jG, kG
    real:: Xyz_D(3)
    logical:: IsValid
    !--------------------------------------------------------------------------
    State_VGB = 0.0
    do iBlock = 1, nBlock
       if(Unused_B(iBlock)) CYCLE
       call cube_node_panel(iNode_B(iBlock), iPanel, jOff, kOff, n)
       do k = 1, nK; do j = 1, nJ
          call cell_xyz(iPanel, jOff + j, kOff + k, n, Xyz_D)
          do i = 1, nI
             State_VGB(:,i,j,k,iBlock) = Xyz_D
          end do
       end do; end do
    end do

    call message_pass_cell(3, State_VGB, nProlongOrderIn=1)

    do iBlock = 1, nBlock
       if(Unused_B(iBlock)) CYCLE
       call cube_node_panel(iNode_B(iBlock), iPanel, jOff, kOff, n)
       do k = MinK, MaxK; do j = MinJ, MaxJ
          if(j >= 1 .and. j <= nJ .and. k >= 1 .and. k <= nK) CYCLE
          ! Only ghost cells filled by a same-level neighbor are exact copies
          if(DiLevelNei_IIIB(0, merge(-1, merge(1, 0, j > nJ), j < 1), &
               merge(-1, merge(1, 0, k > nK), k < 1), iBlock) /= 0) CYCLE
          call cube_edge_map_int(iPanel, jOff + j, kOff + k, n, &
               jPanel, jG, kG, IsValid)
          if(.not.IsValid) CYCLE ! past a cube corner: no source
          call cell_xyz(jPanel, jG, kG, n, Xyz_D)
          if(maxval(abs(State_VGB(:,1,j,k,iBlock) - Xyz_D)) > 1e-12) then
             call error('wrong ghost cell value')
             if(nError < 5) write(*,'(a,5i5,6f9.4)') 'iProc,iBlock,j,k,panel',&
                  iProc, iBlock, j, k, iPanel, State_VGB(:,1,j,k,iBlock), Xyz_D
          end if
       end do; end do
    end do

  end subroutine check_pass
  !============================================================================
  subroutine cell_xyz(iPanel, jCell, kCell, n, Xyz_D)

    integer, intent(in):: iPanel, jCell, kCell, n
    real, intent(out):: Xyz_D(3)
    real:: dXi
    !--------------------------------------------------------------------------
    dXi = cHalfPi/n
    call cube_panel_to_xyz(iPanel, -0.5*cHalfPi + (jCell - 0.5)*dXi, &
         -0.5*cHalfPi + (kCell - 0.5)*dXi, Xyz_D)

  end subroutine cell_xyz
  !============================================================================
  subroutine error(String)
    character(len=*), intent(in):: String
    !--------------------------------------------------------------------------
    nError = nError + 1
    if(nError <= 5) write(*,*) 'iProc=', iProc, ' ERROR: ', String
  end subroutine error
  !============================================================================
end program test_cube
