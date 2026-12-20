!  Copyright (C) 2002 Regents of the University of Michigan,
!  portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf

module ModGitmAmr

  ! Dynamic (run-time) horizontal AMR of GITM with BATL, following BATSRUS
  ! (ModAMR::do_amr):
  !
  !   1. GITM computes one value per block for every criterion named in
  !      #AMRCRITERIA that BATL does not compute itself (gradients of the
  !      state, forcing such as the aurora and the electric field);
  !   2. the prognostic state is packed into one array, BATL decides which
  !      blocks to refine or coarsen (set_amr_criteria), and regrid_batl
  !      prolongs, restricts and moves the blocks, balancing the load with
  !      every block weighted equally;
  !   3. the state is unpacked into the blocks that changed, their geometry,
  !      B0 and mean major mass are recomputed, the cached per-block
  !      quantities (EUV, potential, aurora) are refreshed on the next step,
  !      and the ghost cells are filled.
  !
  ! Only the prognostic state is prolonged; everything derived is recomputed
  ! (user decision). Refinement is horizontal only (iRatio = 1).
  !
  ! Input (read through ModReadParam, BATSRUS syntax):
  !   #DOAMR       DoAmr, DnAmr, DtAmr, IsStrictAmr
  !   #AMRCRITERIA, #AMRCRITERIALEVEL, #AMRCRITERIARESOLUTION,
  !   #AMRCRITERIACELLSIZE, #AMRLIMIT  (parsed by BATL read_amr_criteria)
  !
  ! GITM criteria (CoarsenLimit RefineLimit [...] in #AMRCRITERIA*):
  !   gradt       max horizontal |grad T|           [K/km]
  !   gradlogrho  max horizontal |grad ln(rho)|     [1/km]
  !   gradlogne   max horizontal |grad ln(Ne)|      [1/km]
  !   aurora      max electron energy flux (diffuse+wave+mono) [erg/cm2/s]
  !   efield      max horizontal electric field     [mV/m]
  ! plus BATL's own 'level', 'dx' and 'error <var>' criteria, where <var> is
  ! one of the names of the packed state (see set_regrid_var_names).

  use ModSizeGitm, only: nLons, nLats, nAlts, nBlocksMax

  implicit none

  private

  public :: read_amr_param   ! read #DOAMR, #AMRCRITERIA*, #AMRLIMIT
  public :: do_amr_now       ! .true. if AMR is due after this step
  public :: gitm_amr         ! adapt the grid
  public :: is_amr_command   ! .true. for the commands read_amr_param reads

  logical, public :: DoAmr = .false.
  integer :: DnAmr = -1
  real :: DtAmr = -1.0

  ! Criteria computed by GITM (names returned by BATL's criteria reader)
  integer, parameter :: MaxCrit = 50
  integer :: nCritGitm = 0
  character(len=20) :: NameCritGitm_I(MaxCrit) = "NULL"

  ! Packed prognostic state: nVarBase variables, followed by nVarBase
  ! variables that carry the 4 altitude ghost layers (-1, 0, nAlts+1,
  ! nAlts+2) at i = 1..4 through the regrid (BATL refines, coarsens and
  ! moves the physical cells i = 1:nAlts only, and with iRatio = 1 each
  ! altitude level is prolonged on its own).
  integer :: nVarBase = 0, nVarRegrid = 0
  integer :: iVarRho, iVarTemp, iVarITemp, iVarETemp, iVarVel, iVarIVel, &
             iVarIVelPar, iVarVertVel, iVarNDens, iVarIDens, iVarTempUnit, &
             iVarMeanMass
  character(len=20), allocatable :: NameVarRegrid_V(:)
  real, allocatable :: Regrid_VGB(:, :, :, :, :)

  integer, parameter :: iAltGhost_I(4) = [-1, 0, nAlts + 1, nAlts + 2]

contains

  !============================================================================
  logical function is_amr_command(NameCommand)
    character(len=*), intent(in) :: NameCommand
    !--------------------------------------------------------------------------
    select case (NameCommand)
    case ("#DOAMR", "#AMRCRITERIA", "#AMRCRITERIALEVEL", &
          "#AMRCRITERIARESOLUTION", "#AMRCRITERIACELLSIZE", "#AMRLIMIT")
      is_amr_command = .true.
    case default
      is_amr_command = .false.
    end select
  end function is_amr_command
  !============================================================================
  subroutine read_amr_param(NameCommand)

    ! Read one of the AMR commands. ModReadParam must be positioned at the
    ! command line (read_init), as for BATL's read_region_param.

    use ModReadParam, only: read_var
    use UABATL_lib, only: read_amr_criteria, DoStrictAmr

    character(len=*), intent(in) :: NameCommand

    integer :: nCrit
    logical :: IsStrictAmr
    character(len=*), parameter :: NameSub = 'read_amr_param'
    !--------------------------------------------------------------------------
    call set_regrid_var_names

    select case (NameCommand)
    case ("#DOAMR")
      call read_var('DoAmr', DoAmr)
      if (DoAmr) then
        call read_var('DnAmr', DnAmr)
        call read_var('DtAmr', DtAmr)
        call read_var('IsStrictAmr', IsStrictAmr)
        DoStrictAmr = IsStrictAmr
      endif
    case ("#AMRCRITERIA", "#AMRCRITERIALEVEL", "#AMRCRITERIARESOLUTION", &
          "#AMRCRITERIACELLSIZE")
      call read_var('nCriteria', nCrit)
      if (nCrit > MaxCrit) call stop_gitm(NameSub//': too many criteria')
      nCritGitm = nCrit
      call read_amr_criteria(NameCommand, &
                             nCritInOut=nCritGitm, NameCritOut_I=NameCritGitm_I, &
                             NameStatVarIn_V=NameVarRegrid_V(1:nVarBase), &
                             nStateVarIn=nVarBase)
      call check_criteria_names
    case ("#AMRLIMIT")
      call read_amr_criteria(NameCommand)
    case default
      call stop_gitm(NameSub//': unknown command '//NameCommand)
    end select

  end subroutine read_amr_param
  !============================================================================
  subroutine check_criteria_names

    integer :: iCrit
    !--------------------------------------------------------------------------
    do iCrit = 1, nCritGitm
      select case (NameCritGitm_I(iCrit))
      case ('gradt', 'gradlogrho', 'gradlogne', 'aurora', 'efield')
      case default
        write(*, *) 'Unknown AMR criterion: ', trim(NameCritGitm_I(iCrit))
        write(*, *) 'GITM criteria: gradt, gradlogrho, gradlogne, aurora, efield'
        write(*, *) 'BATL criteria: level, dx, error <variable>'
        call stop_gitm('read_amr_param: unknown AMR criterion')
      end select
    enddo

  end subroutine check_criteria_names
  !============================================================================
  subroutine set_regrid_var_names

    ! Layout and names of the packed prognostic state. The names can be used
    ! in 'error <name>' criteria.

    use ModPlanet, only: nSpecies, nSpeciesTotal, nIons

    integer :: iVar, i
    character(len=20) :: String
    !--------------------------------------------------------------------------
    if (nVarBase > 0) RETURN

    iVarRho = 1
    iVarTemp = 2
    iVarITemp = 3
    iVarETemp = 4
    iVarVel = 5
    ! IVelocity is recomputed by calc_ion_v during the step, but the time
    ! step and the ion drag use the value of the previous step
    iVarIVel = iVarVel + 3
    ! calc_ion_v starts from the previous step's parallel ion velocity
    iVarIVelPar = iVarIVel + 3
    iVarVertVel = iVarIVelPar + 3
    iVarNDens = iVarVertVel + nSpecies
    iVarIDens = iVarNDens + nSpeciesTotal
    ! TempUnit and MeanMajorMass are recomputed by calc_rates during the
    ! step, but are used before that (they are carried so that a block that
    ! only moves to another processor is unchanged)
    iVarTempUnit = iVarIDens + nIons
    iVarMeanMass = iVarTempUnit + 1
    nVarBase = iVarMeanMass
    nVarRegrid = 2*nVarBase

    allocate(NameVarRegrid_V(nVarRegrid))
    NameVarRegrid_V(iVarRho) = 'rho'
    NameVarRegrid_V(iVarTemp) = 't'
    NameVarRegrid_V(iVarITemp) = 'ti'
    NameVarRegrid_V(iVarETemp) = 'te'
    NameVarRegrid_V(iVarVel) = 've'
    NameVarRegrid_V(iVarVel + 1) = 'vn'
    NameVarRegrid_V(iVarVel + 2) = 'vu'
    NameVarRegrid_V(iVarIVel) = 'vie'
    NameVarRegrid_V(iVarIVel + 1) = 'vin'
    NameVarRegrid_V(iVarIVel + 2) = 'viu'
    NameVarRegrid_V(iVarIVelPar) = 'vipare'
    NameVarRegrid_V(iVarIVelPar + 1) = 'viparn'
    NameVarRegrid_V(iVarIVelPar + 2) = 'viparu'
    do i = 1, nSpecies
      write(String, '(a,i0)') 'vv', i
      NameVarRegrid_V(iVarVertVel + i - 1) = String
    enddo
    do i = 1, nSpeciesTotal
      write(String, '(a,i0)') 'n', i
      NameVarRegrid_V(iVarNDens + i - 1) = String
    enddo
    do i = 1, nIons
      write(String, '(a,i0)') 'i', i
      NameVarRegrid_V(iVarIDens + i - 1) = String
    enddo
    NameVarRegrid_V(iVarTempUnit) = 'tempunit'
    NameVarRegrid_V(iVarMeanMass) = 'meanmass'
    do iVar = 1, nVarBase
      NameVarRegrid_V(nVarBase + iVar) = 'ghost_'//NameVarRegrid_V(iVar)
    enddo

  end subroutine set_regrid_var_names
  !============================================================================
  logical function do_amr_now()

    ! Called after the time step (tSimulation and iStep already advanced).

    use ModGITM, only: Dt
    use ModTime, only: tSimulation, iStep
    !--------------------------------------------------------------------------
    do_amr_now = .false.
    if (.not. DoAmr) RETURN
    if (DnAmr > 0) then
      if (mod(iStep, DnAmr) == 0) do_amr_now = .true.
    endif
    if (DtAmr > 0.0) then
      if (floor((tSimulation - Dt)/DtAmr) /= floor(tSimulation/DtAmr)) &
        do_amr_now = .true.
    endif

  end function do_amr_now
  !============================================================================
  subroutine gitm_amr

    use UABATL_lib, only: set_amr_criteria, regrid_batl, message_pass_cell, &
                          IsNewDecomposition, iAmrChange_B, AmrMoved_, &
                          MaxBlock, MinI, MaxI, MinJ, MaxJ, MinK, MaxK
    use ModGITM, only: iProc, Altitude_GB, AltitudeColumn_G
    use ModSizeGitm, only: nBlocks, Unused_B, iNewGrid
    use ModGitmBatl, only: sync_block_info, fix_cube_ghost, write_grid_summary, &
                           sync_subsolar
    use ModTime, only: CurrentTime
    use ModGITM, only: iCommGITM
    use ModMpi
    use ModInputs, only: UseTopography, iDebugLevel, Is1D
    use ModGitmGeometry, only: set_block_geometry

    real, allocatable :: Crit_IB(:, :)
    integer :: iBlock, iLon, iLat, nBlockChanged, iCrit, iError
    integer :: iTime_I(7)
    real :: CritMax_I(max(1, nCritGitm))
    character(len=20) :: NameWhen, String
    character(len=300) :: StringCrit
    character(len=*), parameter :: NameSub = 'gitm_amr'
    !--------------------------------------------------------------------------
    call start_timing(NameSub)
    if (UseTopography) call stop_gitm(NameSub// &
                                      ': AMR cannot be used with topography')
    if (Is1D) call stop_gitm(NameSub//': AMR cannot be used in 1D')
    if (mod(nLons, 2) /= 0 .or. mod(nLats, 2) /= 0) call stop_gitm(NameSub// &
      ': AMR needs even nLons and nLats (Config.pl -g)')
    call set_regrid_var_names

    ! GITM criteria of the current blocks
    allocate(Crit_IB(max(1, nCritGitm), MaxBlock))
    Crit_IB = 0.0
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      call calc_block_criteria(iBlock, Crit_IB(:, iBlock))
    enddo

    ! Packed prognostic state of the current blocks
    allocate(Regrid_VGB(nVarRegrid, MinI:MaxI, MinJ:MaxJ, MinK:MaxK, MaxBlock))
    Regrid_VGB = 0.0
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      call pack_block(iBlock)
    enddo

    ! Let BATL decide which blocks to refine and coarsen ('all': geometric
    ! and physics criteria), then adapt the tree, move the data and balance
    ! the load (equal weight per block)
    ! Largest value of each GITM criterion (for the summary line)
    CritMax_I = -huge(1.0)
    do iBlock = 1, nBlocks
      if (Unused_B(iBlock)) cycle
      CritMax_I(1:nCritGitm) = max(CritMax_I(1:nCritGitm), &
                                   Crit_IB(1:nCritGitm, iBlock))
    enddo
    if (nCritGitm > 0) call MPI_ALLREDUCE(MPI_IN_PLACE, CritMax_I, &
      nCritGitm, MPI_REAL, MPI_MAX, iCommGITM, iError)

    ! A processor that gets its first blocks now has an old subsolar point
    ! (see sync_subsolar), and it may become iProcFirst: copy the current
    ! one while iProcFirst is still a processor with blocks
    call sync_subsolar

    call set_amr_criteria(nVarRegrid, Regrid_VGB, nCritGitm, &
                          Crit_IB(1:nCritGitm, :), TypeAmrIn='all')
    call regrid_batl(nVarRegrid, Regrid_VGB)

    if (IsNewDecomposition) then

      ! Coarsening can leave processors without blocks; that is allowed
      ! (topography, which needs a block on every processor, is not used
      ! with AMR)

      ! New block usage and coordinates
      call sync_block_info
      iNewGrid = iNewGrid + 1

      ! Ghost cells of the packed state on the new grid
      call message_pass_cell(nVarRegrid, Regrid_VGB, nProlongOrderIn=1)
      call fix_cube_ghost(nVarRegrid, Regrid_VGB)

      nBlockChanged = 0
      do iBlock = 1, nBlocks
        if (Unused_B(iBlock)) cycle
        if (iAmrChange_B(iBlock) < AmrMoved_) then
          ! Only the ghost cells of a block that stayed
          call unpack_block(iBlock, DoGhostOnly=.true.)
          cycle
        endif
        nBlockChanged = nBlockChanged + 1

        ! Static geometry and magnetic field of the new block
        do iLat = -1, nLats + 2
          do iLon = -1, nLons + 2
            Altitude_GB(:, iLon, iLat, iBlock) = AltitudeColumn_G
          enddo
        enddo
        call set_block_geometry(iBlock)
        call init_b0_block(iBlock)

        call unpack_block(iBlock, DoGhostOnly=.false.)
      enddo

      call init_heating_efficiency

      ! Ghost cells (and the pole flip of the vectors) of the GITM state
      call exchange_messages_sphere
      call calc_pressure

      ! HME and file tides of the new blocks (their interpolation indices
      ! and point lists depend on the blocks)
      call tides_after_regrid

      if (iDebugLevel > 1) write(*, *) NameSub, ': iProc, nBlocks, changed=', &
        iProc, count(.not. Unused_B(1:nBlocks)), nBlockChanged
    endif

    ! One summary line on every AMR step, also when nothing changed. The
    ! criteria were computed on the grid before this step.
    call time_real_to_int(CurrentTime, iTime_I)
    write(NameWhen, '(i4.4,"-",i2.2,"-",i2.2," ",i2.2,":",i2.2,":",i2.2)') &
      iTime_I(1:6)
    if (IsNewDecomposition) then
      StringCrit = 'changed; max criteria:'
    else
      StringCrit = 'unchanged; max criteria:'
    endif
    do iCrit = 1, nCritGitm
      write(String, '(es10.3)') CritMax_I(iCrit)
      StringCrit = trim(StringCrit)//' '//trim(NameCritGitm_I(iCrit))// &
        '='//trim(adjustl(String))
    enddo
    call write_grid_summary(trim(NameWhen), trim(StringCrit))

    deallocate(Regrid_VGB, Crit_IB)
    call end_timing(NameSub)

  end subroutine gitm_amr
  !============================================================================
  subroutine pack_block(iBlock)

    use ModGITM, only: Rho, Temperature, ITemperature, eTemperature, &
                       Velocity, IVelocity, IVelocityPar, VerticalVelocity, &
                       NDensityS, IDensityS, TempUnit, MeanMajorMass
    use ModPlanet, only: nSpecies, nSpeciesTotal, nIons

    integer, intent(in) :: iBlock
    integer :: iL, i, iVar
    !--------------------------------------------------------------------------
    ! Every cell, so the 'error' criteria see the altitude ghost cells too
    Regrid_VGB(iVarRho, :, :, :, iBlock) = Rho(:, :, :, iBlock)
    Regrid_VGB(iVarTemp, :, :, :, iBlock) = Temperature(:, :, :, iBlock)
    Regrid_VGB(iVarITemp, :, :, :, iBlock) = ITemperature(:, :, :, iBlock)
    Regrid_VGB(iVarETemp, :, :, :, iBlock) = eTemperature(:, :, :, iBlock)
    do i = 1, 3
      Regrid_VGB(iVarVel + i - 1, :, :, :, iBlock) = Velocity(:, :, :, i, iBlock)
      Regrid_VGB(iVarIVel + i - 1, :, :, :, iBlock) = IVelocity(:, :, :, i, iBlock)
      Regrid_VGB(iVarIVelPar + i - 1, :, :, :, iBlock) = &
        IVelocityPar(:, :, :, i, iBlock)
    enddo
    do i = 1, nSpecies
      Regrid_VGB(iVarVertVel + i - 1, :, :, :, iBlock) = &
        VerticalVelocity(:, :, :, i, iBlock)
    enddo
    do i = 1, nSpeciesTotal
      Regrid_VGB(iVarNDens + i - 1, :, :, :, iBlock) = NDensityS(:, :, :, i, iBlock)
    enddo
    do i = 1, nIons
      Regrid_VGB(iVarIDens + i - 1, :, :, :, iBlock) = IDensityS(:, :, :, i, iBlock)
    enddo
    Regrid_VGB(iVarTempUnit, :, :, :, iBlock) = TempUnit(:, :, :, iBlock)
    Regrid_VGB(iVarMeanMass, :, :, :, iBlock) = MeanMajorMass(:, :, :, iBlock)

    ! The altitude ghost layers, stored at i = 1..4 of the extra variables
    do iL = 1, 4
      do iVar = 1, nVarBase
        Regrid_VGB(nVarBase + iVar, iL, :, :, iBlock) = &
          Regrid_VGB(iVar, iAltGhost_I(iL), :, :, iBlock)
      enddo
    enddo

  end subroutine pack_block
  !============================================================================
  subroutine unpack_block(iBlock, DoGhostOnly)

    ! Copy the packed state back into the GITM arrays of block iBlock:
    ! every cell for a new (refined, coarsened or moved) block, only the
    ! horizontal ghost cells for a block that did not change (its neighbors
    ! may have). Afterwards every block has the same, freshly passed ghost
    ! cells, so the result does not depend on which blocks moved.

    use ModGITM, only: Rho, Temperature, ITemperature, eTemperature, &
                       Velocity, IVelocity, IVelocityPar, VerticalVelocity, &
                       NDensityS, IDensityS, TempUnit, MeanMajorMass
    use ModPlanet, only: nSpecies, nSpeciesTotal, nIons

    integer, intent(in) :: iBlock
    logical, intent(in) :: DoGhostOnly

    integer :: iL, i, iVar
    logical :: Use_G(-1:nLons + 2, -1:nLats + 2)
    !--------------------------------------------------------------------------
    ! The altitude ghost layers back into place (the physical cells and the
    ! horizontal ghost cells come from regrid_batl and message_pass_cell)
    do iL = 1, 4
      do iVar = 1, nVarBase
        Regrid_VGB(iVar, iAltGhost_I(iL), :, :, iBlock) = &
          Regrid_VGB(nVarBase + iVar, iL, :, :, iBlock)
      enddo
    enddo

    ! Columns to copy
    Use_G = .true.
    if (DoGhostOnly) Use_G(1:nLons, 1:nLats) = .false.

    call copy_var(Rho(:, :, :, iBlock), iVarRho)
    call copy_var(Temperature(:, :, :, iBlock), iVarTemp)
    call copy_var(ITemperature(:, :, :, iBlock), iVarITemp)
    call copy_var(eTemperature(:, :, :, iBlock), iVarETemp)
    do i = 1, 3
      call copy_var(Velocity(:, :, :, i, iBlock), iVarVel + i - 1)
      call copy_var(IVelocity(:, :, :, i, iBlock), iVarIVel + i - 1)
      call copy_var(IVelocityPar(:, :, :, i, iBlock), iVarIVelPar + i - 1)
    enddo
    do i = 1, nSpecies
      call copy_var(VerticalVelocity(:, :, :, i, iBlock), iVarVertVel + i - 1)
    enddo
    do i = 1, nSpeciesTotal
      call copy_var(NDensityS(:, :, :, i, iBlock), iVarNDens + i - 1)
    enddo
    do i = 1, nIons
      call copy_var(IDensityS(:, :, :, i, iBlock), iVarIDens + i - 1)
    enddo
    call copy_var(TempUnit(:, :, :, iBlock), iVarTempUnit)
    call copy_var(MeanMajorMass(:, :, :, iBlock), iVarMeanMass)

  contains
    !==========================================================================
    subroutine copy_var(Var_G, iVar)

      real, intent(inout) :: Var_G(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2)
      integer, intent(in) :: iVar
      integer :: iLon, iLat
      !------------------------------------------------------------------------
      do iLat = -1, nLats + 2
        do iLon = -1, nLons + 2
          if (Use_G(iLon, iLat)) &
            Var_G(:, iLon, iLat) = Regrid_VGB(iVar, :, iLon, iLat, iBlock)
        enddo
      enddo

    end subroutine copy_var
    !==========================================================================
  end subroutine unpack_block
  !============================================================================
  subroutine calc_block_criteria(iBlock, Crit_I)

    ! One value per GITM criterion for block iBlock: the maximum over the
    ! physical cells. Horizontal gradients use central differences with
    ! the ghost cells.

    use ModGITM, only: Temperature, TempUnit, Rho, IDensityS, &
                       EField, &
                       ElectronEnergyFluxDiffuse, ElectronEnergyFluxWave, &
                       ElectronEnergyFluxMono
    use ModPlanet, only: ie_
    use ModGITM, only: iEast_, iNorth_

    integer, intent(in) :: iBlock
    real, intent(out) :: Crit_I(:)

    integer :: iCrit
    real :: Var_G(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2)
    !--------------------------------------------------------------------------
    Crit_I = 0.0
    do iCrit = 1, nCritGitm
      select case (NameCritGitm_I(iCrit))
      case ('gradt')
        Var_G = Temperature(:, :, :, iBlock)*TempUnit(:, :, :, iBlock)
        Crit_I(iCrit) = max_grad(Var_G)
      case ('gradlogrho')
        Var_G = log(max(Rho(:, :, :, iBlock), 1e-30))
        Crit_I(iCrit) = max_grad(Var_G)
      case ('gradlogne')
        Var_G = log(max(IDensityS(:, :, :, ie_, iBlock), 1.0))
        Crit_I(iCrit) = max_grad(Var_G)
      case ('aurora')
        Crit_I(iCrit) = maxval( &
                        ElectronEnergyFluxDiffuse(1:nLons, 1:nLats, iBlock) &
                        + ElectronEnergyFluxWave(1:nLons, 1:nLats, iBlock) &
                        + ElectronEnergyFluxMono(1:nLons, 1:nLats, iBlock))
      case ('efield')
        ! V/m -> mV/m
        Crit_I(iCrit) = 1000.0*sqrt(maxval( &
                                    EField(1:nAlts, 1:nLons, 1:nLats, iEast_, iBlock)**2 &
                                    + EField(1:nAlts, 1:nLons, 1:nLats, iNorth_, iBlock)**2))
      end select
    enddo

  contains
    !==========================================================================
    real function max_grad(Var_G)
      use ModGitmGeometry, only: iDirJ_, iDirK_, CellLength_GDB

      ! Maximum over the physical cells of the horizontal gradient
      ! magnitude, per km. dLonDist_GB and dLatDist_GB are half of the
      ! distance between the neighbors on the two sides.

      real, intent(in) :: Var_G(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2)
      integer :: iAlt, iLon, iLat
      real :: GradE, GradN
      !------------------------------------------------------------------------
      max_grad = 0.0
      do iLat = 1, nLats
        do iLon = 1, nLons
          do iAlt = 1, nAlts
            GradE = (Var_G(iAlt, iLon + 1, iLat) - Var_G(iAlt, iLon - 1, iLat)) &
                    /(2*CellLength_GDB(iAlt, iLon, iLat, iDirJ_, iBlock))
            GradN = (Var_G(iAlt, iLon, iLat + 1) - Var_G(iAlt, iLon, iLat - 1)) &
                    /(2*CellLength_GDB(iAlt, iLon, iLat, iDirK_, iBlock))
            max_grad = max(max_grad, GradE**2 + GradN**2)
          enddo
        enddo
      enddo
      ! 1/m -> 1/km
      max_grad = 1000.0*sqrt(max_grad)

    end function max_grad
    !==========================================================================
  end subroutine calc_block_criteria
  !============================================================================
end module ModGitmAmr
