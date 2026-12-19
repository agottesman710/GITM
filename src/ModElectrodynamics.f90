! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModElectrodynamics

  use ModSizeGitm
  use ModIEGITM

  ! Stage A layout: GITM-grid arrays are (alt, lon, lat, [n,] iBlock) and
  ! 2D arrays (lon, lat, iBlock); all allocated in init_mod_electrodynamics
  ! (called from init_grid) with nBlocksMax. The *MC arrays live on the
  ! magnetic dynamo grid and are unchanged.

  ! This is the divergence of the Neutral wind current
  ! (1:nAlts, -1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable :: DivJu(:, :, :, :)

  ! This is the height integral of the divergence
  ! (-1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable :: DivJuAlt(:, :, :)

  ! This is the field-line integral of the conductance and divergence
  ! (-1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable, dimension(:, :, :) :: &
    HallFieldLine, PedersenFieldLine, DivJuFieldLine, LengthFieldLine

  ! This is the field-line integral of the conductance and divergence
  ! (-1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable, dimension(:, :, :) :: &
    SigmaPP, SigmaLL, SigmaHH, SigmaCC, SigmaPL, SigmaLP, &
    KDpm, KDlm, Kpm, Klm
  ! (-1:nAlts+2, -1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable, dimension(:, :, :, :) :: ed1, ed2, je1, je2

  ! Field-line trace weights of the default trace (UseNewTrace = F): the
  ! integral of f along the field line from the bottom of column (iLon, iLat)
  ! is sum(TraceWeight_GB(:, iLon, iLat, iBlock)*f(1:nAlts, iLon, iLat)), and
  ! its length is TraceLength_GB. The trace depends only on the grid and the
  ! time independent magnetic field (get_magfield), so calc_trace_weights
  ! runs again only when the grid changes (iTraceGrid /= iNewGrid).
  ! (1:nAlts, -1:nLons+2, -1:nLats+2, nBlocksMax), (-1:nLons+2, -1:nLats+2,
  ! nBlocksMax)
  real, allocatable :: TraceWeight_GB(:, :, :, :), TraceLength_GB(:, :, :)
  integer :: iTraceGrid = -1

  ! This is the field aligned integral in magnetic coordinates
  real, dimension(:, :), allocatable :: DivJuFieldLineMC

  ! These are the conductances in magnetic coordinates
  real, dimension(:, :), allocatable :: SigmaHallMC
  real, dimension(:, :), allocatable :: SigmaPedersenMC

  real, dimension(:, :), allocatable :: SigmaPPMC
  real, dimension(:, :), allocatable :: SigmaLLMC
  real, dimension(:, :), allocatable :: SigmaHHMC
  real, dimension(:, :), allocatable :: SigmaCCMC
  real, dimension(:, :), allocatable :: SigmaPLMC
  real, dimension(:, :), allocatable :: SigmaLPMC
  real, dimension(:, :), allocatable :: AverageMC

  real, dimension(:, :), allocatable :: KDpmMC, kpmMC
  real, dimension(:, :), allocatable :: KDlmMC, klmMC
! New parameters
  real, dimension(:, :), allocatable :: SigmaCowlingMC
  real, dimension(:, :), allocatable :: dSigmaCowlingdpMC
  real, dimension(:, :), allocatable :: dSigmaLLdpMC
  real, dimension(:, :), allocatable :: dKDlmdpMC
  real, dimension(:, :), allocatable :: Ed1new
  real, dimension(:, :), allocatable :: Ed2new
!
  ! These are the magnetic coordinates
  real, dimension(:, :), allocatable :: MagLatMC
  real, dimension(:, :), allocatable :: MagLocTimeMC
  real, dimension(:, :), allocatable :: MagLonMC
  real, dimension(:, :), allocatable :: GeoLonMC
  real, dimension(:, :), allocatable :: GeoLatMC

  real, dimension(:, :), allocatable :: MagBufferMC
  real, dimension(:, :), allocatable :: LengthMC

  real, dimension(:, :), allocatable :: &
    solver_a_mc, solver_b_mc, solver_c_mc, solver_d_mc, solver_e_mc, &
    solver_s_mc, deltalmc, deltapmc, &
    dSigmaLLdlMC, dSigmaLPdlMC, dSigmaPLdpMC, dSigmaPPdpMC, &
    dKDpmdpMC, dKDlmdlMC, DynamoPotentialMC, &
    dKpmdpMC, dKlmdlMC

  real, dimension(:, :), allocatable :: oldpotmc, FullPotentialMC

  real, dimension(:), allocatable :: &
    x, y, rhs, b, d_I, e_I, e1_I, f_I, f1_I

  integer :: nMagLats = 140  ! 1 degrees
  integer :: nMagLons = 90  ! 4 degrees
  real :: MagLatRes = 0.5
  real :: MagLonRes = 4.0

  ! Dynamo solver latitude-boundary state (see UA_calc_electrodynamics).
  ! iLatSolveStart/End are the solver-domain boundary indices, shared with
  ! matvec_gitm. PrevLatBoundOffset persists across timesteps for smoothing.
  integer :: iLatSolveStart, iLatSolveEnd
  real :: PrevLatBoundOffset = -1.0

  ! Poleward latitude of the dynamo solve domain (deg). Exported to
  ! get_potential so the convection<->dynamo blend tracks the dynamic
  ! solve boundary instead of the fixed DynamoHighLatBoundary.
  real :: DynamoSolveLatBound = -1.0

  !----------------------------------------------------------------------
  ! These are in geographic coordinates :

  ! (-1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable, dimension(:, :, :) :: &
    HallConductance, PedersenConductance

  ! (-1:nAlts+2, -1:nLons+2, -1:nLats+2, nBlocksMax)
  real, allocatable, dimension(:, :, :, :) :: &
    Sigma_0, Sigma_Pedersen, Sigma_Hall

  ! (-1:nAlts+2, -1:nLons+2, -1:nLats+2, 3, nBlocksMax)
  real, allocatable, dimension(:, :, :, :, :) :: &
    UxB, Ju

  ! (-1:nAlts+2, -1:nLons+2, -1:nLats+2, 3, 3, nBlocksMax)
  real, allocatable :: SigmaR(:, :, :, :, :, :)

  ! --------------------------------------------------------------------
  ! For ext/Electrodynamics
  ! --------------------------------------------------------------------

  logical :: didInitGetPotential = .false.
  type(ieModel), allocatable :: IEModel_

contains
  !=========================================================================
  subroutine init_mod_electrodynamics

    ! Allocate the GITM-grid arrays (zero-initialized, as the former static
    ! storage was).

    if (allocated(DivJu)) RETURN

    allocate(DivJu(1:nAlts, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    DivJu = 0.0

    allocate(DivJuAlt(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(HallFieldLine(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(PedersenFieldLine(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(DivJuFieldLine(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(LengthFieldLine(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    DivJuAlt = 0.0
    HallFieldLine = 0.0
    PedersenFieldLine = 0.0
    DivJuFieldLine = 0.0
    LengthFieldLine = 0.0

    allocate(SigmaPP(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(SigmaLL(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(SigmaHH(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(SigmaCC(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(SigmaPL(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(SigmaLP(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(KDpm(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(KDlm(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(Kpm(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(Klm(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    SigmaPP = 0.0
    SigmaLL = 0.0
    SigmaHH = 0.0
    SigmaCC = 0.0
    SigmaPL = 0.0
    SigmaLP = 0.0
    KDpm = 0.0
    KDlm = 0.0
    Kpm = 0.0
    Klm = 0.0

    allocate(ed1(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(ed2(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(je1(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(je2(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    ed1 = 0.0
    ed2 = 0.0
    je1 = 0.0
    je2 = 0.0

    allocate(TraceWeight_GB(1:nAlts, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(TraceLength_GB(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    TraceWeight_GB = 0.0
    TraceLength_GB = 0.0
    iTraceGrid = -1

    allocate(HallConductance(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(PedersenConductance(-1:nLons + 2, -1:nLats + 2, nBlocksMax))
    HallConductance = 0.0
    PedersenConductance = 0.0

    allocate(Sigma_0(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(Sigma_Pedersen(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    allocate(Sigma_Hall(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, nBlocksMax))
    Sigma_0 = 0.0
    Sigma_Pedersen = 0.0
    Sigma_Hall = 0.0

    allocate(UxB(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    allocate(Ju(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, nBlocksMax))
    UxB = 0.0
    Ju = 0.0

    allocate(SigmaR(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3, 3, nBlocksMax))
    SigmaR = 0.0

  end subroutine init_mod_electrodynamics
  !=========================================================================
  subroutine clean_mod_electrodynamics

    if (.not. allocated(DivJu)) RETURN
    deallocate(DivJu, DivJuAlt, HallFieldLine, PedersenFieldLine, &
               DivJuFieldLine, LengthFieldLine)
    deallocate(SigmaPP, SigmaLL, SigmaHH, SigmaCC, SigmaPL, SigmaLP, &
               KDpm, KDlm, Kpm, Klm)
    deallocate(ed1, ed2, je1, je2)
    deallocate(TraceWeight_GB, TraceLength_GB)
    iTraceGrid = -1
    deallocate(HallConductance, PedersenConductance)
    deallocate(Sigma_0, Sigma_Pedersen, Sigma_Hall)
    deallocate(UxB, Ju, SigmaR)

  end subroutine clean_mod_electrodynamics
  !=========================================================================
end module ModElectrodynamics
