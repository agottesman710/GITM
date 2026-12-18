!  Copyright (C) 2002 Regents of the University of Michigan,
!  portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf

module UA_wrapper

  ! Wrapper for GITM Upper Atmosphere (UA) component

  use ModUtilities, ONLY: CON_stop, CON_set_do_test

  implicit none
  save

  private ! except

  public:: UA_set_param
  public:: UA_init_session
  public:: UA_run
  public:: UA_save_restart
  public:: UA_finalize
  public:: UA_synchronize_refinement

  ! IE Coupler:
  public :: UA_get_info_for_ie
  public :: UA_get_for_ie
  public :: UA_put_from_ie

  ! GM Coupler (not implemented in this version of GITM):
  public :: UA_get_for_gm
  public :: UA_get_grid_info
  public :: UA_find_points

  ! Variables for UA-IE coupling:
  integer :: iSizeIeHemi, jSizeIeHemi ! Size of IE grid for 1 hemisphere.

  ! CON_coupler_points
  ! These are not called anywhere, should not be public.
  !public:: UA_find_points
  !public:: UA_get_grid_info

  ! GM coupler
  ! These are disabled for the time being:
  !public:: UA_get_for_gm
  !public:: UA_put_from_gm

  ! Are not called; should not be public:
  !public:: UA_put_from_gm_dt
  !public:: UA_put_from_gm_init

contains

  !============================================================================
  subroutine UA_set_param(CompInfo, TypeAction)

    use ModInputs, only: cInputText, iLineOffsetReadParam, nLineReadParam
    use ModReadParam, only: read_text, n_line_read, i_line_read

    use ModTime, ONLY: StartTime, tSimulation, CurrentTime
    use ModInputs, only: iStartTime, IsFramework, iOutputUnit_, set_defaults, &
                         nInputLines, DynamoHighLatBoundary
    use ModTimeConvert, ONLY: time_real_to_int
    use CON_physics, ONLY: get_time
    use ModIoUnit
    use ModProcUA
    use ModGITM, only: iCommGITM, nProcs, iProcGITM => iProc
    use ModPlanet, only: init_planet
    use CON_comp_info
    use ModUtilities, ONLY: check_dir

    character(len=*), parameter :: NameSub = 'UA_set_param'

    ! Arguments
    type(CompInfoType), intent(inout):: CompInfo   ! Information for this comp.
    character(len=*), intent(in)    :: TypeAction ! What to do

    integer :: iError

    iError = 0

    !-------------------------------------------------------------------------
    select case (TypeAction)
    case ('VERSION')

      call put(CompInfo, &
               Use=.true., &
               NameVersion='Global Iono-Thermo Model (Ridley)', &
               Version=2.0)

    case ('MPI')

      call get(CompInfo, iComm=iComm, iProc=iProc, nProc=nProc)

      iCommGITM = iComm
      iProcGITM = iProc
      nProcs = nProc

      if (iProc == 0) then
        call check_dir("UA/DataIn")
        call check_dir("UA/data")
        call check_dir("UA/restartOUT")
      endif

      IsFramework = .true.

      call init_planet
      call set_defaults

    case ('READ')

      ! ModReadParam is positioned on the UA section by CON
      iLineOffsetReadParam = i_line_read()
      nLineReadParam = n_line_read()
      call read_text(cInputText)
      cInputText(n_line_read() + 1) = "#END"
      nInputLines = n_line_read() + 1

      call set_inputs

      ! Parameters required for SWMF coupling:
      DynamoHighLatBoundary = 88.0

    case ('CHECK')

      iError = 0

    case ('STDOUT')

      !     iUnitStdOut=STDOUT_
      !     if(nProc==1)then
      !        StringPrefix='UA:'
      !     else
      !        write(StringPrefix,'(a,i3.3,a)')'UA',iProc,':'
      !     end if

    case ('FILEOUT')

      call get(CompInfo, iUnitOut=iOutputUnit_)
      !     StringPrefix=''

    case ('GRID')

      call UA_set_grid

    case default

      call CON_stop(NameSub//' UA_ERROR: invalid TypeAction='//TypeAction)

    end select

    if (iError /= 0) &
      call CON_stop(NameSub//' UA_ERROR in TypeAction='//TypeAction)

  end subroutine UA_set_param

  !============================================================================

  subroutine UA_set_grid

    ! The grid descriptor of UA: GITM's BATL block tree (rlonlat, or the
    ! cubed sphere with #GRIDCUBE), as BATSRUS' GM_set_grid. Called on all
    ! processors after UA_init_session, when the grid exists. The root
    ! decomposition is set by the root processor of UA and broadcast; the
    ! refined blocks (#GRIDLEVEL, AMR) come from the local decomposition
    ! (synchronize_refinement, also later by UA_synchronize_refinement).
    ! Generalized coordinates are BATL's: radius (m), longitude (or the
    ! panel coordinate of the cube), latitude (rad).

    use CON_coupler, ONLY: done_dd_init, init_decomposition, &
                           set_coord_system, is_proc, is_proc0, &
                           bcast_decomposition, UA_
    use CON_grid_storage, ONLY: synchronize_refinement
    use UA_domain_decomposition, ONLY: UA_Domain, &
                                       UA_get_root_decomposition, UA_update_local_decomposition
    use UABATL_lib, ONLY: CoordMin_D, CoordMax_D, nDim
    use ModGitmGeometry, ONLY: IsLonLatGrid

    character(len=12) :: TypeGeometry
    real :: Coord1_I(2), Coord2_I(2), Coord3_I(2)
    logical :: DoTest, DoTestMe
    character(len=*), parameter :: NameSub = 'UA_set_grid'
    !--------------------------------------------------------------------------
    call CON_set_do_test(NameSub, DoTest, DoTestMe)

    if (done_dd_init(UA_)) RETURN

    call init_decomposition(UA_, UA_, 3, .true.)

    ! The values are set on the processors of UA (broadcast from its root)
    TypeGeometry = 'rlonlat'
    Coord1_I = 0.0; Coord2_I = 0.0; Coord3_I = 0.0
    if (is_proc(UA_)) then
      if (.not. IsLonLatGrid) TypeGeometry = 'cubedsphere6'
      Coord1_I = [CoordMin_D(1), CoordMax_D(1)]
      if (nDim > 1) then
        Coord2_I = [CoordMin_D(2), CoordMax_D(2)]
        Coord3_I = [CoordMin_D(3), CoordMax_D(3)]
      endif
    endif
    call set_coord_system(UA_, &
                          TypeCoord='GEO', &
                          UnitX=1.0, &
                          TypeGeometry=TypeGeometry, &
                          Coord1_I=Coord1_I, &
                          Coord2_I=Coord2_I, &
                          Coord3_I=Coord3_I)

    if (is_proc(UA_)) then
      call init_decomposition(UA_Domain, UA_, 3, .true.)
      call UA_update_local_decomposition(DoInit=.true.)
      UA_Domain%IsLocal = .true.
    endif

    if (is_proc0(UA_)) call UA_get_root_decomposition(UA_)

    call bcast_decomposition(UA_)

    call synchronize_refinement(UA_, UA_Domain)

    if (DoTestMe) write(*, *) NameSub//': TypeGeometry=', TypeGeometry

  end subroutine UA_set_grid

  !============================================================================

  subroutine UA_synchronize_refinement(iProc0, iCommUnion)

    ! Bring the CON grid descriptor up to date after GITM's AMR (as
    ! GM_synchronize_refinement). Collective on iCommUnion.

    use CON_coupler, ONLY: is_proc, UA_
    use CON_grid_storage, ONLY: synchronize_refinement
    use UA_domain_decomposition, ONLY: UA_Domain, &
                                       UA_update_local_decomposition

    integer, intent(in) :: iProc0, iCommUnion
    !--------------------------------------------------------------------------
    if (is_proc(UA_)) call UA_update_local_decomposition

    call synchronize_refinement(UA_, UA_Domain, iProc0, iCommUnion)

  end subroutine UA_synchronize_refinement

  !============================================================================

  subroutine UA_init_session(iSession, SWMFTime)
    use ModTimeConvert, ONLY: TimeType
    use CON_physics, ONLY: get_time
    use ModTime, ONLY: StartTime, EndTime, iTimeArray, CurrentTime, tSimulation

    real, intent(in)    :: SWMFTime
    integer, intent(in) :: iSession

    type(TimeType) :: TimeSwmfEnd
    logical :: IsFirstTime = .true.

    ! Debug variables:
    integer, dimension(7) :: iTimeDebug
    logical :: DoTest, DoTestMe
    character(len=*), parameter :: NameSub = 'UA_init_session'
    !-------------------------------------------------------------------------
    call CON_set_do_test(NameSub, DoTest, DoTestMe)

    if (DoTest) write(*, *) &
      NameSub//' called; IsFirstTime = ', IsFirstTime

    if (IsFirstTime) then

      ! Start GITM timing
      call start_timing('GITM')

      ! Set time related variables for UA
      call get_time(tStartOut=StartTime)
      call get_time(TimeEndOut=TimeSwmfEnd)

      ! Get times as real numbers:
      EndTime = TimeSwmfEnd%Time  ! End time as a real.
      ! GITM's clock: update_time does CurrentTime = StartTime + tSimulation,
      ! so tSimulation must track the framework time too.
      tSimulation = SWMFTime
      CurrentTime = StartTime + SWMFTime
      ! iTimeArray is the CURRENT date/time.
      ! on a restart, StartTime is earlier and initialize_gitm does not refresh it.
      call time_real_to_int(CurrentTime, iTimeArray) ! get time as integers

      if (DoTest) then
        write(*, *) NameSub//' Timing for UA (floating point):'
        write(*, *) NameSub//' Start time   = ', StartTime
        write(*, *) NameSub//' End time     = ', EndTime
        write(*, *) NameSub//' Current time = ', CurrentTime

        write(*, *) NameSub//' Timing for UA (integer datetime):'
        write(*, '(a, 7i5)') NameSub//' Start time   = ', iTimeArray
        call time_real_to_int(EndTime, iTimeDebug)
        write(*, '(a, 7i5)') NameSub//' End time     = ', iTimeDebug
        call time_real_to_int(CurrentTime, iTimeDebug)
        write(*, '(a, 7i5)') NameSub//' Current time = ', iTimeDebug
      endif

      call fix_vernal_time

      call initialize_gitm(CurrentTime)
      call write_output(.false.)

      IsFirstTime = .false.
      call end_timing('GITM')

    endif

  end subroutine UA_init_session

  !==========================================================================

  subroutine UA_run(SWMFTime, SWMFTimeLimit)

    use ModGITM
    use ModTime
    use ModInputs, only: iDebugLevel, Is1D
    use ModTimeConvert, ONLY: time_real_to_int, n_day_of_year
    use ModGitmAmr, only: do_amr_now, gitm_amr

    save

    real, intent(in)    :: SWMFTimeLimit
    real, intent(inout) :: SWMFTime

    integer :: index, lat, long, s, i, j, a, k, jj
    logical :: done, status_ok
    integer :: ierror, CLAWiter, n
    real    :: maxi, tt
    integer :: time_array(7)
    logical :: exist, IsDone

    tSimulation = SWMFTime
    CurrentTime = StartTime + SWMFTime
    EndTime = StartTime + SWMFTimeLimit

    call start_timing('GITM')

    if (iDebugLevel > 1) then
      call time_real_to_int(CurrentTime, time_array)
      write(*, "(a,i5,5i3,i3)") "> Running UA from time : ", time_array(1:7)
    endif

    call calc_pressure

    Dt = 1.e32

    call calc_timestep_vertical
    if (.not. Is1D) call calc_timestep_horizontal

    if (iDebugLevel > 1) write(*, "(a,f13.5)") "> UA_run Dt : ", Dt

    call advance

    iStep = iStep + 1

    call write_output(.false.)

    ! Adapt the grid (#DOAMR)
    if (do_amr_now()) call gitm_amr

    SWMFTime = CurrentTime - StartTime

    call end_timing('GITM')

  end subroutine UA_run

  !==========================================================================

  subroutine UA_save_restart(TimeSimulation)

    use ModInputs

    real, intent(in) :: TimeSimulation

    character(len=*), parameter :: NameSub = 'UA_save_restart'
    !--------------------------------------------------------------------------
    call write_restart("UA/restartOUT/")

  end subroutine UA_save_restart

  !==========================================================================

  subroutine UA_finalize(TimeSimulation)

    real, intent(in) :: TimeSimulation

    character(len=*), parameter :: NameSub = 'UA_finalize'
    !--------------------------------------------------------------------------
    call finalize_gitm

  end subroutine UA_finalize

  !============================================================================
  subroutine UA_get_info_for_ie(nVar, nVarSpec, nEngUA, NameVar_V, &
                                NameVarSpec_V, nMagLat, nMagLon, EngUA)
    ! Get number and names of variables for IE to UA coupling.
    ! UA reports what variables it needs here.
    ! IE will use this info to fill buffers appropriately.

    use ModElectrodynamics, ONLY: MagLatRes, MagLonRes
    use ModInputs, only: DynamoHighLatBoundary, UseDiffuseAurora, &
                         UseMonoAurora, UseWaveAurora, UseIonAurora, UseSpectrumAurora
    use ModSources, only: ED_N_Energies, ED_Energies

    integer, intent(out) :: nVar, nVarSpec, nEngUA
    integer, intent(out), optional :: nMagLat, nMagLon
    real, intent(out), optional :: EngUA(:)
    character(len=*), intent(out), optional :: NameVar_V(:), NameVarSpec_V(:)

    integer :: i
    logical :: DoTest, DoTestMe
    character(len=*), parameter :: NameSub = 'UA_get_info_for_ie'
    !-------------------------------------------------------------------------

    call CON_set_do_test(NameSub, DoTest, DoTestMe)

    ! Right now, nVar = pot + 2 vars for each type of aurora that is enabled
    nVar = 1 + 2*COUNT((/UseDiffuseAurora, UseMonoAurora, UseWaveAurora, &
                         UseIonAurora/))
    ! When using full spectrum precipitation, no need to get diffuse precip
    ! if mono is enabled, then multiply by nEng
    ! nVar = 1 + 2 * nAuroraEng * COUNT((/UseMonoAurora, UseIonAurora/) + &
    !               2 * COUNT((/UseWaveAurora/))
    ! This isn't actually correct because you could have mono turned off and
    ! Diffuse turned on
    ! Also will want a separate nVar and NameVar Length???
    i = 2
    if (present(NameVar_V)) then
      NameVar_V(1) = 'pot'
      if (UseDiffuseAurora) then
!        NameVar_V(i:i+1) = (/'DiffEeFlux', 'DiffEaveE'/)
        NameVar_V(i:i + 1) = (/'def', 'dae'/)
        i = i + 2
      endif
      if (UseMonoAurora) then
!        NameVar_V(i:i+1) = (/'MonoeFlux', 'MonoaveE'/)
        NameVar_V(i:i + 1) = (/'mef', 'mae'/)
        i = i + 2
      endif
      if (UseWaveAurora) then
!        NameVar_V(i:i+1) = (/'WaveeFlux', 'WaveaveE'/)
        NameVar_V(i:i + 1) = (/'wef', 'wae'/)
        i = i + 2
      endif
      if (UseIonAurora) then
!        NameVar_V(i:i+1) = (/'DiffIeFlux', 'DiffIaveE'/)
        NameVar_V(i:i + 1) = (/'ief', 'iae'/)
        i = i + 2
      endif
    endif

    nVarSpec = 0
    if (UseSpectrumAurora) nVarSpec = 2
    if (present(NameVarSpec_V) .and. nVarSpec > 0) &
      NameVarSpec_V = (/'hyd', 'ele'/)

    nEngUA = ED_N_Energies
    if (present(EngUA)) then
      if (.not. allocated(ED_Energies)) &
        call init_energy_deposition()
      EngUA = ED_Energies
    endif

    ! If more information is needed, PARAMs should be set to configure this
    ! behavior and changes made here, e.g.,
    ! if(DoCoupleThing) nVar=nVar+1
    ! if(present(NameVar_I)) NameVar_I(nVar) = 'new'

    ! Pass information on size of GITM's electrodynamic grid.
    ! Set following src/calc_electrodynamcs.f90::calc_electrodynamics
    ! Lines ~101-102 and 341-342 (approx.; see source for more details).
    if (present(nMagLat)) nMagLat = DynamoHighLatBoundary/MagLatRes
    ! 1 hemi ONLY, no equator.
    if (present(nMagLon)) nMagLon = 360.0/MagLonRes + 1

    if (DoTestMe) then
      write(*, *) NameSub//': nVar=', nVar
      if (present(NameVar_V)) write(*, *) NameSub//': NameVar_V=', NameVar_V
    endif

  end subroutine UA_get_info_for_ie

  !============================================================================
  subroutine UA_put_from_ie(Buffer_IIV, iSizeIn, jSizeIn, nVarIn, &
                            NameVarIn_V, nVarSpecIn, Buffer_IIIV, &
                            NameVarSpecIn_V)

    use ModNumConst, only: cPi
    use CON_coupler, ONLY: Grid_C, IE_, ncell_id
    use ModGITM, ONLY: iProcGITM => iProc
    use ModIEGITM
    use ModElectrodynamics, only: IEModel_
    use ModInputs, only: UseDiffuseAurora, &
                         UseMonoAurora, UseWaveAurora, UseIonAurora, UseSpectrumAurora
    use ModInputs, only: iDebugLevel
    use ModSources, only: ED_N_Energies

    ! This gets called for each variable- external loop over all variable names.
    ! Namevar = Pot, Ave, and Tot.

    implicit none

    integer, intent(in)           :: iSizeIn, jSizeIn, nVarIn
    real, intent(in)              :: Buffer_IIV(iSizeIn, jSizeIn, nVarIn)
    character(len=*), intent(in)  :: NameVarIn_V(nVarIn)
    integer, intent(in) :: nVarSpecIn
    real, intent(in), optional    :: Buffer_IIIV(iSizeIn, jSizeIn, ED_N_Energies, &
                                                 nVarSpecIn)
    character(len=*), intent(in), optional :: NameVarSpecIn_V(nVarSpecIn)

    logical :: IsInitialized = .false.

    integer :: i, j, ii, iVar, iError, nCells_D(2)
    real, allocatable :: current_var(:, :), current_var_spec(:, :, :)

    logical :: DoTest, DoTestMe
    character(len=*), parameter :: NameSub = 'UA_put_from_ie'
    !--------------------------------------------------------------------------
    call CON_set_do_test(NameSub, DoTest, DoTestMe)

    if (.not. IEModel_%isCoupleInitialized) then
      ! Gather information on size/shape of IE grid.
      ! Note that this is built for Ridley Serial, which stores its grid
      ! using "iSize - 1".  The +1 here compensates for that.
      nCells_D = ncell_id(IE_)
      ! Build IE grid within UA infrastructure:
      call IEModel_%nIeLats(nCells_D(1)*2 + 1)
      call IEModel_%nIeMlts(nCells_D(2) + 1)
      call IEModel_%nIeBlks(2)

      call IEModel_%ielats(90.0 - (Grid_C(IE_)%Coord1_I)*180.0/cPi)
      call IEModel_%iemlts((Grid_C(IE_)%Coord2_I)*180.0/cPi)

      call IEModel_%initCouple(UseDiffuseAurora, UseMonoAurora, &
                               UseWaveAurora, UseIonAurora, UseSpectrumAurora, &
                               ED_N_Energies)

    endif

    allocate(current_var(IEModel_%havenMlts, IEModel_%havenLats))

    ! Debug: print basic coupling info:
    if ((DoTest .or. iDebugLevel > 3) .and. (iProcGITM == 0)) then
      write(*, *) NameSub//' coupling info:'
!      write(*, *) 'UA/GITM: IE grid set to nLats x nLons = ', &
!        iSizeIeHemi, jSizeIeHemi
      write(*, '(a, 2i5)') ' UA IE nLats, nLons = ', IEModel_%havenLats, &
        IEModel_%havenMLTs
      write(*, *) 'Buffer shape information:'
      write(*, '(a, 3i5)') ' iSizeIn, jSizeIn, nVarIn = ', iSizeIn, jSizeIn, &
        nVarIn
      write(*, *) 'Shape of Buffer_IIV = ', shape(Buffer_IIV)
      write(*, *) 'ncell_id(IE_) = ', ncell_id(IE_)
!      write(*, *) 'iSizeIeHemi, jSizeIeHemi = ', iSizeIeHemi, jSizeIeHemi
    endif

    ! Put each variable where it belongs based on the name.
    ! Currently will not work for RLM because gitm thinks that diffuse precip
    ! is the default, while IE thinks mono precip is the default

    ! this should really be handled as a shallow copy, but I couldn't for the
    ! life of me figure out how to actually do one of those in Fortran
    do iVar = 1, nVarIn
      current_var = Buffer_IIV(:, :, iVar)
      if (DoTest .and. (iProcGITM == 0)) write(*, '(a, 2(e12.5,1x))') &
        'UA '//NameVarIn_V(iVar)//" : ", &
        maxval(current_var(:, :)), &
        minval(current_var(:, :))

      select case (NameVarIn_V(iVar))
        ! There has got to be a better way to do this
        ! Electric Potential:
      case ('pot')
        IEModel_%havePotential = current_var
        ! Diffuse Precipitation/Total energy flux:
      case ('def')
        IEModel_%haveDiffuseEeFlux = current_var*1000 !W/m^2 to ergs/cm^2
        ! Diffuse Precipitation/average energy:
      case ('dae')
        IEModel_%haveDiffuseEaveE = current_var
        ! Monoenergetic Precipitation/Total energy flux:
      case ('mef')
        IEModel_%haveMonoEeFlux = current_var*1000 !W/m^2 to ergs/cm^2
        ! Monoenergetic Precipitation/average energy:
      case ('mae')
        IEModel_%haveMonoEaveE = current_var
        ! Wave Precipitation/Total energy flux:
      case ('wef')
        IEModel_%haveWaveEeFlux = current_var*1000 !W/m^2 to ergs/cm^2
        ! Wave Precipitation/average energy:
      case ('wae')
        IEModel_%haveWaveEaveE = current_var
        ! Ion Precipitation/Total energy flux:
      case ('ief')
        IEModel_%haveDiffuseIeFlux = current_var*1000 !W/m^2 to ergs/cm^2
        ! Ion Precipitation/average energy:
      case ('iae')
        IEModel_%haveDiffuseIaveE = current_var
      case default
        call CON_stop(NameSub//' invalid NameVarIn='//NameVarIn_V(iVar))

      end select
    enddo

    if (present(Buffer_IIIV)) then
      allocate(current_var_spec(IEModel_%havenMlts, IEModel_%havenLats, &
                                ED_N_Energies))
      do iVar = 1, nVarSpecIn
        current_var_spec = Buffer_IIIV(:, :, :, iVar)
        if (DoTest .and. (iProcGITM == 0)) write(*, '(a, 2(e12.5,1x))') &
          'UA '//NameVarSpecIn_V(iVar)//" : ", &
          maxval(current_var_spec), &
          minval(current_var_spec)

        ! Get nflux, convert to energy later!
        select case (NameVarSpecIn_V(iVar))
          ! Hydrogen nflux spectrum:
        case ('hyd')
          IEModel_%haveHydrNflux = current_var_spec
          ! Electron nflux spectrum:
        case ('ele')
          IEModel_%haveElecNflux = current_var_spec
        case default
          call CON_stop(NameSub//' invalid NameVarIn='//NameVarSpecIn_V(iVar))
        end select
      enddo
      deallocate(current_var_spec)
    endif

    ! Insert call here to convert w/m^2 to ergs/cm^2 (multiply by 1000)
    deallocate(current_var)

  end subroutine UA_put_from_ie

!============================================================================
  subroutine UA_get_for_ie(Buffer_IIV, iSizeIn, jSizeIn, nVarIn, NameVarIn_V)

    ! GITM's values for IE on the IE grid (Grid_C(IE_): colatitude from the
    ! north to the south pole x Psi, the angle from noon), as
    ! ModIeGridCouple describes. All UA processors call it; Buffer_IIV is
    ! complete on the root processor of UA, which sends it to IE.
    ! Variables: 'ped', 'hal' (S), 'fac' (A/m2), 'lat' (deg), 'lon' (MLT).

    use CON_coupler, ONLY: Grid_C, IE_
    use ModInputs, ONLY: UseDynamo
    use ModGITM, ONLY: iProcGITM => iProc
    use ModTime, ONLY: CurrentTime
    use ModIeGridCouple, ONLY: get_values_on_ie_grid
    use ModPlotFile, ONLY: save_plot_file
    use ModNumConst, ONLY: cRadToDeg
    use ModTimeConvert, ONLY: time_real_to_int

    integer, intent(in) :: iSizeIn, jSizeIn, nVarIn
    real, intent(out) :: Buffer_IIV(iSizeIn, jSizeIn, nVarIn)
    character(len=3), intent(in) :: NameVarIn_V(nVarIn)

    integer :: nMlt, nLat, time_array(7)
    character(len=80) :: NameFile
    logical :: DoTest, DoTestMe
    character(len=*), parameter :: NameSub = 'UA_get_for_ie'
    !--------------------------------------------------------------------------
    call CON_set_do_test(NameSub, DoTest, DoTestMe)

    ! The conductances and the neutral wind current are computed by the
    ! dynamo part of the electrodynamics only
    if (.not. UseDynamo) call CON_stop(NameSub// &
                                       ': UA -> IE coupling needs #DYNAMO (UseDynamo = T) in UA')

    if (size(Grid_C(IE_)%Coord1_I) /= iSizeIn .or. &
        size(Grid_C(IE_)%Coord2_I) /= jSizeIn) then
      write(*, *) NameSub//': buffer size =', iSizeIn, jSizeIn, &
        ', IE grid size =', size(Grid_C(IE_)%Coord1_I), size(Grid_C(IE_)%Coord2_I)
      call CON_stop(NameSub//': the buffer is not the size of the IE grid')
    endif

    call UA_calc_electrodynamics(nMlt, nLat)

    call get_values_on_ie_grid(iSizeIn, jSizeIn, Grid_C(IE_)%Coord1_I, &
                               Grid_C(IE_)%Coord2_I, nVarIn, NameVarIn_V, Buffer_IIV)

    if (DoTest .and. iProcGITM == 0) then
      call time_real_to_int(CurrentTime, time_array)
      write(NameFile, '(a,i4.4,2i2.2,"_",3i2.2,a)') &
        'UA/data/ua_ie_buffer_t', time_array(1:6), '.out'
      write(*, *) NameSub//': saving the buffer to ', trim(NameFile)
      call save_plot_file(NameFile, &
                          TypeFileIn='ascii', &
                          StringHeaderIn='UA_get_for_ie buffer on the IE grid', &
                          TimeIn=CurrentTime, &
                          NameVarIn='colat psi '//trim(join_names()), &
                          nDimIn=2, &
                          Coord1In_I=Grid_C(IE_)%Coord1_I*cRadToDeg, &
                          Coord2In_I=Grid_C(IE_)%Coord2_I*cRadToDeg, &
                          VarIn_IIV=Buffer_IIV)
    endif

  contains
    !==========================================================================
    function join_names()

      character(len=4*nVarIn) :: join_names
      integer :: iVar
      !------------------------------------------------------------------------
      join_names = ''
      do iVar = 1, nVarIn
        join_names = trim(join_names)//' '//NameVarIn_V(iVar)
      enddo
      join_names = adjustl(join_names)

    end function join_names
    !==========================================================================
  end subroutine UA_get_for_ie

!============================================================================
  subroutine UA_get_for_gm(IsNew, NameVar, nVarIn, nDimIn, nPoint, Xyz_DI, &
                           Data_VI)

    ! This version of GITM does not support coupling directly to GM.

    logical, intent(in) :: IsNew   ! true for new point array
    character(len=*), intent(in) :: NameVar ! List of variables
    integer, intent(in) :: nVarIn  ! Number of variables in Data_VI
    integer, intent(in) :: nDimIn  ! Dimensionality of positions
    integer, intent(in) :: nPoint  ! Number of points in Xyz_DI

    real, intent(in) :: Xyz_DI(nDimIn, nPoint)  ! Position vectors
    real, intent(out):: Data_VI(nVarIn, nPoint) ! Data array

    character(len=*), parameter :: NameSub = 'UA_get_for_gm'

    call CON_stop(NameSub// &
                  ': UA_ERROR: This version of GITM does not support coupling to GM.')

  end subroutine UA_get_for_gm
!============================================================================

  subroutine UA_get_grid_info(nDimOut, iGridOut, iDecompOut)

    ! The grid dimensionality and index (it increases with AMR)

    use UABATL_lib, ONLY: nDim
    use ModSizeGitm, ONLY: iNewGrid

    integer, intent(out):: nDimOut    ! grid dimensionality
    integer, intent(out):: iGridOut   ! grid index
    integer, intent(out):: iDecompOut ! decomposition index
    !--------------------------------------------------------------------------
    nDimOut = nDim
    iGridOut = iNewGrid
    iDecompOut = iNewGrid

  end subroutine UA_get_grid_info
  !============================================================================
  !============================================================================

  subroutine UA_find_points(nDimIn, nPoint, Xyz_DI, iProc_I)
    ! Not implemented in this version of GITM.

    integer, intent(in) :: nDimIn                ! dimension of positions
    integer, intent(in) :: nPoint                ! number of positions
    real, intent(in) :: Xyz_DI(nDimIn, nPoint) ! positions
    integer, intent(out):: iProc_I(nPoint)       ! processor owning position

    character(len=*), parameter:: NameSub = 'UA_find_points'
    call CON_stop(NameSub// &
                  ': UA_ERROR: This version of GITM does not support coupling to GM.')

  end subroutine UA_find_points
  !============================================================================
end module UA_wrapper
