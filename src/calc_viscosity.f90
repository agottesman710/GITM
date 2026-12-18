! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine calc_viscosity(iBlock)

  use ModInputs
  use ModSources
  use ModGITM
  implicit none

  integer, intent(in) :: iBlock
  integer :: iErr, iDir, iSpecies

  ! NeuBCS used for Conduction and Bulk Winds
  logical ::NeuBCS                      ! Set to true if you want Neumann BCs
  ! Species-Specific Boundary Condition Settings
  logical ::VertVelNeuBCS(1:nSpecies)   ! Set to true if you want Neumann BCs

  ! Sub-timestep used in the multi-step conduction
  real :: DtCSLocal

  real :: TmpVel(-1:nAlts + 2, nLons, nLats)
  real :: TmpDiff(0:nAlts + 1, nLons, nLats)
  real :: TmpMulFac(0:nAlts + 1, nLons, nLats)
  real :: Rho110(0:nAlts + 1, nLons, nLats)
  real :: CondResult(0:nAlts + 1, nLons, nLats)

  ! Bulk Viscosity Variables
  real :: VelocityStage0(-1:nAlts + 2, 1:nLons, 1:nLats)
  real :: VelocityStage1(-1:nAlts + 2, 1:nLons, 1:nLats, 1:3)
  real :: VelocityH(-1:nAlts + 2, 1:nLons, 1:nLats, 1:3)
  real :: VelocityF(-1:nAlts + 2, 1:nLons, 1:nLats, 1:3)

  ! Vertical Viscosity Variables
  real :: VerticalVelocityStage0(-1:nAlts + 2, 1:nLons, 1:nLats, 1:nSpecies)
  real :: VerticalVelocityStage1(-1:nAlts + 2, 1:nLons, 1:nLats, 1:nSpecies)
  real :: VerticalVelocityH(-1:nAlts + 2, 1:nLons, 1:nLats, 1:nSpecies)
  real :: VerticalVelocityF(-1:nAlts + 2, 1:nLons, 1:nLats, 1:nSpecies)

  if (iDebugLevel > 4) write(*, *) "=====> Calc Viscosity", iproc
  if (UseBarriers) call MPI_BARRIER(iCommGITM, iErr)

  ! Note, this assumes that all species need Neumann Upper boundary
  ! conditions.  If you specify escape rates in set_vertical_bcs.f90
  ! such as Jeans Escape, then set VertVelNeuBCs(iH_ or iH2_) = .false.
  ! This will allow you to specify escape rates at the top.
  VertVelNeuBCS(1:nSpecies) = .true.

  call calc_viscosity_coef(iBlock)

  ! 07/13/2017:  JMB, Below is the 2nd Order
  ! Implicit method for Horizontal Winds.
  ! We assume that these winds (North, East)
  ! have a zero gradient at the top, so NeuBCS = .true.

  Rho110 = Rho(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)

  NeuBCS = .true.
  do iDir = iEast_, iNorth_

    if (iDebugLevel > 4) write(*, *) "=====> Viscosity stage 1", iproc, iDir, 1
    if (UseBarriers) call MPI_BARRIER(iCommGITM, iErr)

    DtCSLocal = Dt/2.0
    VelocityStage0 = Velocity(-1:nAlts + 2, 1:nLons, 1:nLats, iDir, iBlock)
    TmpDiff = ViscCoef(0:nAlts + 1, 1:nLons, 1:nLats, iBlock) + &
              Rho110*KappaEddyDiffusion(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)

    call calc_conduction_1d(iBlock, DtCSLocal, NeuBCS, &
                            VelocityStage0, TmpDiff, Rho110, CondResult)

    Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock) = CondResult

    VelocityStage1(0:nAlts + 1, 1:nLons, 1:nLats, iDir) = &
      Velocity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock) + &
      Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock)

    if (iDebugLevel > 4) write(*, *) "=====> Viscosity stage 2", iproc, iDir, 2
    if (UseBarriers) call MPI_BARRIER(iCommGITM, iErr)

    DtCSLocal = Dt/2.0
    TmpVel = VelocityStage1(-1:nAlts + 2, 1:nLons, 1:nLats, iDir)
    TmpDiff = ViscCoef(0:nAlts + 1, 1:nLons, 1:nLats, iBlock) + &
              Rho110*KappaEddyDiffusion(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)

    call calc_conduction_1d(iBlock, DtCSLocal, NeuBCS, &
                            TmpVel, TmpDiff, Rho110, CondResult)

    Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock) = CondResult

    VelocityH(0:nAlts + 1, 1:nLons, 1:nLats, iDir) = &
      VelocityStage1(0:nAlts + 1, 1:nLons, 1:nLats, iDir) + &
      Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock)

    if (iDebugLevel > 4) write(*, *) "=====> Viscosity stage 3", iproc, iDir, 3
    if (UseBarriers) call MPI_BARRIER(iCommGITM, iErr)

    DtCSLocal = Dt
    VelocityStage0 = Velocity(-1:nAlts + 2, 1:nLons, 1:nLats, iDir, iBlock)
    TmpDiff = ViscCoef(0:nAlts + 1, 1:nLons, 1:nLats, iBlock) + &
              Rho110*KappaEddyDiffusion(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)
    call calc_conduction_1d(iBlock, DtCSLocal, NeuBCS, &
                            VelocityStage0, TmpDiff, Rho110, CondResult)

    Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock) = CondResult

    VelocityF(0:nAlts + 1, 1:nLons, 1:nLats, iDir) = &
      Velocity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock) + &
      Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock)

    ! This is the final 2nd ORder Implicit Viscosity for
    ! the horizontal Bulk Winds
    Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock) = &
      (2.0*VelocityH(0:nAlts + 1, 1:nLons, 1:nLats, iDir) - &
       VelocityF(0:nAlts + 1, 1:nLons, 1:nLats, iDir)) - &
      Velocity(0:nAlts + 1, 1:nLons, 1:nLats, iDir, iBlock)

  enddo !iDir = iEast_, iNorth_

  if (iDebugLevel > 4) write(*, *) "=====> Vertical Viscosity", iproc
  if (UseBarriers) call MPI_BARRIER(iCommGITM, iErr)

  ! JMB:  07/13/2017
  ! Add 2nd Order Viscosity for Each Species
  Viscosity(:, :, :, iUp_, iBlock) = 0.0

  do iSpecies = 1, nSpecies

    DtCSLocal = Dt/2.0
    VelocityStage0 = VerticalVelocity(-1:nAlts + 2, 1:nLons, 1:nLats, iSpecies, iBlock)
    TmpDiff = (4.0/3.0)*ViscCoefS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) + &
              Mass(iSpecies)*NDensityS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock)* &
              KappaEddyDiffusion(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)
    TmpMulFac = Mass(iSpecies)*NDensityS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock)

    call calc_conduction_1d(iBlock, DtCSLocal, VertVelNeuBCS(iSpecies), &
                            VelocityStage0, TmpDiff, TmpMulFac, CondResult)

    Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iUp_, iBlock) = CondResult

    VerticalVelocityStage1(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies) = &
      VerticalVelocity(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) + &
      Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iUp_, iBlock)

    DtCSLocal = Dt/2.0
    TmpVel = VerticalVelocityStage1(-1:nAlts + 2, 1:nLons, 1:nLats, iSpecies)
    TmpDiff = (4.0/3.0)*ViscCoefS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) + &
              Mass(iSpecies)*NDensityS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock)* &
              KappaEddyDiffusion(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)
    TmpMulFac = Mass(iSpecies)*NDensityS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock)

    call calc_conduction_1d(iBlock, DtCSLocal, VertVelNeuBCS(iSpecies), &
                            TmpVel, TmpDiff, TmpMulFac, CondResult)
    Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iUp_, iBlock) = CondResult

    VerticalVelocityH(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies) = &
      VerticalVelocityStage1(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies) + &
      Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iUp_, iBlock)

    ! Full Time Step Update
    DtCSLocal = Dt
    VelocityStage0 = VerticalVelocity(-1:nAlts + 2, 1:nLons, 1:nLats, iSpecies, iBlock)
    TmpDiff = (4.0/3.0)*ViscCoefS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) + &
              Mass(iSpecies)*NDensityS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock)* &
              KappaEddyDiffusion(0:nAlts + 1, 1:nLons, 1:nLats, iBlock)
    TmpMulFac = Mass(iSpecies)*NDensityS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock)
    call calc_conduction_1d(iBlock, DtCSLocal, VertVelNeuBCS(iSpecies), &
                            VelocityStage0, TmpDiff, TmpMulFac, CondResult)
    Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iUp_, iBlock) = CondResult

    VerticalVelocityF(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies) = &
      VerticalVelocity(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) + &
      Viscosity(0:nAlts + 1, 1:nLons, 1:nLats, iUp_, iBlock)

     !! Simply update the Vertical Winds here (rather than in add_sources)
    !VerticalVelocity(0:nAlts+1, 1:nLons, 1:nLats, iSpecies, iBlock) = &
    !     2.0*VerticalVelocityH(0:nAlts+1, 1:nLons, 1:nLats, iSpecies) - &
    !     VerticalVelocityF(0:nAlts+1, 1:nLons, 1:nLats, iSpecies)

    ! This is the final 2nd ORder Implicit Viscosity for
    ! the horizontal Bulk Winds
    VerticalViscosityS(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock) = &
      (2.0*VerticalVelocityH(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies) - &
       VerticalVelocityF(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies)) - &
      VerticalVelocity(0:nAlts + 1, 1:nLons, 1:nLats, iSpecies, iBlock)

  enddo ! iSpecies

end subroutine calc_viscosity
