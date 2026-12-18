! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModGitmHorizOps

  ! The horizontal operators of GITM on one block: the gradient of a scalar
  ! (UAM_Gradient, UAM_Gradient_GC) and the Rusanov gradient and numerical
  ! diffusion of the horizontal solver (horiz_rusanov).
  !
  ! Each one has two branches, chosen by ModGitmGeometry's UseGenericOps:
  !
  ! legacy  : GITM's lon-lat formulas, with their limits near the poles
  !           (cos(latitude) >= 0.17 in the gradients, >= 0.01 in the cell
  !           lengths). Bit-identical to the code before the operators moved
  !           here.
  ! generic : written only with the per-cell metric of ModGitmGeometry:
  !           derivatives along the J and K grid lines,
  !             dA/ds_d = (stencil along d) / (r*AngularScale_DGB(d)),
  !           turned into east and north with DirToEN_DDGB. Nothing in it
  !           knows that J is longitude and K is latitude, so it is what a
  !           grid whose lines are not the meridians and parallels (the
  !           cubed sphere) runs. On rlonlat it differs from legacy only
  !           through the pole limits.
  !
  ! The face values and the gradient along a grid line use the same
  ! stencils (GradCoef*_IGB, FaceDist_GDB) in both branches: they are
  ! already per direction.
  !
  ! horiz_field_conduction (generic only) is the horizontal part of the heat
  ! conduction along the magnetic field, as a finite volume divergence. The
  ! legacy formula stays in calc_electron_ion_sources.

  use ModSizeGitm, only: nLons, nLats, nAlts
  use ModGITM, only: RadialDistance_GB, InvRadialDistance_GB, cMax_GDB, &
                     dAltDLon_CB, dAltDLat_CB, iEast_, iNorth_, iUp_
  use ModInputs, only: UseTopography
  use ModLimiterGitm, only: Limiter_mc
  use ModGitmGeometry, only: UseGenericOps, iDirJ_, iDirK_, &
                             CosLatitude_GB, GradCoefJ_IGB, GradCoefK_IGB, &
                             InvCellLength_GDB, FaceDist_GDB, InvFaceDist_GDB, &
                             AngularScale_DGB, DirToEN_DDGB, CellLength_GDB, &
                             FaceScaleJ_GB, FaceScaleK_GB, CoordJ_GB, CoordK_GB

  implicit none

  private

  public :: UAM_Gradient, UAM_Gradient_GC, horiz_rusanov
  public :: horiz_field_conduction

contains
  !============================================================================
  subroutine UAM_Gradient(Array_G, Gradient_CD, iBlock)

    ! This routine calculates the gradients of a scalar quantity
    ! in spherical coordinates. It is working with a single block, but needs the
    ! variable "iBlock" because it has to figure out where it is in the
    ! grid. It is assumed that in Array_G the ghostcells are defined.
    !
    ! Stage A layout: Array_G(alt, lon, lat), Gradient_CD(alt, lon, lat, 3)

    integer, intent(in) :: iBlock
    real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2), intent(in)  :: Array_G
    real, dimension(nAlts, nLons, nLats, 3), intent(out) :: Gradient_CD

    ! These are delta altitude variables for a nonuniform grid:
    real :: Drp, Drm, DrmOverDrp, Drr2, Bottom

    real :: InvCosLat

    integer :: iLat, iLon, iAlt
    !---------------------------------------------------------------------------
    Gradient_CD = 0.0

    !\
    ! East First
    !/

    if (UseGenericOps) then
      call gradient_generic(Array_G, 1, nAlts, 1, nLons, 1, nLats, &
                            1, nAlts, 1, nLons, 1, nLats, Gradient_CD, iBlock)
    elseif (nLons > 1) then

      do iLat = 1, nLats
        do iLon = 1, nLons
          !!! angle is limited to 80 degrees. Why ???
          InvCosLat = 1./max(CosLatitude_GB(iLon, iLat, iBlock), 0.17)
          do iAlt = 1, nAlts
            Gradient_CD(iAlt, iLon, iLat, iEast_) = &
              (GradCoefJ_IGB(-1, iLon, iBlock)*Array_G(iAlt, iLon - 1, iLat) &
               + GradCoefJ_IGB(0, iLon, iBlock)*Array_G(iAlt, iLon, iLat) &
               + GradCoefJ_IGB(1, iLon, iBlock)*Array_G(iAlt, iLon + 1, iLat) &
               )*InvRadialDistance_GB(iAlt, iLon, iLat, iBlock)*InvCosLat
          enddo
        enddo
      enddo

    endif

    !\
    ! North Second
    !/

    if (nLats > 1 .and. .not. UseGenericOps) then
      do iLat = 1, nLats
        do iLon = 1, nLons
          do iAlt = 1, nAlts
            Gradient_CD(iAlt, iLon, iLat, iNorth_) = &
              (GradCoefK_IGB(-1, iLat, iBlock)*Array_G(iAlt, iLon, iLat - 1) &
               + GradCoefK_IGB(0, iLat, iBlock)*Array_G(iAlt, iLon, iLat) &
               + GradCoefK_IGB(1, iLat, iBlock)*Array_G(iAlt, iLon, iLat + 1) &
               )*InvRadialDistance_GB(iAlt, iLon, iLat, iBlock)
          enddo
        enddo
      enddo

    endif

    !\
    ! Up Third
    !/

    if (nAlts > 1) then

      do iLat = 1, nLats
        do iLon = 1, nLons
          do iAlt = 1, nAlts
            ! Second order gradient for non-uniform grid
            Drp = RadialDistance_GB(iAlt + 1, iLon, iLat, iBlock) &
                  - RadialDistance_GB(iAlt, iLon, iLat, iBlock)
            Drm = RadialDistance_GB(iAlt, iLon, iLat, iBlock) &
                  - RadialDistance_GB(iAlt - 1, iLon, iLat, iBlock)
            DrmOverDrp = Drm/Drp
            Drr2 = DrmOverDrp**2
            Bottom = Drm*(1 + DrmOverDrp)

            Gradient_CD(iAlt, iLon, iLat, iUp_) = &
              (Drr2*Array_G(iAlt + 1, iLon, iLat) &
               - Array_G(iAlt - 1, iLon, iLat) &
               - (Drr2 - 1)*Array_G(iAlt, iLon, iLat))/Bottom

          enddo
        enddo
      enddo

    endif

  end subroutine UAM_Gradient

  subroutine UAM_Gradient_GC(Array_G, Gradient_GC, iBlock)

    ! This routine calculates the gradients of a scalar quantity
    ! in spherical coordinates. It is working with a single block, but needs the
    ! variable "iBlock" because it has to figure out where it is in the
    ! grid. It is assumed that in Array_G the ghostcells are defined.
    !
    ! Stage A layout: Array_G(alt, lon, lat), Gradient_GC(alt, lon, lat, 3)

    integer, intent(in) :: iBlock
    real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2), intent(in)  :: Array_G
    real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2, 3), intent(out) :: &
      Gradient_GC

    ! These are delta altitude variables for a nonuniform grid:
    real :: Drp, Drm, DrmOverDrp, Drr2, Bottom

    real :: InvCosLat

    integer :: iLat, iLon, iAlt
    !---------------------------------------------------------------------------
    Gradient_GC = 0.0

    if (UseGenericOps) then
      call gradient_generic(Array_G, -1, nAlts + 2, -1, nLons + 2, -1, nLats + 2, &
                            -1, nAlts + 2, 0, nLons + 1, 0, nLats + 1, &
                            Gradient_GC, iBlock)
    elseif (nLons > 1) then

      do iLat = -1, nLats + 2
        do iLon = 0, nLons + 1
          !!! angle is limited to 80 degrees. Why ???
          InvCosLat = 1./max(CosLatitude_GB(iLon, iLat, iBlock), 0.17)
          do iAlt = -1, nAlts + 2
            Gradient_GC(iAlt, iLon, iLat, iEast_) = &
              (GradCoefJ_IGB(-1, iLon, iBlock)*Array_G(iAlt, iLon - 1, iLat) &
               + GradCoefJ_IGB(0, iLon, iBlock)*Array_G(iAlt, iLon, iLat) &
               + GradCoefJ_IGB(1, iLon, iBlock)*Array_G(iAlt, iLon + 1, iLat) &
               )*InvRadialDistance_GB(iAlt, iLon, iLat, iBlock)*InvCosLat
          enddo
        enddo
      enddo

    endif

    !\
    ! North Second
    !/

    if (nLats > 1 .and. .not. UseGenericOps) then
      do iLat = 0, nLats + 1
        do iLon = -1, nLons + 2
          do iAlt = -1, nAlts + 2
            Gradient_GC(iAlt, iLon, iLat, iNorth_) = &
              (GradCoefK_IGB(-1, iLat, iBlock)*Array_G(iAlt, iLon, iLat - 1) &
               + GradCoefK_IGB(0, iLat, iBlock)*Array_G(iAlt, iLon, iLat) &
               + GradCoefK_IGB(1, iLat, iBlock)*Array_G(iAlt, iLon, iLat + 1) &
               )*InvRadialDistance_GB(iAlt, iLon, iLat, iBlock)
          enddo
        enddo
      enddo

    endif

    !\
    ! Up Third
    !/

    if (nAlts > 1) then

      do iLat = -1, nLats + 2
        do iLon = -1, nLons + 2
          do iAlt = 0, nAlts + 1
            ! Second order gradient for non-uniform grid
            Drp = RadialDistance_GB(iAlt + 1, iLon, iLat, iBlock) &
                  - RadialDistance_GB(iAlt, iLon, iLat, iBlock)
            Drm = RadialDistance_GB(iAlt, iLon, iLat, iBlock) &
                  - RadialDistance_GB(iAlt - 1, iLon, iLat, iBlock)
            DrmOverDrp = Drm/Drp
            Drr2 = DrmOverDrp**2
            Bottom = Drm*(1 + DrmOverDrp)

            Gradient_GC(iAlt, iLon, iLat, iUp_) = &
              (Drr2*Array_G(iAlt + 1, iLon, iLat) &
               - Array_G(iAlt - 1, iLon, iLat) &
               - (Drr2 - 1)*Array_G(iAlt, iLon, iLat))/Bottom

          enddo
        enddo
      enddo

    endif

  end subroutine UAM_Gradient_GC

  !============================================================================
  subroutine gradient_generic(Array_G, iAltMin, iAltMax, iLonMin, iLonMax, &
                              iLatMin, iLatMax, iAltMinD, iAltMaxD, iJMinD, &
                              iJMaxD, iKMinD, iKMaxD, Gradient_GD, iBlock)

    ! East and north gradient from the derivatives along the grid lines:
    ! dA/ds_J over iJMinD:iJMaxD, dA/ds_K over iKMinD:iKMaxD (where the
    ! 3 point stencils have their neighbours); outside those ranges the
    ! derivative along that direction is taken to be zero. The cells set
    ! are iAltMin:iAltMax, iLonMin:iLonMax, iLatMin:iLatMax; the vertical
    ! component is left to the caller.

    integer, intent(in) :: iAltMin, iAltMax, iLonMin, iLonMax
    integer, intent(in) :: iLatMin, iLatMax
    integer, intent(in) :: iAltMinD, iAltMaxD, iJMinD, iJMaxD, iKMinD, iKMaxD
    integer, intent(in) :: iBlock
    real, intent(in) :: Array_G(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2)
    real, intent(inout) :: Gradient_GD(iAltMin:iAltMax, iLonMin:iLonMax, &
                                       iLatMin:iLatMax, 3)

    real :: DerivJ, DerivK
    integer :: iAlt, iLon, iLat
    !--------------------------------------------------------------------------
    do iLat = iLatMin, iLatMax
      do iLon = iLonMin, iLonMax
        do iAlt = max(iAltMin, iAltMinD), min(iAltMax, iAltMaxD)
          DerivJ = 0.0
          if (nLons > 1 .and. iLon >= iJMinD .and. iLon <= iJMaxD) &
            DerivJ = &
            (GradCoefJ_IGB(-1, iLon, iBlock)*Array_G(iAlt, iLon - 1, iLat) &
             + GradCoefJ_IGB(0, iLon, iBlock)*Array_G(iAlt, iLon, iLat) &
             + GradCoefJ_IGB(1, iLon, iBlock)*Array_G(iAlt, iLon + 1, iLat)) &
            *InvRadialDistance_GB(iAlt, iLon, iLat, iBlock) &
            /AngularScale_DGB(iDirJ_, iLon, iLat, iBlock)
          DerivK = 0.0
          if (nLats > 1 .and. iLat >= iKMinD .and. iLat <= iKMaxD) &
            DerivK = &
            (GradCoefK_IGB(-1, iLat, iBlock)*Array_G(iAlt, iLon, iLat - 1) &
             + GradCoefK_IGB(0, iLat, iBlock)*Array_G(iAlt, iLon, iLat) &
             + GradCoefK_IGB(1, iLat, iBlock)*Array_G(iAlt, iLon, iLat + 1)) &
            *InvRadialDistance_GB(iAlt, iLon, iLat, iBlock) &
            /AngularScale_DGB(iDirK_, iLon, iLat, iBlock)
          Gradient_GD(iAlt, iLon, iLat, iEast_) = &
            DirToEN_DDGB(1, iDirJ_, iLon, iLat, iBlock)*DerivJ &
            + DirToEN_DDGB(1, iDirK_, iLon, iLat, iBlock)*DerivK
          Gradient_GD(iAlt, iLon, iLat, iNorth_) = &
            DirToEN_DDGB(2, iDirJ_, iLon, iLat, iBlock)*DerivJ &
            + DirToEN_DDGB(2, iDirK_, iLon, iLat, iBlock)*DerivK
        enddo
      enddo
    enddo

  end subroutine gradient_generic
  !============================================================================
  subroutine horiz_rusanov(iAlt, iBlock, Var_G, dVarDAlt_C, &
                           GradEast_C, GradNorth_C, DiffJ_C, DiffK_C)

    ! Rusanov scheme on altitude level iAlt of block iBlock for the scalar
    ! Var_G: the east and north gradient (from the averaged face values,
    ! with the terrain following correction when UseTopography) and the
    ! numerical diffusion along J and K (their sum is the divergence of
    ! the Lax-Friedrichs flux). cMax_GDB(:,:,:,iDir,:) is the largest
    ! signal speed normal to the faces of direction iDir.

    integer, intent(in) :: iAlt, iBlock
    real, intent(in) :: Var_G(-1:nLons + 2, -1:nLats + 2)
    real, intent(in) :: dVarDAlt_C(nLons, nLats)
    real, intent(out) :: GradEast_C(nLons, nLats), GradNorth_C(nLons, nLats)
    real, intent(out) :: DiffJ_C(nLons, nLats), DiffK_C(nLons, nLats)

    real :: GradJ_C(nLons, nLats), GradK_C(nLons, nLats)
    real, dimension(1:nLons + 1) :: VarWest, VarEast, DiffFluxJ
    real, dimension(1:nLats + 1) :: VarSouth, VarNorth, DiffFluxK
    real :: InvdLon(nLons), InvdLat(nLats), TempVar(-1:nLats + 2)
    integer :: iLon, iLat
    !--------------------------------------------------------------------------

    ! Along J
    do iLat = 1, nLats

      InvdLon = InvCellLength_GDB(iAlt, 1:nLons, iLat, iDirJ_, iBlock)

      call calc_facevalues_lons(iLat, iAlt, iBlock, &
                                Var_G(:, iLat), VarWest, VarEast)

      ! Gradient based on averaged West/East values
      GradJ_C(:, iLat) = 0.5* &
                         (VarWest(2:nLons + 1) + VarEast(2:nLons + 1) - &
                          VarWest(1:nLons) - VarEast(1:nLons))*InvdLon

      ! Rusanov/Lax-Friedrichs diffusive term
      DiffFluxJ = 0.5*max( &
                  cMax_GDB(iAlt, 0:nLons, iLat, iDirJ_, iBlock), &
                  cMax_GDB(iAlt, 1:nLons + 1, iLat, iDirJ_, iBlock)) &
                  *(VarEast - VarWest)

      DiffJ_C(:, iLat) = &
        (DiffFluxJ(2:nLons + 1) - DiffFluxJ(1:nLons))*InvdLon

    enddo

    ! Along K
    do iLon = 1, nLons
      TempVar(-1:nLats + 2) = Var_G(iLon, -1:nLats + 2)
      InvdLat = InvCellLength_GDB(iAlt, iLon, 1:nLats, iDirK_, iBlock)

      call calc_facevalues_lats(iLon, iAlt, iBlock, TempVar, &
                                VarSouth, VarNorth)

      ! Gradient based on averaged Left/Right values
      GradK_C(iLon, :) = 0.5* &
                         (VarSouth(2:nLats + 1) + VarNorth(2:nLats + 1) - &
                          VarSouth(1:nLats) - VarNorth(1:nLats))*InvdLat

      ! Rusanov/Lax-Friedrichs diffusive term
      DiffFluxK = 0.5*max( &
                  cMax_GDB(iAlt, iLon, 0:nLats, iDirK_, iBlock), &
                  cMax_GDB(iAlt, iLon, 1:nLats + 1, iDirK_, iBlock)) &
                  *(VarNorth - VarSouth)

      DiffK_C(iLon, :) = &
        (DiffFluxK(2:nLats + 1) - DiffFluxK(1:nLats))*InvdLat

    enddo

    if (UseGenericOps) then
      ! The derivatives along the grid lines to east and north
      GradEast_C = DirToEN_DDGB(1, iDirJ_, 1:nLons, 1:nLats, iBlock)*GradJ_C &
                   + DirToEN_DDGB(1, iDirK_, 1:nLons, 1:nLats, iBlock)*GradK_C
      GradNorth_C = DirToEN_DDGB(2, iDirJ_, 1:nLons, 1:nLats, iBlock)*GradJ_C &
                    + DirToEN_DDGB(2, iDirK_, 1:nLons, 1:nLats, iBlock)*GradK_C
    else
      ! J is east and K is north
      GradEast_C = GradJ_C
      GradNorth_C = GradK_C
    endif

    ! Terrain following coordinates: dAltDLon_CB and dAltDLat_CB are the
    ! east and north slopes of the altitude
    if (UseTopography) then
      GradEast_C = GradEast_C - dVarDAlt_C*dAltDLon_CB(iAlt, :, :, iBlock)
      GradNorth_C = GradNorth_C - dVarDAlt_C*dAltDLat_CB(iAlt, :, :, iBlock)
    endif

  end subroutine horiz_rusanov
  !============================================================================
  subroutine calc_facevalues_lats(iLon, iAlt, iBlock, Var, VarLeft, VarRight)

    integer, intent(in) :: iLon, iAlt, iBlock

    real, intent(in)    :: Var(-1:nLats + 2)
    real, intent(out)   :: VarLeft(1:nLats + 1), VarRight(1:nLats + 1)

    real :: dVarUp, dVarDown, dVarLimited(0:nLats + 1)

    real, parameter :: Factor1 = 0.6250000 ! 15/24
    real, parameter :: Factor2 = 0.0416667 !  1/24
    real :: h

    integer :: iLat
    !---------------------------------------------------------------------------

    iLat = 0

    h = InvFaceDist_GDB(iAlt, iLon, iLat + 1, iDirK_, iBlock)*2
    dVarUp = h*(Factor1*(Var(iLat + 1) - Var(iLat)) - Factor2*(Var(iLat + 2) - Var(iLat - 1)))
    dVarDown = (Var(iLat) - Var(iLat - 1))*InvFaceDist_GDB(iAlt, iLon, iLat, iDirK_, iBlock)
    dVarLimited(iLat) = Limiter_mc(dVarUp, dVarDown)

    do iLat = 1, nLats

      h = InvFaceDist_GDB(iAlt, iLon, iLat + 1, iDirK_, iBlock)*2
      dVarUp = h*(Factor1*(Var(iLat + 1) - Var(iLat)) - Factor2*(Var(iLat + 2) - Var(iLat - 1)))
      h = InvFaceDist_GDB(iAlt, iLon, iLat, iDirK_, iBlock)*2
      dVarDown = h*(Factor1*(Var(iLat) - Var(iLat - 1)) - Factor2*(Var(iLat + 1) - Var(iLat - 2)))

  !     dVarUp   = (Var(iLat+1) - Var(iLat))   * InvDLatDist_FB(iAlt,iLon,iLat+1,iBlock)
  !     dVarDown = (Var(iLat)   - Var(iLat-1)) * InvDLatDist_FB(iAlt,iLon,iLat  ,iBlock)

      dVarLimited(iLat) = Limiter_mc(dVarUp, dVarDown)
    enddo

    iLat = nLats + 1
    dVarUp = (Var(iLat + 1) - Var(iLat))*InvFaceDist_GDB(iAlt, iLon, iLat + 1, iDirK_, iBlock)
    h = InvFaceDist_GDB(iAlt, iLon, iLat, iDirK_, iBlock)*2
    dVarDown = h*(Factor1*(Var(iLat) - Var(iLat - 1)) - Factor2*(Var(iLat + 1) - Var(iLat - 2)))

    dVarLimited(iLat) = Limiter_mc(dVarUp, dVarDown)

    do iLat = 1, nLats + 1
      VarLeft(iLat) = Var(iLat - 1) + 0.5*dVarLimited(iLat - 1)*FaceDist_GDB(iAlt, iLon, iLat, iDirK_, iBlock)
      VarRight(iLat) = Var(iLat) - 0.5*dVarLimited(iLat)*FaceDist_GDB(iAlt, iLon, iLat, iDirK_, iBlock)
    enddo

  end subroutine calc_facevalues_lats

  !============================================================================

  subroutine calc_facevalues_lons(iLat, iAlt, iBlock, Var, VarLeft, VarRight)

    real, intent(in)    :: Var(-1:nLons + 2)
    integer, intent(in) :: iLat, iAlt, iBlock
    real, intent(out)   :: VarLeft(1:nLons + 1), VarRight(1:nLons + 1)

    real :: dVarUp, dVarDown, dVarLimited(0:nLons + 1)
    real, parameter :: Factor1 = 0.6250000 ! 15/24
    real, parameter :: Factor2 = 0.0416667 !  1/24
    real :: h

    integer :: iLon

    iLon = 0

    h = InvFaceDist_GDB(iAlt, iLon + 1, iLat, iDirJ_, iBlock)*2
    dVarUp = h*(Factor1*(Var(iLon + 1) - Var(iLon)) - Factor2*(Var(iLon + 2) - Var(iLon - 1)))
    dVarDown = (Var(iLon) - Var(iLon - 1))*InvFaceDist_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)
    dVarLimited(iLon) = Limiter_mc(dVarUp, dVarDown)

    do iLon = 1, nLons
      h = InvFaceDist_GDB(iAlt, iLon + 1, iLat, iDirJ_, iBlock)*2
      dVarUp = h*(Factor1*(Var(iLon + 1) - Var(iLon)) - Factor2*(Var(iLon + 2) - Var(iLon - 1)))
      h = InvFaceDist_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)*2
      dVarDown = h*(Factor1*(Var(iLon) - Var(iLon - 1)) - Factor2*(Var(iLon + 1) - Var(iLon - 2)))
  !     dVarUp   = (Var(iLon+1) - Var(iLon))  *InvDLonDist_FB(iAlt,iLon+1,iLat,iBlock)
  !     dVarDown = (Var(iLon)   - Var(iLon-1))*InvDLonDist_FB(iAlt,iLon  ,iLat,iBlock)
      dVarLimited(iLon) = Limiter_mc(dVarUp, dVarDown)
    enddo

    iLon = nLons + 1

    dVarUp = (Var(iLon + 1) - Var(iLon))*InvFaceDist_GDB(iAlt, iLon + 1, iLat, iDirJ_, iBlock)
    h = InvFaceDist_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)*2
    dVarDown = h*(Factor1*(Var(iLon) - Var(iLon - 1)) - Factor2*(Var(iLon + 1) - Var(iLon - 2)))
    dVarLimited(iLon) = Limiter_mc(dVarUp, dVarDown)

    do iLon = 1, nLons + 1
      VarLeft(iLon) = Var(iLon - 1) + 0.5*dVarLimited(iLon - 1)*FaceDist_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)
      VarRight(iLon) = Var(iLon) - 0.5*dVarLimited(iLon)*FaceDist_GDB(iAlt, iLon, iLat, iDirJ_, iBlock)
    enddo

  end subroutine calc_facevalues_lons
  !============================================================================
  subroutine horiz_field_conduction(iBlock, Lambda_G, Temp_G, QExpl_C, QDiag_C)

    ! The horizontal part of the heat conduction along the magnetic field,
    !   Q = div_h(K grad_h T),  K = Lambda cos^2(dip) bh bh = Lambda Bh Bh/B^2,
    ! with Bh = (B_east, B_north) and bh its direction: the horizontal block
    ! of the field-aligned conduction tensor Lambda b b (the vertical part is
    ! in the vertical solver with Lambda sin^2(dip); the mixed vertical-
    ! horizontal terms are left out, as in the legacy formula).
    !
    ! Finite volume on the horizontal surface of each altitude: the flux
    ! through a face is (K grad T).n times the face length (from the metric
    ! on the face, FaceScale*_GB, which is 0 at a pole), and Q is the sum of
    ! the face fluxes over the cell area. With A = DirToEN (its column d
    ! is the dual vector a^d of grid direction d, normal to the faces of d)
    ! and the derivatives along the grid lines dT_d,
    !   grad T = A dT,   (K grad T).n_d = (A^T K A)(d,:) dT / |a^d|.
    ! W(d,:) = (A^T K A)(d,:)/|a^d| does not depend on the east-north basis
    ! of the cell, so it can be averaged between the two cells of a face
    ! (east-north components cannot: near a pole the bases of neighboring
    ! cells differ by large angles). The derivative across a face is the
    ! difference of its two cells, the one along it the average of their
    ! centered differences. At the two ends of a block side the derivative
    ! along the face is extrapolated (quadratic, 3 inside cells) instead, so
    ! that the corner ghost cells are not used (on the cubed sphere they are
    ! only first order). A face value must be third order there: a second
    ! order error on one face only is not cancelled by the next face and
    ! makes the divergence first order (as a linear extrapolation does). Everything comes from the per-cell metric: the same code runs
    ! on rlonlat and on the cubed sphere, with no pole limit. Lambda inside
    ! the divergence gives the terms in grad(Lambda).
    !
    ! For the point-implicit solve Q = QExpl - QDiag*T(center): QDiag >= 0
    ! is the coefficient of the center cell in the differences across the
    ! faces, QExpl = Q + QDiag*T. Both are W/m^3 (/K for QDiag), set for
    ! the physical cells, 0 elsewhere.

    use ModGITM, only: B0, iMag_

    integer, intent(in) :: iBlock
    ! Conductivity (W/m/K) and temperature (K)
    real(kind=8), intent(in) :: Lambda_G(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1)
    real(kind=8), intent(in) :: Temp_G(0:nAlts + 1, -1:nLons + 2, -1:nLats + 2)
    real(kind=8), intent(out) :: QExpl_C(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1)
    real(kind=8), intent(out) :: QDiag_C(0:nAlts + 1, 0:nLons + 1, 0:nLats + 1)

    integer :: iAlt, j, k, iFace, iDir
    real :: Bh_D(2), Coef, dTAcross, dTAlong, Length, Flux, Diag, Area
    real :: K_DD(2, 2), A_DD(2, 2), M_DD(2, 2), W_D(2)
    ! W(d,:) of the cells
    real :: W_DDG(2, 2, 0:nLons + 1, 0:nLats + 1)
    ! Centered derivatives along J (DTJ) and along K (DTK) of the cells
    real :: DTJ_G(1:nLons, 0:nLats + 1), DTK_G(0:nLons + 1, 1:nLats)
    real :: FluxJ_F(1:nLons + 1, 1:nLats), FluxK_F(1:nLons, 1:nLats + 1)
    real :: DiagJ_F(1:nLons + 1, 1:nLats), DiagK_F(1:nLons, 1:nLats + 1)
    !--------------------------------------------------------------------------
    QExpl_C = 0.0
    QDiag_C = 0.0

    do iAlt = 0, nAlts + 1

      do k = 0, nLats + 1; do j = 0, nLons + 1
        Bh_D = B0(iAlt, j, k, iEast_:iNorth_, iBlock)
        Coef = Lambda_G(iAlt, j, k)/B0(iAlt, j, k, iMag_, iBlock)**2
        K_DD(:, 1) = Coef*Bh_D(1)*Bh_D
        K_DD(:, 2) = Coef*Bh_D(2)*Bh_D
        A_DD = DirToEN_DDGB(:, :, j, k, iBlock)
        M_DD = matmul(transpose(A_DD), matmul(K_DD, A_DD))
        do iDir = iDirJ_, iDirK_
          W_DDG(iDir, :, j, k) = M_DD(iDir, :)/norm2(A_DD(:, iDir))
        enddo
      enddo; enddo

      do k = 0, nLats + 1; do j = 1, nLons
        DTJ_G(j, k) = (Temp_G(iAlt, j + 1, k) - Temp_G(iAlt, j - 1, k)) &
                      /(FaceDist_GDB(iAlt, j, k, iDirJ_, iBlock) &
                        + FaceDist_GDB(iAlt, j + 1, k, iDirJ_, iBlock))
      enddo; enddo
      do k = 1, nLats; do j = 0, nLons + 1
        DTK_G(j, k) = (Temp_G(iAlt, j, k + 1) - Temp_G(iAlt, j, k - 1)) &
                      /(FaceDist_GDB(iAlt, j, k, iDirK_, iBlock) &
                        + FaceDist_GDB(iAlt, j, k + 1, iDirK_, iBlock))
      enddo; enddo

      ! Faces across J: face j is between cells j-1 and j
      do k = 1, nLats; do iFace = 1, nLons + 1
        dTAcross = (Temp_G(iAlt, iFace, k) - Temp_G(iAlt, iFace - 1, k)) &
                   *InvFaceDist_GDB(iAlt, iFace, k, iDirJ_, iBlock)
        if ((k == 1 .or. k == nLats) .and. iFace == 1 .and. nLons >= 3) then
          dTAlong = (15*DTK_G(1, k) - 10*DTK_G(2, k) + 3*DTK_G(3, k))/8
        elseif ((k == 1 .or. k == nLats) .and. iFace == nLons + 1 .and. &
                nLons >= 3) then
          dTAlong = (15*DTK_G(nLons, k) - 10*DTK_G(nLons - 1, k) &
                     + 3*DTK_G(nLons - 2, k))/8
        else
          dTAlong = 0.5*(DTK_G(iFace - 1, k) + DTK_G(iFace, k))
        endif
        W_D = 0.5*(W_DDG(iDirJ_, :, iFace - 1, k) + W_DDG(iDirJ_, :, iFace, k))
        ! Face length: the metric of the face times the cell width along K
        Length = FaceScaleJ_GB(iFace, k, iBlock) &
                 *0.5*(CoordK_GB(k + 1, iBlock) - CoordK_GB(k - 1, iBlock)) &
                 *0.5*(RadialDistance_GB(iAlt, iFace - 1, k, iBlock) &
                       + RadialDistance_GB(iAlt, iFace, k, iBlock))
        FluxJ_F(iFace, k) = (W_D(iDirJ_)*dTAcross + W_D(iDirK_)*dTAlong)*Length
        DiagJ_F(iFace, k) = W_D(iDirJ_)*Length &
                            *InvFaceDist_GDB(iAlt, iFace, k, iDirJ_, iBlock)
      enddo; enddo

      ! Faces across K: face k is between cells k-1 and k
      do iFace = 1, nLats + 1; do j = 1, nLons
        dTAcross = (Temp_G(iAlt, j, iFace) - Temp_G(iAlt, j, iFace - 1)) &
                   *InvFaceDist_GDB(iAlt, j, iFace, iDirK_, iBlock)
        if ((j == 1 .or. j == nLons) .and. iFace == 1 .and. nLats >= 3) then
          dTAlong = (15*DTJ_G(j, 1) - 10*DTJ_G(j, 2) + 3*DTJ_G(j, 3))/8
        elseif ((j == 1 .or. j == nLons) .and. iFace == nLats + 1 .and. &
                nLats >= 3) then
          dTAlong = (15*DTJ_G(j, nLats) - 10*DTJ_G(j, nLats - 1) &
                     + 3*DTJ_G(j, nLats - 2))/8
        else
          dTAlong = 0.5*(DTJ_G(j, iFace - 1) + DTJ_G(j, iFace))
        endif
        W_D = 0.5*(W_DDG(iDirK_, :, j, iFace - 1) + W_DDG(iDirK_, :, j, iFace))
        Length = FaceScaleK_GB(j, iFace, iBlock) &
                 *0.5*(CoordJ_GB(j + 1, iBlock) - CoordJ_GB(j - 1, iBlock)) &
                 *0.5*(RadialDistance_GB(iAlt, j, iFace - 1, iBlock) &
                       + RadialDistance_GB(iAlt, j, iFace, iBlock))
        FluxK_F(j, iFace) = (W_D(iDirK_)*dTAcross + W_D(iDirJ_)*dTAlong)*Length
        DiagK_F(j, iFace) = W_D(iDirK_)*Length &
                            *InvFaceDist_GDB(iAlt, j, iFace, iDirK_, iBlock)
      enddo; enddo

      do k = 1, nLats; do j = 1, nLons
        ! The cell area: lengths times the sine of the angle of the grid lines
        Area = CellLength_GDB(iAlt, j, k, iDirJ_, iBlock) &
               *CellLength_GDB(iAlt, j, k, iDirK_, iBlock) &
               /abs(DirToEN_DDGB(1, 1, j, k, iBlock)*DirToEN_DDGB(2, 2, j, k, iBlock) &
                    - DirToEN_DDGB(1, 2, j, k, iBlock)*DirToEN_DDGB(2, 1, j, k, iBlock))
        Flux = FluxJ_F(j + 1, k) - FluxJ_F(j, k) + FluxK_F(j, k + 1) - FluxK_F(j, k)
        Diag = DiagJ_F(j + 1, k) + DiagJ_F(j, k) + DiagK_F(j, k + 1) + DiagK_F(j, k)
        QDiag_C(iAlt, j, k) = Diag/Area
        QExpl_C(iAlt, j, k) = (Flux + Diag*Temp_G(iAlt, j, k))/Area
      enddo; enddo

    enddo

  end subroutine horiz_field_conduction

end module ModGitmHorizOps
