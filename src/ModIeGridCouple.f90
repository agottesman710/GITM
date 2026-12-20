! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModIeGridCouple

  ! GITM's values for the ionosphere (IE, UA -> IE coupling), on the IE grid.
  !
  ! The IE grid (CON Grid_C(IE_)) is a magnetic colatitude x magnetic local
  ! time grid: Colat_I from the north pole to the south pole (both
  ! hemispheres, 2*nTheta-1 nodes) and Psi_I, the angle from noon
  ! (MLT = Psi*12/pi + 12). Each node is mapped to its geographic position
  ! (apex coordinates with #APEX, the dipole otherwise, at the altitude of
  ! the lowest cell, as the dynamo's magnetic grid), and the altitude
  ! integrated quantities of GITM's blocks are interpolated there:
  !   'ped' Pedersen conductance (S)       PedersenConductance
  !   'hal' Hall conductance (S)           HallConductance
  !   'fac' neutral wind current (A/m2)    DivJuAlt
  !   'lat' magnetic latitude (deg), 'lon' magnetic local time (hours)
  ! Each node is taken by the one block whose extent contains it
  ! (LonFace_IB, LatFace_IB), so the values add up over the processors
  ! without overlap; the complete buffer is on processor 0 of GITM.
  !
  ! The geographic position of (magnetic latitude, magnetic longitude) does
  ! not change during a run, but the magnetic longitude of an IE node
  ! (fixed MLT) does. The positions are computed once on a table of fixed
  ! magnetic longitudes (the IE resolution in Psi) and interpolated in
  ! magnetic longitude (as unit vectors) for the current time.

  use ModMPI

  implicit none

  private ! except

  public:: get_values_on_ie_grid
  public:: ie_node_geo_position

  ! Table of geographic unit vectors: (3, nColat, 0:nMlon), magnetic
  ! longitude 360*k/nMlon; column nMlon is column 0
  integer:: nColatTable = 0, nMlonTable = 0
  real, allocatable:: Colat_I(:), XyzTable_DII(:,:,:)

contains
  !============================================================================
  subroutine set_table(nColat, ColatIn_I, nMlon)

    ! Geographic positions of the table nodes, computed by the processors
    ! column by column (each column in order of colatitude, so that the
    ! apex search starts from the previous node independently of the number
    ! of processors)

    use ModGITM, only: iProc, nProcs, iCommGITM, AltitudeColumn_G
    use ModInputs, only: UseApex, iStartTime
    use ModTime, only: iJulianDay
    use ModConstants, only: pi

    integer, intent(in):: nColat, nMlon
    real, intent(in):: ColatIn_I(nColat)

    integer, external:: jday
    integer:: i, k, iError, iNorth, iSouth
    real:: Date, aLat, aLon, gLat, gLon, ReferenceAlt, Xyz_D(3)
    real:: ApexLatMin, LatNorth, LatSouth, Weight
    !--------------------------------------------------------------------------
    if (allocated(XyzTable_DII)) deallocate(XyzTable_DII, Colat_I)
    nColatTable = nColat
    nMlonTable = nMlon
    allocate(XyzTable_DII(3, nColat, 0:nMlon), Colat_I(nColat))
    Colat_I = ColatIn_I
    XyzTable_DII = 0.0

    Date = iStartTime(1) + float(iJulianDay)/float(jday(iStartTime(1), 12, 31))
    ReferenceAlt = AltitudeColumn_G(1)/1000.0
    if (UseApex) call cofrm(Date)

    ! Apex latitude (reference height 0) is at least
    ! acos(sqrt(Req/(Req + Alt))) at altitude Alt (7.1 degrees at 100 km):
    ! the field line through the dip equator has its apex there. Nodes
    ! closer to the magnetic equator than this (plus a margin, where the
    ! inversion is ill conditioned) have no geographic point at the
    ! reference altitude; their positions are interpolated along the
    ! column between the nearest nodes on both sides.
    ApexLatMin = acos(sqrt(6378.137/(6378.137 + ReferenceAlt)))*180.0/pi + 2.0

    do k = iProc, nMlon - 1, nProcs
      aLon = 360.0*k/nMlon
      iNorth = 0
      iSouth = 0
      do i = 1, nColat
        ! The pole is the same point for every magnetic longitude
        aLat = max(-89.9, min(89.9, 90.0 - Colat_I(i)*180.0/pi))
        if (UseApex) then
          if (abs(aLat) < ApexLatMin) CYCLE
          if (aLat > 0) iNorth = i
          if (aLat < 0 .and. iSouth == 0) iSouth = i
          ! Newton iterations from the previous node of the column (the
          ! first one from its dipole position)
          if (i == 1) then
            call dipole_to_geo(aLat, aLon, ReferenceAlt, gLat, gLon)
            Xyz_D = unit_vector(gLat*pi/180.0, gLon*pi/180.0)
          endif
          call apex_inverse(Date, aLat, aLon, ReferenceAlt, Xyz_D)
        else
          call dipole_to_geo(aLat, aLon, ReferenceAlt, gLat, gLon)
          Xyz_D = unit_vector(gLat*pi/180.0, gLon*pi/180.0)
        endif
        XyzTable_DII(:, i, k) = Xyz_D
      enddo
      if (.not. UseApex) CYCLE
      if (iNorth == 0 .or. iSouth == 0) call stop_gitm('set_table: '// &
        'the IE grid has no nodes poleward of the apex latitude limit')
      LatNorth = 90.0 - Colat_I(iNorth)*180.0/pi
      LatSouth = 90.0 - Colat_I(iSouth)*180.0/pi
      do i = iNorth + 1, iSouth - 1
        Weight = (LatNorth - (90.0 - Colat_I(i)*180.0/pi))/(LatNorth - LatSouth)
        Xyz_D = (1.0 - Weight)*XyzTable_DII(:, iNorth, k) + &
                Weight*XyzTable_DII(:, iSouth, k)
        XyzTable_DII(:, i, k) = Xyz_D/sqrt(sum(Xyz_D**2))
      enddo
    enddo

    call MPI_Allreduce(MPI_IN_PLACE, XyzTable_DII, size(XyzTable_DII), &
                       MPI_REAL, MPI_SUM, iCommGITM, iError)
    XyzTable_DII(:, :, nMlon) = XyzTable_DII(:, :, 0)

  end subroutine set_table
  !============================================================================
  subroutine apex_inverse(Date, aLat, aLon, Alt, Xyz_D)

    ! The geographic position (unit vector Xyz_D, in: the starting point)
    ! with apex latitude and longitude aLat, aLon (degrees) at altitude Alt
    ! (km), by Newton iterations on the forward APEX routine (cofrm must
    ! have been called). The residual and the steps are taken in the
    ! tangent planes of the apex and the geographic unit spheres, so the
    ! poles are not special. apex_to_geo is not used: its longitude scan
    ! for every point makes it slow, and its tolerance is loose.

    use ModConstants, only: pi

    real, intent(in):: Date, aLat, aLon, Alt
    real, intent(inout):: Xyz_D(3)

    ! Finite difference step and tolerance (radians: 6 km and 0.6 m)
    real, parameter:: Delta = 1e-3, Tolerance = 1e-7
    integer, parameter:: MaxIter = 20
    integer:: iIter
    real:: Target_D(3), East_D(3), North_D(3), Apex_D(3), Res_I(2)
    real:: Geo1_D(3), Geo2_D(3), Jac_II(2, 2), Det, Step_I(2), Step
    character(len=*), parameter:: NameSub = 'apex_inverse'
    !--------------------------------------------------------------------------
    Target_D = unit_vector(aLat*pi/180.0, aLon*pi/180.0)
    call tangent_basis(Target_D, East_D, North_D)

    do iIter = 1, MaxIter
      Apex_D = apex_vector(Xyz_D)
      Res_I = [sum((Apex_D - Target_D)*East_D), sum((Apex_D - Target_D)*North_D)]
      if (sqrt(sum(Res_I**2)) < Tolerance) RETURN

      call tangent_basis(Xyz_D, Geo1_D, Geo2_D)
      Jac_II(:, 1) = residual_change(Geo1_D)
      Jac_II(:, 2) = residual_change(Geo2_D)
      Det = Jac_II(1, 1)*Jac_II(2, 2) - Jac_II(1, 2)*Jac_II(2, 1)
      if (abs(Det) < 1e-12) EXIT
      Step_I = -[Jac_II(2, 2)*Res_I(1) - Jac_II(1, 2)*Res_I(2), &
                 -Jac_II(2, 1)*Res_I(1) + Jac_II(1, 1)*Res_I(2)]/Det
      ! At most 0.1 radians per step
      Step = sqrt(sum(Step_I**2))
      if (Step > 0.1) Step_I = Step_I*0.1/Step
      Xyz_D = Xyz_D + Step_I(1)*Geo1_D + Step_I(2)*Geo2_D
      Xyz_D = Xyz_D/sqrt(sum(Xyz_D**2))
    enddo
    write(*, *) NameSub, ': no convergence at aLat, aLon, residual =', &
      aLat, aLon, sqrt(sum(Res_I**2))
    call stop_gitm(NameSub//': the apex coordinates could not be inverted')

  contains
    !==========================================================================
    function residual_change(Dir_D)

      ! Change of the residual per radian along the tangent direction Dir_D

      real, intent(in):: Dir_D(3)
      real:: residual_change(2), Moved_D(3)
      !------------------------------------------------------------------------
      Moved_D = apex_vector((Xyz_D + Delta*Dir_D)/sqrt(1.0 + Delta**2)) - Apex_D
      residual_change = [sum(Moved_D*East_D), sum(Moved_D*North_D)]/Delta

    end function residual_change
    !==========================================================================
    function apex_vector(Geo_D)

      ! Unit vector of the apex latitude and longitude of a geographic point

      real, intent(in):: Geo_D(3)
      real:: apex_vector(3)
      real:: gLat, gLon, A, ApexLat, ApexLon, Bmag, Bx, By, Bz, Potential
      !------------------------------------------------------------------------
      gLat = asin(max(-1.0, min(1.0, Geo_D(3))))*180.0/pi
      gLon = modulo(atan2(Geo_D(2), Geo_D(1))*180.0/pi, 360.0)
      call apex(Date, gLat, gLon, Alt, A, ApexLat, ApexLon, Bmag, Bx, By, &
                Bz, Potential)
      apex_vector = unit_vector(ApexLat*pi/180.0, ApexLon*pi/180.0)

    end function apex_vector
    !==========================================================================
  end subroutine apex_inverse
  !============================================================================
  subroutine tangent_basis(Xyz_D, East_D, North_D)

    ! Orthonormal tangent vectors at the unit vector Xyz_D: east and north,
    ! or any pair at the poles

    real, intent(in):: Xyz_D(3)
    real, intent(out):: East_D(3), North_D(3)
    !--------------------------------------------------------------------------
    East_D = [-Xyz_D(2), Xyz_D(1), 0.0]
    if (sum(East_D**2) < 1e-12) East_D = [0.0, 1.0, 0.0]
    East_D = East_D/sqrt(sum(East_D**2))
    North_D = [Xyz_D(2)*East_D(3) - Xyz_D(3)*East_D(2), &
               Xyz_D(3)*East_D(1) - Xyz_D(1)*East_D(3), &
               Xyz_D(1)*East_D(2) - Xyz_D(2)*East_D(1)]

  end subroutine tangent_basis
  !============================================================================
  function unit_vector(Lat, Lon)

    real, intent(in):: Lat, Lon ! radians
    real:: unit_vector(3)
    !--------------------------------------------------------------------------
    unit_vector = [cos(Lat)*cos(Lon), cos(Lat)*sin(Lon), sin(Lat)]

  end function unit_vector
  !============================================================================
  subroutine ie_node_geo_position(i, Psi, Lon, Lat, Mlt)

    ! Geographic longitude and latitude (radians) of the IE node with the
    ! table colatitude i and the angle Psi from noon (radians), now

    use ModGITM, only: SubsolarLatitude, SubsolarLongitude, &
                       MagneticPoleColat, MagneticPoleLon
    use ModConstants, only: pi

    integer, intent(in):: i
    real, intent(in):: Psi
    real, intent(out):: Lon, Lat, Mlt

    integer:: k
    real:: aLon, Weight, Xyz_D(3)
    !--------------------------------------------------------------------------
    Mlt = modulo(Psi*12.0/pi + 12.0, 24.0)
    call mlt2alon(Mlt, SubsolarLatitude, SubsolarLongitude, &
                  MagneticPoleColat, MagneticPoleLon, aLon)
    aLon = modulo(aLon, 360.0)*nMlonTable/360.0
    k = min(int(aLon), nMlonTable - 1)
    Weight = aLon - k
    Xyz_D = (1.0 - Weight)*XyzTable_DII(:, i, k) + &
            Weight*XyzTable_DII(:, i, k + 1)
    Xyz_D = Xyz_D/sqrt(sum(Xyz_D**2))
    Lat = asin(max(-1.0, min(1.0, Xyz_D(3))))
    Lon = modulo(atan2(Xyz_D(2), Xyz_D(1)), 2*pi)

  end subroutine ie_node_geo_position
  !============================================================================
  subroutine get_values_on_ie_grid(nColat, nPsi, ColatIn_I, Psi_I, nVar, &
                                   NameVar_V, Buffer_IIV)

    ! Collective (all GITM processors). Buffer_IIV is complete on
    ! processor 0 only. The electrodynamics (conductances, DivJuAlt) must
    ! be up to date (UA_calc_electrodynamics).

    use ModGITM, only: iProc, iCommGITM
    use ModSizeGitm, only: nLons, nLats, nBlocks, Unused_B
    use ModElectrodynamics, only: PedersenConductance, HallConductance, &
                                  DivJuAlt
    use ModGitmBatl, only: LonFace_IB, LatFace_IB, sync_subsolar
    use ModGitmGeometry, only: CoordJ_GB, CoordK_GB, lonlat_to_coord
    use ModConstants, only: pi

    integer, intent(in):: nColat, nPsi, nVar
    real, intent(in):: ColatIn_I(nColat), Psi_I(nPsi)
    character(len=*), intent(in):: NameVar_V(nVar)
    real, intent(out):: Buffer_IIV(nColat, nPsi, nVar)

    real, allocatable:: Count_II(:,:)
    integer:: i, j, iVar, iBlock, ii, jj, iError, nMissing
    real:: Lon, Lat, Mlt, CoordJ, CoordK, mFac, lFac
    character(len=*), parameter:: NameSub = 'get_values_on_ie_grid'
    !--------------------------------------------------------------------------
    if (nColat /= nColatTable .or. max(nPsi - 1, 1) /= nMlonTable) then
      call set_table(nColat, ColatIn_I, max(nPsi - 1, 1))
    elseif (any(ColatIn_I /= Colat_I)) then
      call set_table(nColat, ColatIn_I, max(nPsi - 1, 1))
    endif

    ! The node positions depend on the subsolar point: it must be the same
    ! on every processor, or a node is taken by two blocks or by none
    call sync_subsolar

    allocate(Count_II(nColat, nPsi))
    Buffer_IIV = 0.0
    Count_II = 0.0

    do j = 1, nPsi
      do i = 1, nColat
        call ie_node_geo_position(i, Psi_I(j), Lon, Lat, Mlt)
        call lonlat_to_coord(Lon, Lat, CoordJ, CoordK)

        do iBlock = 1, nBlocks
          if (Unused_B(iBlock)) cycle
          if (CoordJ < LonFace_IB(1, iBlock) .or. &
              CoordJ >= LonFace_IB(2, iBlock)) cycle
          if (CoordK < LatFace_IB(1, iBlock) .or. &
              CoordK >= LatFace_IB(2, iBlock)) cycle

          ! The cells around the point (the first ghost cells included)
          ii = 0
          do while (ii < nLons .and. CoordJ >= CoordJ_GB(ii + 1, iBlock))
            ii = ii + 1
          enddo
          jj = 0
          do while (jj < nLats .and. CoordK >= CoordK_GB(jj + 1, iBlock))
            jj = jj + 1
          enddo
          mFac = (CoordJ - CoordJ_GB(ii, iBlock))/ &
                 (CoordJ_GB(ii + 1, iBlock) - CoordJ_GB(ii, iBlock))
          lFac = (CoordK - CoordK_GB(jj, iBlock))/ &
                 (CoordK_GB(jj + 1, iBlock) - CoordK_GB(jj, iBlock))

          do iVar = 1, nVar
            select case (NameVar_V(iVar))
            case ('ped')
              Buffer_IIV(i, j, iVar) = interpolate(PedersenConductance(:, :, iBlock))
            case ('hal')
              Buffer_IIV(i, j, iVar) = interpolate(HallConductance(:, :, iBlock))
            case ('fac')
              Buffer_IIV(i, j, iVar) = interpolate(DivJuAlt(:, :, iBlock))
            case ('lat')
              Buffer_IIV(i, j, iVar) = 90.0 - ColatIn_I(i)*180.0/pi
            case ('lon')
              Buffer_IIV(i, j, iVar) = Mlt
            case default
              call stop_gitm(NameSub//': unknown variable '//NameVar_V(iVar))
            end select
          enddo
          Count_II(i, j) = Count_II(i, j) + 1.0
          EXIT
        enddo
      enddo
    enddo

    if (iProc == 0) then
      call MPI_Reduce(MPI_IN_PLACE, Buffer_IIV, size(Buffer_IIV), MPI_REAL, &
                      MPI_SUM, 0, iCommGITM, iError)
      call MPI_Reduce(MPI_IN_PLACE, Count_II, size(Count_II), MPI_REAL, &
                      MPI_SUM, 0, iCommGITM, iError)
      ! Every node is in exactly one block of a global grid
      nMissing = count(Count_II /= 1.0)
      if (nMissing > 0) then
        write(*, *) NameSub, ': IE nodes not in exactly one block:', nMissing
        call stop_gitm(NameSub//': the IE grid is not covered by GITM blocks')
      endif
    else
      call MPI_Reduce(Buffer_IIV, Buffer_IIV, size(Buffer_IIV), MPI_REAL, &
                      MPI_SUM, 0, iCommGITM, iError)
      call MPI_Reduce(Count_II, Count_II, size(Count_II), MPI_REAL, &
                      MPI_SUM, 0, iCommGITM, iError)
    endif
    deallocate(Count_II)

  contains
    !==========================================================================
    real function interpolate(Var_II)

      ! Bilinear in the generalized coordinates (as find_mag_point)

      real, intent(in):: Var_II(-1:nLons + 2, -1:nLats + 2)
      !------------------------------------------------------------------------
      interpolate = (1.0 - mFac)*(1.0 - lFac)*Var_II(ii, jj) + &
                    mFac*(1.0 - lFac)*Var_II(ii + 1, jj) + &
                    (1.0 - mFac)*lFac*Var_II(ii, jj + 1) + &
                    mFac*lFac*Var_II(ii + 1, jj + 1)

    end function interpolate
    !==========================================================================
  end subroutine get_values_on_ie_grid
  !============================================================================
end module ModIeGridCouple
!==============================================================================
