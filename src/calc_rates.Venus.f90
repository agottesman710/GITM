! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine calc_rates(iBlock)

! ----------------------------------------------------------------------------
! Modified (01/29/07) : SWB :  Add cp, kt, km formulation from vtgcm2d codes.
!                              Variables from Mars GITM used. CGS to MKS conversion.
! Modified (02/01/07) : SWB :  Add eddy thermal conductivity (reduced by Prandtl)
! Modified (02/06/07) : SWB :  Dimensioned array math redone correctly!
! Modified (02/07/07) : SWB :  RGAS specified (cgs); access arrays explicitly with
!                              all indices inside loops
! Modified (02/20/07) : SWB :  Conversion from cgs to mks for Kt and Km corrected.
!                              Comment out write statements (no longer needed)
! Modified (10/05/07) : SWB :  Scaling-off of Km for spin-up stability fo winds.
! Modified (13/03/26) : SWB :  Sens test of Km (eddy viscosity) for minimum wind impact
! Modified (13/04/18) : SWB :  Standard Km (eddy viscosity) for modest wind impact
! Modified (08/03/17) : SWB :  Rescaling of Eddy Viscosity for doubling of Kzz
! ----------------------------------------------------------------------------
  use ModGITM
  use ModRates
  use ModConstants
  use ModPlanet
  use ModInputs
  use ModEUV, only: SunPlanetDistance
  use ModSources, only: KappaEddyDiffusion

  implicit none

  integer, intent(in) :: iBlock

  integer :: iAlt, iIon, iSpecies, iError, iiAlt, iLat, iLon

  real, dimension(nAlts, nLons, nLats) :: &
    Tn, Ti, TWork1, TWork2, TWork3, NO2

  real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2) :: &
    Ne, mnd, Te, tmp, invmnd, invNe

  real :: ScaleHeight(nLons, nLats)

  real :: e2

! ------------------------------------------------------------------------------
! cpktkm.F add-ons
  integer :: is
  real ::  rrco2, cpco2, crn, prco
  real, dimension(8) ::  cmrf, com
  real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2) :: &
    po, pco, pco2, pn2, cpmix, ktmix, kmmix, &
    ttot, cokm, co2kt, cokt, tt, co2km

! ------------------------------------------------------------------------------

  logical :: trouble

  call report("calc_rates", 2)
  call start_timing("calc_rates")

  trouble = .false.

! ------------------------------------------------------------------------------

  cmrf = (/135.8, 185.7, 230.4, 271.0, 308.3, 343.3, 373.7, 406.1/)
  com = (/0.3966, 0.7692, 1.0776, 1.340, 1.574, 1.787, 1.986, 2.172/)

! -------------------------------------------------------------------------------
!     write(*,*) '1st, Some Preliminary Diagnostics for Calc_Rates ===----------------+'
!       do iLon = -1,nLons+2
!         do iLat = -1,nLats+2
!           do iAlt = -1,nAlts+2

!             if( .not. (Temperature(iAlt, iLon, iLat,iBlock) < 0.0) .and. &
!                 .not. (Temperature(iAlt, iLon, iLat,iBlock) > 0.0) ) then
!               write(*,*)'Temperature(',iLon,iLat,iAlt,iBlock,') = ',&
!                   Temperature(iAlt, iLon, iLat,iBlock)
!                   trouble = .true.
!             elseif( Temperature(iAlt, iLon, iLat,iBlock) <= -1.0e+300) then
!               write(*,*)'Temperature(',iLon,iLat,iAlt,iBlock,') = ',&
!                   Temperature(iAlt, iLon, iLat,iBlock)
!                   trouble = .true.
!             elseif(Temperature(iAlt, iLon, iLat,iBlock) >= 1.0e+300) then
!               write(*,*)'Temperature(',iLon,iLat,iAlt,iBlock,') = ',&
!                   Temperature(iAlt, iLon, iLat,iBlock)
!                   trouble = .true.
!             elseif(Temperature(iAlt, iLon, iLat,iBlock) <= 0.0) then
!               write(*,*)'Temperature(',iLon,iLat,iAlt,iBlock,') = ',&
!                   Temperature(iAlt, iLon, iLat,iBlock)
!                   trouble = .true.
!             endif

!             do iSpecies = 1,nSpecies !Total
!                  if( .not. (NDensityS(iAlt, iLon, iLat,iSpecies,iBlock) < 0.0) .and. &
!                      .not. (NDensityS(iAlt, iLon, iLat,iSpecies,iBlock) > 0.0) ) then
!                          write(*,*)'NDensityS(',iLon,iLat,iAlt,iSpecies,iBlock,') = ',&
!                           NDensityS(iAlt, iLon, iLat,iSpecies,iBlock)
!                    trouble = .true.
!                  elseif(NDensityS(iAlt, iLon, iLat,iSpecies,iBlock) <= -1.0e+300) then
!                    write(*,*)'NDensityS(',iLon,iLat,iAlt,iSpecies,iBlock,') = ',&
!                        NDensityS(iAlt, iLon, iLat,iSpecies,iBlock)
!                    trouble = .true.
!                  elseif(NDensityS(iAlt, iLon, iLat,iSpecies,iBlock) >= 1.0e+300) then
!                    write(*,*)'NDensityS(',iLon,iLat,iAlt,iSpecies,iBlock,') = ',&
!                        NDensityS(iAlt, iLon, iLat,iSpecies,iBlock)
!                    trouble = .true.
!                  elseif(NDensityS(iAlt, iLon, iLat,iSpecies,iBlock) <= 0.0) then
!                    write(*,*)'NDensityS(',iLon,iLat,iAlt,iSpecies,iBlock,') = ',&
!                        NDensityS(iAlt, iLon, iLat,iSpecies,iBlock)
!                    trouble = .true.
!                  endif
!             enddo !iSpecies = 1,nSpeciesTotal

!             if( .not. (NDensity(iAlt, iLon, iLat,iBlock) < 0.0) .and. &
!                 .not. (NDensity(iAlt, iLon, iLat,iBlock) > 0.0) ) then
!               write(*,*)'NDensity(',iLon,iLat,iAlt,iBlock,') = ',&
!                   NDensity(iAlt, iLon, iLat,iBlock)
!                   trouble = .true.
!             elseif( NDensity(iAlt, iLon, iLat,iBlock) <= -1.0e+300) then
!               write(*,*)'NDensity(',iLon,iLat,iAlt,iBlock,') = ',&
!                   NDensity(iAlt, iLon, iLat,iBlock)
!                   trouble = .true.
!             elseif(NDensity(iAlt, iLon, iLat,iBlock) >= 1.0e+300) then
!               write(*,*)'NDensity(',iLon,iLat,iAlt,iBlock,') = ',&
!                   NDensity(iAlt, iLon, iLat,iBlock)
!                   trouble = .true.
!             elseif(NDensity(iAlt, iLon, iLat,iBlock) <= 0.0) then
!               write(*,*)'NDensity(',iLon,iLat,iAlt,iBlock,') = ',&
!                   NDensity(iAlt, iLon, iLat,iBlock)
!                   trouble = .true.
!             endif

!           enddo
!         enddo
!      enddo

! -------------------------------------------------------------------------------

  if (trouble) then
    write(*, *) 'trouble found!!'
    write(*, *) 'Stop GITM'
    stop
  endif

! -------------------------------------------------------------------------------

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iDebugLevel > 4) write(*, *) "=====> mean major mass", iblock

!write(*,*) '==> calc_rates:  Before NDensityS Statements.'

  where (NDensityS(:, :, :, :, iBlock) < 1.0e3)
    NDensityS(:, :, :, :, iBlock) = 1.0e3
  end where

!write(*,*) '==> calc_rates:  Before IDensityS Statements.'

!  where(IDensityS < 1.0e3)
!    IDensityS = 1.0e3
!  end where

!write(*,*) '==> calc_rates:  Before Ne Set.'

  Ne = IDensityS(:, :, :, ie_, iBlock)

  ! We add 1 because this is in the denominator a lot, and the corners
  ! don't have anything. Total number density.

  mnd = (NDensity(:, :, :, iBlock) + 1.0)
  invmnd = 1/mnd
!write(*,*) '==> calc_rates:  Before MeanMajorMass Calculation.'

  MeanIonMass(:, :, :, iBlock) = 0.0
  MeanMajorMass(:, :, :, iBlock) = 0.0
  do iSpecies = 1, nSpecies
    MeanMajorMass(:, :, :, iBlock) = MeanMajorMass(:, :, :, iBlock) + &
                    Mass(iSpecies)* &
                    NDensityS(:, :, :, iSpecies, iBlock)
  enddo
  MeanMajorMass(:, :, :, iBlock) = MeanMajorMass(:, :, :, iBlock)*invmnd
!  MMM_3D(1:nAlts,1:nLons,1:nLats,iBlock) = MeanMajorMass(1:nAlts,1:nLons,1:nLats,iBlock)/AMU

! Once again, in the corners, the meanmajormass is 0.

  where (MeanMajorMass(:, :, :, iBlock) == 0) MeanMajorMass(:, :, :, iBlock) = Mass(1)

!write(*,*) '==> calc_rates:  Before MeanIonMass Calculation.'

  invNe = 1/Ne
  do iIon = 1, nIons - 1
    MeanIonMass(:, :, :, iBlock) = MeanIonMass(:, :, :, iBlock) + &
                  MassI(iIon)*IDensityS(:, :, :, iIon, iBlock)
  enddo
  MeanIonMass(:, :, :, iBlock) = MeanIonMass(:, :, :, iBlock)*invNe

! -------------------------------------------------------------------------------
  TempUnit(:, :, :, iBlock) = MeanMajorMass(:, :, :, iBlock)/Boltzmanns_Constant
! -------------------------------------------------------------------------------

!write(*,*) '==> calc_rates:  Before Mixing Ratio Calculation.'

!   Mixing Ratios needed for Kt and Km calculations below
!   Temperature Arrays needed for Kt amd Km calculation below

  ! do iAlt = 0, nAlts+1

!   Mixing Ratios
!    po(0:nAlts+1,:,:)   = NDensityS(0:nAlts+1,:,:,iO_,iBlock)*invmnd(0:nAlts+1,:,:)
!    pco(0:nAlts+1,:,:)  = NDensityS(0:nAlts+1,:,:,iCO_,iBlock)*invmnd(0:nAlts+1,:,:)
!    pn2(0:nAlts+1,:,:)  = NDensityS(0:nAlts+1,:,:,iN2_,iBlock)*invmnd(0:nAlts+1,:,:)
!    pco2(0:nAlts+1,:,:) = NDensityS(0:nAlts+1,:,:,iCO2_,iBlock)*invmnd(0:nAlts+1,:,:)

! !   Temperature Based Arrays
!    ttot(0:nAlts+1,:,:) = Temperature(0:nAlts+1,:,:,iBlock) * &
!                          TempUnit(0:nAlts+1,:,:,iBlock)
!    tt(0:nAlts+1,:,:) = ttot(0:nAlts+1,:,:)**0.69

  po = NDensityS(:, :, :, iO_, iBlock)*invmnd
  pco = NDensityS(:, :, :, iCO_, iBlock)*invmnd
  pn2 = NDensityS(:, :, :, iN2_, iBlock)*invmnd
  pco2 = NDensityS(:, :, :, iCO2_, iBlock)*invmnd

!   Temperature Based Arrays
  ttot = Temperature(:, :, :, iBlock)* &
         TempUnit(:, :, :, iBlock)
  tt = ttot**0.69

!  enddo

! -------------------------------------------------------------------------------

  !\
  ! These are needed for the Euv Heating and other thermodynamics:
  !/

!write(*,*) '==> calc_rates:  Before Kt, Km Calculation (after vtgcm2d).'

! -------------------------------------------------------------------------------
!---- KT, KM FORMULATION TAKEN FROM VTGCM INPUT DATASET CODE
!     ( BANKS AND KOCKARTS )
!---- KM=((PO*3.9)+(PN2*3.42))*TT*1.E-06 +(PCO*COKM)+(PCO2*CO2KM)
!---- KT=((PO*75.9)+(PN2*56.))*TT +(PCO*COKT)+(PCO2*CO2KT)
! -------------------------------------------------------------------------------
  ! Loop order (lon, lat, alt) kept on purpose: crn and prco are only set
  ! conditionally, so their values carry over from the previous point.
  do iLon = -1, nLons + 2
    do iLat = -1, nLats + 2
      do iAlt = 0, nAlts + 1

! co2 factors:

        is = int((ttot(iAlt, iLon, iLat) - 173.3)/100.)

        if (is <= 1) is = 1
        if (is >= 7) is = 7

        rrco2 = RGAS*AMU/Mass(iCO2_)

        if (ttot(iAlt, iLon, iLat) < 500.) &
          crn = 1.64 - (ttot(iAlt, iLon, iLat) - 500.)*2.5e-4
        co2km(iAlt, iLon, iLat) = cmrf(is) + (cmrf(is + 1) - cmrf(is))* &
                                  (ttot(iAlt, iLon, iLat) - (is*100.+73.3))*0.01

        co2km(iAlt, iLon, iLat) = co2km(iAlt, iLon, iLat)*1.e-06
        cpco2 = 3.5*RGAS*AMU/Mass(iCO2_)
        co2kt(iAlt, iLon, iLat) = (cpco2 - rrco2)*co2km(iAlt, iLon, iLat)*crn
!
! co factors:

        is = int(ttot(iAlt, iLon, iLat)/100.)
        if (is <= 1) is = 1
        if (is >= 7) is = 7
        if (ttot(iAlt, iLon, iLat) > 400.) prco = 0.72
        if (ttot(iAlt, iLon, iLat) > 300. .and. ttot(iAlt, iLon, iLat) < 400.) &
          prco = 0.73 - (ttot(iAlt, iLon, iLat) - 350.)*1.5e-04
        if (ttot(iAlt, iLon, iLat) < 300.) &
          prco = 0.75 - (ttot(iAlt, iLon, iLat) - 250.)*2.6e-04
        cokm(iAlt, iLon, iLat) = com(is) + (com(is + 1) - com(is))* &
                                 (ttot(iAlt, iLon, iLat) - 100.*is)*0.01
        cokm(iAlt, iLon, iLat) = cokm(iAlt, iLon, iLat)*1.65e-04
        cokt(iAlt, iLon, iLat) = (3.5*RGAS* &
                                  cokm(iAlt, iLon, iLat))/(28.*prco)
!
! Total mixture kt and km formulation : B&K (1973) from vtgcm2d code
! *******Modified the units (cgs to mks for Mars GIM code)*******
! *******Corrected units (2/20/07); S. W. Bougher *******

        kmmix(iAlt, iLon, iLat) = ((pn2(iAlt, iLon, iLat)*3.42 + &
                                    po(iAlt, iLon, iLat)*3.9)*1.0e-06*tt(iAlt, iLon, iLat) + &
                                   pco2(iAlt, iLon, iLat)*co2km(iAlt, iLon, iLat) + &
                                   pco(iAlt, iLon, iLat)*cokm(iAlt, iLon, iLat))*0.10

        ktmix(iAlt, iLon, iLat) = ((po(iAlt, iLon, iLat)*75.9 + &
                                    pn2(iAlt, iLon, iLat)*56.)*tt(iAlt, iLon, iLat) + &
                                   pco(iAlt, iLon, iLat)*cokt(iAlt, iLon, iLat) + &
                                   pco2(iAlt, iLon, iLat)*co2kt(iAlt, iLon, iLat))* &
                                  1.0E-05

      enddo
    enddo
  enddo
! -------------------------------------------------------------------------------

  if (iDebugLevel > 4) write(*, *) "=====> Before cp and kappatemp", iblock

  do iLat = 1, nLats
    do iLon = 1, nLons
      do iAlt = 0, nAlts + 1

! -------------------------------------------------------------------------------
!
!    if (Is1D .and. UseKappa1DCorrection) then
!       KappaTemp(iAlt,:,:,iBlock) = KappaTemp0 * &
!            (Temperature(iAlt,1:nLons,1:nLats,iBlock) * &
!            TempUnit(iAlt,1:nLons,1:nLats,iBlock) / &
!            Kappa1DCorrectionFactor)**Kappa1dCorrectionPower
!    else
!       KappaTemp(iAlt,:,:,iBlock) = KappaTemp0 * &
!           (Temperature(iAlt,1:nLons,1:nLats,iBlock) * &
!            TempUnit(iAlt,1:nLons,1:nLats,iBlock))**0.75
!    endif

        KappaTemp(iAlt, iLon, iLat, iBlock) = ktmix(iAlt, iLon, iLat)

! -------------------------------------------------------------------------------
! This adds the eddy turbulent conduction Term (scaled by Prandtl number)
! Simplified from Yue's
! Prandtl = 10. Small to Start!
!

        KappaTemp(iAlt, iLon, iLat, iBlock) = &
          KappaTemp(iAlt, iLon, iLat, iBlock) + &
          KappaEddyDiffusion(iAlt, iLon, iLat, iBlock)*cp(iAlt, iLon, iLat, iBlock)* &
          Rho(iAlt, iLon, iLat, iBlock)/10.
! -------------------------------------------------------------------------------

!   Earth GITM formulation for Molecular Viscosity (mks)
!    ViscCoef(iAlt,:,:,iBlock) = 4.5e-5 * &
!         (Temperature(iAlt,1:nLons,1:nLats,iBlock)*&
!         TempUnit(iAlt,1:nLons,1:nLats,iBlock)/ 1000.)**(-0.71)
!   MTGCM formulation for Molecular Viscosity requires cgs to mks conversion
!   * Scaling of Molecular Viscosity for spun-up stability
!    ViscCoef(iAlt,:,:,iBlock) =  kmmix(iAlt,1:nLons,1:nLats)*10.0
!   * No scaling of molecular vciscosity
        ViscCoef(iAlt, iLon, iLat, iBlock) = kmmix(iAlt, iLon, iLat)

!  * Benchmark: Jan.-March 2013
!    ViscCoef(iAlt,1:nLons,1:nLats,iBlock)  =  ViscCoef(iAlt,1:nLons,1:nLats,iBlock)  + 500.0*&
!                          Rho(iAlt,1:nLons,1:nLats,iBlock)*KappaEddyDiffusion(iAlt,1:nLons,1:nLats,iBlock)
!  * Rescaled as KappaEddyDiffusion is Doubled : August 2017
!    ViscCoef(iAlt,1:nLons,1:nLats,iBlock)  =  ViscCoef(iAlt,1:nLons,1:nLats,iBlock)  + 250.0*&
!                          Rho(iAlt,1:nLons,1:nLats,iBlock)*KappaEddyDiffusion(iAlt,1:nLons,1:nLats,iBlock)
!  * Rescaled as KappaEddyDiffusion is Doubled plus new Testing : September 2017
        ViscCoef(iAlt, iLon, iLat, iBlock) = ViscCoef(iAlt, iLon, iLat, iBlock) + &
                                             200.0*Rho(iAlt, iLon, iLat, iBlock) &
                                             *KappaEddyDiffusion(iAlt, iLon, iLat, iBlock)

!     Visc_3D(iAlt,:,:,iBlock) =  kmmix(iAlt,1:nLons,1:nLats)

! -------------------------------------------------------------------------------
      enddo
    enddo
  enddo

  call end_timing("calc_rates")

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iDebugLevel > 4) write(*, *) "=====> Done with calc_rates"

end subroutine calc_rates

subroutine calc_collisions(iBlock)

  use ModGITM
  use ModRates
  use ModConstants
  use ModPlanet
  use ModInputs
  use ModSources, only: KappaEddyDiffusion

  implicit none

  integer, intent(in) :: iBlock

  real, dimension(nAlts, nLons, nLats) :: Tn, Ti, e2

  integer :: iError

  real, dimension(-1:nAlts + 2, -1:nLons + 2, -1:nLats + 2) :: &
    Ne, mnd, Te

  !\
  ! Need to get the neutral, ion, and electron temperature
  !/

  Tn = Temperature(1:nAlts, 1:nLons, 1:nLats, iBlock)* &
       TempUnit(1:nAlts, 1:nLons, 1:nLats, iBlock)
  Ti = ITemperature(1:nAlts, 1:nLons, 1:nLats, iBlock)

  mnd = NDensity(:, :, :, iBlock) + 1.0
  Ne = IDensityS(:, :, :, ie_, iBlock)

  !\
  ! -----------------------------------------------------------
  ! Collision Frequencies
  ! -----------------------------------------------------------
  !/

  e_gyro(:, :, :, iBlock) = &
    Element_Charge*B0(:, :, :, iMag_, iBlock)/Mass_Electron

  e2 = Element_Charge*Element_Charge

!
! Ion Neutral Collision Frequency (From Kelley, 1989, pp 460):
!

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iDebugLevel > 4) write(*, *) "=====> vin", iblock

  Collisions(:, :, :, iVIN_, iBlock) = 2.6e-15*(mnd + Ne)/sqrt(MeanMajorMass(:, :, :, iBlock)/AMU)

!
! Electron Neutral Collision Frequency
!

  if (UseBarriers) call MPI_BARRIER(iCommGITM, iError)
  if (iDebugLevel > 4) write(*, *) "=====> ven", iblock

  Te = eTemperature(:, :, :, iBlock)
  where (te == 0.0) te = 1000.0
  Collisions(:, :, :, iVEN_, iBlock) = 5.4e-16*(mnd)*sqrt(Te)

!!!!
!!!! Electron Ion Collision Frequency
!!!!
!!!
!!!  if (UseBarriers) call MPI_BARRIER(iCommGITM,iError)
!!!  if (iDebugLevel > 4) write(*,*) "=====> vei", iblock
!!!
!!!  tmp = (34.0 + 4.18*log((TE**3.0)/(Ne*1.0e-6)))
!!!  Collisions(:,:,:,iVEI_,iBlock) = tmp*Ne*TE**(-3.0/2.0) * 1.0e-6

!!  Collisions(:,:,:,VEI,iBlock) = (34.0 + 4.18*log((TE**3.0)/(Ne*1.0e-6))) &
!!       * Ne * TE**(-3.0/2.0) * 1.0e-6
!

  i_gyro(:, :, :, iBlock) = Element_Charge*B0(:, :, :, iMag_, iBlock)/MeanIonMass(:, :, :, iBlock)

end subroutine calc_collisions

subroutine calc_viscosity_coef(iBlock)

  use ModGITM

  implicit none

  integer, intent(in) :: iBlock

end subroutine calc_viscosity_coef
