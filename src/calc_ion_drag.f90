! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine calc_ion_drag(iBlock)

  use ModInputs
  use ModSources
  use ModGITM
  implicit none

  integer, intent(in) :: iBlock
  integer :: iErr, iSpecies, iDir

  real :: tmp(nAlts, nLons, nLats)
  real :: RhoI(nAlts, nLons, nLats)

  if (iDebugLevel > 4) write(*, *) "=====> Ion Drag", iproc
  if (UseBarriers) call MPI_BARRIER(iCommGITM, iErr)

  RhoI = IDensityS(1:nAlts, 1:nLons, 1:nLats, ie_, iBlock)* &
         MeanIonMass(1:nAlts, 1:nLons, 1:nLats, iBlock)

  !
  ! This method should work, but seems to be way, way too strong, and I don't know why:
  !

!  if (UseIonDrag) then
!
!     do iSpecies = 1, nSpecies
!
!        Weight = Mass(iSpecies) * NDensityS(1:nAlts,1:nLons,1:nLats,iSpecies,iBlock) / &
!             Rho(1:nAlts,1:nLons,1:nLats,iBlock)
!
!        do iIon = 1, nIons-1
!
!           ! Generalize to use all collisions, AJR - Nov. 3, 2019
!
!           tmp = &
!                IonCollisions(1:nAlts,1:nLons,1:nLats,iIon,iSpecies,iBlock) * &
!                IDensityS(1:nAlts,1:nLons,1:nLats,iIon,iBlock) * MassI(iIon) / &
!                (NDensityS(1:nAlts,1:nLons,1:nLats,iSpecies,iBlock) * Mass(iSpecies))
!
!           do iDir = 1, 3
!              IonDrag(:,:,:,iDir,iBlock) = IonDrag(:,:,:,iDir,iBlock) + &
!                   tmp * &
!                   (IVelocity(1:nAlts,1:nLons,1:nLats,iDir,iBlock) - &
!                   Velocity(1:nAlts,1:nLons,1:nLats,iDir,iBlock)) * &
!                   Weight
!           enddo
!
!           VerticalIonDrag(:,:,:,iSpecies,iBlock) = VerticalIonDrag(:,:,:,iSpecies,iBlock) + &
!                tmp * &
!                (IVelocity(1:nAlts,1:nLons,1:nLats,iUp_,iBlock) - &
!                VerticalVelocity(1:nAlts,1:nLons,1:nLats,iSpecies,iBlock))
!
!        enddo
!     enddo
!
!  endif

  tmp = Collisions(1:nAlts, 1:nLons, 1:nLats, iVIN_, iBlock)* &
        RhoI/Rho(1:nAlts, 1:nLons, 1:nLats, iBlock)

  do iDir = 1, 3
    IonDrag(:, :, :, iDir, iBlock) = tmp* &
                                     (IVelocity(1:nAlts, 1:nLons, 1:nLats, iDir, iBlock) - &
                                      Velocity(1:nAlts, 1:nLons, 1:nLats, iDir, iBlock))
  enddo

  ! F_iondrag = rho_i/rho * Vis * (Ui-Un)
  ! where Vis = Vin *(Ns/N)

  do iSpecies = 1, nSpecies

    tmp = Collisions(1:nAlts, 1:nLons, 1:nLats, iVIN_, iBlock)* &
          RhoI/ &
          (Mass(iSpecies)* &
           NDensityS(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock))* &
          (NDensityS(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock)/ &
           NDensity(1:nAlts, 1:nLons, 1:nLats, iBlock))

    VerticalIonDrag(:, :, :, iSpecies, iBlock) = tmp* &
                                                 (IVelocity(1:nAlts, 1:nLons, 1:nLats, iUp_, iBlock) - &
                                                  VerticalVelocity(1:nAlts, 1:nLons, 1:nLats, iSpecies, iBlock))

  enddo

end subroutine calc_ion_drag

