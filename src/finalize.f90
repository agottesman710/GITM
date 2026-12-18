! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine finalize_gitm

  use ModGITM
  use ModInputs
  use ModGitmBatl, only: clean_gitm_batl
  use ModErrors

  implicit none

  integer :: iError, iBlock, iOutputType
  integer :: nMLTsTmp, nLatsTmp

  call start_timing("Finalize")

  ! if (.not. Is1D) &
  !   call UA_calc_electrodynamics(nMLTsTmp, nLatsTmp)

  ! Write every output type at the final time (not twice if write_output
  ! already wrote it at this time)
  call write_output(.true.)

  if (IsOpenLogFile) close(iLogFileUnit_)

  if (.not. IsFrameWork) call write_restart("UA/restartOUT/")

  if (iProc == 0) then
    open(unit=iOutputUnit_, file="GITM.DONE", status="unknown")
    close(iOutputUnit_)
  endif

  if (iProc == 0) then
    call report_errors
    call report_warnings
  endif

  call end_timing("Finalize")
  if (.not. IsFramework) call end_timing("GITM")

  if (iDebugLevel >= 0) call report_timing("all")

  call clean_gitm_batl

  ! cleanup mpi
  if (.not. IsFrameWork) call MPI_FINALIZE(iError)

end subroutine finalize_gitm
