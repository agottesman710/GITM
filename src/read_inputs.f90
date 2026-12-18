! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

subroutine read_inputs(cFile)

  use ModGITM
  use ModInputs
  use ModMpi
  use ModReadParam, only: read_file, read_init, read_text, n_line_read
  implicit none

  character(len=*), intent(in) :: cFile

  character(len=iCharLen_) :: line
  logical :: IsThere
  integer :: iError, i

  if (.not. IsFramework) then
    ! Standalone: read through share's ModReadParam (handles #INCLUDE) so
    ! that BATL's parameter readers see the same text (see set_inputs).
    call report("Reading Inputs", 0)
    inquire(file=cFile, EXIST=IsThere)
    if (.not. IsThere) &
      call stop_gitm(trim(cFile)//" cannot be found by read_inputs")
    call read_file(cFile, iCommGITM)
    nLineReadParam = n_line_read()
    if (nLineReadParam + 1 > nInputMaxLines) &
      call stop_gitm("Too many lines of input in read_inputs")
    call read_init(iLineIn=0, nLineIn=nLineReadParam)
    iLineOffsetReadParam = 0
    cInputText = ''
    call read_text(cInputText)
    ! read_file drops #END and what follows it
    cInputText(nLineReadParam + 1) = "#END"
    nInputLines = nLineReadParam + 2
    RETURN
  endif

  if (iProc == 0) then

    call report("Reading Inputs", 0)

    nInputLines = 1

    inquire(file=cFile, EXIST=IsThere)
    if (.not. IsThere) &
      call stop_gitm(trim(cFile)//" cannot be found by read_inputs")

    open(iInputUnit_, file=cFile, status="old")

    iError = 0
    do while (iError == 0)

      read(iInputUnit_, '(a)', iostat=iError) line

      if (nInputLines > nInputMaxLines) &
        call stop_gitm("Too many lines of input in read_inputs")

      cInputText(nInputLines) = line
      nInputLines = nInputLines + 1

    enddo

    close(iInputUnit_)

    if (nInputLines == 0) &
      call stop_gitm("No lines of input read by read_inputs")

  endif

  ! Broadcast the number of lines and the text itself to all processors
  call MPI_Bcast(nInputLines, 1, MPI_Integer, 0, iCommGITM, ierror)

  if (iError > 0) &
    call stop_gitm("nInputLines could not be broadcast by read_inputs")

  call MPI_Bcast(cInputText, len(cInputText(1))*nInputLines, &
                 MPI_Character, 0, iCommGITM, ierror)

  if (iError > 0) &
    call stop_gitm("cInputText could not be broadcast by read_mpi")

end subroutine read_inputs
