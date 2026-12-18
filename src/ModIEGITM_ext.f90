! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModIEGITM

  ! Stand-alone GITM: the high-latitude models of ext/Electrodynamics
  ! (module ModIE), under the name that GITM uses, ModIEGITM. In the SWMF
  ! the module ModIEGITM comes from srcCoupleIE instead (IE values from the
  ! coupler); this file is not compiled there (src/Makefile IEGITM_OBJ).
  !
  ! The SWMF version has three more model indices and the auroral spectrum.
  ! Here the indices never match a model of ModIE (whose indices are 0 and
  ! up), and asking for the spectrum stops the code: only the SWMF provides
  ! one (#AURORAMODEL ...spec..., UseSpectrumAurora).

  use ModIE, ieModelExt => ieModel

  implicit none

  integer, parameter, public :: iSwmfPot_ = -101
  integer, parameter, public :: iSwmfAur_ = -102
  integer, parameter, public :: iSwmfSpec_ = -103

  type, public, extends(ieModelExt) :: ieModel
  contains
    procedure :: get_aurora_spectrum => no_aurora_spectrum
  end type ieModel

contains
  !============================================================================
  subroutine no_aurora_spectrum(this, eSpec, iSpec)

    class(ieModel) :: this
    real, intent(out) :: eSpec(:, :, :), iSpec(:, :, :)
    !--------------------------------------------------------------------------
    eSpec = 0.0
    iSpec = 0.0
    call stop_gitm('ModIEGITM: the auroral spectrum (UseSpectrumAurora) '// &
                   'is only available when GITM runs in the SWMF')

  end subroutine no_aurora_spectrum
  !============================================================================
end module ModIEGITM
