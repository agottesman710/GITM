# Develop bugs fixed on the BATL branch

Bugs found in `develop` (commit 2f70c33) while the grid was moved to BATL,
and fixed on this branch. They were found by nagfor `-C=all -nan
-ieee=stop` runs, by gfortran `-fcheck=all` runs, by code review, and by
tests that run the same case on different numbers of processors.

"Results" says whether a run that develop could already do (Earth, one
block per processor) gives different output after the fix.

## Uninitialized and out-of-bounds data

| Where | Bug | Fix | Results |
|---|---|---|---|
| `src/set_inputs.f90`, `read_in_int/real/time/logical/string` | `variable` was `intent(out)`, but the read is skipped when an earlier read of the command failed (optional trailing parameters, e.g. in `#DYNAMO`). The variable became undefined instead of keeping its default. | `intent(inout)`. | No change with gfortran (in practice the old value survived); nagfor `-nan` read NaN. |
| `src/vertical_solver_rusanov.f90`, `advance_vertical_1stage` | `NewVertVel` was `intent(out)` but only `1:nAlts` is set; the callers then read the ghost cells, which were undefined. Hit with `#AUSMSOLVER F`. | `intent(inout)`. | No change with gfortran. |
| `src/vertical_solver_ausm.f90` | After the altitude loop, `VertTau(iAlt)` was written with `iAlt = nAlts+3`, an out-of-bounds write when `#DAMPING T`. The block (and the sponge `NuSP`) was never used by the AUSM solver. | Removed the dead block and its unused variables. | No change (memory corruption risk removed). `#DAMPING` still has no effect with the AUSM solver, as before. |
| `src/ModGITM.f90` (`ExB`, `EField` and about 100 other arrays) | Static arrays read before they are set (e.g. `UA_calc_electrodynamics` reads `EField` during initialize; `minval(IDensityS)` over unused blocks). | All block arrays are allocated and zeroed in `init_mod_gitm`. | No change (gfortran zero-filled them). |
| `src/ModSources.f90` | Allocatable source arrays (e.g. `LowAtmosRadRate`) not initialized. | Zeroed when allocated. | No change for Earth. |
| `srcSphereAB` (old grid library) | `AB_ITER_create` kept a pointer to a dummy argument whose actual (`uam_grp`) had no `TARGET`: a dangling pointer. | The library is replaced by BATL. | None. |
| `src/output_common.f90`, `output_3demi`, `output_1demi` | `Emissions` holds interior cells only (`1:nLons, 1:nLats, 1:nAlts`), but the writers looped over the ghost cells (`-1:nLons+2`, ...) and read it out of bounds. | The output producers (`fill_3demi`, `fill_1demi`, from the couple2swmf output system) write the interior only. | 3DEMI/1DEMI files have no ghost cells; before, they could not be written at all (see `bad_outputtype` below). |

## Wrong with more than one block per processor

develop stopped Earth runs with more than one block per processor. These
are the bugs behind that restriction. With them fixed the restriction is
gone, and a run gives byte-identical output on any number of processors.

| Where | Bug | Fix |
|---|---|---|
| `check_for_nans.f90`, `correct_min_ion_density` and diagnostics | Only block 1 was checked or corrected. | All used blocks. |
| `Earth.f90`, `calc_eddy_diffusion_coefficient` | Zeroed `KappaEddyDiffusion` of all blocks for each block, so all but the last block had no eddy diffusion. | Zero the current block only. |
| `aurora.Earth.f90` | `AuroralIonRateS = 0` cleared all blocks; the hemispheric power normalization summed one block's power across processors. | Per block; the hemispheric power is summed over all blocks in a fixed order (`sum_all_blocks`). |
| `aurora.Earth.f90`, `initialize_fang_arrays` | Called once per block; the second `allocate` failed. | Return if already allocated. |
| `get_glow.f90`, `calc_sources.f90`, `calc_euv.f90`, `Earth.f90` | Whole arrays (all blocks) were zeroed or updated inside per-block routines. | Index the current block. |
| `get_potential.f90` | MPI collectives (cross polar cap potential, aurora checks) inside the per-block routine: wrong results with several blocks, and a hang when processors have different numbers of blocks. | Moved to `get_potential(0)`, called once by every processor after its block loop. |
| `initialize.f90`, `advance.f90` | `get_potential(1)`: only block 1 got a potential. | All blocks. |
| `tides.f90` (HME and file tides) | Block 1 hard-coded. HME read its coefficient files only for `iBlock == 1`, so not at all when block 1 is unused or the processor has no blocks. | All used blocks; the files are read once per day per processor. |
| `calc_electrodynamics.f90`, magnetic grid (`apex_to_geo` seeds) | The apex-to-geographic inversion iterates from a seed to a loose tolerance (stop below 1 km or after 20 steps), so its result depends on the seed. The seed came from the previous magnetic longitude column, but the columns are split among the processors, so the first column of every processor was seeded differently: the geographic positions of the magnetic grid (up to 0.6 degrees) and the dynamo depended on the number of processors. The seed was also passed in radians to a routine that expects degrees, so every seeded search started near the equator. | Seed from the previous point of the same column, in degrees (the first point of a column searches from scratch). | The dynamo (#APEX T) changes at the percent level; 2 and 4 processors are now byte-identical. |
| `user.f90`, `user.etemp.f90`, `user.aurora.f90` (`user_perturbation`, #PERTURBATION) | The perturbation width came from block 1's spacing; block 1 is unused on a processor without blocks or after AMR (width 0, NaN). | The root-grid cell size from #GRID. | #PERTURBATION runs only. |

## Other

| Where | Bug | Fix | Results |
|---|---|---|---|
| `share/Library/src/ModUtility.f90`, `CON_stop` (stand-alone stub) | Printed only "CON_stop cannot be called in GITM stand-alone mode" and aborted, dropping the caller's message. A BATL stop (for example, a regrid needing more blocks than #GRIDBLOCK allows) gave no hint of the cause. | Also prints the message. | Output only. |
| `src/ModHmeModel.f90` | Its own `real :: pi = 3.141592` (relative error 2e-7), a variable, not a constant. | Uses `ModConstants`' `pi`. | HME tides change at the 1e-7 level. |
| `src/ModHmeModel.f90` (`read_HmeInputs`, `read_hme_file`, `read_coef_file`) | A missing file printed a message and returned; the run went on with unread arrays and segfaulted. TIDI coefficients exist only for some dates (`tidi_coef/<year>`: 2003, 2008, 2010, ...), so any other start date crashed. | `stop_gitm` with the file name. | None for valid runs; a clear stop otherwise. |
| `src/tides.f90`, `update_hme_tides` | The HME fields hold the longitudes -1:nLons+2 at indexes 1:nLons+4, but were read with the GITM index `iLon` itself: the tides were shifted 2 cells in longitude, and the 2 western ghost cells read outside the arrays. | Read index `iLon + 2`. | HME tides move to the right longitudes. |
| `src/tides.f90`, `init_hme` | The altitude interpolation weight used `hmeAlts(iAlt_Hme(iAlt + 1))` (the next GITM cell's index, not yet set: 0 or garbage) instead of `hmeAlts(iAlt_Hme(iAlt) + 1)`. Out of bounds; with -fcheck it stops, without it the weight is garbage or the run crashes. | `iAlt_Hme(iAlt) + 1`. | HME tides at the lower boundary change. |
| `src/calc_electron_temperature.Earth.f90`, `calc_electron_ion_sources` (horizontal part of the heat conduction along B, `Qeconhm`, `Qiconhm`) | The conductivity-gradient cross term `sin(dec) cos(dec)/sin(theta) * (dT/dtheta dLambda/dphi + dT/dphi dLambda/dtheta)` used `dtedtheta*dledphe` twice (ions: `dtidtheta*dlidphe` twice), so the `dT/dphi dLambda/dtheta` half was missing. `calc_electron_temperature.Titan.f90` has the same lines (not changed: Earth only). | Second product `dtedphe*dledtheta` (ions `dtidphe*dlidtheta`). | Small: after 5 min (3d_apex) Te and Ti change by about 1e-5 of their global rms; after 2 min (3d_default 4x4) Te by at most 2e-4 relative, the ion drift by up to 5% where it is small. 1D unchanged. Only the legacy operators (`#GEOMETRYOPS legacy`, the default) use this formula. |
| `src/ModHmeModel.f90`, `set_hme_longitudes` | Converted radians to degrees with a literal `3.141592`. | `pi`. | HME longitudes change at the 1e-7 level. |
| `srcData/UAM.in.1d`, `UAM.in.3d`, `UAM.in.test`, `UAM.in.Full`, `srcData/Earth/*`, `Eclipses`, `Mars`, `Titan`, `Venus`; `srcTests/auto_test/UAM.in.02.eclipse.test.manualonly`; `srcTests/test.IonPrecip/UAM.in` (18 files) | `#SOLARWIND` had 4 values, but `set_inputs` reads 5 (`swN`), so these inputs stopped at start-up. | Added `5.0  Solar wind density (/cc)`. | These inputs run again. |
| `set_horizontal_bcs.f90` (#GITMBCS) | The north boundary was tested with `LatStart > -pi/2` instead of `LatEnd < pi/2`: no north boundary for a domain that starts at the south pole, and a spurious one at the north pole (the virtual pole ghost cells lie beyond LatEnd) for a domain that ends there. | One edge test for both boundary-condition paths (`is_domain_edge`). | Regional #GITMBCS runs only. |
| `calc_physics.f90` (non-Earth MLT) | The north-pole test used `Latitude(0)` (the south ghost cell) instead of `Latitude(nLats+1)`. | `has_pole`. | Non-Earth only. |
| `Config.pl -s`, `-show` | `share`'s `show_settings_` exits before GITM's `show_settings`, so the grid size was never shown; and GITM called `show_settings_` again, so the installation summary was printed twice (`-show` stand-alone; in the SWMF, `-s` repeated what the SWMF's `Config.pl -show` had already printed). | GITM shows only its own settings (block size, planet). | None. |
| `share/Scripts/DiffNum.py` (used by `srcTests/auto_test/run_all_tests.sh`) | `#!/usr/bin/env python`: there is no `python` on macOS, so the test comparison could not run. | `python3`. | None. |
| `ext/Electrodynamics` (separate repository, `run_weimer05_model`) | `setmodel` was called only when the dipole tilt changed, so changes of IMF By, Bz, solar wind speed or density were ignored until the next tilt change. | Call it when any of them changes. **Fixed only in the local clone; needs a pull request to GITMCode/Electrodynamics.** | Weimer05 potential follows the drivers. |
| `src/output_common.f90`, `bad_outputtype` | `NameValidTypes` lacks `3DEMI` and `1DEMI`, so `#SAVEPLOTS` refused them although their writers exist. | The type list is the output system's `is_known_output_type`. | 3DEMI/1DEMI can be requested. |
| `src/output_common.f90`, `output_3dthm` (`Conduction`, `ChemicalHeatingRate`) and `output_3dmoh` (`Visc_Ve_rshear`, `Visc_Vn_rshear`) | Divided by `dt`, which is 0 at the output before the first step: Inf/NaN in the initial file (a floating-point trap with `-ffpe-trap=zero`). | 0 when `dt = 0` (`fill_3dthm`, `fill_3dmoh`). | Only the initial 3DTHM/3DMOH file changes (0 instead of Inf/NaN). |
| `srcPython/pGITM.py`, `read_header` (TIME) | The milliseconds of the header were passed as the seventh argument of `datetime.datetime`, which is microseconds: the file times were off by up to 1 ms (999 us instead of 999 ms). | `iMilli*1000`. | Times with milliseconds only (sub-second outputs). |
| `Makefile`, `install` | The files touched at installation were found through `${UADIR}` (`${UADIR}/srcSphereAB`); in the SWMF, `UADIR` still points to the previously selected UA version (`UA/Empty` on a fresh install) while the components are installed, so `Config.pl -install` failed for GITM. couple2swmf had fixed it for srcSphereAB. | Paths relative to the GITM directory (also for srcUABATL and srcCoupleIE). | SWMF installation only. |
| `src/calc_electrodynamics.f90`, `UA_calc_electrodynamics` (fill of `KDlmMC` near the magnetic equator) | The wind-driven current K_lambda is filled in within 8 deg of the equator by 0.92 per point, which leaves 0.92^16 = 26% of it at the equator. In the folded (abs(lambda)) dynamo equation the lambda part of the source integrates to -K_lambda(equator), so this is a net current source along the equator: the whole low-latitude potential is offset, by about -90 kV with `DynamoHighLatBoundary` 88 (SWMF runs: -95 to -134 kV) and about -20 kV with 65. The comment at `doDynamoSubtractEquatorialAvg` in `ModInputs.f90` already said the fill tapers to 0. | Linear taper from the 8 deg value to 0 at the equator. | Standalone, Weimer, 88 deg: low-latitude mean -92 -> -8 kV (00:01), steady in time; 65 deg: -21 -> -7 kV. Same with a 100x tighter solver tolerance. Mirror, boundary conditions and tolerance had no effect on the offset. |
| `src/calc_electrodynamics.f90`, `UA_calc_electrodynamics` (equator row of the summed conductances) | `SigmaPPMC`, `SigmaLLMC`, `SigmaPLMC` and `SigmaLPMC` at the equator are set from the neighbors before the two hemispheres are summed: Sigma_PP and Sigma_LL were half of the summed values beside them, and Sigma_PL and Sigma_LP had the southern sign and were clamped to +-0.001. | Set the equator row from the summed neighbors after the sum. | A few kV at low latitudes (standalone, with the K_lambda fix). |

## Found but not fixed

- **Restart:** a restarted run is not exactly the continuous run (T up to
  2% on a 4x4 grid after 10 min). The same happens in develop. Cause not
  found; see `~/Research/devToDo/gitmRestartMismatch.md`.
- **Heat conduction along B (horizontal part):** in
  `calc_electron_ion_sources`, the term `- sin(dec) cos(dec) cos(theta)/sin^2(theta)
  dT/dphi` is wrong under either reading of the formula, and the divergence
  form's `- cos^2(dec) tan(lat) dT/dlat` term is missing. Not corrected (user's
  decision); see `~/Research/devToDo/gitmFieldConductionMetric.md`. The
  generic operators (`#GEOMETRYOPS generic`, the cubed sphere) use a
  divergence form without this problem.
- **Venus only:** `Venus.f90` `nlte_tcool` reads `referenceAltitude2(32)`
  and `referenceAltitude1(57)` past their ends; `calc_ir_heating.f90`
  (called only for Venus) compares altitudes in m with a table in km and
  runs past its tables. Not fixed: this branch supports Earth only.
- **Titan, Jupiter, LV-426:** develop does not build for them (missing
  orbital elements and symbols). Not fixed, for the same reason. The Mars
  build fixes made during Stage A are in the tree, but Mars is not
  maintained either (`Config.pl` stops for planets other than Earth).
- **`#GITMBCS`** keeps global per-boundary state, so it still needs one
  block per processor (it stops with a clear message otherwise).
