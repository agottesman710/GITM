#!/bin/bash
# Vendor upstream BATL (SWMFsoftware/srcBATL) into GITM's srcUABATL.
# usage: ./update_batl.sh /path/to/srcBATL     (run from srcUABATL)
# Renames module names only (BATL_* -> UABATL_*) so GITM's BATL cannot clash
# with BATSRUS's in SWMF; applies the edits needed for GITM's older share/;
# resolves #ifdef blocks so no preprocessor flag is needed.
set -e
SRC=${1:?usage: $0 /path/to/srcBATL}
cd "$(dirname "$0")"
LIB="BATL_amr BATL_amr_criteria BATL_geometry BATL_grid BATL_high_order
 BATL_interpolate_amr BATL_lib BATL_mpi BATL_particles BATL_pass_cell
 BATL_pass_cell_gpu_parallel BATL_pass_face BATL_pass_face_field
 BATL_pass_node BATL_region BATL_test BATL_tree"
for f in $LIB; do cp "$SRC/$f.f90" .; done
cp "$SRC/BATL_size_orig.f90" "$SRC/LICENSE.txt" .
echo "$(git -C "$SRC" log -1 --format='%H %ad' --date=short 2>/dev/null || echo unknown)" > UPSTREAM_VERSION

# 1. module names only
perl ../share/Scripts/Rename.pl -r -w -n=1 -i=./RenameListUABATL.pl BATL_*.f90 > /dev/null
rm -f BATL_*.f90~
if grep -i -E -l "^\s*(use|module)\s+BATL_" BATL_*.f90; then echo "rename incomplete"; exit 1; fi
grep -q "IsFormatted = StringLine(1:4) == 'BATL'" BATL_tree.f90 || { echo "tree-file format check damaged"; exit 1; }

# 2. GITM share compatibility
perl -i -pe 's/^(\s*use ModUtilities, ONLY: CON_stop), CON_stop_simple\s*$/$1\n/; s/\bcall CON_stop_simple\(/call CON_stop(/; s/(TypeGeometryBatl=)\x27, TypeGeometryBatl\)/$1\x27\/\/TypeGeometryBatl)/' BATL_geometry.f90
perl -i -pe 's/^(\s*)use ModUtilities, ONLY: UnitTmp_, open_file, close_file\s*$/$1use ModUtilities, ONLY: open_file, close_file\n$1use ModIoUnit, ONLY: UnitTmp_\n/' BATL_tree.f90
perl -0 -i -pe 's/(UseGhostCell\s*=\s*\.true\.),\s*&\s*\n\s*iProcRef\s*=\s*iProcRef\)/$1)/' BATL_interpolate_amr.f90
! grep -n "CON_stop_simple\|UnitTmp_, open_file\|iProcRef *= *iProcRef" BATL_*.f90 || { echo "compat edit failed"; exit 1; }

# 3. no refinement in altitude (i) in 3D; iRatio=2 in 1D so that nChild=2
perl -i -pe 's/^(\s*iRatio = )min\(2, nI\)(, jRatio = min\(2, nJ\), kRatio = min\(2, nK\))/${1}min(2, max(1, 3 - nJ))$2/' BATL_size_orig.f90
grep -q "max(1, 3 - nJ)" BATL_size_orig.f90 || { echo "iRatio edit failed"; exit 1; }
# GITM's default block (nAlts, nLons, nLats) = (50, 8, 8); BATL_size.f90 is the
# only place GITM's block size is set (Config.pl -g writes it)
perl -i -pe 's/^(\s*integer, parameter :: nI = )\d+(, nJ = )\d+(, nK = )\d+/${1}50${2}8${3}8/' BATL_size_orig.f90
grep -q "nI = 50, nJ = 8, nK = 8" BATL_size_orig.f90 || { echo "block size edit failed"; exit 1; }

# 4. resolve preprocessor blocks (CPU build, TESTACC on as in SWMF)
for f in BATL_*.f90; do
  if grep -q '^#' $f; then
    set +e; unifdef -t -U_OPENACC -UNOACCMODULE -DTESTACC -o $f $f; rc=$?; set -e
    [ $rc -le 1 ] || { echo "unifdef failed on $f"; exit 1; }
  fi
done
! grep -l '^#' BATL_*.f90 || { echo "preprocessor lines left"; exit 1; }

# 5. GITM's six-panel cubed sphere ('cubedsphere6', #GRIDCUBE): a separate
# patch set meant for upstream (cube/README.md). If it no longer applies,
# port it by hand and regenerate cube/cubedsphere6.patch.
patch -p1 -d .. --dry-run < cube/cubedsphere6.patch > /dev/null || \
  { echo "cube/cubedsphere6.patch does not apply: port it by hand"; exit 1; }
patch -p1 -d .. < cube/cubedsphere6.patch > /dev/null
echo "srcUABATL updated from $SRC"
