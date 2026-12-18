# The six-panel cubed sphere in BATL (GITM patch)

GITM's `#GRIDCUBE` grid needs a BATL geometry that upstream BATL does not
have: a cubed sphere shell whose 6 panels are connected along their edges
(BATSRUS's `cubedsphere` geometry is a single panel). This directory holds
that addition as a separate patch set, so it can be offered upstream and
re-applied when srcUABATL is updated (`update_batl.sh`, step 5).

- `cubedsphere6.patch`: the changes to `BATL_geometry.f90`, `BATL_tree.f90`,
  `BATL_pass_cell.f90` and `BATL_grid.f90`, relative to the vendored
  upstream files after the renaming done by `update_batl.sh`. Every change
  is marked `GITM patch` in the source.
- `test_cube.f90`: stand-alone test (below).

## The geometry: `TypeGeometry = 'cubedsphere6'`

Equiangular gnomonic panels: the point with panel angles (Xi, Eta),
|Xi|, |Eta| <= pi/4, of panel p is the direction of

    Center_p + tan(Xi)*AxisXi_p + tan(Eta)*AxisEta_p

(`PanelFrame_DDI(:, 1:3, p)`). Panels 1-4 are around the equator
(centers at longitude 0, 90, 180, 270 degrees, AxisXi east, AxisEta north),
panel 5 is over the north pole, panel 6 over the south pole.

BATL sees the 6 panels side by side along the second coordinate:

    nRoot_D  = (1, 6*n, n)              n root blocks along a panel side
    CoordMin = (r0, 0,    -pi/4)
    CoordMax = (r1, 3*pi,  pi/4)
    Coord2   = (p-1)*pi/2 + pi/4 + Xi,  Coord3 = Eta

nJ must equal nK, the grid is 3D and the first (radial) direction is not
refined in GITM. No direction is periodic: the panel edges are connected
by the edge table.

## What the patch does

- **Edge table** (`BATL_geometry`): `iEdgeNei_III(:, iSide, iPanel)` gives,
  for each side (1: -Xi, 2: +Xi, 3: -Eta, 4: +Eta) of each panel, the
  neighbor panel, its side and whether the coordinate along the edge is
  reversed. It is computed from the panel frames (not typed in) and checked
  for symmetry. `cube_edge_map_real` and `cube_edge_map_int` map a point or
  a cell index past an edge onto the neighbor panel.
- **Neighbors** (`BATL_tree`): `find_neighbor` and
  `find_neighbor_for_anynode` use `cube_neighbor`, which continues the
  usual probe points through a panel edge. Past a cube corner (3 panels
  meet, out of the panel in both directions) there is no neighbor (Unset_).
- **AMR rule** (`BATL_tree`, `adapt_tree`): blocks that share a face across
  a panel edge must be at the same level; diagonal neighbors across an edge
  may differ by one. Refining a block refines its face neighbors across
  panel edges (repeated until nothing changes; level 0 blocks included),
  and a block cannot coarsen if such a neighbor stays.
- **Message passing** (`BATL_pass_cell`): same-level exchanges across a
  panel edge copy each ghost cell from the neighbor cell named by
  `cube_edge_map_int` (local copy and MPI buffers, any orientation).
  Diagonal exchanges across an edge at a resolution change are skipped
  (the receiver must fill those corner ghost cells); a face resolution
  change across an edge stops the code (the AMR rule excludes it).
- **Cell volumes** (`BATL_grid`): the cubed sphere area formula with the
  panel of the block.

The ghost cells receive a **topological copy**: the values of the neighbor
panel's cells, not values at the positions of the ghost cells on the
extended panel. GITM interpolates them along the edge afterwards
(`fix_cube_ghost` in `src/ModGitmBatl.f90`); with the equiangular grid only
a 1D interpolation along the edge is needed. Vector components are passed
unchanged (GITM's are east, north, up).

## Test

`test_cube.f90` checks the edge table, every face and diagonal neighbor
(level, symmetry, Unset_ past cube corners) and the ghost cells of a
message pass of the cell-center unit vectors, on 4 grids: the root grid,
one panel-corner root block refined, everything refined, one more edge
block refined. It links with the BATL, TIMING and SHARE libraries, e.g.
(gfortran + MPICH, built GITM tree in `$B`):

    mpif90 -O0 -g -fcheck=all -fdefault-real-8 -fdefault-double-8 \
      -fallow-argument-mismatch -I$B/share/include -I$B/srcUABATL \
      -o test_cube.exe srcUABATL/cube/test_cube.f90 -L$B/lib \
      -lUABATL -lTIMING -lSHARE
    mpiexec -n 3 ./test_cube.exe

Every stage must report `errors 0` on any number of processors.

## Limitations

- Face neighbors across a panel edge must be at the same level (no
  prolongation or restriction across an edge).
- The corner ghost cells at a cube corner and those skipped at a diagonal
  resolution change are left to the caller.
