#!/usr/bin/env python3
'''
Handle all unconcatenated output fragments
produced during a GITM simulation.

This script works robustly and securely on a range of
unix-like environments with Python available
(i.e., any modern computer.)

Supports three output formats written by the GITM I/O backends.
The output backend used during the simulation is written to .header:
  legacy  - Per-block unformatted sequential files (.bNNNN) with an ASCII
            .header; blocks are merged and converted to a single .bin file
  mpiio   - A single .bin file (no record markers) with blocks at fixed
            offsets, plus a .header. The blocks are merged and rewritten
            as .bin (identical to using "legacy" after processing)
  netcdf  - Output is written directly as a complete .nc file; no .header
            is written and no post-processing is needed.

GITM's grid is a BATL block tree. The header of a geographic output type
has a GRID section (geometry, root blocks, number of refinement levels)
and a BLOCKLIST (for each block: its slot in an mpiio file, its global
number = the .bNNNN of a legacy file, its level and its position at that
level). The merged .bin is always one regular longitude-latitude array:
  rlonlat, no refinement  - the blocks are put side by side (as before);
  rlonlat, refined (AMR)  - every block is put on the grid of the finest
                            level; a coarser block fills 2^dLevel x 2^dLevel
                            fine cells with each of its cells (no
                            interpolation), and the Longitude and Latitude
                            are the fine cell centers;
  cubedsphere6            - the cell values are interpolated linearly (on the
                            spherical Delaunay triangulation of the cell
                            centers) to a regular grid with about the cube's
                            resolution
                            (-nlon/-nlat to choose it). The two ghost cells on
                            each side are interpolated too: across the poles
                            they hold the values 180 degrees away, as in GITM.
Headers without GRID (older runs, magnetic-grid types) are merged as before.
'''

import os
from glob import glob
from subprocess import run
import argparse
import re
import datetime
import numpy as np
from multiprocessing import Pool

from scipy.io import FortranFile
from struct import unpack

# check if netcdf can be imported. if not, don't error unless writing netcdf files
canWriteCDF = True
try:
    from netCDF4 import Dataset
    from pyitm.fileio import variables
except:
    canWriteCDF = False

# This should work on most systems:
endChar='<'

# Resolution of the regular grid for cubed-sphere output (None = automatic)
cubeGrid = {'nLon': None, 'nLat': None}

# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------

def get_args_pgitm():
    parser = argparse.ArgumentParser(
        description = "Post-process GITM model results."
        " (note: NetCDF functionality is only available through post_process.py)")
    parser.add_argument('-v',  \
                        action='store_true', default = False, \
                        help = 'set verbose to true')
    parser.add_argument('-norm',  \
                        action='store_true', default = False, \
                        help = 'DO NOT REMOVE processed files')
    parser.add_argument('-dir',
                        default = 'UA/data',
                        help = 'Directory to find unprocessed files')
    parser.add_argument('-header',
                        default = 'none',
                        help = 'Can process just one file if we want')
    parser.add_argument('-nlon', type = int, default = None,
                        help = 'Cubed sphere: number of longitudes of the '
                        'regular grid (default: 4 x cells along a cube edge)')
    parser.add_argument('-nlat', type = int, default = None,
                        help = 'Cubed sphere: number of latitudes of the '
                        'regular grid (default: nlon/2)')
    args = parser.parse_args()

    return args

# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------

def write_gitm_file(file, data, isVerbose = False):

    if (isVerbose):
        print(' -> Writing Fortran Binary file : ', file)
    fp = FortranFile(file, 'w')

    val = np.array([data["version"]], dtype = np.float64)
    fp.write_record(val)
    iVals = [data["nLonsTotal"], data["nLatsTotal"], data["nAltsTotal"]]
    fp.write_record(np.array(iVals, dtype = np.int32))

    # Write out variables!
    val = np.array([data["nVars"]], dtype = np.int32)
    fp.write_record(val)
    for var in data["vars"]:
        varpad = var.ljust(40).encode('utf-8')
        fp.write_record(varpad)

    # Write out time:
    ymdhmsm = np.array([data["time"].year, \
                        data["time"].month, \
                        data["time"].day, \
                        data["time"].hour, \
                        data["time"].minute, \
                        data["time"].second, \
                        int(data["time"].microsecond/1000.0)], \
                      dtype=np.int32)
    fp.write_record(ymdhmsm)

    for iVar in np.arange(data["nVars"]):
        v = data["vars"][iVar]
        vals = np.array(data[v], dtype = np.float64)
        fp.write_record(vals)

    fp.close()

# ----------------------------------------------------------------------------
# GITM writes longitude and latitude in degrees (couple2swmf output system);
# older runs wrote radians.
# ----------------------------------------------------------------------------

def is_radians(lon, lat):
    finite = np.isfinite(lat)
    if not finite.any():
        return False
    return (np.abs(lat[finite]).max() < 1.65 and
            np.abs(lon[np.isfinite(lon)]).max() < 7.0)

def to_degrees(values, isRad):
    return np.rad2deg(values) if isRad else values

def create_netcdf(filename, data, isVerbose=False):

    if isVerbose:
        print(" --> Creating netCDF file:", filename)

    # get dimensions:
    nz, ny, nx = data["Longitude"].shape
    isRad = is_radians(data['Longitude'], data['Latitude'])

    with Dataset(filename, mode="w", format="NETCDF4") as ncfile:
        # Dimensions
        t = ncfile.createDimension('time', None)
        xdim = ncfile.createDimension('lon', nx)
        ydim = ncfile.createDimension('lat', ny)
        zdim = ncfile.createDimension('z', nz)

        # time!
        reftime = datetime.date(1965, 1, 1)
        time = ncfile.createVariable('time', np.float64, ('time',))
        time.units = 'seconds since ' + str(reftime)
        time.long_name = 'time'
        time[:] = [(data['time']
                    - datetime.datetime(reftime.year, reftime.month, reftime.day)
                    ).total_seconds()]

        if isVerbose:
            print(" --> Created dataset with dimensions:")
            [print(dim) for dim in ncfile.dimensions.items()]

        # Add in attributes. Version, etc.
        ncfile.title = f"{filename[:5]} GITM Outputs"
        ncfile.model = "GITM"
        ncfile.version = data['version']

        if isVerbose:
            print(" --> Attributes added. Current ncfile:")
            print(ncfile)

        # We'll try to add the coordinates, if they can be added cleanly...
        if np.all(data['Longitude'][0, 0, :] == data['Longitude']):
            lon = ncfile.createVariable('lon', np.float64, ('lon'))
            lon[:] = to_degrees(data['Longitude'][0, 0, :], isRad)
            lon.units = 'degrees_east'
            lon.long_name = 'Longitude'

        # Latitude needs to be checked differently...
        diffarray = np.diff(data['Latitude'], axis=2)
        if np.all(diffarray == diffarray[0, 0, 0]):
            lat = ncfile.createVariable('lat', np.float64, ('lat'))
            lat[:] = to_degrees(data['Latitude'][0, :, 0], isRad)
            lat.units = 'degrees_north'
            lat.long_name = 'Latitude'

        if np.all(data['Altitude'][:, 0, 0] == data['Altitude'].T):
            alt = ncfile.createVariable('z', np.float64, ('z'))
            alt[:] = data['Altitude'][:, 0, 0] / 1000
            alt.units = 'km'
            alt.long_name = 'Altitude'

        # Then put the variables in
        for varname in data['vars']:
            unit = None
            newname = variables.get_short_names([varname])[0]
            newname = newname.replace('[', '').replace(']', '')
            thisvar = ncfile.createVariable(newname, np.float64,
                                            ('time', 'lon', 'lat', 'z'))
            thisvar[0, :, :, :] = data[varname].T
            if 'V' in newname:
                unit = 'm/s'
            elif '[' in varname:
                unit='/m3'
            elif 'Temp' in varname:
                unit = 'K'
            if unit:
                ncfile[newname].units = unit

            ncfile[newname].long_name = variables.get_long_names([varname])[0]

    return

def append_netcdf(filename, data, isVerbose):

    if isVerbose:
        print(" --> file already found. appending...")

    with Dataset(filename, mode='a', format='NETCDF4') as ncfile:
        time = ncfile['time']

        reftime = datetime.datetime.strptime(time.units.split("since ")[-1], "%Y-%m-%d")
        time[len(time)] = (data["time"] - reftime).total_seconds()

        for varname in data['vars']:
            newname = variables.get_short_names([varname])[0]
            newname = newname.replace('[', '').replace(']', '')
            ncfile[newname][-1, :, :, :] = data[varname].T

    return


def write_to_netcdf(file, data, combine=False, runname='', isVerbose=False):
    """
        Dispatcher for writing/appending netCDFs

    inputs:
        file (str): file name (that the bin would have been written to). Used to
            determine if the data is 2D/3D & whether we need to drop ghost cells
        data (dict): The gitm outputs.
        runname (str, optional): name to add to processed files. output format is:
            'runname_3DALL.nc', or if no runname is given its just '3DALL.nc'
        isVerbose (bool): whether to print extra info.

    """

    if combine:
        file = file.split('_')[0] + '.nc'
        if runname:
            file = runname + '_' + file
    else:
        file = file.replace('bin', 'nc')

    if file.startswith('1D'):
        raise ValueError("Cannot write netcdf files for 1D outputs yet!")

    if (isVerbose):
        print(' -> Writing NetCDF for: ', file, " to:", runname)

    if os.path.exists(file) and combine:
        append_netcdf(file, data, isVerbose)
    else:
        create_netcdf(file, data, isVerbose)

# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------

def read_record_float(fp, nPoints):
    recLen = unpack(endChar+'l',fp.read(4))[0]
    values = np.array(unpack(endChar+'%id'%(nPoints),fp.read(recLen)))
    endLen = np.array(unpack(endChar+'l',fp.read(4))[0])
    return values

# ----------------------------------------------------------------------------
# We want to eliminate all interior ghostcells, so we need to figure out
# whether we are on interior or exterior block, and then get the range of
# indices to be correct (i.e., include left ghosts or right ghosts or neither)
# ----------------------------------------------------------------------------

def determine_bounds(iBlock, nBlocks, nPts, nGCs):

    if (iBlock == 0):
        iWholeStart = 0
        iStart = 0
    else:
        iWholeStart = nGCs + iBlock * nPts
        iStart = nGCs
    if (iBlock == nBlocks - 1):
        iWholeEnd = nGCs + (iBlock + 1) * nPts + nGCs
        iEnd = nGCs + nPts + nGCs
    else:
        iWholeEnd = nGCs + (iBlock + 1) * nPts
        iEnd = nGCs + nPts
    return iWholeStart, iStart, iWholeEnd, iEnd

# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------

def read_one_binary_file(file, nVars, nLons, nLats, nAlts, isVerbose = False,
                         allow_missing = False):
    # Store in reversed order, due to the whole fortran / python order diff
    data = np.zeros((nVars, nAlts, nLats, nLons))
    if not os.path.exists(file):
        if allow_missing:
            if (isVerbose):
                print('   --> Block file not found (expected for regional blocks): ', file)
            # Unwritten regional blocks hold no data; mark as NaN so downstream
            # consumers don't misread them as altitude=0 / value=0 samples.
            data[:] = np.nan
            return data
        else:
            raise FileNotFoundError(f"Required block file not found: {file}")
    if (isVerbose):
        print('   --> Reading file : ', file)
    fpin = open(file, 'rb')
    for iAlt in range(nAlts):
        for iLat in range(nLats):
            for iLon in range(nLons):
                data[:, iAlt, iLat, iLon] = read_record_float(fpin, nVars)
    fpin.close()
    return data

# ----------------------------------------------------------------------------
# Read one block from mpiio binary file.
# mpiio writes buffer(nV, nX, nY, nZ) at a fixed byte offset per block
# (its slot = position of the block in the Morton order of the BATL tree),
# in Fortran column-major order, no record markers.
# Returns array shaped (nVars, nAlts, nLats, nLons) to match
# read_one_binary_file.
# nX = nLons (with ghosts), nY = nLats (with ghosts), nZ = nAlts (with ghosts)
# ----------------------------------------------------------------------------

def read_mpiio_file(binfile, nVars, nX, nY, nZ, iSlot,
                    bytes_per_real=8, isVerbose=False, allow_missing=False):
    nWords = nVars * nX * nY * nZ
    offset = (iSlot - 1) * nWords * bytes_per_real
    dtype = np.float64 if bytes_per_real == 8 else np.float32

    if isVerbose:
        print('   --> Reading mpiio block %i from : %s' % (iSlot, binfile))
    with open(binfile, 'rb') as f:
        f.seek(offset)
        raw = np.frombuffer(f.read(nWords * bytes_per_real), dtype=dtype).copy()
    if raw.size < nWords:
        # A regional (HIME) block outside the region is not written
        if allow_missing:
            return np.full((nVars, nZ, nY, nX), np.nan)
        raise ValueError(f"mpiio file {binfile} too short for block {iSlot}")
    # Reshape in Fortran column-major order: buffer(nV, nX, nY, nZ), nV fastest.
    block = raw.reshape((nVars, nX, nY, nZ), order='F')
    # Reorder to (nVars, nAlts, nLats, nLons) = (nV, nZ, nY, nX)
    return block.transpose(0, 3, 2, 1)

# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------

def read_header(headerFile, isVerbose = False):

    if (isVerbose):
        print(' --> Reading file : ', headerFile)
    fpin = open(headerFile, 'r')
    lines = fpin.readlines()
    fpin.close()

    nGhostsLat = 2
    nGhostsLon = 2
    nGhostsAlt = 2
    useGhostCells = True

    nBlocksAlt = 1
    nBlocksLat = 1
    nBlocksLon = 1

    nVars = 0
    nAlts = 0

    isDone = False
    iLine = 0
    nLines = len(lines)

    def get_int(line):
        l7 = line[0:7]
        smashed = l7.replace(" ", "")
        return int(smashed)

    headerInfo = {}
    headerInfo['format'] = 'legacy' # Default is legacy format
    headerInfo['bytes_per_real'] = 8  # default: GITM compiled with -fdefault-real-8
    # BATL grid (GRID / BLOCKLIST sections); absent in older headers
    headerInfo['geometry'] = None
    headerInfo['nLevel'] = 0
    headerInfo['blocks'] = None
    while (not isDone):
        line = lines[iLine].strip('\n')
        smashed = line.replace(" ", "")
        line = line.replace("  ", "")

        if smashed == 'BLOCKS':
            nBlocksAlt = get_int(lines[iLine + 1])
            nBlocksLat = get_int(lines[iLine + 2])
            nBlocksLon = get_int(lines[iLine + 3])
            iLine += 3

        if smashed == 'GRID':
            headerInfo['geometry'] = lines[iLine + 1].split()[0]
            headerInfo['nRootLon'] = get_int(lines[iLine + 2])
            headerInfo['nRootLat'] = get_int(lines[iLine + 3])
            headerInfo['nLevel'] = get_int(lines[iLine + 4])
            headerInfo['nBlocksUsed'] = get_int(lines[iLine + 5])
            iLine += 5

        if smashed == 'BLOCKLIST':
            # header line, then iFile iBlockGlobal iLevel iLon iLat per block
            blocks = []
            iLine += 2
            while iLine < nLines and len(lines[iLine].split()) == 5:
                blocks.append([int(x) for x in lines[iLine].split()])
                iLine += 1
            headerInfo['blocks'] = blocks
            iLine -= 1

        m = re.match(r'NGHOSTCELLS', smashed)
        if m:
            nGhostsAlt = get_int(lines[iLine + 1])
            nGhostsLat = get_int(lines[iLine + 2])
            nGhostsLon = get_int(lines[iLine + 3])
            iLine += 3

        m = re.match(r'NOGHOSTCELLS', smashed)
        if m:
            nGhostsLat = 0
            nGhostsLon = 0
            nGhostsAlt = 0
            useGhostCells = False

        m = re.match(r'NUMERICAL', smashed)
        if m:
            nVars = get_int(lines[iLine + 1])
            headerInfo['nVars'] = nVars
            nAlts = get_int(lines[iLine + 2])
            nLats = get_int(lines[iLine + 3])
            nLons = get_int(lines[iLine + 4])
            iLine += 4

        m = re.match(r'VARIABLE', smashed)
        if m:
            headerInfo['vars'] = []
            for iV in range(headerInfo['nVars']):
                v = lines[iLine + 1 + iV][7:]
                v = v.strip('\n')
                v = v.replace(" ", "")
                nv = re.sub('!U', '', v)
                nv = re.sub('!N', '', nv)
                nv = re.sub('!D', '', nv)
                if (isVerbose):
                    print('   --> Var ', iV, ': ', nv)
                headerInfo['vars'].append(nv)

        m = re.match(r'TIME', smashed)
        if m:
            iYear = get_int(lines[iLine + 1])
            iMonth = get_int(lines[iLine + 2])
            iDay = get_int(lines[iLine + 3])
            iHour = get_int(lines[iLine + 4])
            iMinute = get_int(lines[iLine + 5])
            iSecond = get_int(lines[iLine + 6])
            iMilli = get_int(lines[iLine + 7])
            headerInfo['time'] = \
                datetime.datetime(iYear, iMonth, iDay, iHour, iMinute, iSecond,
                                  iMilli * 1000)
            iLine += 4

        m = re.match(r'FORMAT', smashed)
        if m:
            fmt = lines[iLine + 1].strip().replace(" ", "")
            headerInfo['format'] = fmt
            iLine += 1

        m = re.match(r'PRECISION', smashed)
        if m:
            headerInfo['bytes_per_real'] = get_int(lines[iLine + 1])
            iLine += 1

        m = re.match(r'VERSION', smashed)
        if m:
            line = lines[iLine + 1]
            smashed = line.replace(" ", "")
            headerInfo['version'] = float(smashed)

        m = re.match(r'END', smashed)
        if m:
            isDone = True
        iLine += 1
        if (iLine >= nLines):
            isDone = True

    headerInfo['useGhostCells'] = useGhostCells
    headerInfo['nLons'] = nLons - 2 * nGhostsLon
    headerInfo['nBlocksLon'] = nBlocksLon
    headerInfo['nGhostsLon'] = nGhostsLon

    headerInfo['nLats'] = nLats - 2 * nGhostsLat
    headerInfo['nBlocksLat'] = nBlocksLat
    headerInfo['nGhostsLat'] = nGhostsLat

    headerInfo['nAlts'] = nAlts - 2 * nGhostsAlt
    headerInfo['nBlocksAlt'] = nBlocksAlt
    headerInfo['nGhostsAlt'] = nGhostsAlt

    return headerInfo

# ----------------------------------------------------------------------------
# The blocks of a file: (iFile, iBlockGlobal, iLevel, iLon, iLat), with iLon
# and iLat counted from 1 at the block's level. Without a BLOCKLIST, the
# blocks are numbered longitude first (the order before BATL, and also the
# order of the BATL root blocks).
# ----------------------------------------------------------------------------

def block_list(headerInfo):
    if headerInfo.get('blocks'):
        return headerInfo['blocks']
    blocks = []
    iBlock = 1
    for iLat in range(headerInfo['nBlocksLat']):
        for iLon in range(headerInfo['nBlocksLon']):
            blocks.append([iBlock, iBlock, 0, iLon + 1, iLat + 1])
            iBlock += 1
    return blocks

def grid_kind(headerInfo):
    '''simple (blocks side by side), amr or cube'''
    if headerInfo.get('geometry') in (None, 'rlonlat'):
        return 'amr' if headerInfo.get('nLevel', 0) > 0 else 'simple'
    return 'cube'

# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------

def remove_files(header, write_nc=False, isVerbose=False):

    if (isVerbose):
        print('  --> removing files associated with : ', header)
    headerInfo = read_header(header, isVerbose = isVerbose)
    fmt = headerInfo.get('format', 'legacy')

    if fmt == 'mpiio':
        # mpiio: .bin was overwritten with merged output
        # Only the .header stub needs to be removed.
        command = 'rm -f ' + header
        if (isVerbose):
            print('     --> running command : ' + command)
        os.system(command)

        rawFile = header.replace('.header', '.raw')
        command = 'rm -f ' + rawFile
        os.system(command)

        if write_nc:
            # Then we need to remove .bin file too. MPIIO writes .bin & .header,
            # we have changed it to .nc
            command = 'rm -f ' + header.replace('.header', '.bin')
            if (isVerbose):
                print('     --> running command : ' + command)
            os.system(command)
    else:
        # legacy: remove per-block .bNNNN files and .header
        for block in block_list(headerInfo):
            cBlock = '.b%4.4i' % block[1]
            file = header.replace('.header', cBlock)
            command = 'rm -f ' + file
            if (isVerbose):
                print('     --> running command : ' + command)
            os.system(command)
        command = 'rm -f ' + header
        if (isVerbose):
            print('     --> running command : ' + command)
        os.system(command)
    return

# ----------------------------------------------------------------------------
# Read every block of a file: list of (block, array(nVars, nZ, nY, nX))
# ----------------------------------------------------------------------------

def read_blocks(header, data, isVerbose=False):

    fmt = data.get('format', 'legacy')
    mpiio_bin = None
    if fmt == 'mpiio':
        mpiio_bin = header.replace('.header', '.raw')
        if not os.path.exists(mpiio_bin):
            mpiio_bin = header.replace('.header', '.bin')

    bytes_per_real = data.get('bytes_per_real', 8)
    nX = data['nLons'] + 2 * data['nGhostsLon']
    nY = data['nLats'] + 2 * data['nGhostsLat']
    nZ = data['nAlts'] + 2 * data['nGhostsAlt']
    is_regional = "HME" in os.path.basename(header)

    out = []
    for block in block_list(data):
        if fmt == 'mpiio':
            oneFile = read_mpiio_file(mpiio_bin, data['nVars'],
                                      nX, nY, nZ, block[0],
                                      bytes_per_real=bytes_per_real,
                                      isVerbose=isVerbose,
                                      allow_missing=is_regional)
        else:
            file = header.replace('.header', '.b%4.4i' % block[1])
            oneFile = read_one_binary_file(file, data['nVars'],
                                           nX, nY, nZ,
                                           isVerbose=isVerbose,
                                           allow_missing=is_regional)
        out.append((block, oneFile))
    return out

# ----------------------------------------------------------------------------
# Blocks side by side (no refinement)
# ----------------------------------------------------------------------------

def merge_simple(data, blocks):

    nBlocksLon = max(b[3] for b, _ in blocks)
    nBlocksLat = max(b[4] for b, _ in blocks)
    data['nLonsTotal'] = nBlocksLon * data['nLons'] + 2 * data['nGhostsLon']
    data['nLatsTotal'] = nBlocksLat * data['nLats'] + 2 * data['nGhostsLat']
    data['nAltsTotal'] = data['nAlts'] + 2 * data['nGhostsAlt']

    for v in data['vars']:
        # Make the data array in reverse order so that it will write out correctly:
        data[v] = np.zeros((data['nAltsTotal'], data['nLatsTotal'], data['nLonsTotal']))

    for block, oneFile in blocks:
        iLonBlock = block[3] - 1
        iLatBlock = block[4] - 1
        iWholeLonStart, iLonStart, iWholeLonEnd, iLonEnd = \
            determine_bounds(iLonBlock, nBlocksLon, data['nLons'], data['nGhostsLon'])
        iWholeLatStart, iLatStart, iWholeLatEnd, iLatEnd = \
            determine_bounds(iLatBlock, nBlocksLat, data['nLats'], data['nGhostsLat'])
        for iVar, v in enumerate(data['vars']):
            data[v][:, iWholeLatStart:iWholeLatEnd, iWholeLonStart:iWholeLonEnd] = \
                oneFile[iVar][:, iLatStart:iLatEnd, iLonStart:iLonEnd]

# ----------------------------------------------------------------------------
# Refined longitude-latitude grid: every block on the finest level's grid
# ----------------------------------------------------------------------------

def merge_amr(data, blocks):

    nLev = max(b[2] for b, _ in blocks)
    nLons, nLats = data['nLons'], data['nLats']
    gX, gY = data['nGhostsLon'], data['nGhostsLat']
    nX = data['nRootLon'] * nLons * 2**nLev
    nY = data['nRootLat'] * nLats * 2**nLev
    data['nLonsTotal'] = nX + 2 * gX
    data['nLatsTotal'] = nY + 2 * gY
    data['nAltsTotal'] = data['nAlts'] + 2 * data['nGhostsAlt']

    nVars = data['nVars']
    whole = np.full((nVars, data['nAltsTotal'], nY + 2 * gY, nX + 2 * gX), np.nan)
    iLonVar = data['vars'].index('Longitude')
    iLatVar = data['vars'].index('Latitude')

    for block, oneFile in blocks:
        iLevel, iLon, iLat = block[2], block[3], block[4]
        r = 2**(nLev - iLevel)
        # this block's cells repeated r x r times (ghost cells included)
        fine = np.repeat(np.repeat(oneFile, r, axis=2), r, axis=3)
        # fine index 0 of the block lies at global index i0 - gX*r
        i0 = gX + (iLon - 1) * nLons * r
        j0 = gY + (iLat - 1) * nLats * r
        nXb, nYb = nLons * r, nLats * r
        # the ranges taken: interior, plus the ghost cells next to it on a
        # domain boundary (from the ghost cell next to the interior)
        iS, iE = i0, i0 + nXb
        jS, jE = j0, j0 + nYb
        if iLon == 1:
            iS = 0
        if i0 + nXb == nX + gX:
            iE = nX + 2 * gX
        if iLat == 1:
            jS = 0
        if j0 + nYb == nY + gY:
            jE = nY + 2 * gY
        fi = lambda i: i - i0 + gX * r
        fj = lambda j: j - j0 + gY * r
        # ghost layers of width g at the boundary come from the r*g fine
        # cells next to the interior
        cols = np.arange(iS, iE)
        rows = np.arange(jS, jE)
        ci = np.clip(fi(cols), gX * r - gX, gX * r + nXb + gX - 1)
        rj = np.clip(fj(rows), gY * r - gY, gY * r + nYb + gY - 1)
        whole[:, :, jS:jE, iS:iE] = fine[:, :, rj][:, :, :, ci]

        # cell-center coordinates of the fine grid (uniform: #STRETCH
        # cannot be used with AMR)
        lon = oneFile[iLonVar][0, 0, :]
        lat = oneFile[iLatVar][0, :, 0]
        dLon = (lon[gX + nLons - 1] - lon[gX]) / max(nLons - 1, 1) / r
        dLat = (lat[gY + nLats - 1] - lat[gY]) / max(nLats - 1, 1) / r
        lonStart = lon[gX] - 0.5 * r * dLon - (iLon - 1) * nLons * r * dLon
        latStart = lat[gY] - 0.5 * r * dLat - (iLat - 1) * nLats * r * dLat
        data['_fineLon'] = lonStart + (np.arange(nX + 2 * gX) - gX + 0.5) * dLon
        data['_fineLat'] = latStart + (np.arange(nY + 2 * gY) - gY + 0.5) * dLat

    whole[iLonVar] = data.pop('_fineLon')[None, None, :]
    whole[iLatVar] = data.pop('_fineLat')[None, :, None]
    for iVar, v in enumerate(data['vars']):
        data[v] = whole[iVar]

# ----------------------------------------------------------------------------
# Cubed sphere: linear interpolation to a regular longitude-latitude grid
# ----------------------------------------------------------------------------

def unit_vectors(lonDeg, latDeg):
    lon = np.deg2rad(lonDeg); lat = np.deg2rad(latDeg)
    return np.column_stack([np.cos(lat) * np.cos(lon),
                            np.cos(lat) * np.sin(lon),
                            np.sin(lat)])

def sphere_interpolator(lonDeg, latDeg):
    '''Linear interpolation on the sphere: the convex hull of the points (unit
    vectors) is their spherical Delaunay triangulation; a target is
    interpolated with the barycentric weights of the hull triangle its
    direction passes through. Returns f(lonDegOut, latDegOut) -> (index,
    weight) arrays of shape (nTarget, 3).'''
    from scipy.spatial import ConvexHull, cKDTree
    P = unit_vectors(lonDeg, latDeg)
    tri = ConvexHull(P).simplices                     # (nTri, 3)
    M = np.transpose(P[tri], (0, 2, 1))               # columns = vertices
    Minv = np.linalg.inv(M)
    center = P[tri].mean(axis=1)
    center /= np.linalg.norm(center, axis=1)[:, None]
    tree = cKDTree(center)

    def weights(lonOut, latOut):
        T = unit_vectors(lonOut, latOut)
        nCand = min(16, len(tri))
        _, cand = tree.query(T, k=nCand)
        cand = cand.reshape(len(T), nCand)
        w = np.einsum('tcij,tj->tci', Minv[cand], T)  # (nT, nCand, 3)
        ok = np.all(w >= -1e-10, axis=2)
        found = ok.any(axis=1)
        if not found.all():
            # far from the candidate centers: test every triangle
            for t in np.where(~found)[0]:
                wa = Minv @ T[t]
                k = np.where(np.all(wa >= -1e-10, axis=1))[0][0]
                cand[t, 0] = k; w[t, 0] = wa[k]; ok[t, :] = False; ok[t, 0] = True
        first = np.argmax(ok, axis=1)
        iTri = cand[np.arange(len(T)), first]
        wt = w[np.arange(len(T)), first]
        wt = wt / wt.sum(axis=1)[:, None]
        return tri[iTri], wt
    return weights

def merge_cube(data, blocks, nLonOut=None, nLatOut=None):

    nLons, nLats = data['nLons'], data['nLats']
    gX, gY, gZ = data['nGhostsLon'], data['nGhostsLat'], data['nGhostsAlt']
    nZ = data['nAlts'] + 2 * gZ
    nVars = data['nVars']
    iLonVar = data['vars'].index('Longitude')
    iLatVar = data['vars'].index('Latitude')

    # interior cells of all blocks
    lons, lats, vals = [], [], []
    nCellFine = 0
    nLev = max(b[2] for b, _ in blocks)
    for block, oneFile in blocks:
        inner = oneFile[:, :, gY:gY + nLats, gX:gX + nLons]
        lons.append(inner[iLonVar, 0].ravel())
        lats.append(inner[iLatVar, 0].ravel())
        vals.append(inner.reshape(nVars * nZ, -1).T)
        nCellFine += nLons * nLats * 4**(nLev - block[2])
    lon = np.concatenate(lons)
    lat = np.concatenate(lats)
    val = np.concatenate(vals)                         # (nPoints, nVars*nZ)
    isRad = is_radians(lon, lat)
    lon = to_degrees(lon, isRad)
    lat = to_degrees(lat, isRad)

    # regular grid: about the cube's resolution (4 cube edges around the
    # equator), with the ghost cells (beyond the poles: the point at
    # 180-lat, lon+180, as in GITM)
    if nLonOut is None:
        nEdge = int(round(np.sqrt(nCellFine / 6.0)))
        nLonOut = 4 * nEdge
    if nLatOut is None:
        nLatOut = nLonOut // 2
    dLon = 360.0 / nLonOut
    dLat = 180.0 / nLatOut
    lonOut = (np.arange(nLonOut + 2 * gX) - gX + 0.5) * dLon
    latOut = -90.0 + (np.arange(nLatOut + 2 * gY) - gY + 0.5) * dLat
    gLon, gLat = np.meshgrid(lonOut, latOut)

    iPt, wt = sphere_interpolator(lon, lat)(gLon.ravel(), gLat.ravel())
    out = np.einsum('tk,tkv->tv', wt, val[iPt])        # (nTarget, nVars*nZ)
    out = out.T.reshape(nVars, nZ, latOut.size, lonOut.size)

    out[iLonVar] = to_degrees(np.deg2rad(lonOut), not isRad)[None, None, :]
    out[iLatVar] = to_degrees(np.deg2rad(latOut), not isRad)[None, :, None]
    data['nLonsTotal'] = lonOut.size
    data['nLatsTotal'] = latOut.size
    data['nAltsTotal'] = nZ
    for iVar, v in enumerate(data['vars']):
        data[v] = out[iVar]

# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------

def process_one_file(header, isVerbose = False, dowrite=True,
                     write_nc=False, combine=False, runname='', doRemove=True):

    fileOut = header.replace('.header','.bin')

    print(' -> Processing : ', header)
    headerInfo = read_header(header, isVerbose = isVerbose)

    data = {}
    # Move all of the header info into the data dictionary:
    for key in headerInfo.keys():
        if (isVerbose):
            print('   -> found key in header : ', key)
            print('      value : ', headerInfo[key])
        data[key] = headerInfo[key]

    fmt = data.get('format', 'legacy')
    if data['nBlocksAlt'] != 1:
        raise ValueError("Only one block in altitude is supported")

    # Now read in all of the binary files and put the data where it belongs:
    blocks = read_blocks(header, data, isVerbose=isVerbose)
    kind = grid_kind(data)
    if kind == 'simple':
        merge_simple(data, blocks)
    elif kind == 'amr':
        merge_amr(data, blocks)
    else:
        merge_cube(data, blocks, cubeGrid['nLon'], cubeGrid['nLat'])

    for key in ('blocks',):
        data.pop(key, None)

    if dowrite:
        if write_nc:
            if canWriteCDF:
                write_to_netcdf(fileOut, data, runname=runname, combine=combine,
                                 isVerbose=isVerbose)
            else:
                raise ImportError("Cant import netCDF4")
        else: # default !!
            tmpFile = fileOut + ".tmp"
            write_gitm_file(tmpFile, data, isVerbose = isVerbose)

            if fmt == 'mpiio' and not doRemove:
                rawFile = header.replace('.header', '.raw')
                # If we're reading from .bin, rename it to .raw before replacing
                if not os.path.exists(rawFile) and os.path.exists(fileOut):
                    os.rename(fileOut, rawFile)

            os.replace(tmpFile, fileOut)
        if doRemove:
            remove_files(header, write_nc=write_nc, isVerbose=isVerbose)
        return

    # return data if dowrite is false (for debugging)
    return data

#########################################
##              Wrappers               ##
#########################################

def process_file_list(headers, isVerbose=False, dowrite=True,
                      write_nc=False, combine=False, runname='', doRemove=True):
    for h in headers:
        process_one_file(h, isVerbose=isVerbose, dowrite=dowrite,
                         write_nc=write_nc, combine=combine, runname=runname,
                         doRemove=doRemove)

def post_process_gitm(dir, doRemove, isVerbose = False,
                      write_nc=False, combine=False, runname='', nProcs=1):

    # Get into the correct directory for processing
    processDir = dir
    if (not os.path.exists(processDir)):
        print('Processing directory doesnt exist: ', processDir)
        print('Make sure to put in a valid -dir= ')
        exit()
    # Move into the UA/data directory
    if (isVerbose):
        print('Moving into processing directory : ', processDir)
    cwd = os.getcwd()
    os.chdir(processDir)

    # Get list of header files to process:
    headers = sorted(glob('*.header'))
    if (isVerbose):
        print('Found %i files to process' % len(headers))
    elif len(headers) == 0:
        print(" -> Did not find any files to process.")

    # Separate out files that can be processed by Fortran PostGITM.exe
    use_post_exe = os.path.exists("../../PostGITM.exe")
    python_headers = []

    for head in headers:
        headerInfo = read_header(head)
        fmt = headerInfo.get('format', 'legacy')

        # PostGITM.exe only understands the legacy per-block format of
        # unrefined longitude-latitude grids.
        if fmt == 'legacy' and use_post_exe and grid_kind(headerInfo) == 'simple':
            if (isVerbose):
                print(f' --> Processing {head} (format: {fmt})')
            if write_nc:
                raise ValueError(
                    "Cannot use PostGITM and netCDF at the same time, yet."
                    "\n  >> either remove PostGITM.exe or disable -nc option")
            # Use the legacy Fortran postprocessor (faster).
            run(f"echo {head} | ../../PostGITM.exe ", check=True, shell=True)
            if (doRemove):
                remove_files(head, write_nc=write_nc, isVerbose=isVerbose)
        else:
            python_headers.append(head)

    if not python_headers:
        if (isVerbose):
            print('Moving into old directory : ', cwd)
        os.chdir(cwd)
        return True

    if nProcs > 1:
        if write_nc and combine:
            # Group by output type to maintain sequential writes per-type
            headers_by_type = {}
            for head in python_headers:
                thisType = head.split('_')[0]
                headers_by_type.setdefault(thisType, []).append(head)

            arglists = [(hlist, isVerbose, True, write_nc, combine, runname, doRemove)
                        for hlist in headers_by_type.values()]

            with Pool(min(nProcs, len(arglists))) as pool:
                pool.starmap(process_file_list, arglists)
        else:
            arglists = [(head, isVerbose, True, write_nc, combine, runname, doRemove)
                        for head in python_headers]
            with Pool(nProcs) as pool:
                pool.starmap(process_one_file, arglists)
    else:
        # Sequential processing
        for head in python_headers:
            if (isVerbose):
                fmt = read_header(head).get('format', 'legacy')
                print(f' --> Processing {head} (format: {fmt})')
            process_one_file(head, isVerbose=isVerbose, write_nc=write_nc,
                             combine=combine, runname=runname, doRemove=doRemove)

    if (isVerbose):
        print('Moving into old directory : ', cwd)
    os.chdir(cwd)

    return True

# ----------------------------------------------------------------------------
# Main Code
# ----------------------------------------------------------------------------

if __name__ == '__main__':

    # Get the input arguments
    args = get_args_pgitm()

    doPrint = args.v
    doRemove = not args.norm
    cubeGrid['nLon'] = args.nlon
    cubeGrid['nLat'] = args.nlat

    if (args.header != 'none'):
        data = process_one_file(args.header, isVerbose = doPrint, doRemove=doRemove)
        exit()

    post_process_gitm(args.dir, doRemove, isVerbose = doPrint)
