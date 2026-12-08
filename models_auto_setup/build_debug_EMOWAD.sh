#!/bin/bash
# Debug build of EMOWAD (GOTM + BFM 2024 + GETM) with bounds checking, kept
# apart from the normal build. Run on a compute node:
#   ssh no75 'bash -l ~/home/EMOWAD_build/build_debug.sh [conf]'   (conf default 16x15)
# Result: ~/home/EMOWAD_build/debug/getm_debug.<conf>
set -eo pipefail

conf=${1:-16x15}
SET="$HOME/home/GETM_ERSEM_SETUPS"
EMO="$SET/EMOWAD"
BLD="$HOME/home/EMOWAD_build"
SRC="$BLD/sources"
DBG="$BLD/debug"
FFLAGS="-O0 -g -fbacktrace -fcheck=bounds,pointer,do,mem"

export BFMDIR="$SRC/BFM_2024_test/bfm-git-2024"
export GOTMDIR="$SRC/gotm-git"
export FABMDIR="$HOME/home/fabm-git/fabm"
export GOTM_BUILD_DIR="$DBG/build/gotm"

# stale BFM file-list caches stop the CMake configure
find "$BFMDIR/src" -name .files -delete

if [ -z "$ONLY_GETM" ]; then
rm -rf "$DBG/build" "$DBG/local" "$DBG/getm_build"
mkdir -p "$GOTM_BUILD_DIR" "$DBG/local/gotm" "$DBG/getm_build"

# --- GOTM + BFM 2024 (GETM links the BFM libraries from this build) ---
cd "$GOTM_BUILD_DIR"
cmake "$GOTMDIR" -DFABM_BASE="$FABMDIR" -DGOTM_USE_BFM=ON \
      -DCMAKE_BUILD_TYPE=Debug -DCMAKE_Fortran_FLAGS_DEBUG="$FFLAGS" \
      -DCMAKE_INSTALL_PREFIX="$DBG/local/gotm" > cmake.log 2>&1
make install > build.log 2>&1
echo "GOTM debug build done"
else
# ONLY_GETM=1: keep the GOTM/BFM debug build, rebuild GETM only
rm -rf "$DBG/getm_build" "$DBG/local/getm"
mkdir -p "$DBG/getm_build"
fi

# --- GETM (same options as Container_dependency/getm_configure.sh, plus Debug) ---
cd "$DBG/getm_build"
cmake "$SRC/getm-git/src" \
      -DGETM_EMBED_VERSION=on \
      -DGOTM_BASE="$GOTMDIR" \
      -DGETM_USE_FABM=off \
      -DFABM_BASE="$FABMDIR/" \
      -DCMAKE_Fortran_COMPILER=gfortran \
      -DGETM_USE_PARALLEL=on \
      -DGETM_USE_STATIC=ON \
      -DGETM_COORDINATE_TYPE=Spherical \
      -DGETM_FLAGS="-D_DELAY_SLOW_IP_ -D_SLR_V26_ -D_NEW_DAF_" \
      -DGETM_USE_BFM=ON \
      -DCMAKE_BUILD_TYPE=Debug -DCMAKE_Fortran_FLAGS_DEBUG="$FFLAGS" \
      -DCMAKE_INSTALL_PREFIX="$DBG/local/getm" > cmake.log 2>&1
ln -sf "$EMO/Configurations/$conf/dws_500m.dim" dimensions.h
make install > build.log 2>&1
cp "$DBG/local/getm/bin/getm" "$DBG/getm_debug.$conf"
echo "GETM debug build done: $DBG/getm_debug.$conf"
