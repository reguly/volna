#!/usr/bin/env bash
# Convert the larger Volna cases when their inputs are available locally.
# CI checkouts do not contain these meshes, so each missing case is skipped.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
VOLNA2HDF5=${VOLNA2HDF5:-"$ROOT/sp/volna2hdf5/volna2hdf5"}
CHECK="$ROOT/tests/check_volna_h5.py"
WORKDIR="$ROOT/tests/build/volna2hdf5-local"

if [[ ! -x "$VOLNA2HDF5" ]]; then
  echo "skip local volna2hdf5 checks: $VOLNA2HDF5 is not built"
  exit 0
fi

fail() {
  echo "FAIL $*" >&2
  exit 1
}

CASE_ROOTS=()
if [[ -n "${VOLNA_CASE_DIR:-}" ]]; then
  CASE_ROOTS+=("$VOLNA_CASE_DIR")
fi
CASE_ROOTS+=("$HOME/projects/volna" "$ROOT/sp/volna2hdf5")

find_case_dir() {
  local rel=$1
  local root
  for root in "${CASE_ROOTS[@]}"; do
    if [[ -e "$root/$rel" ]]; then
      printf '%s\n' "$root/$rel"
      return 0
    fi
    if [[ -e "$root/sp/volna2hdf5/$rel" ]]; then
      printf '%s\n' "$root/sp/volna2hdf5/$rel"
      return 0
    fi
  done
  return 1
}

require_files() {
  local dir=$1
  shift
  local name
  for name in "$@"; do
    [[ -e "$dir/$name" ]] || fail "$dir is missing $name"
  done
}

link_files() {
  local src=$1
  local dest=$2
  shift 2
  local name
  mkdir -p "$dest"
  for name in "$@"; do
    ln -sfn "$src/$name" "$dest/$name"
  done
}

run_case() {
  local name=$1
  local dir=$2
  local config=$3
  shift 3
  echo "local case: $name"
  (
    cd "$dir"
    stdbuf -o0 -e0 "$VOLNA2HDF5" "$config" "$@"
  ) > "$dir/convert.log" 2>&1 || {
    cat "$dir/convert.log" >&2
    fail "$name conversion failed"
  }
}

rm -rf "$WORKDIR"
mkdir -p "$WORKDIR"
ran=0

if nu3=$(find_case_dir NU3); then
  require_files "$nu3" Problem.vln Mesh_Full_Binary.msh bathy0000.txt bathy0001.txt bathy0002.txt
  CASE="$WORKDIR/nu3"
  link_files "$nu3" "$CASE" Problem.vln Mesh_Full_Binary.msh bathy0000.txt bathy0001.txt bathy0002.txt
  run_case NU3 "$CASE" Problem.vln old-format
  python3 "$CHECK" "$CASE/Problem.h5" ncell=949565 cfl=1.2 ftime=2000 \
    events=InitBathymetry,OutputTime bathycount=3 bathy=initBathymetry2
  ran=$((ran + 1))
else
  echo "skip NU3: inputs not found"
fi

if four=$(find_case_dir 4h); then
  require_files "$four" Problem.vln Mesh_Full_Binary.msh bathy0000.txt bathy0001.txt bathy0002.txt
  CASE="$WORKDIR/4h"
  link_files "$four" "$CASE" Problem.vln Mesh_Full_Binary.msh bathy0000.txt bathy0001.txt bathy0002.txt
  run_case 4h "$CASE" Problem.vln old-format
  python3 "$CHECK" "$CASE/Problem.h5" ncell=1442160 cfl=0.99 ftime=21600 \
    nevents=10154 bathycount=3 bathy=initBathymetry0
  ran=$((ran + 1))
else
  echo "skip 4h: inputs not found"
fi

root_case=""
for candidate in "${CASE_ROOTS[@]}"; do
  if [[ -f "$candidate/Problem.vln" && -f "$candidate/bathy_geom.txt" && -f "$candidate/Mesh_Full_Binary.msh" ]]; then
    root_case=$candidate
    break
  fi
done
if [[ -n "$root_case" ]]; then
  require_files "$root_case" Problem.vln Mesh_Full_Binary.msh bathy_init.txt bathy_geom.txt \
    bathy0000.txt bathy0001.txt bathy0002.txt
  CASE="$WORKDIR/root"
  link_files "$root_case" "$CASE" Problem.vln Mesh_Full_Binary.msh bathy_init.txt bathy_geom.txt \
    bathy0000.txt bathy0001.txt bathy0002.txt
  run_case root "$CASE" Problem.vln
  python3 "$CHECK" "$CASE/Problem.h5" ncell=1394744 cfl=0.99 ftime=1000 \
    lifted=1 bathycount=3 bathy=initBathymetry2
  ran=$((ran + 1))
else
  echo "skip root new-format case: inputs not found"
fi

cascadia_root=""
for candidate in "${CASE_ROOTS[@]}"; do
  if [[ -f "$candidate/cascadia_10.vln" && -f "$candidate/mergedmesh.msh" && -d "$candidate/data_10" ]]; then
    cascadia_root=$candidate
    break
  fi
done
if [[ -n "$cascadia_root" ]]; then
  require_files "$cascadia_root" cascadia_10.vln mergedmesh.msh \
    data_10/bathy_init.txt data_10/bathy_geom.txt data_10/bathy0000.txt data_10/bathy4000.txt
  CASE="$WORKDIR/cascadia"
  mkdir -p "$CASE/data_10"
  link_files "$cascadia_root" "$CASE" cascadia_10.vln mergedmesh.msh
  for src in "$cascadia_root/data_10/"*; do
    ln -sfn "$src" "$CASE/data_10/$(basename "$src")"
  done
  run_case cascadia "$CASE" cascadia_10.vln
  python3 "$CHECK" "$CASE/cascadia_10.h5" ncell=2392352 cfl=0.45 ftime=2000 \
    events=InitBathymetry lifted=1 bathycount=401 bathy=initBathymetry400
  ran=$((ran + 1))
else
  echo "skip cascadia: inputs not found"
fi

big=""
for candidate in "$ROOT/sp/volna2hdf5" "${CASE_ROOTS[@]}"; do
  if [[ -f "$candidate/Problem.vln" && -f "$candidate/Mesh_Full_Binary.msh" && -f "$candidate/bathy0000.txt" && ! -f "$candidate/bathy_geom.txt" ]]; then
    # The 6.9-million-node mesh is the large old-format sample.
    if [[ $(stat -c %s "$candidate/Mesh_Full_Binary.msh") -gt 500000000 ]]; then
      big=$candidate
      break
    fi
  fi
done
if [[ -n "$big" ]]; then
  require_files "$big" Problem.vln Mesh_Full_Binary.msh bathy0000.txt bathy0001.txt bathy0002.txt
  CASE="$WORKDIR/big"
  link_files "$big" "$CASE" Problem.vln Mesh_Full_Binary.msh bathy0000.txt bathy0001.txt bathy0002.txt
  run_case big "$CASE" Problem.vln old-format
  python3 "$CHECK" "$CASE/Problem.h5" ncell=13840065 cfl=0.99 ftime=100 \
    events=InitBathymetry,OutputTime bathycount=3 bathy=initBathymetry2
  ran=$((ran + 1))
else
  echo "skip large Problem case: inputs not found"
fi

rm -rf "$WORKDIR"

if [[ $ran -eq 0 ]]; then
  echo "test_volna2hdf5_local: skipped, no large-case inputs found"
else
  echo "test_volna2hdf5_local: ok ($ran cases)"
fi
