#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${BUILD:-"$ROOT/tests/build"}
cd "$ROOT/tests"

echo "== unit: getMaxSpeed =="
"$BUILD/test_getMaxSpeed"

echo "== unit: readOceanMesh =="
"$BUILD/test_readOceanMesh"

echo "== unit: gatherLocations =="
"$BUILD/test_gatherLocations"

echo "== unit: init helpers =="
"$BUILD/test_init_helpers"

echo "== helper scripts =="
./test_helpers.sh

if [[ -x "$BUILD/test_headers" ]]; then
  echo "== op2: header guards =="
  "$BUILD/test_headers"
  echo "test_headers: ok"
fi

if [[ -x "$BUILD/test_map_checks" ]]; then
  echo "== op2: map checks =="
  "$BUILD/test_map_checks" valid
  "$BUILD/test_map_checks" identity
  "$BUILD/test_map_checks" sort

  set +e
  oob_out=$("$BUILD/test_map_checks" print-oob 2>&1)
  oob_rc=$?
  unref_out=$("$BUILD/test_map_checks" unreferenced 2>&1)
  unref_rc=$?
  set -e

  if [[ $oob_rc -eq 0 ]]; then
    echo "FAIL print_map_row accepted row == from->size" >&2
    echo "$oob_out" >&2
    exit 1
  fi
  if ! grep -q "not within the range 0...1" <<<"$oob_out"; then
    echo "FAIL print_map_row error message did not report the last valid index" >&2
    echo "$oob_out" >&2
    exit 1
  fi

  if [[ $unref_rc -eq 0 ]]; then
    echo "FAIL check_map accepted unreferenced destination elements" >&2
    echo "$unref_out" >&2
    exit 1
  fi
  if ! grep -q "element 2" <<<"$unref_out" || ! grep -q "element 3" <<<"$unref_out"; then
    echo "FAIL check_map did not report every unreferenced destination element" >&2
    echo "$unref_out" >&2
    exit 1
  fi
  echo "test_map_checks: ok"
fi

if [[ -x "$BUILD/write_vtk_fixture" && -x "$ROOT/sp/hdf52vtk/hdf52vtk" ]]; then
  echo "== op2: hdf52vtk =="
  BUILD="$BUILD" ./test_hdf52vtk.sh
fi

if [[ -x "$BUILD/write_solver_fixture" && -x "$ROOT/sp/volna_seq" ]]; then
  echo "== op2: solver VTK output =="
  BUILD="$BUILD" ./test_solver_output.sh
fi

if [[ -x "$ROOT/sp/volna2hdf5/volna2hdf5" ]]; then
  echo "== op2: volna2hdf5 =="
  ./test_volna2hdf5.sh
  echo "== local: volna2hdf5 large cases =="
  ./test_volna2hdf5_local.sh
fi

echo "all requested tests passed"
