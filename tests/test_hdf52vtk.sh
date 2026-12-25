#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${BUILD:-"$ROOT/tests/build"}
HDF52VTK=${HDF52VTK:-"$ROOT/sp/hdf52vtk/hdf52vtk"}
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

"$BUILD/write_vtk_fixture" "$WORKDIR/geom.h5" "$WORKDIR/sim.h5" >/dev/null

header_kind() {
  python3 - "$1" <<'PY'
import sys
path = sys.argv[1]
with open(path, "rb") as fh:
    text = fh.read(80).decode("latin1")
if "BINARY" in text:
    print("BINARY")
elif "ASCII" in text:
    print("ASCII")
else:
    raise SystemExit("unrecognised VTK header in %s" % path)
PY
}

expect_kind() {
  local path=$1
  local want=$2
  local got
  got=$(header_kind "$path")
  if [[ "$got" != "$want" ]]; then
    echo "FAIL $path: got $got want $want" >&2
    exit 1
  fi
}

# Default conversion with no format flag writes ASCII.
"$HDF52VTK" "$WORKDIR/geom.h5" "$WORKDIR/sim.h5" >/dev/null
expect_kind "$WORKDIR/sim.vtk" ASCII

# Format flag without an output filename.
"$HDF52VTK" "$WORKDIR/geom.h5" "$WORKDIR/sim.h5" 1 >/dev/null
expect_kind "$WORKDIR/sim.vtk" BINARY

# Format flag with an explicit output filename must honour binary output.
"$HDF52VTK" "$WORKDIR/geom.h5" "$WORKDIR/sim.h5" 1 "$WORKDIR/named_binary.vtk" >/dev/null
expect_kind "$WORKDIR/named_binary.vtk" BINARY

"$HDF52VTK" "$WORKDIR/geom.h5" "$WORKDIR/sim.h5" 0 "$WORKDIR/named_ascii.vtk" >/dev/null
expect_kind "$WORKDIR/named_ascii.vtk" ASCII

# Invalid format codes must be rejected even when a filename is present.
if "$HDF52VTK" "$WORKDIR/geom.h5" "$WORKDIR/sim.h5" 2 "$WORKDIR/bad.vtk" >/dev/null 2>&1; then
  echo "FAIL hdf52vtk accepted invalid format 2 with an output filename" >&2
  exit 1
fi

echo "test_hdf52vtk: ok"
