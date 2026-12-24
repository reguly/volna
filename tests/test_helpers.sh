#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

fail() {
  echo "FAIL $*" >&2
  exit 1
}

# rename.sh must double zero-padded indices without octal errors or overwrites.
CASE="$WORKDIR/rename"
mkdir -p "$CASE"
printf 'zero\n' > "$CASE/bathy0000.txt"
printf 'one\n' > "$CASE/bathy0001.txt"
printf 'eight\n' > "$CASE/bathy0008.txt"
printf 'nine\n' > "$CASE/bathy0009.txt"
printf 'init\n' > "$CASE/bathy_init.txt"
(
  cd "$CASE"
  bash "$ROOT/sp/rename.sh" > rename.log
) || fail "rename.sh failed on zero-index or no-digit bathymetry names"
[[ $(cat "$CASE/bathy0000.txt") == "zero" ]] || fail "bathy0000.txt was changed or overwritten"
[[ $(cat "$CASE/bathy_init.txt") == "init" ]] || fail "bathy_init.txt was renamed"
[[ $(cat "$CASE/bathy0002.txt") == "one" ]] || fail "bathy0001.txt was not renamed to bathy0002.txt"
[[ $(cat "$CASE/bathy0016.txt") == "eight" ]] || fail "bathy0008.txt was not renamed with base-10 arithmetic"
[[ $(cat "$CASE/bathy0018.txt") == "nine" ]] || fail "bathy0009.txt was not renamed with base-10 arithmetic"
[[ ! -e "$CASE/bathy0001.txt" ]] || fail "rename.sh left the original bathy0001.txt"

# The converter script must succeed in a directory with no HDF5 snapshots.
CASE="$WORKDIR/empty"
mkdir -p "$CASE"
(
  cd "$CASE"
  bash "$ROOT/sp/hdf52vtk/hdf52vtk_convert_files.sh" geom.h5 > convert.log
) || fail "hdf52vtk_convert_files.sh failed when no .h5 files were present"
if grep -q '\*\.h5' "$CASE/convert.log"; then
  fail "hdf52vtk_convert_files.sh tried to convert the literal glob *.h5"
fi

# read_gauges.py must run under Python 3 and print the documented gauge columns.
python3 - "$WORKDIR/gauges.h5" <<'PY'
import sys
import h5py
import numpy as np
path = sys.argv[1]
dims = np.array([4, 2], dtype=np.int32)
# slot 0 is the timestamp; slots 1..3 are gauges 1..3. Use 24 columns so
# gauges 10 and 23 exist, matching the example reader.
dims = np.array([25, 2], dtype=np.int32)
data = np.zeros(50, dtype=np.float32)
data[0] = 0.0
data[10] = 1.5
data[23] = 2.5
data[25] = 1.0
data[35] = 3.5
data[48] = 4.5
with h5py.File(path, "w") as handle:
    handle.create_dataset("dims", data=dims)
    handle.create_dataset("gauges", data=data)
PY
out=$(python3 "$ROOT/sp/read_gauges.py" "$WORKDIR/gauges.h5")
echo "$out" | grep -q "timestamp gauge 10 gauge 23" || fail "read_gauges.py did not print the Python 3 header"
echo "$out" | grep -q "1.5 2.5" || fail "read_gauges.py did not print gauges 10 and 23"

echo "test_helpers: ok"
