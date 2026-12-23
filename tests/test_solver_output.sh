#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${BUILD:-"$ROOT/tests/build"}
VOLNA=${VOLNA:-"$ROOT/sp/volna_seq"}
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

if [[ ! -x "$VOLNA" ]]; then
  echo "skip solver output test: $VOLNA is not built"
  exit 0
fi

"$BUILD/write_solver_fixture" "$WORKDIR/tiny.h5" >/dev/null

# VTK output whose stream name has no %i used to crash in strcpy.
(
  cd "$WORKDIR"
  "$VOLNA" tiny.h5 1 old-format >run.log 2>&1
)

if [[ ! -f "$WORKDIR/final_state.vtk" ]]; then
  echo "FAIL solver did not write final_state.vtk" >&2
  cat "$WORKDIR/run.log" >&2
  exit 1
fi
if [[ ! -f "$WORKDIR/maxspeed.vtk" ]]; then
  echo "FAIL solver did not write maxspeed.vtk" >&2
  cat "$WORKDIR/run.log" >&2
  exit 1
fi

python3 - "$WORKDIR/final_state.vtk" "$WORKDIR/maxspeed.vtk" <<'PY'
import sys
for path in sys.argv[1:]:
    with open(path, "rb") as fh:
        header = fh.read(80).decode("latin1")
    if "ASCII" not in header and "BINARY" not in header:
        raise SystemExit("unrecognised VTK header in %s" % path)
print("solver VTK outputs written")
PY

echo "test_solver_output: ok"
