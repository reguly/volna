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

# OutputSimulation and OutputMaxSpeed that first fire after iteration 0 used to
# dereference a NULL temporary buffer. A dry gauge must also keep finite speeds.
ROOT_CONV=${VOLNA2HDF5:-"$ROOT/sp/volna2hdf5/volna2hdf5"}
if [[ -x "$ROOT_CONV" ]]; then
  CASE="$WORKDIR/delayed"
  mkdir -p "$CASE"
  cat > "$CASE/strip.txt" <<'EOF'
OceanMesh2D
3 5
1 0 0
2 1 0
3 2 0
4 0 1
5 1 1
1 3 1 2 5
2 3 1 5 4
3 3 2 3 5
EOF
  printf -- '-1.0\n-1.0\n0.5\n' > "$CASE/bathy.txt"
  printf -- '0.0\n0.0\n0.0\n' > "$CASE/eta.txt"
  cat > "$CASE/delayed.vln" <<'EOF'
Time { end = 0.2 dtmax = 0.05 }
NumericalParams { cfl = 0.4 }
Mesh "strip.txt"
Init { istart = 0 } Bathymetry "bathy.txt"
Init { } Eta "eta.txt"
OutputSimulation { start = 0.05 step = 0.05 } "sim_%i.vtk"
OutputMaxSpeed { start = 0.05 step = -1 } "maxspeed.vtk"
OutputLocation { istep = 1 } "dry-gauge.txt" { x = 1.4 y = 0.2 }
EOF
  (
    cd "$CASE"
    "$ROOT_CONV" delayed.vln old-format no-reorder > convert.log 2>&1
    "$VOLNA" delayed.h5 1 old-format > run.log 2>&1
  ) || {
    echo "FAIL delayed output or dry-gauge solver run failed" >&2
    cat "$CASE/convert.log" "$CASE/run.log" >&2
    exit 1
  }
  if ! ls "$CASE"/sim_*.vtk >/dev/null 2>&1; then
    echo "FAIL delayed OutputSimulation wrote no VTK snapshots" >&2
    cat "$CASE/run.log" >&2
    exit 1
  fi
  if [[ ! -f "$CASE/maxspeed.vtk" ]]; then
    echo "FAIL delayed OutputMaxSpeed wrote no VTK file" >&2
    cat "$CASE/run.log" >&2
    exit 1
  fi
  python3 - "$CASE" <<'PY'
import math
import sys
from pathlib import Path
case = Path(sys.argv[1])
for name in ("gauges_U.h5", "gauges_V.h5", "gauges.h5"):
    path = case / name
    if not path.exists():
        raise SystemExit("missing %s" % path)
import h5py
with h5py.File(case / "gauges_U.h5", "r") as handle:
    speeds = handle["/gauges"][()]
with h5py.File(case / "gauges.h5", "r") as handle:
    elevation = handle["/gauges"][()]
if not all(math.isfinite(float(v)) for v in list(speeds) + list(elevation)):
    raise SystemExit("dry gauge output contains a non-finite value")
snapshots = sorted(case.glob("sim_*.vtk"))
if len(snapshots) < 2:
    raise SystemExit("expected periodic VTK snapshots, found %d" % len(snapshots))
for path in snapshots:
    values = []
    take = False
    for line in path.read_text().splitlines():
        if line.startswith("SCALARS"):
            take = True
            continue
        if line.startswith("LOOKUP_TABLE"):
            continue
        if take:
            if not line.strip():
                take = False
                continue
            values.append(float(line))
    if not values or not all(math.isfinite(v) for v in values):
        raise SystemExit("%s contains a non-finite field value" % path.name)
    # Rest state: wet free surface stays near 0 and the dry cell stays dry.
    eta = values[:3]
    inundated = values[12:15]
    if any(abs(v) > 0.05 for v in eta[:2]):
        raise SystemExit("%s wet eta drifted to %s" % (path.name, eta[:2]))
    if inundated[2] != 0.0:
        raise SystemExit("%s dry cell is inundated: %s" % (path.name, inundated[2]))
print("delayed outputs and dry gauge values are finite")
PY

  # Formula bathymetry used to pass a NULL z_zero and crash on the first loop.
  CASE="$WORKDIR/formula-bathy"
  mkdir -p "$CASE"
  cp "$WORKDIR/delayed/strip.txt" "$CASE/strip.txt"
  cat > "$CASE/formula.vln" <<'EOF'
Time { end = 0.05 dtmax = 0.05 }
Mesh "strip.txt"
Init { } Bathymetry { return -1.0; }
OutputSimulation { istep = 1 } "formula.vtk"
EOF
  (
    cd "$CASE"
    "$ROOT_CONV" formula.vln no-reorder > convert.log 2>&1
    "$VOLNA" formula.h5 1 > run.log 2>&1
  ) || {
    echo "FAIL formula bathymetry solver run failed" >&2
    cat "$CASE/convert.log" "$CASE/run.log" >&2
    exit 1
  }
  if [[ ! -f "$CASE/formula.vtk" ]]; then
    echo "FAIL formula bathymetry solver wrote no VTK file" >&2
    cat "$CASE/run.log" >&2
    exit 1
  fi

  # A delayed maximum that never fires must not dereference a NULL buffer.
  CASE="$WORKDIR/never-max"
  mkdir -p "$CASE"
  cp "$WORKDIR/delayed/strip.txt" "$CASE/strip.txt"
  printf -- '-1.0\n-1.0\n0.5\n' > "$CASE/bathy.txt"
  cat > "$CASE/never.vln" <<'EOF'
Time { end = 0.02 dtmax = 0.05 }
Mesh "strip.txt"
Init { istart = 0 } Bathymetry "bathy.txt"
OutputMaxSpeed { start = 10.0 step = -1 } "maxspeed.vtk"
OutputMaxElevation { start = 10.0 step = -1 } "maxelev.vtk"
EOF
  (
    cd "$CASE"
    "$ROOT_CONV" never.vln old-format no-reorder > convert.log 2>&1
    "$VOLNA" never.h5 1 old-format > run.log 2>&1
  ) || {
    echo "FAIL solver crashed when delayed maximum output never fired" >&2
    cat "$CASE/convert.log" "$CASE/run.log" >&2
    exit 1
  }

  # Old-format InitBathyRelative used to abort because the format check was inverted.
  CASE="$WORKDIR/old-relative"
  mkdir -p "$CASE"
  cp "$WORKDIR/delayed/strip.txt" "$CASE/strip.txt"
  printf -- '-1.0\n-1.1\n-1.2\n' > "$CASE/bathy.txt"
  cat > "$CASE/relative.vln" <<'EOF'
Time { end = 0.05 dtmax = 0.05 }
Mesh "strip.txt"
Init { istart = 0 } Bathymetry "bathy.txt"
Init { } BathyRelative { return 0.1; }
OutputSimulation { istep = 1 } "relative.vtk"
EOF
  (
    cd "$CASE"
    "$ROOT_CONV" relative.vln old-format no-reorder > convert.log 2>&1
    "$VOLNA" relative.h5 1 old-format > run.log 2>&1
  ) || {
    echo "FAIL old-format InitBathyRelative solver run failed" >&2
    cat "$CASE/convert.log" "$CASE/run.log" >&2
    exit 1
  }
  if grep -q "InitBathyRelative with new-format" "$CASE/run.log"; then
    echo "FAIL old-format InitBathyRelative was rejected" >&2
    cat "$CASE/run.log" >&2
    exit 1
  fi
  if [[ ! -f "$CASE/relative.vtk" ]]; then
    echo "FAIL old-format InitBathyRelative wrote no VTK file" >&2
    cat "$CASE/run.log" >&2
    exit 1
  fi
fi

echo "test_solver_output: ok"
