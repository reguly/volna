#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
VOLNA2HDF5=${VOLNA2HDF5:-"$ROOT/sp/volna2hdf5/volna2hdf5"}
VOLNA=${VOLNA:-"$ROOT/sp/volna_seq"}
CHECK="$ROOT/tests/check_volna_h5.py"
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

if [[ ! -x "$VOLNA2HDF5" ]]; then
  echo "skip volna2hdf5 tests: $VOLNA2HDF5 is not built"
  exit 0
fi

fail() {
  echo "FAIL $*" >&2
  exit 1
}

run_convert() {
  local dir=$1
  shift
  (
    cd "$dir"
    stdbuf -o0 -e0 "$VOLNA2HDF5" "$@"
  )
}

expect_fail() {
  local dir=$1
  local pattern=$2
  shift 2
  local out rc
  set +e
  out=$(run_convert "$dir" "$@" 2>&1)
  rc=$?
  set -e
  if [[ $rc -eq 0 ]]; then
    fail "volna2hdf5 $* succeeded, expected a clean failure"
  fi
  if [[ $rc -ge 128 ]]; then
    fail "volna2hdf5 $* crashed with status $rc"
    printf '%s\n' "$out" >&2
  fi
  if ! grep -q "$pattern" <<<"$out"; then
    fail "volna2hdf5 $* did not report '$pattern'"
    printf '%s\n' "$out" >&2
  fi
}

write_strip() {
  local dir=$1
  mkdir -p "$dir"
  cat > "$dir/strip.txt" <<'EOF'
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
}

# --- valid configurations -------------------------------------------------

CASE="$WORKDIR/ocean"
write_strip "$CASE"
cat > "$CASE/ocean.vln" <<'EOF'
Time { end = 0.2 dtmax = 0.05 }
NumericalParams { cfl = 0.4 }
PhysicalParams { g = 9.81 }
Friction { Mn = 0.01 }
Coordinate { Spherical = 0 }
Mesh "strip.txt"
Init { } Bathymetry { return -1.5; }
Init { } Eta { return 0.25; }
Init { } U { return 0.0; }
Init { } V { return 0.0; }
OutputTime { istep = 1 } "cout"
OutputSimulation { istep = 1 } "sim.vtk"
OutputLocation { istep = 1 } "gauge.txt" { x = 0.4 y = 0.2 }
OutputMaxElevation { } "maxelev.h5"
OutputMaxSpeed { } "maxspeed.h5"
EOF

run_convert "$CASE" ocean.vln no-reorder > "$CASE/no-reorder.log" 2>&1 \
  || fail "OceanMesh conversion with no-reorder failed"
python3 "$CHECK" "$CASE/ocean.h5" ncell=3 cfl=0.4 ftime=0.2 spherical=0 mn=0.01 g=9.81 \
  events=InitBathymetry,InitEta,InitU,InitV,OutputTime,OutputSimulation,OutputLocation,OutputMaxElevation,OutputMaxSpeed

run_convert "$CASE" ocean.vln > "$CASE/reorder.log" 2>&1 \
  || fail "OceanMesh conversion with default reordering failed"
python3 "$CHECK" "$CASE/ocean.h5" ncell=3 cfl=0.4

CASE="$WORKDIR/spherical"
write_strip "$CASE"
cat > "$CASE/sphere.vln" <<'EOF'
Time { end = 0.1 }
Coordinate { Spherical = 1 }
Mesh "strip.txt"
Init { } Bathymetry { return -1.0; }
Init { } BathyRelative { return 0.2; }
EOF
run_convert "$CASE" sphere.vln no-reorder old-format > "$CASE/sphere.log" 2>&1 \
  || fail "spherical conversion with both CLI flags failed"
python3 "$CHECK" "$CASE/sphere.h5" ncell=3 spherical=1 \
  events=InitBathymetry,InitBathyRelative
grep -q '\*values = \*bathy0 + val' "$WORKDIR/initBathyRelative_formula.h" \
  || fail "BathyRelative formula header does not store the relative bathymetry"
if grep -q "values\[3\]" "$WORKDIR/initBathyRelative_formula.h"; then
  fail "BathyRelative formula header writes past the 1-component bathymetry value"
fi

CASE="$WORKDIR/file-init"
write_strip "$CASE"
printf -- '0.1\n0.2\n0.3\n' > "$CASE/eta.txt"
printf -- '0.0\n0.0\n0.0\n' > "$CASE/u.txt"
printf -- '0.0\n0.0\n0.0\n' > "$CASE/v.txt"
cat > "$CASE/files.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { istart = 0 } Bathymetry { return -1.0; }
Init { istart = 0 } Eta "eta.txt"
Init { istart = 0 } U "u.txt"
Init { istart = 0 } V "v.txt"
EOF
run_convert "$CASE" files.vln no-reorder > "$CASE/files.log" 2>&1 \
  || fail "file-based initial condition conversion failed"
python3 "$CHECK" "$CASE/files.h5" ncell=3 \
  events=InitBathymetry,InitEta,InitU,InitV

CASE="$WORKDIR/rectangle"
mkdir -p "$CASE"
cat > "$CASE/rect.vln" <<'EOF'
Time { end = 0.1 dtmax = 0.05 }
NumericalParams { cfl = 0.55 }
Mesh Rectangle 0 2 0 1 2 1
Init { } Bathymetry { return -2.0; }
OutputConservedQuantities { istep = 1 } "cout"
EOF
run_convert "$CASE" rect.vln no-reorder > "$CASE/rect.log" 2>&1 \
  || fail "rectangle mesh conversion failed"
python3 "$CHECK" "$CASE/rect.h5" ncell=4 cfl=0.55 nx=2 \
  events=InitBathymetry,OutputConservedQuantities

CASE="$WORKDIR/gaussian"
mkdir -p "$CASE"
cat > "$CASE/gaussian.vln" <<'EOF'
Time { end = 2 }
Mesh Rectangle -5 10 -5 5 100 100
PhysicalParams { g = 9.81 }
NumericalParams { cfl = .45 }
Init {istart=0 istep=1 iend=10000} Bathymetry {return .2*(-5-x)*(x<0)-(x>=0)+.2*(t<1)*exp(-(x+3-2*t)*(x+3-2*t)-y*y)+.2*(t>=1)*exp(-(x+1)*(x+1)-y*y);}
OutputTime { istep = 10 } "cout"
OutputSimulation { istep = 10 } "snapshot%i.vtk"
OutputMaxElevation { istep = 10 } "max%i.vtk"
OutputConservedQuantities { istep = 10 } "cout"
EOF
GAUSS_FORMULA=' .2f*(-5.0f-x)*(x<0.0f)-(x>=0.0f)+.2f*(t<1.0f)*exp(-(x+3.0f-2.0f*t)*(x+3.0f-2.0f*t)-y*y)+.2f*(t>=1.0f)*exp(-(x+1.0f)*(x+1.0f)-y*y);'
run_convert "$CASE" gaussian.vln > "$CASE/gaussian.log" 2>&1 \
  || fail "Gaussian formula conversion failed"
python3 "$CHECK" "$CASE/gaussian.h5" ncell=20000 cfl=0.45 ftime=2 nx=100 \
  events=InitBathymetry,OutputTime,OutputSimulation,OutputMaxElevation,OutputConservedQuantities \
  "formula0=$GAUSS_FORMULA"
grep -q "Written expression to formula file (InitBathymetry)" "$CASE/gaussian.log" \
  || fail "Gaussian conversion did not report the bathymetry formula"
[[ -f "$WORKDIR/initBathymetry_formula.h" ]] \
  || fail "Gaussian conversion did not write initBathymetry_formula.h"
grep -Fq "$GAUSS_FORMULA" "$WORKDIR/initBathymetry_formula.h" \
  || fail "Gaussian formula header does not contain the rewritten expression"
grep -q "float t = \*time" "$WORKDIR/initBathymetry_formula.h" \
  || fail "Gaussian formula header does not bind the simulation time"
grep -q "\*values = val" "$WORKDIR/initBathymetry_formula.h" \
  || fail "Gaussian formula header does not store the bathymetry value"
if grep -q "values\[3\]" "$WORKDIR/initBathymetry_formula.h"; then
  fail "Gaussian formula header writes past the 1-component bathymetry value"
fi

CASE="$WORKDIR/paraboloid"
mkdir -p "$CASE"
cp "$ROOT/tests/data/paraboloid_4x4_bin_dx0_6.msh" "$CASE/"
cat > "$CASE/paraboloid.vln" <<'EOF'
Time { end=10. }
PhysicalParams { g=9.81 }
NumericalParams { cfl=0.2}
Mesh "paraboloid_4x4_bin_dx0_6.msh"
Init {istart=0 istep=0 } Eta { return   0.1*(0.9756/(1.-0.2195) -1 - ((x-2.)*(x-2.) +(y-2.)*(y-2.))/(1.) *
   (0.9518/((1 - 0.2195)*(1 - 0.2195))   -1) )    ;}
Init {istart=0 istep=0} U { return     0  ;}
Init {istart=0 istep=0} V { return     0  ;}
Init {istart=0 istep=0} Bathymetry { return -0.1*(1.-((x-2.)*(x-2.) +(y-2.)*(y-2.))/(1.)) ;}
OutputLocation { istep=1 } "gage1.txt" { x=2 y=2 }
OutputLocation { istep=1 } "gage2.txt" { x=2.5 y=2 }
OutputLocation { istep=1 } "gage3.txt" { x=1 y=2 }
EOF
run_convert "$CASE" paraboloid.vln > "$CASE/paraboloid.log" 2>&1 \
  || fail "paraboloid binary Gmsh conversion failed"
python3 "$CHECK" "$CASE/paraboloid.h5" ncell=124 cfl=0.2 ftime=10 \
  events=InitEta,InitU,InitV,InitBathymetry,OutputLocation,OutputLocation,OutputLocation \
  "formula1=     0.0f  ;" \
  "formula3= -0.1f*(1.f-((x-2.f)*(x-2.f) +(y-2.f)*(y-2.f))/(1.f)) ;"
grep -q "gmsh filetype: binary" "$CASE/paraboloid.log" \
  || fail "paraboloid mesh was not read as binary Gmsh"
grep -q "0.9756f" "$WORKDIR/initEta_formula.h" \
  || fail "paraboloid eta formula was not rewritten with float literals"
grep -q "0.2195f" "$WORKDIR/initEta_formula.h" \
  || fail "paraboloid eta formula lost the rewritten decimal literals"
python3 - "$CASE/paraboloid.h5" <<'PY'
import sys
import h5py
with h5py.File(sys.argv[1]) as handle:
    xs = [float(v) for v in handle["event_location_x"][4:7]]
    ys = [float(v) for v in handle["event_location_y"][4:7]]
if xs != [2.0, 2.5, 1.0] or ys != [2.0, 2.0, 2.0]:
    raise SystemExit("paraboloid gauges are %s %s" % (xs, ys))
PY

CASE="$WORKDIR/old-bathy"
write_strip "$CASE"
printf -- '-1.0\n-1.1\n-1.2\n' > "$CASE/bathy.txt"
cat > "$CASE/old.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { istart = 0 } Bathymetry "bathy.txt"
EOF
run_convert "$CASE" old.vln old-format no-reorder > "$CASE/old.log" 2>&1 \
  || fail "old-format bathymetry conversion failed"
python3 "$CHECK" "$CASE/old.h5" ncell=3 cfl=0.5 mn=0 bathy=initBathymetry

CASE="$WORKDIR/old-series"
write_strip "$CASE"
printf -- '-1.0\n-1.0\n-1.0\n' > "$CASE/bathy0.txt"
printf -- '-1.2\n-1.2\n-1.2\n' > "$CASE/bathy1.txt"
cat > "$CASE/series.vln" <<'EOF'
Time { end = 1 dtmax = 1 }
Mesh "strip.txt"
Init { istart = 0 istep = 1 iend = 1 } Bathymetry "bathy%i.txt"
EOF
run_convert "$CASE" series.vln old-format no-reorder > "$CASE/series.log" 2>&1 \
  || fail "indexed old-format bathymetry conversion failed"
python3 "$CHECK" "$CASE/series.h5" ncell=3 bathy=initBathymetry0
python3 "$CHECK" "$CASE/series.h5" bathy=initBathymetry1

CASE="$WORKDIR/new-bathy"
write_strip "$CASE"
printf -- '-1.0\n-1.0\n-1.0\n' > "$CASE/bathy_init.txt"
cat > "$CASE/bathy_geom.txt" <<'EOF'
1 3
1 2 3
0 0 0
2 0 0
0 1 0
EOF
printf -- '-0.2\n-0.2\n-0.2\n' > "$CASE/bathy0.txt"
cat > "$CASE/new.vln" <<'EOF'
Time { end = 1 dtmax = 1 }
Mesh "strip.txt"
Init { istart = 0 iend = 0 } Bathymetry "bathy%i.txt"
EOF
run_convert "$CASE" new.vln no-reorder > "$CASE/new.log" 2>&1 \
  || fail "new-format coarse bathymetry conversion failed"
python3 "$CHECK" "$CASE/new.h5" ncell=3 lifted=1 bathy=initBathymetry

if [[ -f "$ROOT/sp/volna2hdf5/catalina2/cata2.vln" ]]; then
  CASE="$WORKDIR/catalina"
  mkdir -p "$CASE"
  cp "$ROOT/sp/volna2hdf5/catalina2/cata2.vln" \
     "$ROOT/sp/volna2hdf5/catalina2/catalina2-99k.msh" \
     "$ROOT/sp/volna2hdf5/catalina2/bathy-99k.txt" \
     "$CASE/"
  run_convert "$CASE" cata2.vln old-format > "$CASE/cata.log" 2>&1 \
    || fail "Catalina2 conversion failed"
  python3 "$CHECK" "$CASE/cata2.h5" ncell=98198 cfl=0.45 ftime=1 \
    events=InitBathymetry,OutputTime bathy=initBathymetry
fi

if [[ -x "$VOLNA" ]]; then
  CASE="$WORKDIR/solver"
  write_strip "$CASE"
  printf -- '-1.0\n-1.0\n-1.0\n' > "$CASE/bathy.txt"
  printf -- '0.25\n0.25\n0.25\n' > "$CASE/eta.txt"
  cat > "$CASE/solver.vln" <<'EOF'
Time { end = 0.1 dtmax = 0.05 }
NumericalParams { cfl = 0.4 }
Friction { Mn = 0.0 }
Mesh "strip.txt"
Init { istart = 0 } Bathymetry "bathy.txt"
Init { } Eta "eta.txt"
OutputSimulation { istep = 1 } "sim_%i.vtk"
EOF
  run_convert "$CASE" solver.vln old-format no-reorder > "$CASE/convert.log" 2>&1 \
    || fail "solver input conversion failed"
  (
    cd "$CASE"
    "$VOLNA" solver.h5 1 old-format > run.log 2>&1
  ) || fail "volna_seq failed on a file produced by volna2hdf5"
  python3 - "$CASE" <<'PY'
import math
import sys
from pathlib import Path

def fields(path):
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
    return values

snapshots = sorted(Path(sys.argv[1]).glob("sim_*.vtk"))
if len(snapshots) < 2:
    raise SystemExit("solver wrote %d VTK snapshots" % len(snapshots))
first = fields(snapshots[0])
if len(first) < 15 or any(abs(v - 0.25) > 1e-4 for v in first[:3]):
    raise SystemExit("first snapshot eta is %s, expected 0.25" % first[:3])
for path in snapshots:
    values = fields(path)
    if len(values) < 15 or not all(math.isfinite(v) for v in values):
        raise SystemExit("%s contains a non-finite field value" % path.name)
    if any(abs(v) > 5.0 for v in values[:9]):
        raise SystemExit("%s has an out-of-range eta or velocity: %s" % (path.name, values[:9]))
print("converted solver output is finite and starts from the converted eta")
PY
fi

# A .txt mesh under a directory whose name contains ".msh" must still be read
# as OceanMesh2D. Matching ".msh" anywhere in the path used to select Gmsh.
CASE="$WORKDIR/suffix"
write_strip "$CASE"
mkdir -p "$CASE/case.msh"
cp "$CASE/strip.txt" "$CASE/case.msh/strip.txt"
cat > "$CASE/suffix.vln" <<'EOF'
Time { end = 0.1 }
Mesh "case.msh/strip.txt"
Init { } Bathymetry { return -1.0; }
EOF
run_convert "$CASE" suffix.vln no-reorder > "$CASE/suffix.log" 2>&1 \
  || fail "OceanMesh2D file under a .msh directory was not converted"
grep -q "OceanMesh2D file" "$CASE/suffix.log" \
  || fail "mesh under case.msh was not recognized as OceanMesh2D"
python3 "$CHECK" "$CASE/suffix.h5" ncell=3

# Custom gravity, relative mesh paths, and hyphenated output names.
CASE="$WORKDIR/paths"
write_strip "$CASE"
mkdir -p "$CASE/meshes"
cp "$CASE/strip.txt" "$CASE/meshes/strip.txt"
cat > "$CASE/paths.vln" <<'EOF'
Time { end = 0.1 }
PhysicalParams { g = 1.0 }
Mesh "./meshes/strip.txt"
Init { } Bathymetry { return -1.0; }
OutputSimulation { istep = 1 } "sim-out.vtk"
EOF
run_convert "$CASE" paths.vln no-reorder > "$CASE/paths.log" 2>&1 \
  || fail "relative mesh path with a custom gravity value failed"
python3 "$CHECK" "$CASE/paths.h5" ncell=3 g=1.0 events=InitBathymetry,OutputSimulation

# A configuration file that does not end in .vln must still produce an HDF5 file.
cp "$CASE/paths.vln" "$CASE/paths.cfg"
run_convert "$CASE" paths.cfg no-reorder > "$CASE/cfg.log" 2>&1 \
  || fail "configuration file without a .vln suffix crashed or failed"
python3 "$CHECK" "$CASE/paths.cfg.h5" ncell=3 g=1.0

# A formula init that follows a file init must not inherit the previous filename.
CASE="$WORKDIR/init-reset"
write_strip "$CASE"
printf -- '-1.0\n-1.1\n-1.2\n' > "$CASE/bathy.txt"
cat > "$CASE/init-reset.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { istart = 0 } Bathymetry "bathy.txt"
Init { } Eta { return 0.25; }
EOF
run_convert "$CASE" init-reset.vln old-format no-reorder > "$CASE/init-reset.log" 2>&1 \
  || fail "formula init after a file bathymetry failed to convert"
python3 - "$CASE/init-reset.h5" <<'PY'
import sys
import h5py
with h5py.File(sys.argv[1], "r") as handle:
    stream = handle["event_streamName1"][()]
    if isinstance(stream, bytes):
        stream = stream.decode()
    if stream:
        raise SystemExit("InitEta inherited stream name %r" % stream)
    formula = handle["event_formula1"][()]
    if isinstance(formula, bytes):
        formula = formula.decode()
    if "0.25" not in formula:
        raise SystemExit("InitEta formula is %r, expected 0.25" % formula)
print("init source reset: ok")
PY

# --- invalid configurations and error handling ----------------------------

CASE="$WORKDIR/errors"
write_strip "$CASE"
cat > "$CASE/ok.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { } Bathymetry { return -1.0; }
EOF

expect_fail "$CASE" "Please specify the VOLNA configuration"
expect_fail "$CASE" "Unable to open Volna configuration file" missing.vln
expect_fail "$CASE" "Unrecognized option" ok.vln reorder-please
expect_fail "$CASE" "Unrecognized option" ok.vln no-reorder old-format extra

cat > "$CASE/bad-syntax.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
NotAKeyword 3
EOF
expect_fail "$CASE" "Failed to parse Volna configuration file" bad-syntax.vln no-reorder

cat > "$CASE/missing-mesh.vln" <<'EOF'
Time { end = 0.1 }
Mesh "absent.txt"
EOF
expect_fail "$CASE" "Unable to open mesh file" missing-mesh.vln no-reorder

cat > "$CASE/no-mesh.vln" <<'EOF'
Time { end = 0.1 }
NumericalParams { cfl = 0.5 }
EOF
expect_fail "$CASE" "Could not initialize the mesh" no-mesh.vln no-reorder

cat > "$CASE/ascii.msh" <<'EOF'
$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
3
1 0 0 0
2 1 0 0
3 0 1 0
$EndNodes
$Elements
1
1 2 2 0 1 1 2 3
$EndElements
EOF
cat > "$CASE/ascii.vln" <<'EOF'
Time { end = 0.1 }
Mesh "ascii.msh"
EOF
expect_fail "$CASE" "Mesh contains no nodes or cells" ascii.vln no-reorder

cat > "$CASE/missing-bathy.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { istart = 0 } Bathymetry "no-such-bathy.txt"
EOF
expect_fail "$CASE" "can't open file no-such-bathy.txt" missing-bathy.vln old-format no-reorder

cat > "$CASE/missing-geom.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { istart = 0 iend = 0 } Bathymetry "bathy%i.txt"
EOF
printf -- '-1.0\n-1.0\n-1.0\n' > "$CASE/bathy_init.txt"
expect_fail "$CASE" "can't open file bathy_geom.txt" missing-geom.vln no-reorder

cat > "$CASE/zero-istep.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { istart = 0 istep = 0 iend = 1 } Bathymetry "bathy%i.txt"
EOF
printf -- '-1.0\n-1.0\n-1.0\n' > "$CASE/bathy0.txt"
printf -- '-1.1\n-1.1\n-1.1\n' > "$CASE/bathy1.txt"
expect_fail "$CASE" "requires istep > 0" zero-istep.vln old-format no-reorder

CASE="$WORKDIR/zero-istep-single"
write_strip "$CASE"
printf -- '-1.0\n-1.1\n-1.2\n' > "$CASE/bathy.txt"
cat > "$CASE/single.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { istart = 0 istep = 0 } Bathymetry "bathy.txt"
EOF
run_convert "$CASE" single.vln old-format no-reorder > "$CASE/single.log" 2>&1 \
  || fail "single-file InitBathymetry with istep = 0 failed"
python3 "$CHECK" "$CASE/single.h5" ncell=3 bathy=initBathymetry

cat > "$CASE/missing-eta.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { istart = 0 } Eta "no-such-eta.txt"
EOF
expect_fail "$CASE" "can't open file no-such-eta.txt" missing-eta.vln no-reorder

cat > "$CASE/bad-order.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { } BathyRelative { return 0.1; }
Init { } Bathymetry { return -1.0; }
EOF
expect_fail "$CASE" "InitBathymetry event before InitBathymetryRelative" bad-order.vln no-reorder

cat > "$CASE/old-init.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init eta { return 1; }
EOF
expect_fail "$CASE" "please use Init events" old-init.vln no-reorder

cat > "$CASE/outside.vln" <<'EOF'
Time { end = 0.1 }
Mesh "strip.txt"
Init { } Bathymetry { return -1.0; }
OutputLocation { istep = 1 } "gauge.txt" { x = 9 y = 9 }
EOF
out=$(run_convert "$CASE" outside.vln no-reorder 2>&1) \
  || fail "OutputLocation outside the mesh should warn and still write the HDF5 file"
grep -q "OutputLocation at 9 9 not found" <<<"$out" \
  || fail "missing OutputLocation warning"
python3 "$CHECK" "$CASE/outside.h5" ncell=3

echo "test_volna2hdf5: ok"
