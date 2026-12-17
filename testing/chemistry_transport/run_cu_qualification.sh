#!/usr/bin/env bash
# Final C6 coupled qualification on eight ranks. Source the GCC model environment first.
# CASE_ROOT is from prepare_global_120km.sh and TUVX_DATA is the TUV-x data/ directory.
# Prior inert, negative, restart and MPI runs have their own drivers in this directory.
set -euo pipefail
if (( $# != 4 )); then
    echo "Usage: $0 CASE_ROOT RUN_ROOT MODEL TUVX_DATA" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
model=$(realpath "$3")
test -x "$model"
if [[ -e $2 || -L $2 ]]; then
    echo "Use a new run root; existing runs are preserved: $2" >&2
    exit 2
fi
mkdir -p "$2/provenance"
run_root=$(cd "$2" && pwd)
case_root=$run_root/inputs
prov=$run_root/provenance
date -u +%Y-%m-%dT%H:%M:%SZ > "$prov/started-utc"
git -C "$repo" rev-parse HEAD > "$prov/chempas_revision"
git -C "$repo" status --short > "$prov/source-status"
gfortran --version > "$prov/compiler"
mpiexec --version > "$prov/mpi"
build=$(dirname "$model")/../provenance
if [[ -f $build/chempas_revision ]]; then
    cp "$build/chempas_revision" "$prov/model-build-revision"
    cp "$build/source.patch" "$prov/model-build.patch"
fi
python "$here/prepare_cu_reactive.py" "$1" "$case_root" "$4" "$model"
# shellcheck source=cu_cases.sh
source "$here/cu_cases.sh"
cases=()
for scheme in nt gf; do
    suite=mesoscale_reference
    if [[ $scheme == gf ]]; then suite=convection_permitting; fi
    for chemistry in lnox chapman; do
        for mode in off on; do
            name=$scheme-$chemistry-$mode
            enabled=.false.
            if [[ $mode == on ]]; then enabled=.true.; fi
            stage "$name" suite="$suite" chemistry="$chemistry" cu_transport="$enabled" \
                pbl_transport="$enabled" budget=.true. conv_interval=none history=reactive \
                duration=01:00:00 restart_interval=none ranks=8
            cases+=("$name")
        done
    done
done
(
    cd "$run_root"
    sha256sum */namelist.atmosphere */streams.atmosphere */stream_list.atmosphere.output \
        */*.yaml */*.json nt-lnox-on/*.TBL nt-lnox-on/*DATA* gf-lnox-on/MP_THOMPSON_*_DATA.DBL
) > "$prov/staged-sha256.txt"
for name in "${cases[@]}"; do
    echo "== $name"
    rc=0
    run_model "$name" || rc=$?
    echo "$rc" > "$run_root/$name/exit-status"
    if (( rc )); then
        echo "Model failed in $name (exit $rc)" >&2
        exit "$rc"
    fi
done
date -u +%Y-%m-%dT%H:%M:%SZ > "$prov/finished-utc"
(cd "$run_root" && sha256sum --check --quiet provenance/staged-sha256.txt)
python "$here/check_cu_reactive.py" "$run_root" "$model" --json "$run_root/summary.json" --csv "$run_root/reactive.csv"
