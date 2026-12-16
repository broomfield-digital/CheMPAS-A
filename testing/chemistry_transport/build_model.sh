#!/usr/bin/env bash
# Build the atmosphere model (GNU, double precision, MUSICA, no OpenMP) from
# this checkout's tracked files in RUN_ROOT/build. The checkout's own build is
# untouched.
#
# Usage: build_model.sh RUN_ROOT [--doubles]
#
# The tracked files are copied to RUN_ROOT/build, with the git-ignored
# externals (physics_mmm, physics_noaa, physics_wrf/files) copied from this
# checkout as they are. --doubles puts model_doubles/mpas_atmphys_pbl_gas.F
# and model_doubles/mpas_atmphys_cu_gas.F in place of the production modules
# (the test doubles of check_realized_increment.sh and the CU capture), and
# adds the CU double's prerequisite mpas_atmphys_vars.o to the build tree's
# physics Makefile. The model is
# RUN_ROOT/build/atmosphere_model; the build logs are RUN_ROOT/build.log and
# RUN_ROOT/build-clean.log; RUN_ROOT/provenance/ records the revision, the
# source status and patch, the SHA-256 of every external file but build products
# (*.o, *.mod, *.a), and of the model.
#
# Source the toolchain's environment.sh first (it sets PIO). RUN_ROOT may
# exist, but RUN_ROOT/build must not: an existing build is preserved.
set -euo pipefail
usage() {
    echo "Usage: $0 RUN_ROOT [--doubles]" >&2
    exit 2
}
(( $# == 1 || $# == 2 )) || usage
doubles=0
if (( $# == 2 )); then
    [[ $2 == --doubles ]] || usage
    doubles=1
fi
run_root=$1
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
if [[ -z ${PIO:-} ]]; then
    echo "PIO is not set: source the toolchain's environment.sh first" >&2
    exit 2
fi
if [[ -e "$run_root/build" ]]; then
    echo "Use a new run root; existing builds are preserved: $run_root/build" >&2
    exit 2
fi
mkdir -p "$run_root/provenance"
run_root=$(cd "$run_root" && pwd)

git -C "$repo" rev-parse HEAD > "$run_root/provenance/chempas_revision"
git -C "$repo" status --short > "$run_root/provenance/source-status"
git -C "$repo" diff --binary -- src Makefile > "$run_root/provenance/source.patch"
build=$run_root/build
mkdir "$build"
(cd "$repo" && git ls-files -z | xargs -0 cp --parents -t "$build")
for dir in physics_mmm physics_noaa physics_wrf/files; do
    mkdir -p "$build/src/core_atmosphere/physics/$(dirname "$dir")"
    cp -a "$repo/src/core_atmosphere/physics/$dir" "$build/src/core_atmosphere/physics/$dir"
done
# The externals are git-ignored, so the revision does not record them. Build products left in them by
# earlier builds are not sources, and make clean removes them.
(cd "$build/src/core_atmosphere/physics" && \
    find physics_mmm physics_noaa physics_wrf/files -path '*/.git' -prune -o -type f \
        ! -name '*.o' ! -name '*.mod' ! -name '*.a' -print0 | \
    sort -z | xargs -0 sha256sum) > "$run_root/provenance/externals-sha256.txt"
if (( doubles )); then
    cp "$here/model_doubles/mpas_atmphys_pbl_gas.F" "$build/src/core_atmosphere/physics/mpas_atmphys_pbl_gas.F"
    cp "$here/model_doubles/mpas_atmphys_cu_gas.F" "$build/src/core_atmosphere/physics/mpas_atmphys_cu_gas.F"
    # The CU double's capture reads the physics state from mpas_atmphys_vars, which the production module
    # does not use, so its build order needs this prerequisite.
    printf '\nmpas_atmphys_cu_gas.o: mpas_atmphys_vars.o\n' >> "$build/src/core_atmosphere/physics/Makefile"
fi
(cd "$build" && make clean CORE=atmosphere > "$run_root/build-clean.log" 2>&1 && \
    make -j8 gfortran CORE=atmosphere PRECISION=double OPENMP=false PIO="$PIO" MUSICA=true \
    AUTOCLEAN=true > "$run_root/build.log" 2>&1)
model=$build/atmosphere_model
test -x "$model"
sha256sum "$model" > "$run_root/provenance/model-sha256.txt"
echo "built $model"
