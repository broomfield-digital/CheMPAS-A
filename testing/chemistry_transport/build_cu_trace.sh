#!/usr/bin/env bash
# C7 only. Trace detached updraft detrainment in an isolated copy of a
# build_model.sh --doubles tree. Keep the source build and its manifest intact.
set -euo pipefail
if (( $# != 2 )); then
    echo "Usage: $0 DOUBLE_BUILD NEW_TRACE_BUILD" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
base=$(cd "$1" && pwd)
physics=src/core_atmosphere/physics
cmp "$base/$physics/mpas_atmphys_cu_gas.F" "$here/model_doubles/mpas_atmphys_cu_gas.F"
mkdir "$2"
trace=$(cd "$2" && pwd)
cp -a "$base/." "$trace/"
cd "$trace/$physics"
file=physics_mmm/cu_ntiedtke.F90
patches=patches/mmm-physics
# Start from the expected plume export, then register the combined diagnostic
# patch against the original pin. The normal build verifies both endpoints.
old=62fdc478e9546fae008e7e41010f617d8aea8e34ab711c7325c692abac6a1b89
new=120af8630921d987bd06d84ae6f141bcdf3d8f5722754b954bb8c8fb6ccfbef8
echo "$old  $file" | sha256sum --check
python - "$file" > "$trace/traced.F90" <<'PY'
import sys
from pathlib import Path
p = Path(sys.argv[1])
s = p.read_text()
for step, marker in [("ascent", "!*     (b) check cloud depth and change entrainment"),
                     ("scaled", "       call cuflxn "), ("final", "! some adjustments needed")]:
    if s.count(marker) != 1:
        sys.exit(f"expected one occurrence of {marker!r}")
    s = s.replace(marker, f'''! C7 diagnostic, with the scheme's own top-down indices.
      do jl = 1, klon
        if (.not.ldcum(jl)) cycle
        do jk = 2, kctop(jl)-2
          if (pmfude_rate(jl,jk) > 0.) then
            write(*,'(a,5i6,3es25.16)') 'C7 {step:6s}', jl, ktype(jl), kcbot(jl), kctop(jl), jk, &
                pmfude_rate(jl,jk), pmfu(jl,jk+1), pmfu(jl,jk)
          end if
        end do
      end do

''' + marker)
sys.stdout.write(s)
PY
echo "$new  $trace/traced.F90" | sha256sum --check
./apply_mmm_patches.sh --revert
rc=0
diff -U3 --label "a/$file" --label "b/$file" "$file" "$trace/traced.F90" > "$patches/trace-exports.patch" || rc=$?
[[ $rc == 1 ]]
sed -e "s/^cu_ntiedtke-export-plumes.patch /trace-exports.patch /" -e "s/$old/$new/" \
    "$patches/MANIFEST" > "$patches/trace.manifest"
mv "$patches/trace.manifest" "$patches/MANIFEST"
./apply_mmm_patches.sh
cmp "$file" "$trace/traced.F90"
cd "$trace"
make -j4 gfortran CORE=atmosphere PRECISION=double OPENMP=false PIO="$PIO" MUSICA=true \
    AUTOCLEAN=true > trace-build.log 2>&1
sha256sum atmosphere_model
