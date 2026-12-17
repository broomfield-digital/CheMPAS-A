#!/usr/bin/env bash
# C8 diagnostic on the 8-rank global GF LNOx case, with one block per
# rank, one thread and split transport. Only the private build writes
# the gas concentrations and mass corrections before MPAS clips them.
set -euo pipefail
if (( $# != 2 )); then
    echo "Usage: $0 MODEL_BUILD NEW_TRACE_BUILD" >&2
    exit 2
fi
repo=$(cd "$(dirname "$0")/../.." && pwd)
base=$(cd "$1" && pwd)
file=src/core_atmosphere/dynamics/mpas_atm_time_integration.F
cmp "$base/$file" "$repo/$file"
mkdir "$2"
trace=$(cd "$2" && pwd)
cp -a "$base/." "$trace/"
cd "$trace"
python - <<'PY'
from pathlib import Path
p = Path("src/core_atmosphere/dynamics/mpas_atm_time_integration.F")
s = p.read_text()
start = s.index("   subroutine atm_advance_scalars_mono_work(")
end = s.index("   end subroutine atm_advance_scalars_mono_work", start)
body = s[start:end]
for marker, addition in [
    ("      logical :: local_advance_density", """
      integer, save :: c8_step = 0
      real(kind=RKIND) :: c8_vertical, c8_horizontal, c8_kg
"""),
    ("      !  for positive-definite or monotonic option", """
      if (field_name == 'scalars') c8_step = c8_step + 1
"""),
    ("         ! the update should be positive definite.", """
         ! In the GF LNOx test scalar slots 9 through 11 are the three gases.
         if (field_name == 'scalars' .and. local_advance_density .and. iScalar >= 9) then
            do iCell = cellSolveStart, cellSolveEnd
               if (bdyMaskCell(iCell) > nSpecZone) cycle
               do k = 1, nVertLevels
                  if (scalar_new(k,iCell) >= 0.0_RKIND) cycle
                  c8_vertical = rdnw(k) * (max(0.0_RKIND,wwAvg(k+1,iCell)) - min(0.0_RKIND,wwAvg(k,iCell)))
                  c8_horizontal = 0.0_RKIND
                  do i = 1, nEdgesOnCell(iCell)
                     iEdge = edgesOnCell(i,iCell)
                     c8_horizontal = c8_horizontal + dvEdge(iEdge) * &
                        max(0.0_RKIND, edgesOnCell_sign(i,iCell)*uhAvg(k,iEdge)) * invAreaCell(iCell)
                  end do
                  c8_kg = -scalar_new(k,iCell)*rho_zz_int(k,iCell)/(rdnw(k)*invAreaCell(iCell))
                  if (c8_kg > 1.e-15_RKIND) then
                     write(*,'(a,5i7,4es25.16)') 'C8 clip ', c8_step, iScalar, block%blockID, iCell, k, &
                        scalar_new(k,iCell), c8_kg, dt*c8_vertical/rho_zz_old(k,iCell), &
                        dt*c8_horizontal/rho_zz_old(k,iCell)
                  end if
               end do
            end do
         end if
""")]:
    if body.count(marker) != 1:
        raise ValueError(f"missing or ambiguous marker {marker}")
    body = body.replace(marker, addition + marker)
p.write_text(s[:start] + body + s[end:])
PY
make -j4 gfortran CORE=atmosphere PRECISION=double OPENMP=false PIO="$PIO" MUSICA=true \
    AUTOCLEAN=true > trace-build.log 2>&1
sha256sum atmosphere_model
