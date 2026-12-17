#!/usr/bin/env bash
# Run selected C8 global cases in sequence, reusing the checked C6 inputs.
# Each case needs a fresh directory under RUN_ROOT. No old runs are removed.
set -euo pipefail
if (( $# < 4 )); then
    echo "Usage: $0 C6_INPUTS RUN_ROOT MODEL {nt,gf}-{lnox,chapman}-{on,off} [...]" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
case_root=$(realpath "$1")
mkdir -p "$2"
run_root=$(cd "$2" && pwd)
model=$(realpath "$3")
shift 3
python - "$here" "$case_root" "$model" <<'PY'
from pathlib import Path
import json, sys
sys.path.insert(0, sys.argv[1])
from prepare_cu_reactive import input_hashes
inputs = Path(sys.argv[2])
if input_hashes(inputs, Path(sys.argv[3])) != json.loads((inputs / "sha256.json").read_text()):
    sys.exit("model or input mismatch with C6")
PY
source "$here/cu_cases.sh"
for name in "$@"; do
    if [[ ! $name =~ ^(nt|gf)-(lnox|chapman)-(on|off)$ ]]; then
        echo "Unknown day case $name" >&2
        exit 2
    fi
    suite=mesoscale_reference
    dt=720
    if [[ ${BASH_REMATCH[1]} == gf ]]; then
        # The 720 s GF pilot added NO in resolved transport near the end of day one.
        suite=convection_permitting
        dt=360
    fi
    chemistry=${BASH_REMATCH[2]}
    enabled=.false.
    if [[ ${BASH_REMATCH[3]} == on ]]; then enabled=.true.; fi
    stage "$name" suite="$suite" dt="$dt" chemistry="$chemistry" cu_transport="$enabled" \
        pbl_transport="$enabled" budget=.true. conv_interval=none history=day \
        duration=1_00:00:00 restart_interval=none ranks=8
    echo "== $name"
    dir=$run_root/$name
    (
        cd "$dir"
        git -C "$repo" rev-parse HEAD > revision
        git -C "$repo" status --short > source-status
        cp "$case_root/sha256.json" input-hashes.json
        sha256sum namelist.atmosphere streams.atmosphere stream_list.atmosphere.output \
            *.yaml *.json *.TBL *DATA* atmosphere_model > staged-sha256.txt
        date -u +%Y-%m-%dT%H:%M:%SZ > started-utc
    )
    rc=0
    run_model "$name" || rc=$?
    echo "$rc" > "$dir/exit-status"
    date -u +%Y-%m-%dT%H:%M:%SZ > "$dir/finished-utc"
    if (( rc )); then
        echo "Model failed in $name (exit $rc)" >&2
        exit "$rc"
    fi
    (cd "$dir" && sha256sum --check --quiet staged-sha256.txt)
done
