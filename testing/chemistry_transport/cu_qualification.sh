# Shared staging, execution and checks for check_cu_ntiedtke.sh and check_cu_gf.sh.
if (( $# < 3 || $# > 4 )); then
    echo "Usage: $0 CASE_ROOT RUN_ROOT MODEL [BASE_RUN|--gates-only]" >&2
    exit 2
fi
case_root=$(cd "$1" && pwd)
run_root=$2
model=$(realpath "$3")
gates_only=0
base_run=
if [[ ${4:-} == --gates-only ]]; then
    gates_only=1
elif [[ -n ${4:-} ]]; then
    base_run=$(cd "$4" && pwd)
fi
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
test -x "$model"
if [[ -z ${NETCDF:-} ]]; then
    echo "NETCDF is not set: source the toolchain's environment.sh first" >&2
    exit 2
fi
if [[ -e "$run_root" ]]; then
    echo "Use a new run root; existing runs are preserved: $run_root" >&2
    exit 2
fi
if [[ -n "$base_run" && ! -f "$base_run/history.nc" ]]; then
    echo "No history.nc in the base run $base_run" >&2
    exit 2
fi
checker=$here/check_cu_ntiedtke.py
echo "== checker self-test"
python "$checker" --self-test

mkdir -p "$run_root/provenance" "$run_root/checks"
run_root=$(cd "$run_root" && pwd)
prov=$run_root/provenance
date -u +%Y-%m-%dT%H:%M:%SZ > "$prov/started-utc"
git -C "$repo" rev-parse HEAD > "$prov/chempas_revision"
git -C "$repo" status --short > "$prov/source-status"
sha256sum "$model" > "$prov/model-sha256.txt"
build_prov=$(dirname "$model")/../provenance
if [[ -f "$build_prov/chempas_revision" ]]; then
    model_revision=$(< "$build_prov/chempas_revision")
    echo "$model_revision" > "$prov/model-build-revision"
    stat -c %s "$build_prov/source.patch" > "$prov/model-build-source-patch-bytes"
    git -C "$repo" diff --name-only "$model_revision" HEAD -- src Makefile > "$prov/src-changes-since-model-build"
    [[ -s "$prov/src-changes-since-model-build" ]] || echo none > "$prov/src-changes-since-model-build"
fi
echo "$case_root" > "$prov/case-root"
(cd "$case_root" && sha256sum gas_init.nc gas_init_zero_NO2.nc inert.yaml x1.40962.graph.info.part.8) \
    > "$prov/case-inputs-sha256.txt"
echo "${base_run:-none}" > "$prov/base-run"

# shellcheck source=cu_cases.sh
source "$here/cu_cases.sh"

run_cases() {
    local c rc
    echo "== run (eight ranks each)"
    for c in "${cases[@]}"; do
        rc=0
        run_model "$c" || rc=$?
        echo "$rc" > "$run_root/$c/exit-status"
        echo "   $c: exit status $rc, $(sed -n -e 's/.*Elapsed (wall clock) time (h:mm:ss or m:ss): //p' -e 's/^real  *//p' "$run_root/$c/run-time.txt")"
    done
    date -u +%Y-%m-%dT%H:%M:%SZ > "$prov/finished-utc"
}

status=0
check() {
    # check CASE NAME COMMAND ARGS...: runs one check of check_cu_ntiedtke.py, which writes
    # checks/CASE.NAME.json, and records its exit status in checks/ledger.tsv.
    local case=$1 name=$2 rc=0
    shift 2
    python "$checker" "$@" --case "$case" --json "$run_root/checks/$case.$name.json" || rc=$?
    printf '%s\t%s\t%s\n' "$case" "$name" "$rc" >> "$run_root/checks/ledger.tsv"
    (( rc == 0 )) || status=1
}
exit_status() { cat "$run_root/$1/exit-status"; }
run_check() {
    # run_check CASE HOURS PBL CU ARGS...: the run check, with PBL and CU the intended transport (T or F)
    local c=$1 hours=$2 pbl=$3 cu=$4
    shift 4
    check "$c" run run "$run_root/$c" --exit-status "$(exit_status "$c")" --model "$model" --hours "$hours" \
        --pbl-transport "$pbl" --cu-transport "$cu" "$@"
}
gate_check() {
    # gate_check CASE MESSAGE ARGS...: the gate check
    local c=$1 message=$2
    shift 2
    check "$c" gate gate "$run_root/$c" --exit-status "$(exit_status "$c")" --model "$model" --message "$message" "$@"
}

check_cases() {
    local pair=$1
    shift
    echo "== off"
    run_check off 6 F F "$@"
    if [[ -n "$base_run" ]]; then
        check off base-off pair "$run_root/off" "$base_run" --label base-off --all-fields
    else
        # recorded as not made, so that the summary lists it and cannot read as a pass of it
        printf 'off\tbase-off\tnot-made\n' >> "$run_root/checks/ledger.tsv"
        echo "NOT MADE off: no BASE_RUN given; the disabled path was not compared with the base model's run"
    fi
    echo "== cu"
    run_check cu 6 F T "$@" --nonnegative --budget CU
    check cu off pair "$run_root/cu" "$run_root/off" --equal-gas qNO2 --differ-gas qNO --differ-gas qO3
    echo "== cu-zero"
    run_check cu-zero 1 F T "$@" --nonnegative --zero-gas qNO2 --budget CU
    echo "== $pair"
    run_check "$pair" 6 T T "$@" --nonnegative --budget PBL --budget CU
    check "$pair" off pair "$run_root/$pair" "$run_root/off" --equal-gas qNO2 --differ-gas qNO --differ-gas qO3
}

summarize() {
    echo "== summary"
    python "$checker" summary "$run_root" --cases "${cases[@]}" || status=1
    exit "$status"
}
