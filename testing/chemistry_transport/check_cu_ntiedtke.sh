#!/usr/bin/env bash
# Qualify convective MICM gas transport with new Tiedtke on the 120-km global case (#41): the
# x1.40962 mesh from GFS for 2024-10-15 00 UTC, mesoscale_reference (YSU, new Tiedtke), eight
# ranks, config_dt = 720, three inert gases with vertical structure (cu_cases.sh).
#
# Usage: check_cu_ntiedtke.sh CASE_ROOT RUN_ROOT MODEL [BASE_RUN]
#
# CASE_ROOT is the case staged by prepare_global_120km.sh, MODEL the production atmosphere_model
# (built by build_model.sh) and BASE_RUN, if given, a run of case off made with the stage's base
# model. RUN_ROOT must not exist. Source the toolchain's environment.sh first.
#
# Cases, six hours with the transport budget log on unless noted:
#   off            no transport option set
#   cu             convective gas transport on, PBL gas transport off
#   cu-zero        as cu, from gas_init_zero_NO2.nc (qNO2 = 0), one hour
#   cu-ysu         convective and PBL gas transport on (YSU with new Tiedtke)
#   gate-pbl-only  PBL gas transport on, convective off: stops with the pairing rule's message
#   gate-mynn      bl_mynn and sf_mynn, both on: stops, the pair is not qualified
#   gate-kf        cu_kain_fritsch, convective on: stops, no adapter
#   gate-interval  config_conv_interval = '00:30:00', convective on: stops, interval not qualified
# The gate cases are staged for one step, in case a gate does not stop the model.
#
# The checks are in check_cu_ntiedtke.py, whose self-test runs first:
#   - every run completed as intended: exit status 0, no error log, the namelist records read, the
#     schemes, DT_CU = 720, 30 time steps and 30 convection calls (5 in cu-zero), the transport
#     line with the intended T/F values, hourly history and the restart file with every value
#     finite;
#   - off: with BASE_RUN, every variable of history.nc and of the restart file bitwise equal to it;
#     without it, the comparison is recorded as not made (ledger status not-made), and the summary
#     lists it as not made, neither passed nor failed;
#   - cu and cu-ysu: every variable but the gases bitwise equal to off; qNO2 (uniform) equal to off
#     within atol 1e-20, rtol 1e-12; qNO and qO3 different from off by more than 1e-3 relative
#     somewhere, located; each gas nonnegative to roundoff; the CU budget (and the PBL budget in
#     cu-ysu) on every step for 3 gases with dt = 720, |rel| and the column residual <= 1e-12 per
#     line, sum(|rel|) <= 1e-8 over the run, refresh = t and active columns on every line; the
#     census with deep, shallow and mid-level columns and no closure;
#   - cu-zero: qNO2 exactly zero at every record and at the end, and its CU budget;
#   - each gate case: a nonzero exit status, its message in a log, no time step, and the options
#     it was given read.
# Results: RUN_ROOT/checks/ (one JSON per check, ledger.tsv), RUN_ROOT/summary.json and
# RUN_ROOT/summary.md (per case and per gas), RUN_ROOT/provenance/.
set -euo pipefail
if (( $# < 3 || $# > 4 )); then
    echo "Usage: $0 CASE_ROOT RUN_ROOT MODEL [BASE_RUN]" >&2
    exit 2
fi
case_root=$(cd "$1" && pwd)
run_root=$2
model=$(realpath "$3")
base_run=${4:+$(cd "$4" && pwd)}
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

echo "== stage"
stage off
stage cu cu_transport=.true. budget=.true.
stage cu-zero cu_transport=.true. budget=.true. init=gas_init_zero_NO2.nc duration=01:00:00
stage cu-ysu pbl_transport=.true. cu_transport=.true. budget=.true.
stage gate-pbl-only pbl_transport=.true. cu_transport=.false. budget=.true. duration=00:12:00
stage gate-mynn pbl=bl_mynn sfclayer=sf_mynn pbl_transport=.true. cu_transport=.true. budget=.true. \
    duration=00:12:00
stage gate-kf convection=cu_kain_fritsch cu_transport=.true. budget=.true. duration=00:12:00
stage gate-interval conv_interval=00:30:00 cu_transport=.true. budget=.true. duration=00:12:00
cases=(off cu cu-zero cu-ysu gate-pbl-only gate-mynn gate-kf gate-interval)

echo "== run (eight ranks each)"
for c in "${cases[@]}"; do
    rc=0
    run_model "$c" || rc=$?
    echo "$rc" > "$run_root/$c/exit-status"
    echo "   $c: exit status $rc, $(sed -n 's/.*Elapsed (wall clock) time (h:mm:ss or m:ss): //p' "$run_root/$c/run-time.txt")"
done
date -u +%Y-%m-%dT%H:%M:%SZ > "$prov/finished-utc"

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
ysu=(--convection cu_ntiedtke --pbl bl_ysu --sfclayer sf_monin_obukhov_rev)

echo "== off"
run_check off 6 F F "${ysu[@]}"
if [[ -n "$base_run" ]]; then
    check off base-off pair "$run_root/off" "$base_run" --label base-off --all-fields
else
    # recorded as not made, so that the summary lists it and cannot read as a pass of it
    printf 'off\tbase-off\tnot-made\n' >> "$run_root/checks/ledger.tsv"
    echo "NOT MADE off: no BASE_RUN given; the disabled path was not compared with the base model's run"
fi
echo "== cu"
run_check cu 6 F T "${ysu[@]}" --nonnegative --budget CU
check cu off pair "$run_root/cu" "$run_root/off" --equal-gas qNO2 --differ-gas qNO --differ-gas qO3
echo "== cu-zero"
run_check cu-zero 1 F T "${ysu[@]}" --nonnegative --zero-gas qNO2 --budget CU
echo "== cu-ysu"
run_check cu-ysu 6 T T "${ysu[@]}" --nonnegative --budget PBL --budget CU
check cu-ysu off pair "$run_root/cu-ysu" "$run_root/off" --equal-gas qNO2 --differ-gas qNO --differ-gas qO3

echo "== gate cases"
# The messages of pbl_gas_capability and cu_gas_capability, as tracer_transport_check_capability
# writes them.
gate_check gate-pbl-only "[transport] MICM gas PBL transport is not supported with bl_ysu: parameterized \
convection is active but convective MICM gas transport is off; set config_micm_convective_transport = .true." \
    "${ysu[@]}"
gate_check gate-mynn "[transport] MICM gas PBL transport is not supported with bl_mynn: this PBL and \
convection scheme pair is not qualified yet for MICM gas transport (#41); use bl_ysu with cu_ntiedtke, or set \
config_convection_scheme = 'off' (convection-resolving configurations)" \
    --convection cu_ntiedtke --pbl bl_mynn --sfclayer sf_mynn
gate_check gate-kf "[transport] MICM gas CU transport is not supported with cu_kain_fritsch: no MICM gas \
adapter for this convection scheme; use cu_ntiedtke" \
    --convection cu_kain_fritsch --pbl bl_ysu --sfclayer sf_monin_obukhov_rev
gate_check gate-interval "[transport] MICM gas CU transport is not supported with cu_ntiedtke: convective \
MICM gas transport is not qualified yet at a convection interval other than the default (#41); set \
config_conv_interval = 'none'" \
    "${ysu[@]}" --dt-cu 1800

echo "== summary"
python "$checker" summary "$run_root" --cases "${cases[@]}" || status=1
exit "$status"
