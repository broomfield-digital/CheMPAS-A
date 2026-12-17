#!/usr/bin/env bash
# Qualify convective MICM gas transport with new Tiedtke on the 120-km global case (#41): the
# x1.40962 mesh from GFS for 2024-10-15 00 UTC, mesoscale_reference (YSU, new Tiedtke), eight
# ranks, config_dt = 720, three inert gases with vertical structure (cu_cases.sh).
#
# Usage: check_cu_ntiedtke.sh CASE_ROOT RUN_ROOT MODEL [BASE_RUN|--gates-only]
# --gates-only runs just the initialization rejections on the current build.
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
#   gate-original  cu_tiedtke, convective on: stops, no adapter
#   gate-interval  config_conv_interval shorter than config_dt: stops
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
source "$(dirname "$0")/cu_qualification.sh"

echo "== stage"
cases=()
if (( ! gates_only )); then
    stage off
    stage cu cu_transport=.true. budget=.true.
    stage cu-zero cu_transport=.true. budget=.true. init=gas_init_zero_NO2.nc duration=01:00:00
    stage cu-ysu pbl_transport=.true. cu_transport=.true. budget=.true.
    cases=(off cu cu-zero cu-ysu)
fi
stage gate-pbl-only pbl_transport=.true. cu_transport=.false. budget=.true. duration=00:12:00
stage gate-mynn pbl=bl_mynn sfclayer=sf_mynn pbl_transport=.true. cu_transport=.true. budget=.true. \
    duration=00:12:00
stage gate-kf convection=cu_kain_fritsch cu_transport=.true. budget=.true. duration=00:12:00
stage gate-original convection=cu_tiedtke cu_transport=.true. budget=.true. duration=00:12:00
stage gate-interval conv_interval=00:10:00 cu_transport=.true. budget=.true. duration=00:12:00
cases+=(gate-pbl-only gate-mynn gate-kf gate-original gate-interval)

run_cases
ysu=(--convection cu_ntiedtke --pbl bl_ysu --sfclayer sf_monin_obukhov_rev)

if (( ! gates_only )); then check_cases cu-ysu "${ysu[@]}"; fi

echo "== gate cases"
# The messages of pbl_gas_capability and cu_gas_capability, as tracer_transport_check_capability
# writes them.
gate_check gate-pbl-only "[transport] MICM gas PBL transport is not supported with bl_ysu: parameterized \
convection is active but convective MICM gas transport is off; set config_micm_convective_transport = .true." \
    "${ysu[@]}"
gate_check gate-mynn "[transport] MICM gas PBL transport is not supported with bl_mynn: this PBL and \
convection scheme pair is not qualified yet for MICM gas transport (#41); use bl_ysu with cu_ntiedtke, \
bl_mynn with cu_grell_freitas or config_convection_scheme = 'off'" \
    --convection cu_ntiedtke --pbl bl_mynn --sfclayer sf_mynn
gate_check gate-kf "[transport] MICM gas CU transport is not supported with cu_kain_fritsch: no MICM gas \
adapter for this convection scheme; use cu_ntiedtke or cu_grell_freitas" \
    --convection cu_kain_fritsch --pbl bl_ysu --sfclayer sf_monin_obukhov_rev
gate_check gate-original "[transport] MICM gas CU transport is not supported with cu_tiedtke: no MICM gas \
adapter for this convection scheme; use cu_ntiedtke or cu_grell_freitas" \
    --convection cu_tiedtke --pbl bl_ysu --sfclayer sf_monin_obukhov_rev
gate_check gate-interval "[transport] MICM gas CU transport is not supported with cu_ntiedtke: config_conv_interval must be \
'none' or at least one model step for convective MICM gas transport" "${ysu[@]}" --dt-cu 600

summarize
