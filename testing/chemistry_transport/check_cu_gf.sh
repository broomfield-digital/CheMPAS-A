#!/usr/bin/env bash
# Qualify Grell-Freitas and MYNN EDMF on the eight-rank 120-km case (#41).
# Usage: check_cu_gf.sh CASE_ROOT RUN_ROOT MODEL [BASE_RUN|--gates-only]
# --gates-only runs just the initialization rejections on the current build.
# As for check_cu_ntiedtke.sh, supply a new run root and, for the disabled-path
# comparison, an off run of the pre-change model with suite=convection_permitting.
set -euo pipefail
source "$(dirname "$0")/cu_qualification.sh"

echo "== stage"
suite=suite=convection_permitting
cu=("$suite" cu_transport=.true. budget=.true.)
coupled=("${cu[@]}" pbl_transport=.true.)
step=duration=00:12:00
cases=()
if (( ! gates_only )); then
    stage off "$suite"
    stage cu "${cu[@]}"
    stage cu-zero "${cu[@]}" init=gas_init_zero_NO2.nc duration=01:00:00
    stage cu-mynn "${coupled[@]}"
    cases=(off cu cu-zero cu-mynn)
fi
stage gate-pbl-only "$suite" pbl_transport=.true. cu_transport=.false. "$step"
stage gate-ysu "${coupled[@]}" pbl=bl_ysu sfclayer=sf_monin_obukhov_rev "$step"
stage gate-deep "${cu[@]}" closure_deep=1 "$step"
stage gate-shallow "${cu[@]}" closure_shallow=0 "$step"
stage gate-edmf "${coupled[@]}" mynn_edmf=0 "$step"
stage gate-dd "${coupled[@]}" mynn_edmf_dd=1 "$step"
stage gate-interval "${cu[@]}" conv_interval=00:10:00 "$step"
cases+=(gate-pbl-only gate-ysu gate-deep gate-shallow gate-edmf gate-dd gate-interval)
sha256sum "$run_root"/gate-pbl-only/MP_THOMPSON_*_DATA.DBL > "$prov/thompson-sha256.txt"

run_cases
mynn=(--convection cu_grell_freitas --pbl bl_mynn --sfclayer sf_mynn)
if (( ! gates_only )); then
    check_cases cu-mynn "${mynn[@]}"
    check cu-mynn cu pair "$run_root/cu-mynn" "$run_root/cu" --label cu --equal-gas qNO2 --differ-gas qNO --differ-gas qO3
fi

echo "== gate cases"
pbl_error="[transport] MICM gas PBL transport is not supported with bl_mynn:"
cu_error="[transport] MICM gas CU transport is not supported with cu_grell_freitas:"
gate_check gate-pbl-only "$pbl_error parameterized convection is active but convective MICM gas transport is off; \
set config_micm_convective_transport = .true." "${mynn[@]}"
gate_check gate-ysu "[transport] MICM gas PBL transport is not supported with bl_ysu: this PBL and convection scheme \
pair is not qualified yet for MICM gas transport (#41); use bl_ysu with cu_ntiedtke, bl_mynn with cu_grell_freitas \
or config_convection_scheme = 'off'" --convection cu_grell_freitas --pbl bl_ysu --sfclayer sf_monin_obukhov_rev
for gate in gate-deep gate-shallow; do
    gate_check "$gate" "$cu_error Grell-Freitas gas transport requires config_gfconv_closure_deep = 0 \
and config_gfconv_closure_shallow = 8" "${mynn[@]}"
done
for gate in gate-edmf gate-dd; do
    gate_check "$gate" "$pbl_error MYNN with Grell-Freitas gas transport requires config_mynn_edmf = 1 \
and config_mynn_edmf_dd = 0" "${mynn[@]}"
done
gate_check gate-interval "$cu_error config_conv_interval must be \
'none' or at least one model step for convective MICM gas transport" "${mynn[@]}" --dt-cu 600

summarize
