#!/usr/bin/env bash
# Stage the 120-km global case for convective gas transport (#41): the
# x1.40962 mesh initialized from GFS for 2024-10-15 00 UTC, with three inert
# MICM gases. The cases themselves are staged and run with cu_cases.sh.
#
# Usage: prepare_global_120km.sh CASE_ROOT INIT_MODEL
#
# 1. Copies x1.40962.static.nc, x1.40962.graph.info.part.8 and the ungribbed
#    GFS:2024-10-15_00 from ~/Data/MPAS-GOCART2G/inputs into CASE_ROOT.
# 2. Runs INIT_MODEL (init_atmosphere_model, double precision) on eight ranks
#    in CASE_ROOT: config_init_case = 7, 55 levels, config_ztop = 30000 and
#    the other vertical-grid settings of
#    ~/Data/MPAS-GOCART2G/runs/full_120km/namelist.init_atmosphere, with the
#    vertical grid and the GFS interpolation in this one run and no chemistry
#    preprocessing. Writes x1.40962.init.nc and checks that it loads.
# 3. Writes the gas inits with make_global_gas_init.py: gas_init.nc, and
#    gas_init_zero_NO2.nc with qNO2 = 0; and inert.yaml, the LNOx-O3
#    mechanism (micm_configs/lnox_o3.yaml) with the titration's A = 0.
# CASE_ROOT/provenance/ records the SHA-256 of every input and output, the
# init model's, the source records of the inputs that the MPAS-GOCART2G tree
# holds (it records no download URL), and the revision of this checkout.
#
# Source the toolchain's environment.sh first. CASE_ROOT must not exist.
set -euo pipefail
if (( $# != 2 )); then
    echo "Usage: $0 CASE_ROOT INIT_MODEL" >&2
    exit 2
fi
case_root=$1
init_model=$(realpath "$2")
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
gocart=$HOME/Data/MPAS-GOCART2G
inputs=$gocart/inputs
if [[ ! -x "$init_model" ]]; then
    echo "The init model is not an executable file: $init_model" >&2
    exit 2
fi
if [[ -z ${NETCDF:-} ]]; then
    echo "NETCDF is not set: source the toolchain's environment.sh first" >&2
    exit 2
fi
if [[ -e "$case_root" ]]; then
    echo "Use a new case root; existing cases are preserved: $case_root" >&2
    exit 2
fi
mkdir -p "$case_root/provenance"
case_root=$(cd "$case_root" && pwd)
prov=$case_root/provenance
git -C "$repo" rev-parse HEAD > "$prov/chempas_revision"
git -C "$repo" status --short > "$prov/source-status"

echo "== stage the inputs"
static=$inputs/mesh/x1.40962/x1.40962.static.nc
partition=$inputs/mesh/x1.40962/x1.40962.graph.info.part.8
gfs=$inputs/gfs/2024101500/ungrib/GFS:2024-10-15_00
cp --preserve=timestamps "$static" "$partition" "$gfs" "$case_root/"
(cd "$case_root" && sha256sum x1.40962.static.nc x1.40962.graph.info.part.8 GFS:2024-10-15_00) \
    > "$prov/inputs-sha256.txt"
sha256sum "$static" "$partition" "$gfs" > "$prov/inputs-origin-sha256.txt"
cmp <(cut -d' ' -f1 "$prov/inputs-sha256.txt") <(cut -d' ' -f1 "$prov/inputs-origin-sha256.txt")
sha256sum "$init_model" > "$prov/init-model-sha256.txt"

# What the MPAS-GOCART2G tree records about where the inputs came from.
mkdir "$prov/sources"
cp "$gocart/logs/download_inputs.log" "$prov/sources/"
for name in namelist.wps Vtable ungrib.stdout; do
    cp "$inputs/gfs/2024101500/ungrib/$name" "$prov/sources/ungrib.$name"
done
cp "$gocart/runs/full_120km/namelist.init_atmosphere" "$prov/sources/full_120km.namelist.init_atmosphere"
sha256sum "$inputs/gfs/2024101500/gfs.t00z.pgrb2.0p25.f000" "$inputs/mesh/x1.40962/x1.40962.tar.gz" \
    "$inputs/mesh/x1.40962/x1.40962_static.tar.gz" > "$prov/sources/upstream-files-sha256.txt"
cat > "$prov/sources/README" <<EOF
Source records for the inputs of this case, copied from $gocart.

That tree records no download URL and no checksum for these inputs: it holds
no README, manifest or download script for them. What it does record:

- download_inputs.log (from logs/): one line per download, "gfs ok" for the
  GFS analysis, without a URL.
- ungrib.namelist.wps, ungrib.Vtable, ungrib.stdout (from
  inputs/gfs/2024101500/ungrib/): GFS:2024-10-15_00 is ungrib's output for
  gfs.t00z.pgrb2.0p25.f000 (GRIBFILE.AAA) at 2024-10-15_00:00:00. The
  Vtable's comment names the NCEP NOMADS directory pattern for GFS files in
  general; it is not a record of where this file was downloaded.
- upstream-files-sha256.txt: the SHA-256 of that GRIB file and of the mesh
  archives x1.40962.tar.gz and x1.40962_static.tar.gz that sit beside the
  mesh files, whose origin is not recorded either.
- full_120km.namelist.init_atmosphere: the earlier run's namelist, from which
  this case takes its vertical-grid settings.
EOF

echo "== init_atmosphere_model (config_init_case = 7)"
cat > "$case_root/namelist.init_atmosphere" <<'EOF'
&nhyd_model
    config_init_case = 7
    config_start_time = '2024-10-15_00:00:00'
    config_stop_time = '2024-10-15_00:00:00'
    config_theta_adv_order = 3
    config_coef_3rd_order = 0.25
    config_interface_projection = 'linear_interpolation'
/
&dimensions
    config_nvertlevels = 55
    config_nsoillevels = 4
    config_nfglevels = 38
    config_nfgsoillevels = 4
/
&data_sources
    config_met_prefix = 'GFS'
    config_sfc_prefix = 'GFS'
    config_fg_interval = 86400
    config_use_spechumd = false
/
&vertical_grid
    config_ztop = 30000.0
    config_hybrid_coordinate = true
    config_hybrid_top_z = 30000.0
    config_nsmterrain = 1
    config_smooth_surfaces = true
    config_dzmin = 0.3
    config_nsm = 30
    config_tc_vertical_grid = true
    config_blend_bdy_terrain = false
/
&interpolation_control
    config_extrap_airtemp = 'linear'
/
&preproc_stages
    config_static_interp = false
    config_native_gwd_static = false
    config_native_gwd_gsl_static = false
    config_vertical_grid = true
    config_met_interp = true
    config_input_sst = false
    config_frac_seaice = true
/
&physics
    config_tsk_seaice_threshold = 100.0
/
&io
    config_pio_num_iotasks = 0
    config_pio_stride = 1
/
&decomposition
    config_block_decomp_file_prefix = 'x1.40962.graph.info.part.'
/
EOF
cat > "$case_root/streams.init_atmosphere" <<'EOF'
<streams>
<immutable_stream name="input"
                  type="input"
                  filename_template="x1.40962.static.nc"
                  input_interval="initial_only" />

<immutable_stream name="output"
                  type="output"
                  filename_template="x1.40962.init.nc"
                  packages="initial_conds"
                  output_interval="initial_only" />

<immutable_stream name="ugwp_oro_data"
                  type="output"
                  filename_template="x1.40962.ugwp_oro_data.nc"
                  packages="gwd_gsl_stage_out"
                  output_interval="initial_only" />

<immutable_stream name="surface"
                  type="output"
                  filename_template="x1.40962.sfc_update.nc"
                  filename_interval="none"
                  packages="sfc_update"
                  output_interval="86400" />

<immutable_stream name="lbc"
                  type="output"
                  filename_template="lbc.$Y-$M-$D_$h.$m.$s.nc"
                  filename_interval="output_interval"
                  packages="lbcs"
                  output_interval="3:00:00" />

</streams>
EOF
ln -s "$init_model" "$case_root/init_atmosphere_model"
set +e
(cd "$case_root" && mpiexec -n 8 ./init_atmosphere_model > init.out 2>&1)
init_status=$?
set -e
log=$case_root/log.init_atmosphere.0000.out
if (( init_status != 0 )); then
    echo "FAIL init_atmosphere_model exited with status $init_status; see $case_root" >&2
    exit 1
fi
shopt -s nullglob
errs=("$case_root"/log.init_atmosphere.*.err)
shopt -u nullglob
if (( ${#errs[@]} > 0 )); then
    echo "FAIL init_atmosphere_model wrote error logs: ${errs[*]}" >&2
    exit 1
fi
# Every record is in the namelist (&physics holds its default), so this message means a record
# was not read and its defaults were used instead.
if grep -q "Encountered an issue while attempting to read namelist record" "$log"; then
    echo "FAIL init_atmosphere_model did not read every namelist record; see $log" >&2
    exit 1
fi
grep -Eq "Critical error messages = +0$" "$log" || { echo "FAIL $log reports critical errors" >&2; exit 1; }

echo "== the init file loads"
python - "$case_root/x1.40962.init.nc" <<'PY' | tee "$prov/init-check.txt"
import sys

import numpy as np
from netCDF4 import Dataset, chartostring

with Dataset(sys.argv[1]) as ds:
    assert len(ds.dimensions["nCells"]) == 40962, len(ds.dimensions["nCells"])
    assert len(ds.dimensions["nVertLevels"]) == 55, len(ds.dimensions["nVertLevels"])
    assert len(ds.dimensions["Time"]) == 1, len(ds.dimensions["Time"])
    xtime = str(chartostring(ds["xtime"][0])).strip()
    assert xtime == "2024-10-15_00:00:00", xtime
    assert ds["qv"].dtype == np.float64 and ds["theta"].dtype == np.float64, "not double precision"
    zgrid = np.asarray(ds["zgrid"][:])
    assert np.allclose(zgrid[:, -1], 30000.0, rtol=0.0, atol=1e-6), (zgrid[:, -1].min(), zgrid[:, -1].max())
    assert np.all(np.diff(zgrid, axis=1) > 0.0), "zgrid is not monotonic"
    checked = 0
    for name, var in ds.variables.items():
        if var.dtype.kind == "f":
            assert np.all(np.isfinite(np.asarray(var[:]))), f"{name} has nonfinite values"
            checked += 1
    for name in ("theta", "rho"):
        assert np.all(np.asarray(ds[name][:]) > 0.0), f"{name} is not positive"
    print(f"{sys.argv[1]}: xtime {xtime}, 40962 cells x 55 levels, double precision, "
          f"model top {zgrid[:, -1].max():.1f} m, {checked} floating-point fields finite")
    # init_atmosphere_model interpolates GFS horizontally with sixteen points, which can overshoot
    # below zero where moisture changes sharply; the model is given qv as interpolated.
    qv = np.asarray(ds["qv"][0])
    negative = qv < 0.0
    print(f"qv < 0 in {negative.sum()} of {qv.size} values, {negative.any(axis=1).sum()} cells, "
          f"levels {sorted({int(k) + 1 for k in np.nonzero(negative)[1]})}, minimum {qv.min():.6e}")
PY

echo "== gas inits and the inert mechanism"
python "$here/make_global_gas_init.py" "$case_root/x1.40962.init.nc" "$case_root/gas_init.nc"
python "$here/make_global_gas_init.py" "$case_root/x1.40962.init.nc" "$case_root/gas_init_zero_NO2.nc" --zero NO2
# MICM needs at least one rate parameter, so the reactions stay but do nothing:
# the Arrhenius titration gets A = 0, and photolysis has j = 0 (TUV-x off and
# config_j_no2_max = 0 in the cases' namelist).
python - "$repo/micm_configs/lnox_o3.yaml" "$case_root/inert.yaml" <<'PY'
import re
import sys
from pathlib import Path
text = Path(sys.argv[1]).read_text()
text, count = re.subn(r'^(\s*A:\s*)\S+', r'\g<1>0.0', text, flags=re.M)
assert count == 1, 'expected one Arrhenius A'
assert 'type: PHOTOLYSIS' in text
Path(sys.argv[2]).write_text(text)
PY

(cd "$case_root" && sha256sum namelist.init_atmosphere streams.init_atmosphere x1.40962.init.nc \
    gas_init.nc gas_init_zero_NO2.nc inert.yaml) > "$prov/outputs-sha256.txt"
echo "staged $case_root"
