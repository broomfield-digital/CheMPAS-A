# Shared helpers for the convective gas transport cases on the 120-km global case (#41), the
# counterparts of pbl_cases.sh. Source after setting:
#   case_root  the case staged by prepare_global_120km.sh (partition file, gas inits, inert.yaml)
#   run_root   directory for the cases; each case is run_root/CASE and must not exist
#   model      atmosphere_model for cases that do not set model= (may be empty if every case does)
# By default cases run on eight ranks from 2024-10-15_00:00:00 with config_dt = 720, the inert
# mechanism (titration A = 0, j = 0, TUV-x off), lightning off and radiation every 30 minutes.
# History (history.nc) every hour: xtime, scalars, rainc, rainnc, theta and rho. The MICM gases
# (qNO, qNO2, qO3) are added to scalars at run time, so a stream cannot name them; scalars also
# holds qv and the hydrometeors. A restart file at the end of the run. The physics tables are
# linked from the model's directory.

stage() {
    # stage CASE KEY=VALUE...  keys:
    #   suite          config_physics_suite (default mesoscale_reference)
    #   pbl_transport  config_micm_pbl_transport            } written only when given
    #   cu_transport   config_micm_convective_transport     }
    #   budget         config_micm_transport_budget         }
    #   convection     config_convection_scheme             }
    #   conv_interval  config_conv_interval                 }
    #   pbl            config_pbl_scheme                    }
    #   sfclayer       config_sfclayer_scheme               }
    #   closure_deep, closure_shallow  config_gfconv_closure_deep / _shallow (integer)
    #   mynn_edmf, mynn_edmf_dd       config_mynn_edmf / config_mynn_edmf_dd (integer)
    #   init           initial state (default gas_init.nc); a relative path is taken in case_root
    #   duration       config_run_duration and the restart interval (default 06:00:00)
    #   dt             config_dt in whole seconds (default 720)
    #   chemistry      inert (default), lnox or chapman (inputs from run_cu_qualification.sh)
    #   chemistry_interval  config_chemistry_interval in seconds (default 0)
    #   restart_interval    defaults to duration, or none to skip restart output
    #   restart_from   restart file whose timestamp sets config_start_time
    #   ranks          MPI tasks (1, 2, 4 or 8), partition defaults to the case's file for that size
    #   partition      alternate partition file for the requested ranks
    #   history        standard (default), cadence (also cell IDs), native (tendencies every step)
    #                  reactive (scalars and dry mass every step) or day (same fields every 6 h)
    #   model          atmosphere_model (default $model)
    # The case directory is made only after the options are checked.
    if (( $# < 1 )) || [[ -z $1 ]]; then
        echo "Usage: stage CASE [KEY=VALUE...]" >&2
        return 2
    fi
    python - "$run_root/$1" "$case_root" "${model:-}" "${@:2}" <<'PY'
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

run, case_root, default_model = Path(sys.argv[1]), Path(sys.argv[2]).resolve(), sys.argv[3]
if os.path.lexists(run):
    print(f'Use a new case; existing runs are preserved: {run}', file=sys.stderr)
    sys.exit(2)
options = {}
for arg in sys.argv[4:]:
    key, sep, value = arg.partition('=')
    if not sep or key in options:
        sys.exit(f'stage: expected KEY=VALUE, each key once: {arg}')
    options[key] = value
keys = {'suite', 'pbl_transport', 'cu_transport', 'budget', 'convection', 'conv_interval', 'pbl',
        'sfclayer', 'init', 'duration', 'model', 'chemistry_interval', 'restart_interval', 'restart_from',
        'ranks', 'partition', 'history', 'chemistry', 'dt'}
integers = {'closure_deep': 'config_gfconv_closure_deep', 'closure_shallow': 'config_gfconv_closure_shallow',
            'mynn_edmf': 'config_mynn_edmf', 'mynn_edmf_dd': 'config_mynn_edmf_dd'}
keys.update(integers)
unknown = sorted(set(options) - keys)
if unknown:
    sys.exit(f'stage: unknown keys {unknown}; known keys are {sorted(keys)}')
for key in ('pbl_transport', 'cu_transport', 'budget'):
    if key in options and not re.fullmatch(r'\.?(true|false)\.?', options[key], flags=re.I):
        sys.exit(f'stage: {key} must be a logical, not {options[key]!r}')
duration = options.get('duration', '06:00:00')
restart_interval = options.get('restart_interval', duration)
for key, value in [('duration', duration), ('restart_interval', restart_interval)]:
    if key == 'restart_interval' and value == 'none':
        continue
    if not re.fullmatch(r'(\d+_)?\d\d:\d\d:\d\d', value):
        sys.exit(f'stage: {key} must be [D_]HH:MM:SS, not {value!r}')
restart = None
start = '2024-10-15_00:00:00'
if 'restart_from' in options:
    restart = Path(options['restart_from']).resolve()
    stamp = re.fullmatch(r'restart\.(\d{4}-\d\d-\d\d_\d\d\.\d\d\.\d\d)\.nc', restart.name)
    if not stamp or not restart.is_file():
        sys.exit(f'stage: invalid restart file: {restart}')
    start = stamp[1].replace('.', ':')
chemistry = int(options.get('chemistry_interval', '0'))
if chemistry < 0:
    sys.exit('stage: chemistry_interval must be nonnegative')
history = options.get('history', 'standard')
if history not in ('standard', 'cadence', 'native', 'reactive', 'day'):
    sys.exit(f'stage: unknown history selection: {history}')
dt = int(options.get('dt', '720'))
if dt <= 0:
    sys.exit('stage: dt must be positive')
output_interval = '1:00:00'
if history in ('native', 'reactive'):
    output_interval = f'{dt // 3600:02d}:{dt // 60 % 60:02d}:{dt % 60:02d}'
if history == 'day':
    output_interval = '06:00:00'
mechanisms = {'inert': 'inert.yaml', 'lnox': 'lnox_o3.yaml', 'chapman': 'chapman_nox.yaml'}
kind = options.get('chemistry', 'inert')
if kind not in mechanisms:
    sys.exit(f'stage: unknown chemistry: {kind}')
chapman = kind == 'chapman'

model = options.get('model', default_model)
if not model:
    sys.exit('stage: no model: set model= or $model')
model_dir = Path(os.path.abspath(model)).parent
model = Path(model).resolve()
if not (model.is_file() and os.access(model, os.X_OK)):
    sys.exit(f'stage: not an executable: {model}')
init = Path(options.get('init', 'chapman.nc' if chapman else 'gas_init.nc'))
init = (init if init.is_absolute() else case_root / init).resolve()
if not init.is_file():
    sys.exit(f'stage: no initial state: {init}')
tables = sorted(p for p in model_dir.iterdir() if p.name.endswith('.TBL') or 'DATA' in p.name)
if not any(p.name == 'RRTMG_LW_DATA.DBL' for p in tables):
    sys.exit(f'stage: no physics tables beside the model in {model_dir}')
if options.get('suite') == 'convection_permitting':
    # Thompson reads these unformatted tables at initialization. Generate them once, serially,
    # with the utility from this build if the model directory does not already supply them.
    thompson = [f'MP_THOMPSON_{key}_DATA.DBL' for key in ('QRacrQG', 'QRacrQS', 'freezeH2O', 'QIautQS')]
    if not any((model_dir / name).exists() for name in thompson):
        directory = run.parent / 'thompson'
        if not directory.exists():
            run.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=run.parent) as tmp:
                output = Path(tmp) / 'tables'
                output.mkdir()
                subprocess.run([model_dir / 'build_tables'], cwd=output, check=True)
                output.rename(directory)
        tables.extend(directory / name for name in thompson)
    ready = {p.name for p in tables if p.name in thompson and p.is_file() and p.stat().st_size}
    if ready != set(thompson):
        sys.exit(f'stage: incomplete Thompson tables, missing or empty: {sorted(set(thompson) - ready)}')
ranks = int(options.get('ranks', '8'))
if ranks not in (1, 2, 4, 8):
    sys.exit('stage: ranks must be 1, 2, 4 or 8')
part_name = f'x1.40962.graph.info.part.{ranks}'
partition = Path(options.get('partition', case_root / part_name)).resolve()
if ranks > 1 and not partition.is_file():
    sys.exit(f'stage: no partition file: {partition}')
try:
    mechanism = (case_root / mechanisms[kind]).read_bytes()
except OSError as exc:
    sys.exit(f'stage: cannot read the mechanism: {exc}')
if chapman:
    for name in ('tuvx_chapman_nox.json', 'tuvx_upper_atm.csv', 'data'):
        if not (case_root / name).exists():
            sys.exit(f'stage: missing Chapman photolysis input: {name}')

photolysis = [
    ('config_tuvx_config_file', "'tuvx_chapman_nox.json'" if chapman else "''"),
    ('config_tuvx_top_extension', 'true' if chapman else 'false'),
    ('config_tuvx_upper_column_mode', "'legacy_static'" if chapman else "'none'"),
    ('config_tuvx_extension_file', "'tuvx_upper_atm.csv'" if chapman else "''"),
    ('config_j_no2_max', '0.01' if kind == 'lnox' else '0.0'),
]
if kind != 'inert':
    photolysis.append(('config_chemistry_use_grid_coords', 'true'))
if chapman:
    photolysis.append(('config_tuvx_update_interval', '3600.0'))

physics = [
    ('config_sst_update', 'false'),
    ('config_sstdiurn_update', 'false'),
    ('config_deepsoiltemp_update', 'false'),
    ('config_radtlw_interval', "'00:30:00'"),
    ('config_radtsw_interval', "'00:30:00'"),
    ('config_bucket_update', "'none'"),
    ('config_physics_suite', f"'{options.get('suite', 'mesoscale_reference')}'"),
]
optional = [('convection', 'config_convection_scheme', True), ('conv_interval', 'config_conv_interval', True),
            ('pbl', 'config_pbl_scheme', True), ('sfclayer', 'config_sfclayer_scheme', True),
            ('pbl_transport', 'config_micm_pbl_transport', False),
            ('cu_transport', 'config_micm_convective_transport', False),
            ('budget', 'config_micm_transport_budget', False)]
for key, name, quoted in optional:
    if key in options:
        physics.append((name, f"'{options[key]}'" if quoted else options[key]))
for key, name in integers.items():
    if key in options:
        physics.append((name, str(int(options[key]))))

groups = [
    ('nhyd_model', [
        ('config_time_integration_order', '2'),
        ('config_dt', f'{dt}.0'),
        ('config_start_time', f"'{start}'"),
        ('config_run_duration', f"'{duration}'"),
        ('config_split_dynamics_transport', 'true'),
        ('config_number_of_sub_steps', '4'),
        ('config_dynamics_split_steps', '3'),
        ('config_horiz_mixing', "'2d_smagorinsky'"),
        ('config_visc4_2dsmag', '0.05'),
        ('config_scalar_advection', 'true'),
        ('config_monotonic', 'true'),
        ('config_coef_3rd_order', '0.25'),
        ('config_smdiv', '0.1'),
    ]),
    ('damping', [
        ('config_zd', '22000.0'),
        ('config_xnutr', '0.2'),
    ]),
    ('limited_area', [('config_apply_lbcs', 'false')]),
    # With MPICH/PIO on macOS, multiple writers can stall at the first history record.
    # Use the same single writer for the base and test models, keeping eight compute ranks.
    ('io', [('config_pio_num_iotasks', '1' if sys.platform == 'darwin' else '0'), ('config_pio_stride', '1')]),
    ('decomposition', [('config_block_decomp_file_prefix', "'x1.40962.graph.info.part.'")]),
    ('restart', [('config_do_restart', 'true' if restart else 'false')]),
    ('printout', [
        ('config_print_global_minmax_vel', 'true'),
        ('config_print_global_minmax_sca', 'true'),
    ]),
    ('IAU', [('config_IAU_option', "'off'")]),
    ('chemistry', [
        ('config_micm_file', f"'{mechanisms[kind]}'"),
        ('config_chemistry_interval', f'{chemistry}.0'),
        ('config_chem_substeps', '1'),
    ]),
    ('photolysis', photolysis),
    ('lnox', [('config_lnox_source_rate', '0.0')]),
    ('physics', physics),
    ('soundings', [('config_sounding_interval', "'none'")]),
]
run.parent.mkdir(parents=True, exist_ok=True)
run.mkdir()
(run / 'namelist.atmosphere').write_text(''.join(
    f'&{group}\n' + ''.join(f'    {name} = {value}\n' for name, value in entries) + '/\n'
    for group, entries in groups))

(run / 'streams.atmosphere').write_text(f'''<streams>
<immutable_stream name="input"
                  type="input"
                  filename_template="init.nc"
                  input_interval="initial_only" />

<immutable_stream name="restart"
                  type="input;output"
                  filename_template="restart.$Y-$M-$D_$h.$m.$s.nc"
                  input_interval="initial_only"
                  output_interval="{restart_interval}" />

<stream name="output"
        type="output"
        filename_template="history.nc"
        filename_interval="none"
        output_interval="{output_interval}" >

	<file name="stream_list.atmosphere.output"/>
</stream>

<stream name="diagnostics"
        type="output"
        filename_template="diag.$Y-$M-$D_$h.$m.$s.nc"
        output_interval="none" >
</stream>

<stream name="surface"
        type="input"
        filename_template="x1.40962.sfc_update.nc"
        filename_interval="none"
        input_interval="none" >
</stream>

<immutable_stream name="iau"
                  type="input"
                  filename_template="x1.40962.AmB.$Y-$M-$D_$h.$m.$s.nc"
                  filename_interval="none"
                  packages="iau"
                  input_interval="initial_only" />

<immutable_stream name="lbc_in"
                  type="input"
                  filename_template="lbc.$Y-$M-$D_$h.$m.$s.nc"
                  filename_interval="input_interval"
                  packages="limited_area"
                  input_interval="none" />

</streams>
''')
fields = ['xtime', 'scalars', 'rainc', 'rainnc', 'theta', 'rho']
if history in ('cadence', 'reactive', 'day'):
    fields.append('indexToCellID')
    if history in ('reactive', 'day'):
        fields += ['areaCell', 'zgrid', 'zz', 'rho_zz']
elif history == 'native':
    fields = ['xtime', 'rthcuten', 'rqvcuten', 'rainc', 'indexToCellID']
(run / 'stream_list.atmosphere.output').write_text('\n'.join(fields) + '\n')

(run / mechanisms[kind]).write_bytes(mechanism)
if chapman:
    for name in ('tuvx_chapman_nox.json', 'tuvx_upper_atm.csv', 'data'):
        os.symlink((case_root / name).resolve(), run / name)
os.symlink(model, run / 'atmosphere_model')
os.symlink(init, run / 'init.nc')
if restart:
    os.symlink(restart, run / restart.name)
if ranks > 1:
    os.symlink(partition, run / part_name)
(run / 'ranks.txt').write_text(f'{ranks}\n')
for path in tables:
    os.symlink(path.resolve(), run / path.name)
(run / 'stage.txt').write_text(''.join(f'{arg}\n' for arg in sys.argv[4:]) +
                               f'model {model}\ninit {init}\ntables {model_dir}\n')
PY
}

run_model() {
    # run_model CASE: runs run_root/CASE on the staged ranks and returns the model's exit status;
    # run-time.txt records the wall-clock time. The caller's shell options are left as they are.
    local case_dir=$run_root/$1 rc=0 timing=-v ranks
    read -r ranks < "$case_dir/ranks.txt" || return 2
    if [[ $OSTYPE == darwin* ]]; then timing=-p; fi
    (cd "$case_dir" && /usr/bin/time "$timing" -o run-time.txt mpiexec -n "$ranks" ./atmosphere_model > run.out 2>&1) || rc=$?
    return $rc
}
