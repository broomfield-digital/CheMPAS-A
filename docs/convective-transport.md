# Convective transport of MICM gases

Use this option to redistribute prognostic gases vertically with the plumes
from the selected MPAS convection scheme. PBL transport and convective
transport are separate switches, both off by default. Neither process removes
gas in precipitation.

## Enable a supported configuration

Use the [double-precision GNU build](../README.md#build-overview) with
`MUSICA=true` and `OPENMP=false`. Use one MPAS block per MPI rank.
The Makefile applies the checked export patch to the pinned MMM-physics
sources. Start with a working MPAS case, a nonempty `config_micm_file`
in `&chemistry`, and an initial state containing the gases of interest.

Merge these entries into the existing `&physics` group of
`namelist.atmosphere` for new Tiedtke and YSU. Leave the scheme selectors
at their suite defaults.

```fortran
&physics
    config_physics_suite = 'mesoscale_reference'
    config_micm_convective_transport = .true.
    config_micm_pbl_transport = .true.
    config_micm_transport_budget = .true.
    config_conv_interval = 'none'
    config_pbl_interval = 'none'
/
```

For Grell-Freitas and MYNN, change `config_physics_suite` to
`'convection_permitting'`. The suite name still selects parameterized
convection. The table gives the resolved schemes and the restrictions
when both gas processes are on.

| Physics suite | Convection | PBL and surface layer | Required settings |
| --- | --- | --- | --- |
| `mesoscale_reference` | `cu_ntiedtke`, deep, shallow and mid-level | `bl_ysu` and `sf_monin_obukhov_rev` | Suite defaults |
| `convection_permitting` | `cu_grell_freitas`, deep and shallow | `bl_mynn` and `sf_mynn` | `config_gfconv_closure_deep = 0`, `config_gfconv_closure_shallow = 8`, `config_mynn_edmf = 1`, `config_mynn_edmf_dd = 0` |

- For convection alone, set `config_micm_pbl_transport = .false.`.
  The Grell-Freitas closure restrictions still apply.
- With parameterized convection active, requesting PBL gas transport also
  requires convective gas transport and one of the pairs above.
- With `config_convection_scheme = 'off'` the CU contribution is zero.
  The [PBL-only settings](https://github.com/broomfield-digital/CheMPAS-A/blob/chempas-a-pbl-complete/docs/plans/pbl-transport.md)
  still apply. An empty prognostic gas map also gives zero transport.
- Kain-Fritsch (`cu_kain_fritsch`) and original Tiedtke (`cu_tiedtke`)
  lack gas adapters. Unsupported requests with transported gases stop at
  initialization. The log gives the resolved scheme and reason.

## Choose the interval and restart time

`config_conv_interval = 'none'` calls convection every model step.
A specified interval must be at least `config_dt`. At `config_dt = 720` s
the tested alternatives were `'00:30:00'` and `'00:36:00'`. The alarm
rings on the first model step at or after each nominal time. The model
holds the plume fluxes between calls. It rebuilds plume concentrations
from the current gases every step, even when the chemistry solve is
skipped.

Each step starts with the gases after chemistry. PBL mixing acts first,
then convection acts on the PBL result. The sum of the two changes enters
the scalar tendency once, weighted by dry density. Gas state and restart
values are dry mass mixing ratios in kg/kg. Bound water and prescribed O2
and N2 are excluded. A mechanism such as Chapman/NOx that evolves O2
independently includes it in transport.

For continuous-run agreement, restart on a common boundary of the
convection and other physics clocks. The first step after restart rebuilds
the operator. An off-boundary restart shifts the refresh schedule and
can change gas profiles. See the [measured restart differences](plans/convective-transport.md#restart).

## Check a run

1. Find `[MUSICA] transport:` in `log.atmosphere.0000.out`. Check every
   gas name and scalar index, `nMicmTransport`, the resolved schemes and
   the enabled flags. Request `scalars` in the history stream to save
   the runtime gases.
2. With `config_micm_transport_budget = .true.`, inspect `[transport] budget`
   for each enabled process, gas and step. `before` and `after` are kg
   over the process's active columns. `increment` sums the column mass
   changes. `rel` divides that sum by the starting mass, and `residual`
   is the largest relative column error. `qmin`, `qmax` and `max_dq` give
   the output range and largest absolute layer change in kg/kg.
   `max_nsub` is the largest substep count across active columns. Local
   diffusion takes one step. Subcycling comes from the plume calculation.
   `refresh` and `dt` give the operator time and applied step in seconds.
3. Check the CU census for plume activity and `max_dq` for redistribution.
   Grell-Freitas counts a column with both plumes in both populations.
   Its gas budget counts that column once. Inactive columns contribute
   zero change. For a whole-domain balance add the CU increment to the
   post-PBL mass when the PBL covers the full domain.
4. Inspect all rank error logs, verify that the model finished and check
   the saved fields. The budget switch adds MPI reductions and logging.
   It can be turned off after diagnosis.

For the one-hour LNOx qualification with five 720 s steps and three gases,
run the following from the repository root with `log` set to the rank-zero
log path. Use six gases for the Chapman/NOx case.

```bash
for process in PBL CU; do
    python testing/chemistry_transport/check_transport_budget.py "$log" \
        --process "$process" --expect-steps 5 --expect-gases 3 --dt 720
done
```

## Scope of the tests

The [one-hour tests](plans/convective-transport.md#c6-record) use
720 s steps for both suites. For the [24-hour tests](plans/convective-transport.md#c8-record)
on this global case, use **720 s for new Tiedtke + YSU and 360 s for
Grell-Freitas + MYNN**. At 720 s the longer Grell-Freitas LNOx pilot
gained 1.56 kg of NO when the resolved advection code reset negative
values to zero. PBL and CU budgets still closed. The [day-run
budgets](plans/convective-transport-c8-budgets.csv) and [vertical
profiles](plans/convective-transport.md#vertical-redistribution) cover the tested timesteps.
Recheck conservation on other grids, dates and timesteps.

To reproduce the tested solver settings, copy `lnox_o3.yaml` or
`chapman_nox.yaml` and set
`__absolute tolerance` for NO alone to `1e-18` mol/m³. The original
settings produced measurable nitrogen drift as nighttime NO approached
zero. The [dark-box experiment](plans/convective-transport.md#why-the-no-tolerance-matters)
quantifies this solver effect. For a new mechanism, check the reaction invariants
separately from the PBL and CU budgets. A closed transport budget alone
cannot detect a change in gas mass inside chemistry.

For new Tiedtke the [C7 review](plans/convective-transport.md#c7-record)
retains plume-specific dry fractions, the source-layer fraction where
plume water was unset, and detrainment only where plume flux touches a
layer. Each plume has its own upwind compensating motion. Opposing
plumes therefore mix across the interface even when their mass fluxes
cancel. This choice matters particularly for sharp tracer gradients.

Qualification covers numerical behavior on the 120 km global case with
GCC/gfortran and MPI. Physical validation against observations, Clang/Flang,
threaded execution, scavenging, deposition and aerosol transport are
outside this record.
