# Implementation plan: convective transport of MICM tracers

Status: in progress. C2, the harness, the column kernel and the held operator,
landed on 2026-12-15 with no scheme connected (convective gas transport stays
disabled); see [Work and tracking](#work-and-tracking). The
[C3 plan](#c3-plan-new-tiedtke) was written the same day and is not started. The plan was
refreshed on 2026-12-15, after `chempas-a` gained the PBL gas transport (#40,
PR #43) and was merged into this branch. The [refresh](#refresh-2026-12-15)
records what changed since the original audit of 2026-10-18. The user
confirmed all nine of its [decisions](#decisions-in-this-refresh) on
2026-12-15: the scheme order, the scope, the MYNN-EDMF pairing with
Grell-Freitas, the PBL pairing rule, the harness copy, the global test case,
the gas downdraft's starting air, how the export patch is carried and the
MMM-physics pin.
These are development plans, not supported capabilities.

- Tracking issue: [CheMPAS-A #41](https://github.com/NCAR/CheMPAS-A/issues/41).
- Branch: `chempas-a-convect`, from `chempas-a` at `89008ed5`. On 2026-12-15
  `chempas-a` at `9c7c0a3c` (PR #43) was merged in as `c59bb862`.
- Companion: the [PBL transport plan](https://github.com/broomfield-digital/CheMPAS-A/blob/chempas-a-pbl-complete/docs/plans/pbl-transport.md),
  on `chempas-a-pbl-complete`. That branch also holds the qualification
  harness and its results; `chempas-a` carries only the Fortran.
- Coordination: [MUSICA #1073](https://github.com/NCAR/musica/issues/1073).
  Standalone MICM contribution #39 is a separate effort.

Add parameterized convective redistribution for every runtime prognostic MICM
gas. Use the selected scheme's own final plume transport, with conservative
dry-air budgets. Emissions, lightning sources, scavenging, deposition, aqueous
chemistry, and aerosol transport remain separate work. Keep these processes
disabled in transport qualification: precipitation must not remove an inert
gas.

## Refresh (2026-12-15)

1. **The shared foundation is in place (the old C1).**
   `physics/mpas_atmphys_tracer_transport.F` runs once per model step, after
   chemistry. On scratch copies of each owned column it computes
   `q1 = PBL(q0, dt)`, then `q2 = CU(q1, dt)`. `physics_get_tend` then adds
   `(R_pbl + R_cu)*rho_zz` once per mapped scalar. Convection enters through
   `physics/mpas_atmphys_cu_gas.F`, a stub that is never enabled. Its interface
   is `cu_gas_init`, `cu_gas_enabled`, `cu_gas_active(iCell)`,
   `cu_gas_apply(iCell, dt, m_d, q)` and `cu_gas_finalize`. The pieces that
   already handle `TRANSPORT_CU`:
   - the species map;
   - the dry-mass weight `m_d = zz*rho_zz*dz`, at `rho_zz` time level 2;
   - the per-process budgets;
   - the `config_micm_transport_budget` log.
2. **A plume kernel exists.** `physics/mpas_atmphys_pbl_edmf.F` provides
   `pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, q, nsub, ok)`, a closed-column
   transport by any number of updrafts and downdrafts, with compensating
   environmental motion. Its inputs are dry face mass fluxes and per-layer
   entrainment; detrainment follows from continuity. Each plume roots where its
   flux starts, and its concentrations are rebuilt from the current gases at
   every substep. Its substeps are the fewest equal ones that keep every layer's
   outflow within its mass. That makes the scheme monotone, keeps uniform
   profiles and zero species exact, and conserves to roundoff. Only
   `pbl_edmf_updraft_fluxes` and `pbl_edmf_downdraft_fluxes` are specific to
   MYNN. A convective adapter that produces `Mu`, `Eu`, `Nd` and `Ed` can
   therefore reuse the column routine, which supersedes the original C2
   kernel sketch.
3. **The PBL gate.** `pbl_gas_capability` stops gas PBL transport when any
   convection scheme is active, and when more than one OpenMP thread runs. This
   plan lifts the convection part for each combination it qualifies.
4. **The held-operator precedent.** The PBL operator is refreshed at each PBL
   call and stamped (`pbl_gas_cache_refreshed`). It is applied every step with
   the model `dt`. The model stops if the operator is older than its interval
   (`pbl_gas_begin_step`). The operator is not restarted: the alarm rings at
   the restart time, so the first step rebuilds it. Continuous and restarted
   runs are then bitwise identical on an interval boundary. Convection follows
   the same pattern, because the convection alarm also starts at `startTime`
   (`mpas_atmphys_manager.F`). The restart fields of the original plan are
   dropped for new Tiedtke and Grell-Freitas.
5. **Harness location.** The qualification harness is on
   `chempas-a-pbl-complete` under `testing/chemistry_transport/`, not on
   `chempas-a`. It holds the column fixtures, the unit tests, the `check_*.sh`
   cases, `check_budget.py` and the realized-increment proof. The Fortran on
   `chempas-a` matches `chempas-a-pbl-complete` except that comments and
   namelist descriptions no longer refer to the plan or the harness. Code
   written here follows that convention, so it can reach `chempas-a` the same
   way.
6. **Prior art for new Tiedtke.** In July 2025 Laura Fowler (MMM) added
   optional outputs to MMM-physics `cu_ntiedtke.F90`, in commits `051364f` and
   `2da4b02` (+109/−27 lines). They export `ldcum`, `lddraf`, `kctype`, `kcbot`,
   `kctop`, `kdtop`, `pmfu` and `pmfd`, plus the updraft and downdraft
   entrainment and detrainment rates. The values are taken at the end of
   `cumastrn`, after the final mass-flux scaling and after the detrainment
   fix-up that keeps entrainment nonnegative. She also added
   `cu_ntiedtke_ctrans.F90`, the IFS `cuctracer` transport.
   - Both live only on the fork `PACE-DAAQ/MMM-physics`, branch
     `gocart2G/cu_ntiedtke`, which MPAS-GOCART2G uses
     (`config_ntiedtke_ctrchems`). Neither is in `NCAR/MMM-physics` (checked
     2026-12-15) or in our pin `20250616-MPASv8.3`. Our pinned
     `cu_ntiedtke.F90` is byte-identical to the fork's base `0cfab11`, so her
     export applies unchanged.
   - We do not adopt her transport routine. It meets the CFL limit by scaling
     the mass fluxes down (`zmfs <= 1`, against `ztmst = dt*stepcu`) instead of
     substepping, which changes the transport. It skips mid-level convection
     (`kctype = 3`), which the scheme does apply to heat and moisture. It also
     mixes scavenging into the transport. With scavenging off and `zmfs = 1`,
     it is an independent check, but not of the same discretization (C2
     review, 2026-12-15). Its updraft detrains the concentration that enters
     a layer, not the mixed one. Its downdraft starts at `kdtop` as
     `0.1*zcu + 0.9*pcen`, where ours starts from the environment. It
     compensates the net flux `pmfu + pmfd` with the half-level value, not
     upwind per plume. It therefore agrees with our operator to
     discretization error, not roundoff, and C3 sets the cross-check
     tolerance from these differences.
7. **Prior art for Grell-Freitas.** WRF-Chem's `phys/module_cu_gf_ctrans.F`
   (`ctrans_gf`) transports chemistry in the GSL Grell-Freitas lineage
   (`module_cu_gf_deep.F`). MPAS's `module_cu_gf.mpas.F` is an older port, so
   `ctrans_gf` is a guide, not a drop-in. It uses the same quantities: `zuo`,
   `zdo`, `up_massentro`, `up_massdetro`, `dd_massentro`, `dd_massdetro`, `xmb`
   and `edto`.
8. **No case activates convection.** The tracked cases (`supercell`,
   `jw_baroclinic_wave`, `chapman_nox_global`) all use
   `config_physics_suite = 'none'`. A 120-km global real-data setup exists in
   `~/Data/MPAS-GOCART2G/runs/full_120km`: mesh `x1.40962`, static and init
   files from GFS 2024-10-15 00 UTC, `config_dt = 720`, new Tiedtke. It is the
   active-convection case (confirmed 2026-12-15).
9. **Suite defaults.** `mesoscale_reference` is YSU with new Tiedtke. YSU gas
   transport is already qualified, so new Tiedtke completes a whole suite.
   `convection_permitting` combines two components that are on by default:
   - MYNN with its mass-flux scheme (`config_mynn_edmf = 1`);
   - Grell-Freitas, whose shallow component is always on (`ishallow = 1` in
     `mpas_atmphys_vars.F`).

   The original plan rejected MYNN EDMF with shallow convection. That would
   exclude the `convection_permitting` suite entirely, so this plan qualifies
   the combination in the Grell-Freitas stage instead.
10. **Retired and deferred.**
    - ABBA is retired. Reactive checks use the LNOx invariants
      (N = NO + NO2, Ox = NO2 + O3) and Chapman/NOx.
    - Clang/Flang is deferred, so qualification uses GCC/gfortran only.
    - OpenMP threading stays rejected.
    - Data paths refer to Orion (`~/Data/CheMPAS-A/...`).

## Decisions in this refresh

### Confirmed by the user (2026-12-15)

- **Order: new Tiedtke first, then Grell-Freitas.** Four reasons:
  - The scheme's maintainers have already written the new-Tiedtke export.
  - An independent transport reference exists.
  - A real-data case using new Tiedtke is on disk.
  - Together with the qualified YSU, it completes `mesoscale_reference`.

  The original order put Grell-Freitas first because `convection_permitting`
  selects it. That suite also needs the MYNN-EDMF combination, which is the
  larger job.
- **Harness.** In C2, copy `testing/chemistry_transport/` from
  `chempas-a-pbl-complete` onto this branch by path checkout, without its
  `results/`. Do not merge that branch: its Fortran differs from `chempas-a`
  only in comments.
- **Active-convection case: the 120-km global real-data run** (Refresh 8,
  [Test cases](#test-cases)).
- **Scope: new Tiedtke and Grell-Freitas.** Kain-Fritsch and original Tiedtke
  stay rejected at initialization, and are not scheduled until a science case
  selects them. Kain-Fritsch keeps its cloud over a lifetime `nca` that spans
  calls, so it would need a restarted operator.
- **MYNN EDMF with Grell-Freitas shallow: follow the meteorology.** In that
  suite MPAS applies both to θ and qv, so the gases get both, in the shared
  PBL → CU order. C4 qualifies the pair rather than rejecting it.
- **The PBL gate becomes a pairing rule.** Once a scheme's stage passes, gas
  PBL transport may run with it, but only when
  `config_micm_convective_transport` is also on. That rule keeps gases from
  being mixed by the PBL yet left unconvected where the meteorology is
  convected. C3 applies it to YSU with new Tiedtke.
- **Gas downdrafts start from environmental air** (raised by the C2 review).
  C2's operator roots a downdraft in its start layer with the layer's own
  gases, as MYNN's downdrafts are, and C3 keeps that. Tiedtke's heat and
  moisture downdraft starts from a 50/50 mix of updraft and environmental
  air, and `cuctracer` from 10/90. C3 measures the difference on captured
  120-km operators. Carrying updraft air into the downdraft would add an
  updraft-to-downdraft transfer to the `(Mu, Du, Nd, Dd)` interface.
- **The new-Tiedtke export patch** is carried like the YSU and MYNN patches:
  - hash-checked under `physics/patches/mmm-physics/`;
  - applied by `apply_mmm_patches.sh`;
  - attributed to its author and to the fork commits.

  It also carries three plume-water arrays of ours, which the moist-to-dry
  rule needs and her export lacks (confirmed 2026-12-15, with the
  [C3 plan](#c3-plan-new-tiedtke)). Her part stays verbatim.

  Offering it upstream to MMM-physics or PACE-DAAQ is the user's call.
- **The MMM-physics pin stays.** `NCAR/MMM-physics` main has moved past it (YSU
  top-down mixing fixes, 2026-05). A pin bump would need the YSU and MYNN
  patches regenerated, and it is outside this plan.

## Findings

Paths are relative to `src/core_atmosphere/`.

| Location | Finding and consequence |
| --- | --- |
| `physics/mpas_atmphys_tracer_transport.F`, `mpas_atmphys_cu_gas.F` | Shared driver and convective stub ([Refresh](#refresh-2026-12-15) 1). The stub's interface is the only hook needed. `cu_gas_apply` receives the post-PBL column and the model `dt`. |
| `physics/mpas_atmphys_pbl_edmf.F` | Generic column transport to reuse (Refresh 2). MYNN plumes root in layer 1, and their entrainment is rebuilt from a mixing fraction. Convective plumes root at the scheme's source level, and entrainment follows from the exported fluxes and detrainment by continuity. |
| `physics/mpas_atmphys_pbl_gas.F` | Convection and OpenMP gate (Refresh 3). Its stamp and age check are the model for the convective cache (Refresh 4). |
| `physics/mpas_atmphys_driver_convection.F` | Calls Grell-Freitas, Kain-Fritsch, and original and new Tiedtke when `l_conv` is set. No gas array or operator crosses it today. The capture call goes after the scheme call, on owned columns. |
| `physics/mpas_atmphys_manager.F` | `l_conv` comes from the convection alarm, which starts at `startTime`, including after a restart. `dt_cu` is the interval, and `n_cu = max(nint(dt_cu/dt_dyn), 1)`. |
| `physics/physics_wrf/cu_ntiedtke_pre.F`, `module_cu_ntiedtke.F`, `cu_ntiedtke_post.F` | In-tree wrappers. New Tiedtke integrates with `delt = dt*stepcu`. It works top-down (k = 1 at the model top), on interface arrays `prsi` and `ghti`. The adapter flips to MPAS's bottom-up faces. |
| `physics/physics_mmm/cu_ntiedtke.F90` (pinned) | `pmfu`, `pmfd`, `pmfude_rate` and `pmfdde_rate` are internal to `cumastrn`; Fowler's export (Refresh 6) adds them as optional outputs. It diagnoses updraft entrainment by continuity above cloud base only. Below cloud base, where `pmfu` ramps linearly in pressure from the surface, take it from continuity too. Downdraft entrainment covers every level below the downdraft top. The fluxes are moist-air mass fluxes over the total-pressure layer mass `dp/g`. |
| `physics/physics_wrf/module_cu_gf.mpas.F` | In-tree, so the Grell-Freitas exports are direct edits, not an MMM patch. The deep (`CUP_gf`) and shallow (`CUP_gf_sh`) schemes keep normalized profiles `zuo` and `zdo`, with `up_massentro`/`up_massdetro` and `dd_massentro`/`dd_massdetro` (updraft continuity at line 1222 for deep and 4592 for shallow). The physical flux is `xmb*profile`, with the final scale-aware `xmb = sig*xmb_ave` (line 3721); downdrafts are also multiplied by `edto`. `ishallow = 1` is fixed. |
| `physics/physics_wrf/module_cu_kfeta.F`, `module_cu_tiedtke.F` | Out of scope this round ([Decisions](#decisions-in-this-refresh)). Kain-Fritsch's internal `UMF`, `DMF`, `UER`, `UDR`, `DER` and `DDR` go through closure adjustment, and its cloud persists over `nca` across calls. |
| `physics/mpas_atmphys_interface.F` | Physics density includes vapor (`zz*rho_zz*(1+qv)`), whereas gas mixing ratios are per kg of dry air. |

## Column operator

For each owned column with active convection, the adapter builds a
species-independent operator from the scheme's final exports. It uses MPAS's
bottom-up face indexing and dry-air units [kg m-2 s-1]:

- the updraft mass flux `Mu >= 0` and downdraft mass flux `Nd >= 0` (downward)
  on faces, with zero flux through the ground and the model top;
- per-layer entrainment `Eu` and `Ed`. These are taken from the exported fluxes
  and detrainment by continuity, and checked to be nonnegative, as are the
  implied detrainments;
- whether the column is active.

`pbl_edmf_column` then applies the operator to the current gases. In it, the
environment compensates each plume upwind, and the total flux `F` vanishes at
the ground and the top, so that `m_d(k)*R(k) = F(k) - F(k+1)`. A uniform gas
has zero tendency. Either call it from `cu_gas_apply`, or first move it to a
shared module, with the PBL tests bitwise unchanged; that choice is the
builder's.

Requirements kept from the original plan:

- **Fidelity.** Preserve the scheme's final closure, scale awareness and active
  masks. Include mid-level convection when the scheme applies it. Never infer
  plumes from precipitation, the cloud-base flux alone or a mixing depth. Never
  fall back to a diffusion surrogate.
- **Current gases.** Rebuild plume gas from the current environment. Never
  carry it across chemistry or PBL updates.
- **Moist to dry.** The schemes' fluxes are moist-air mass over total-pressure
  layers. Convert them face by face, with the humidity of the air that crosses
  each face, not with one column-wide factor:
  - plume vapor and condensate for plume fluxes;
  - environmental humidity for the compensation.

  Then reconcile dry continuity, and compare with the scheme's exchange in its
  own coordinates. Measure the size of this correction on the 120-km case
  before considering a simpler form.
- **No repair.** Never clip negative values or floor zero species. A negative
  value is a failed check.

## Scheme stages

| Stage | Scheme | Export | Qualification before enabling |
| --- | --- | --- | --- |
| C3 | New Tiedtke (`cu_ntiedtke`), deep, shallow and mid-level | Fowler's MMM-physics export, as a hash-checked patch. Pass-through in the in-tree pre/run/post wrappers. Adapter: flip to bottom-up, convert moist to dry, reconcile continuity. | Column tests on captured operators. A cross-check against `cuctracer` with scavenging off, in single explicit steps where neither substeps nor scales. The difference a mixed downdraft start (50/50 and 10/90) would make on captured 120-km operators, recorded. The 120-km case with inert gases: PBL gas transport off, then with YSU. Lift the PBL gate for YSU with new Tiedtke (`mesoscale_reference`). |
| C4 | Grell-Freitas (`cu_grell_freitas`), deep and shallow | In-tree exports from `CUP_gf` and `CUP_gf_sh` after the final closure, combining deep and shallow exactly once; `ctrans_gf` as a guide. | Deep-only, shallow-only, combined, downdraft and inactive columns, with the default closures listed. The 120-km case in `convection_permitting`, with MYNN EDMF on and its gas transport on. Lift the PBL gate for MYNN with Grell-Freitas. |
| — | Kain-Fritsch, original Tiedtke | none | Rejected at initialization while gas transport is on. |

## Cadence, held operators and restart

- **Capture.** On each `l_conv` call, capture every owned column's operator,
  storing a zero operator for an inactive one. Stamp the cache with
  `cu_gas_cache_refreshed(time, dt_cu)`.
- **Apply.** Apply the held operator every step, with the model `dt`, to the
  fresh post-PBL gases. Stop if it was never refreshed, or if
  `age*dt >= interval`, as `pbl_gas_begin_step` does. Never reuse a species
  tendency, and never multiply by `dt_cu`.
- **Native cadence first.** Before relying on the convection alarm, check it
  the way P5 Task 1 checked the PBL alarm, which turned out to be broken. Count
  the calls, check the `delt` each scheme integrates with, and check that the
  native tendencies are held between calls.
- **Intervals.** Qualify `'none'`, three model steps, and one interval that is
  not a multiple of `config_dt`. The alarm rings at the first step at or after
  each interval, so the oldest operator used is `ceiling(interval/dt) - 1`
  steps old.
- **Chemistry intervals.** Every step, every 3 steps and every 7 steps. The
  convective increment must be applied exactly once per step, whether or not
  chemistry ran (the realized-increment check).
- **Restart.** The operator is rebuilt at restart. Continuous and restarted
  runs must be bitwise identical on an interval boundary. A restart off the
  boundary shifts the cadence, as for PBL and radiation; that is reported, not
  required to vanish.
- **MPI.** Runs on 1, 2, 4 and 8 ranks, aligned by `indexToCellID`, including a
  rank with no active columns.

## Test cases

- **Column fixtures.**
  - Hand-built two- and three-layer cases.
  - Operators captured from the 120-km run, dumped per column.
  - References: an exact dense solve, an explicit numpy step, and `cuctracer`
    for new Tiedtke.
  - Profiles: uniform, zero, pulse and gradient gases; nonuniform `m_d`;
    large Courant numbers.
- **Model case.** The 120-km global real-data case, staged from the
  MPAS-GOCART2G inputs, with their URLs and checksums recorded. Regenerate the
  init file with this branch's `init_atmosphere_model` if the existing one does
  not load.
  - Suites: `mesoscale_reference` for C3, `convection_permitting` for C4.
  - Gases: inert MICM mechanisms with vertically varying initial gases, as
    `make_pbl_init.py` does for PBL. Uniform gases show no transport.
  - Runs: 6 to 24 h at `config_dt = 720`, on eight ranks.
- **Smoke test.** The supercell with a convection scheme serves as a fast check
  only if the scheme triggers there. Resolved overturning does not validate
  this feature.

## Work and tracking

- [x] Audit #41, the four MPAS schemes, ownership and time ordering
  (2026-10-18).
- [x] Record this plan and its PBL dependency.
- [x] C1: shared foundation, from `chempas-a` (PR #43, `9c7c0a3c`), merged here
  as `c59bb862` (2026-12-15).
- [x] Refresh this plan after the merge (2026-12-15).
- [x] C2: harness and kernel ([C2 plan](#c2-plan-harness-and-kernel)),
  2026-12-15, commits `5472058a..210d2411`.
  - Copy the harness ([Decisions](#decisions-in-this-refresh)).
  - Wire `pbl_edmf_column` behind the convective adapter interface.
  - Column references and unit tests at the frozen thresholds.
  - No scheme is connected yet, and the stub stays disabled.
  - Evidence (GCC, Orion): Fortran unit suite 14 of 14, including
    `test_cu_gas` (42 checks) and `test_cu_gas_column` (41); Python self-tests
    5 of 5; realized increments `CHEMPAS_RI_SET=cu` 7 of 7 and, with the same
    model, `pbl` 36 of 36. Runs in
    `~/Data/CheMPAS-A/c2-dev/realized-{cu,pbl}`.
  - Carried into C3 from the C2 review: reject export shapes that do not
    match faces, layers and the cache's plume counts; compute a column's
    activity only from a valid export (a NaN export may trap in DEBUG
    builds); detect a column the adapter did not store at a refresh; name
    `m_d <= 0` in the apply failure message; add tests for a one-layer
    shifted export, downdraft rejection near the tolerance, a per-plume
    tolerance and thin upper layers; stop `check_realized_increment.py`
    overwriting an earlier report.
- [ ] C3: new Tiedtke ([Scheme stages](#scheme-stages),
  [C3 plan](#c3-plan-new-tiedtke)).
  - `config_micm_convective_transport`, capability table, capture, stamp and
    age check.
- [ ] C4: Grell-Freitas deep and shallow, with MYNN EDMF
  ([Scheme stages](#scheme-stages)).
- [ ] C5: native cadence check, convection intervals, chemistry intervals,
  restart and MPI ([Cadence](#cadence-held-operators-and-restart)).
- [ ] C6: coupled reactive runs, the final qualification, and close #41.
  - Reactive runs with the LNOx invariants and Chapman/NOx.
  - A GCC eight-rank qualification run, with recorded results.
  - The supported-configuration table and a user guide.

Deferred: Kain-Fritsch, original Tiedtke, Clang/Flang, OpenMP threading, a
bump of the MMM-physics pin, and scavenging and wet deposition (with emissions
and aerosols, as separate efforts).

## C2 plan: harness and kernel

Goal: a convective gas operator that is complete apart from its scheme. It
converts exported plume fluxes and detrainment into a held, stamped,
age-checked operator, and applies it with `pbl_edmf_column`. It is proven
against exact references and realized once in the model, through a test
double. No scheme is connected: `cu_gas_init` still never enables transport,
and production results are unchanged.

Constraints for every task:

- Convention: MPAS k = 1 at the ground, and face k is the lower interface of
  layer k.
- Units: fluxes are dry air [kg m-2 s-1], gases are kg/kg of dry air, and `m_d`
  is `zz*rho_zz*dz`.
- Fortran style follows `chempas-a`: comments refer to no plan document and no
  harness file.
- The thresholds are the frozen ones in `check_budget.py`.
- Never clip a species or floor a zero species.
- Unit tests run with `testing/chemistry_transport/unit/run_unit_tests.sh`
  (gfortran with `-fcheck=all`), in the environment of
  `~/Data/CheMPAS-A/p1-dev/smoke-60s-p1-final/environment.sh`.

Review focus (failure modes no scheme exercises yet):

1. **Off-by-one alignment of an exported operator.** Detrainment in a layer
   with no flux through either face must be rejected (Task 2).
2. **Plumes rooted above the ground.** Deep convection rooted at cloud base,
   and mid-level convection, must be transported correctly (Task 4, cases
   `deep` and `midlevel`).
3. **Large Courant numbers in thin upper layers.** These need many substeps,
   and an implausible operator must be rejected (Task 4 `courant`; Task 3
   rejection).
4. **Roundoff-negative entrainment from continuity.** It is zeroed within
   `1e-12` of the plume's largest flux; anything larger is rejected (Task 2).
5. **A stale operator.** A missed refresh must stop the model (Task 3 validity
   checks).

### Task 1: harness

- Files:
  - Copy `testing/chemistry_transport/` from `origin/chempas-a-pbl-complete`,
    without `results/`.
  - Add `.gitignore` entries: `!testing/chemistry_transport/columns/diffusion_*.txt`
    now, and `plume_*.txt` in Task 4.
- Verify, before any change:
  - `run_unit_tests.sh` passes every test;
  - the Python self-tests `test_check_*.py` pass.
- Commit: `testing: copy the chemistry transport harness from
  chempas-a-pbl-complete (#41)`.

### Task 2: operator from plume fluxes and detrainment

- Files: `physics/mpas_atmphys_cu_gas.F` and
  `testing/chemistry_transport/unit/test_cu_gas.F90`.
- Produces
  `pure subroutine cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)`, which works per
  plume:
  - `Mu(nz+1,nup)` is the updraft flux, ≥ 0, on faces, and `Du(nz,nup)` its
    detrainment, ≥ 0;
  - `Nd(nz+1,ndown)` is the downward flux, ≥ 0, and `Dd(nz,ndown)` its
    detrainment; `ndown` may be 0;
  - `Eu(k) = Mu(k+1) - Mu(k) + Du(k)` and `Ed(k) = Nd(k) - Nd(k+1) + Dd(k)`.
- `ok` is false, and `Eu` and `Ed` are zero, unless all of the following hold:
  - every value is finite;
  - `M`, `N` and `D` are ≥ 0;
  - faces 1 and `nz+1` carry no flux;
  - there is no detrainment in a layer with no flux through either face;
  - every `E` ≥ `-1e-12*maxval(` that plume's flux `)`.

  Values in `[-tol, 0)` become 0.
- Tests:
  - hand cases with exact expected `E`: an updraft rooted in layer 3 that
    detrains over layers 6–8, and a downdraft from layer 5 that ends in layer
    1;
  - each rejection above;
  - zeroing of roundoff-negative entrainment;
  - `ndown = 0`.
- Commit: `physics: convective gas operator from plume fluxes and detrainment
  (#41)`.

### Task 3: held operator

- Files:
  - `physics/mpas_atmphys_cu_gas.F`;
  - `physics/mpas_atmphys_tracer_column.F`;
  - `physics/mpas_atmphys_pbl_gas.F` (delegation only);
  - `physics/mpas_atmphys_tracer_transport.F`;
  - `physics/Makefile`;
  - the harness double `unit/doubles/test_tracer_transport_ops/mpas_atmphys_cu_gas.F90`;
  - `unit/test_cu_gas.F90`.
- Produces:
  - `pure logical function transport_operator_valid(age, dt, interval)` in
    `mpas_atmphys_tracer_column`, with the body of `pbl_gas_operator_valid`.
    The PBL function returns it, bitwise the same.
  - In `mpas_atmphys_cu_gas`:
    - `cu_gas_cache_setup(nlevels, ncells, nup, ndown)`;
    - `cu_gas_cache_store_column(iCell, Mu, Du, Nd, Dd, ok)`, which stores
      `cu_gas_operator`'s result. The column is active when `ok` and any flux
      is > 0, and is otherwise stored as zero and inactive.
    - `cu_gas_cache_refreshed(time_s, interval_s)`, `cu_gas_begin_step(dt)`
      (fatal if never refreshed or stale), and `real cu_gas_refresh_time()`.
    - `cu_gas_active(iCell)`, true only for a stored active column.
    - `cu_gas_apply(iCell, dt, m_d, q)`, which calls `pbl_edmf_column` and is
      fatal if it is not `ok`.
    - `cu_gas_finalize`, which also resets the cache and the stamp.
    - `cu_gas_enabled()` stays false: `cu_gas_init` does not change in C2.
- The shared driver calls `cu_gas_begin_step(dt)` when convection is enabled,
  and records `cu_gas_refresh_time()` in the CU budgets. The Makefile adds
  `mpas_atmphys_pbl_edmf.o` and `mpas_atmphys_utilities.o` to
  `mpas_atmphys_cu_gas.o`'s dependencies.
- Tests:
  - activity of stored, zero, invalid and never-stored columns;
  - `cu_gas_apply` equals `pbl_edmf_column` on `cu_gas_operator`'s output,
    bitwise;
  - `transport_operator_valid`, with the seven cases from `test_pbl_gas`;
  - finalize then setup starts clean;
  - `test_pbl_gas`, `test_tracer_transport_ops` and
    `test_tracer_transport_stubs` still pass.
- Commit: `physics: held convective gas operator with refresh stamp (#41)`.

### Task 4: exact column references

- Files:
  - `columns/make_plume_fixtures.py`;
  - `columns/plume_*.txt`;
  - `unit/test_cu_gas_column.F90`;
  - the `.gitignore` entry.
- The reference works in exact `Fraction` arithmetic. It applies `nsub`
  explicit substeps of `dt/nsub` in the layer-budget form:

  `m_d(k) dq(k)/dt = Σ[D c(k) − E q(k)] − (Mtot(k) + Ntot(k+1)) q(k) + Mtot(k+1) q(k+1) + Ntot(k) q(k−1)`

  - `E` comes from continuity on the exported `D`, and the plume
    concentrations are rebuilt at every substep.
  - `nsub = max(1, ceil(courant))`, where
    `courant = dt*max((ΣEu + Mtot(1:nz) + ΣEd + Ntot(2:nz+1))/m_d)`. Cases
    with `courant` within `1e-6` of an integer are rejected.
- File format:
  - a comment line;
  - `nz nt nup ndown nsub`;
  - `dt`;
  - `m_d`;
  - `Mu` and `Du` rows, then `Nd` and `Dd` rows;
  - `q0` rows, then reference rows.
- Cases:
  - `deep`: rooted in layer 3, detraining aloft, with subsidence;
  - `updown`: an updraft and a downdraft reaching layer 1;
  - `midlevel`: rooted in layer 5, with nonuniform `m_d`;
  - `courant`: `nsub` ≥ 5;
  - `twoplumes`: deep and shallow.
- Species: a bottom pulse, a pulse aloft, a gradient, a uniform profile and a
  zero profile.
- Tests:
  - per fixture, `nsub` matches, and the results agree within
    `1e-13·max|q0 row|`;
  - mass residual ≤ `1e-12` per call and ≤ `1e-10` over 1,000 calls;
  - the uniform profile within `atol 1e-20`, `rtol 1e-12`;
  - the zero species exactly zero;
  - the nonnegativity floor;
  - invariance to species order, bitwise.
- Commit: `testing: exact column references for the convective gas operator
  (#41)`.

### Task 5: realized increment through the convective leg

- Files:
  - `model_doubles/mpas_atmphys_cu_gas.F`;
  - `check_realized_increment.sh`;
  - `check_realized_increment.py`.
- The double takes its mode from `CHEMPAS_TEST_CU_GAS`:
  - `source`: `q += dt*S1*n*(1 + 0.5*cos(k))`, with `S1 = 2e-13`;
  - `plume`: one updraft with flux `M0 = 0.05` on faces 2–10, rooted in layer
    1 and detraining all of it in layer 10, applied with `pbl_edmf_column`;
  - anything else: off.

  It provides the whole production interface from Task 3.
- The checker takes `--cu-mode {source,plume,off}`. It predicts the result
  independently, with numpy explicit substeps in layer-budget form, and
  composes `CU(PBL(q))` with the PBL double.
- New cases, in the rest regime:
  - `mono`, `ordinary` and `mono_chem3`, each with CU `source` and with CU
    `plume`;
  - `mono` with PBL `diffusion` and CU `plume` together. There the checker
    also reports the error of the reversed order, `PBL(CU(q))`, which must
    exceed the tolerance.
- `CHEMPAS_RI_SET={pbl,cu,all}` (default `all`) selects the cases.
- Verify: `CHEMPAS_RI_SET=cu check_realized_increment.sh <baseline> <new run root>`
  prints PASS, using the baseline
  `~/Data/CheMPAS-A/baselines/supercell_lnox/20261107T201901Z-2c6ff111`.
- Commit: `testing: realized-increment proof for the convective gas leg (#41)`.

## C3 plan: new Tiedtke

Written on 2026-12-15 and confirmed by the user the same day; not started.
Spec: [Scheme stages](#scheme-stages) row
C3, [Column operator](#column-operator) and
[Verification](#verification-and-completion-criteria).

Goal: new Tiedtke's final plumes drive the held convective gas operator.
`config_micm_convective_transport` is enabled for `cu_ntiedtke` at the default
convection interval, qualified on column tests and on the 120-km global case,
and the PBL gate is lifted for YSU with new Tiedtke.

Architecture: the MMM-physics patch exports the scheme's final plumes, and
the in-tree wrapper passes them out, flipped by layer. One pure adapter in
`mpas_atmphys_cu_gas` turns them into the `(Mu, Du, Nd, Dd)` dry operator that
C2 built; the convection driver stores it per column and the physics driver
stamps it. A harness double captures the raw exports of the real run, and
independent Python references check the adapter and kernel on them.

### What the survey fixed (2026-12-15)

Checked in the source, in Fowler's `cuctracer`, and by running the patched
scheme offline on four synthetic columns (source kept in
`~/Data/CheMPAS-A/c3-dev/probe/`).

- **Staggering.** Tiedtke index `jk` counts from the top. `pmfu(jk) >= 0` and
  `pmfd(jk) <= 0` sit on the top face of layer `jk`. `pmfu_detr(jk)` is the
  updraft detrainment in layer `jk`. `pmfd_detr(jk)` is the downdraft
  detrainment in layer `jk-1`, the layer the downdraft crosses to reach that
  face. There is no value for the lowest layer: what reaches its top face
  detrains there.
- **Every plume reaches the ground.** Below cloud base the flux ramps to zero
  at the surface, linearly in pressure, and quadratically for mid-level
  convection (`kctype = 3`). Entrainment there follows from continuity. The
  flux that leaves layer `kctop` detrains wholly in the layer above it.
- **The exports are passive.** With and without the optional arguments the
  scheme's own outputs are bitwise equal. An inactive column exports zeros.
- **Continuity closes.** In the deep (with a downdraft), shallow and
  mid-level columns, entrainment from continuity is nonnegative to roundoff
  (`1e-17`). The scheme's own fix-up, which raises a detrainment until the
  entrainment is not negative, runs over levels 2 to `klev-1` only. A
  downdraft that ends at the lowest half level is outside it.
- **Fowler's exported entrainment is not used.** It omits the updraft below
  cloud base and the downdraft's starting layer, and the downdraft value is
  negated.
- **No plume water in Fowler's export.** The
  [moist-to-dry rule](#column-operator) needs the plume's vapor and
  condensate on each face. The patch therefore adds three arrays to hers
  (Task 2). The user confirmed this addition on 2026-12-15. They are
  specific contents (kg per kg of moist air), as the scheme holds them.
- **Layer mass.** The scheme's pressure layers are built from
  `rho_p = zz*rho_zz*(1+qv)`, so its layer mass is `m_d*(1+qv)` exactly.
- **The 120-km inputs are not usable as they are.** The init file is single
  precision, written by the GOCART fork, and its namelist selects that fork's
  suite. The static file, the eight-rank partition and the ungribbed GFS file
  are usable. No CheMPAS-A run has yet used real data or a physics suite.
- **Builds.** The checkout's `atmosphere_model` predates C2. Model builds for
  this stage are made in a run tree, from tracked files, as
  `check_realized_increment.sh` does.
- **An existing check changes.** `check_pbl_ysu.sh` case `gate-convection`
  expects the PBL gate's message, which Task 5 replaces.

### Constraints for every task

- Conventions and units as in the [C2 plan](#c2-plan-harness-and-kernel).
- Fortran on this branch refers to no plan document and no harness file.
- Thresholds are the frozen ones in `check_budget.py`. None is loosened.
- A real column that the adapter rejects, or a continuity closure anywhere
  but where this plan expects it, is a finding. Stop and report it; do not
  change a tolerance or a rule to pass.
- Toolchain: GCC, double precision, MUSICA on, one OpenMP thread, in the
  environment of `~/Data/CheMPAS-A/p1-dev/smoke-60s-p1-final/environment.sh`.
- Run data go under `~/Data/CheMPAS-A/c3-dev/`: the staged case in
  `global120/`, each model in its own build root, and the cases in `runs/`.
  The supercell baseline `B` is
  `~/Data/CheMPAS-A/baselines/supercell_lnox/20261107T201901Z-2c6ff111`.
- Each task ends with `unit/run_unit_tests.sh` passing every test and the
  Python self-tests `test_*.py` passing.

### Review focus

Failure modes the stage implies that are most likely to bite, each pinned by
a test in the task that owns the code:

1. **The downdraft's detrainment is shifted one layer against the
   updraft's.** A wrong shift still conserves mass. Task 3: an asymmetric hand
   export with exact expected `Dd`, and the probe's deep column.
2. **A downdraft that ends at the lowest half level.** The scheme's fix-up
   does not reach it, and the exported detrainment then implies negative
   entrainment. It must close by the scheme's rule and be counted, not stop
   the model. Task 3.
3. **Plume humidity where there is no plume.** The scheme leaves
   environmental values, or nothing, on faces without flux. A NaN there must
   neither reject the column nor trap in a debug build; a NaN on a face with
   flux must reject it. Task 3. The scheme also leaves a zero on one face
   that has flux, in every mid-level column; the adapter takes the
   environment's dry fraction there (found by Task 7's capture: the rule as
   amended, and the mid-level fixture).
4. **Half-transported gases.** PBL gas transport with a convection scheme
   active but convective gas transport off must stop at initialization, as
   must an unqualified pair or interval. Task 5 unit cases and Task 9 model
   cases.
5. **Large Courant numbers at `config_dt = 720`.** The scheme allows a flux
   of three layer masses per step, so the operator substeps in most deep
   columns. Task 7 takes the column with the largest Courant number as a
   fixture.

### Task 1: the 120-km case and the base reference

Nothing in `src/` changes, so the model built here is the stage's base.

- Files, all in `testing/chemistry_transport/`:
  - `build_model.sh RUN_ROOT [--doubles]`: the build steps of
    `check_realized_increment.sh`, moved here unchanged (tracked files copied
    to `RUN_ROOT/build`, externals copied, `model_doubles/` overlaid with
    `--doubles`, the same two `make` lines, provenance and the model's
    SHA-256). `check_realized_increment.sh` calls it.
  - `prepare_global_120km.sh CASE_ROOT INIT_MODEL`: stages
    `x1.40962.static.nc`, `x1.40962.graph.info.part.8` and
    `GFS:2024-10-15_00` from `~/Data/MPAS-GOCART2G/inputs`, runs
    `init_atmosphere_model` (`config_init_case = 7`, 55 levels,
    `config_ztop = 30000`, the vertical-grid settings of
    `~/Data/MPAS-GOCART2G/runs/full_120km/namelist.init_atmosphere`, no
    chemistry preprocessing), then writes the gas inits and `inert.yaml`. It
    records the SHA-256 of every input and output in
    `CASE_ROOT/provenance/`, with the source URLs where the MPAS-GOCART2G
    tree records them.
  - `make_global_gas_init.py SOURCE_INIT OUTPUT_INIT [--zero GAS]`: creates
    or overwrites `qNO`, `qNO2` and `qO3`, with `z` the layer mid-height above
    the local surface from `zgrid`:
    - `qNO = 2e-9*exp(-z/1500) + 1e-12` (rich near the ground);
    - `qNO2 = 1e-9` (uniform);
    - `qO3 = 3e-8*exp(z/7000)` (rich aloft).

    `--zero GAS` writes zeros for that gas. `--self-test` checks the profiles
    on a synthetic `zgrid`.
  - `cu_cases.sh`: `stage CASE key=value...` and `run_model CASE`, the
    counterparts of `pbl_cases.sh` for this case. Keys: `suite` (default
    `mesoscale_reference`), `pbl_transport`, `cu_transport`, `budget`,
    `convection`, `conv_interval`, `pbl`, `sfclayer`, `init` (default the gas
    init), `duration` (default `06:00:00`), `model`. Fixed settings:
    `config_dt = 720`, start `2024-10-15_00:00:00`, radiation every 30 min,
    `inert.yaml` (`micm_configs/lnox_o3.yaml` with `A: 0.0`),
    `config_j_no2_max = 0`, `config_lnox_source_rate = 0`, TUV-x off, history
    every hour with the three gases, `rainc`, `rainnc`, `theta`, `qv` and
    `rho`, a restart file at the end, eight ranks.
- Verify:
  - `build_model.sh ~/Data/CheMPAS-A/c3-dev/model-base` builds
    `build/atmosphere_model` there, and
    `CHEMPAS_RI_SET=cu check_realized_increment.sh B <new root>` still prints
    PASS through the moved build steps.
  - `prepare_global_120km.sh ~/Data/CheMPAS-A/c3-dev/global120 <init model>`
    completes, and the init file loads.
  - Case `base-off` (no transport option set) completes six hours with no
    critical error. The log shows 30 `cu_ntiedtke` calls, `DT_CU = 720` and
    `nMicmTransport = 3`. `rainc` is positive somewhere and every field is
    finite.
- Commit: `testing: stage the 120-km global case for convective gas transport
  (#41)`.

### Task 2: export patch and wrapper

- Files:
  - Create `physics/patches/mmm-physics/cu_ntiedtke-export-plumes.patch` and
    `cu_ntiedtke-export-plumes.chempas-part.diff`; modify `MANIFEST` and
    `README.md` there.
  - Modify `physics/physics_wrf/module_cu_ntiedtke.F`.
  - Modify `unit/run_unit_tests.sh`: add `physics_mmm/cu_ntiedtke.F90`,
    `physics_wrf/cu_ntiedtke_pre.F`, `cu_ntiedtke_post.F` and
    `module_cu_ntiedtke.F` to `sources`, before the `mpas_atmphys_*` files.
  - Create `unit/ntiedtke_column.F90` (a `late_support` module that builds
    the four columns below) and `unit/test_cu_ntiedtke_export.F90`.
- The patch, one file against the pinned `cu_ntiedtke.F90` (SHA-256
  `e762101f04d4acd2d19047a92d0b7cd4e244df930f9f9ef7aabae54bfe9a9fd1`):
  - Part 1, verbatim: Laura Fowler's export, `PACE-DAAQ/MMM-physics` branch
    `gocart2G/cu_ntiedtke`, commits `051364f` and `2da4b02`. Its result has
    SHA-256
    `7bc4e0239d749d8aa023c0978feaab80ae03016bcbcac8932e560ffb03365945`, and is
    `git show 2da4b02:cu_ntiedtke.F90` in the local clone,
    `~/Data/MPAS-GOCART2G/build/atmosphere/gocartMPAS/src/core_atmosphere/physics/physics_mmm`.
  - Part 2, CheMPAS-A: three more optional outputs of `cu_ntiedtke_run`,
    `pqu`, `plu` and `pqd(:,:)`, after `pmfd_entr`: updraft vapor, updraft
    condensate and downdraft vapor on half levels. They are copied inside
    Fowler's `present(ldcum)` block when all three are present. `zqd` becomes
    an argument of `cumastrn`. Nothing else changes.
  - `…chempas-part.diff` is Part 2 alone, against Fowler's file. It is not in
    `MANIFEST`. `test_apply_mmm_patches.sh` gains one check: the patched file
    with that diff reversed has Fowler's SHA-256.
  - `README.md` gains the table row, the attribution of each part and the two
    hashes.
- Produces, in `cu_ntiedtke_driver`: optional `intent(out)` arguments, all
  present or none:
  - `ktype_gas(ims:ime,jms:jme)`, integer: 0 none, 1 deep, 2 shallow, 3
    mid-level;
  - `mfu_gas`, `mfd_gas`, `detru_gas`, `detrd_gas`, `qtu_gas` and
    `qtd_gas(ims:ime,kms:kme,jms:jme)`.

  Index `k` holds the scheme's value at `jk = kte+kts-k`, flipped as `tf` is,
  with no other change: `mfu_gas >= 0` and `mfd_gas <= 0` on the top face of
  layer `k`, `detru_gas` in layer `k`, `detrd_gas` in layer `k+1`,
  `qtu_gas = pqu+plu` and `qtd_gas = pqd` on the top face. Without them the
  call to `cu_ntiedtke_run` is today's.
- The four columns: 55 layers, interfaces at `30000*((k-1)/55)**1.7` m,
  surface pressure 1010 hPa, hydrostatic with `Tv = T*(1+0.608*qv)`,
  `qv = RH*0.622*es/(p-es)`, `es = 610.78*exp(17.2693882*(T-273.16)/(T-35.86))`,
  `u = 5`, `v = 0`, no condensate, `dt = 720`, `dx = 120 km`, and below
  1500 m the tendencies `qvften = 5e-8` and `thften = 2e-5`. Call the wrapper
  with `itimestep = 0`, or it zeroes the tendencies.

  | Column | `T(z)` [K] | `RH(z)` | `w` on interfaces [m s-1] | `qfx`, `hfx`, surface | Expected |
  | --- | --- | --- | --- | --- | --- |
  | deep | `max(300 - 6.8e-3*z, 195)` | 0.90 below 1000 m, then `max(0.80 - 0.35*(z-1000)/12000, 0.1)` | `0.02*sin(pi*min(z,14000)/14000)` | `1.2e-4`, 20, water | `kctype = 1`, downdraft |
  | shallow | `295 - 9e-3*min(z,1500) + 4*clip((z-1500)/300,0,1) - 5.5e-3*max(z-1800,0)`, at least 205 | 0.80 below 1500 m, then 0.25 | 0 | `1.2e-4`, 20, water | `kctype = 2`, no downdraft |
  | inactive | `max(285 - 3e-3*z, 210)` | 0.40 | 0 | 0, -10, water | `kctype = 0` |
  | mid-level | `max(300 - 6.8e-3*z, 195)` | 0.35, and 0.95 from 3500 to 9000 m | `0.08*sin(pi*clip(z-3000,0,7000)/7000)` | `1e-5`, 5, land | `kctype = 3` |

- Tests (`test_cu_ntiedtke_export`):
  - with and without the exports, `cu_ntiedtke_run`'s outputs are bitwise
    equal, and so are the wrapper's tendencies and precipitation;
  - the four `kctype` values and the downdraft flags are as expected, so the
    test is known to exercise each type;
  - the inactive column exports exact zeros;
  - in each active column: `pmfu >= 0`, `pmfd <= 0`, both zero at `jk = 1`,
    `pmfu(klev) > 0`, `pmfu_detr(kctop-1) == pmfu(kctop)`, and entrainment
    from continuity (indices as in the survey) is at least `-1e-12` times the
    largest flux for both plumes;
  - `0 <= pqu+plu <= 0.05` and `0 <= pqd <= 0.05` on faces with flux;
  - the wrapper's arrays equal the direct exports at `jk = kte+kts-k`.
- Verify: `run_unit_tests.sh` and `test_apply_mmm_patches.sh`.
- Commit: `physics: export new Tiedtke's final plumes (#41)`.

### Task 3: the adapter

- Files: `physics/mpas_atmphys_cu_gas.F`, `unit/test_cu_gas.F90`,
  `unit/test_cu_ntiedtke_export.F90`.
- Produces
  `pure subroutine cu_gas_ntiedtke_plumes(mfu,mfd,detru,detrd,qtu,qtd,qv,Mu,Du,Nd,Dd,nclosed,ok)`:
  the first six arguments are one column of the wrapper's arrays, `qv(nz)` is
  the environment's vapor mixing ratio, the outputs are `Mu(nz+1,1)`,
  `Du(nz,1)`, `Nd(nz+1,1)` and `Dd(nz,1)` in dry air, and `nclosed` counts
  the layers the scheme's rule had to close. `qv` is the mixing ratio MPAS
  passes to the scheme, so the environment's dry fraction `1/(1+qv)` is
  exactly `m_d` over the scheme's layer mass. The plume water `qtu` and `qtd`
  is specific, in kg per kg of moist air: the scheme works in specific
  humidity (`zqp1 = pqv/(1+pqv)`), so a plume's dry fraction is `1 - qt`.
  (Task 2 found this; the plan first took all three as mixing ratios.)

  ```text
  moist faces        Mm(1) = 0, Mm(k+1) = mfu(k);    Nm(1) = 0, Nm(k+1) = -mfd(k)
  moist detrainment  Dum(k) = detru(k);    Ddm(1) = Nm(2), Ddm(k) = detrd(k-1) for k = 2..nz
                     but Dum(k) = 0 where Mm(k) = Mm(k+1) = 0, and Ddm(k) = 0 where Nm(k) = Nm(k+1) = 0
  the scheme's rule  Dum(k) = max(Dum(k), Mm(k) - Mm(k+1));    Ddm(k) = max(Ddm(k), Nm(k+1) - Nm(k))
                     nclosed counts the layers raised by more than 1e-12 times the column's largest flux
  moist entrainment  Eum(k) = Mm(k+1) - Mm(k) + Dum(k);    Edm(k) = Nm(k) - Nm(k+1) + Ddm(k)
  dry fractions      fe(k) = 1/(1+qv(k));    fu = fd = 1 on faces without flux;    on faces with flux:
                     fu(k+1) = 1 - qtu(k) where qtu(k) > 0, else fe(k);    fd(k+1) = 1 - qtd(k) where qtd(k) > 0, else fe(k+1)
  dry faces          Mu(k) = fu(k)*Mm(k);    Nd(k) = fd(k)*Nm(k)
  detrained air      fuo(k) = fu(k+1) where Mm(k+1) > 0, else fu(k);    fdo(k) = fd(k) where Nm(k) > 0, else fd(k+1)
  dry detrainment    Du(k) = fuo(k)*Dum(k) + max(0, fe(k)*Eum(k) - fuo(k)*Dum(k) - (Mu(k+1) - Mu(k)))
                     Dd(k) = fdo(k)*Ddm(k) + max(0, fe(k)*Edm(k) - fdo(k)*Ddm(k) - (Nd(k) - Nd(k+1)))
  ```

  The last two lines reconcile dry continuity: `cu_gas_operator` then finds
  `Eu = max(fe*Eum, Mu(k+1) - Mu(k) + fuo*Dum) >= 0`, and likewise `Ed`. The
  water a plume loses or gains between two faces appears as entrainment or
  detrainment of that size, never as a negative rate.

  A plume water of exactly zero on a face with flux is a value the scheme
  never set, so that face takes the dry fraction of the layer the air leaves.
  Task 7's capture found it on the top face of the lowest layer of every
  mid-level column (33,621 of 33,621): `cuascn` zeroes `pqu(klev)` in columns
  that are not convective yet and never sets it again. The flux there is up
  to 0.7 percent of the column's largest. Where a flux is below the scheme's
  minimum of `1e-10`, the scheme scales the plume water down with it; those
  fluxes are negligible and take the rule as written.

  Exported detrainment in a layer that touches no face with that plume's flux
  is not part of the final plume, and the adapter drops it. The scheme
  rescales and fixes up `pmfude_rate` only from `kctop-1` down, and its own
  tendencies read it only there; above that the array keeps what an earlier
  pass of `cuascn` left. Task 9's first six-hour run stopped on such a column
  at the 13th convection call: 2 of 734,781 columns over the 30 calls, both
  shallow, with 6.15 and 0.447 times the column's largest flux in the second
  layer above the plume top. Task 7's capture of calls 6, 18 and 30 held
  none. The scheme clears the downdraft's rate itself where no flux enters a
  layer from above; the adapter applies the same reading to both plumes.
- `ok` is false, and the outputs are zero, unless: the seven inputs have one
  size and the outputs match it; `mfu`, `mfd`, `detru`, `detrd` and `qv` are
  finite; `mfu >= 0`, `mfd <= 0`, `detru >= 0`, `detrd >= 0`, `qv >= 0`;
  `mfu(nz) = mfd(nz) = detrd(nz) = 0`; and `qtu` (`qtd`) is finite and in
  `[0, 1)` wherever `mfu > 0` (`mfd < 0`). A humidity is read only on a face
  with flux, behind `ieee_is_finite`.
- Tests:
  - a dry asymmetric hand export (updraft from the ground to the top face of
    layer 4, detraining in layers 3 to 5; downdraft from the top face of
    layer 3 to the top face of layer 1): exact `Mu`, `Du`, `Nd`, `Dd`, with
    `Dd(1) = Nd(2)` and `nclosed = 0`; then `cu_gas_operator` accepts it;
  - with `qv = 0.02` and `qtu = qtd = 0.02/1.02` everywhere (one humidity in
    both conventions), every output is the dry result divided by 1.02 within
    `1e-15` relative;
  - a plume that dries upward in a layer with `Eum = 0`, and one that
    moistens: `Du` as the rule gives, and both rates nonnegative;
  - a downdraft ending at the lowest half level with too little exported
    detrainment: it closes and `nclosed = 1`;
  - NaN humidity on a face without flux: accepted, and no trap with
    `-ffpe-trap=invalid`; on a face with flux: rejected;
  - zero plume water on a face with flux (added after Task 7's capture): the
    updraft's face takes `fe` of the layer below it and the downdraft's face
    `fe` of the layer above it, with exact expected `Mu`, `Du`, `Nd` and
    `Dd`; a plume water of `1e-300` there is read as plume water;
  - detrainment in a layer that touches no face with flux (added after Task
    9's first run), for the updraft two layers above its top face and for the
    downdraft: every output equals that of the same export without it;
  - each rejection above, with zero outputs;
  - in `test_cu_ntiedtke_export`: the three active columns pass through the
    adapter and `cu_gas_operator` with `nclosed = 0`, and the inactive column
    gives a zero operator.
- Commit: `physics: new Tiedtke plumes as a dry gas operator (#41)`.

### Task 4: store, census and the items carried from C2

- Files: `physics/mpas_atmphys_cu_gas.F`,
  `physics/mpas_atmphys_tracer_transport.F`, the two harness doubles of
  `mpas_atmphys_cu_gas`, `unit/test_cu_gas.F90`, `check_transport_budget.py`
  with its self-test, `check_realized_increment.py` with its self-test.
- Produces, in `mpas_atmphys_cu_gas`:
  - `cu_gas_cache_store_ntiedtke_column(iCell,ktype,mfu,mfd,detru,detrd,qtu,qtd,qv,ok)`:
    the adapter, then `cu_gas_cache_store_column`; it also counts the
    column's type and its `nclosed`.
  - `cu_gas_cache_store_column` rejects shapes that do not match the cache's
    levels and plume counts, takes a column's activity only from a valid
    export, and marks the column stored.
  - `logical function cu_gas_cache_complete()`: true when every column was
    stored since the last refresh. `cu_gas_cache_refreshed` stops the model
    when it is false, then keeps this refresh's census and clears the marks.
  - `cu_gas_census(counts)`: `integer counts(5)` for the last refresh:
    columns stored, deep, shallow, mid-level, layers closed.
  - `cu_gas_apply`'s failure message also names a nonpositive `m_d`.
- `tracer_transport_log_budget` adds one line per step when convective
  transport is enabled, summed over ranks:
  `[transport] census CU t=… refresh=… columns=… deep=… shallow=… midlevel=… closed=…`.
- `check_transport_budget.py --process CU` parses the census lines and takes
  `--expect-types` (each of deep, shallow and mid-level seen at least once in
  the run) and `--max-closed N`.
- `check_realized_increment.py` takes `--json OUT` (default as now) and exits
  2 instead of overwriting an existing report.
- Tests:
  - the census after storing one column of each type and one closed layer;
  - `cu_gas_cache_complete()` with every column stored, with one missing,
    and after a refresh;
  - the C2 review's cases: a shape mismatch, a one-layer shifted export, a
    downdraft rejected just past the tolerance and accepted just inside it, a
    tolerance taken per plume with two updrafts of different size, thin upper
    layers (`m_d` falling by 100 over the column), and a NaN export stored as
    invalid and inactive without a trap;
  - the checker's census parsing and both new options; the report guard.
- Commit: `physics: store new Tiedtke columns and log a plume census (#41)`.

### Task 5: option, capability, initialization and the pairing rule

- Files: `Registry.xml`, `physics/mpas_atmphys_cu_gas.F`,
  `physics/mpas_atmphys_pbl_gas.F`, the harness doubles,
  `unit/test_cu_gas.F90`, `unit/test_pbl_gas.F90`, `pbl_cases.sh`,
  `check_pbl_ysu.sh`.
- Produces:
  - `config_micm_convective_transport`, logical, default false, next to
    `config_micm_pbl_transport`. Its description names new Tiedtke, the
    default `config_conv_interval`, one OpenMP thread, and the stop at
    initialization. The PBL option's description drops "with parameterized
    convection off" and states the pairing rule.
  - `pure subroutine cu_gas_capability(convection_scheme,conv_interval,nthreads,supported,reason)`:

    | `convection_scheme` | Result |
    | --- | --- |
    | `off` | supported, not enabled |
    | `cu_ntiedtke` | supported |
    | `cu_grell_freitas` | not supported: not qualified yet |
    | any other | not supported: no MICM gas adapter for this convection scheme |

    Then, for an active scheme: a `conv_interval` other than `none` is not
    supported (not qualified yet), and more than one thread is not supported.
  - `cu_gas_init` follows `pbl_gas_init`: it returns when the option is off
    or absent, logs a no-op when no gas is transported, checks capability
    through `tracer_transport_check_capability('CU', …)`, enables for an
    active scheme, sets up the cache with one updraft and one downdraft, and
    logs the scheme and interval. `cu_gas_enabled()` returns that state.
  - `pbl_gas_capability` gains `cu_transport` (logical, the convective
    option) before `nthreads`. With a convection scheme active, PBL gas
    transport is supported only for `bl_ysu` with `cu_ntiedtke` and only when
    `cu_transport` is true. The two reasons: convective gas transport is off
    (set `config_micm_convective_transport`), or the pair is not qualified.
    `pbl_gas_init` reads the option from the configs.
- Tests:
  - `cu_gas_capability`: each row, a nondefault interval and two threads;
  - `pbl_gas_capability`: YSU with new Tiedtke on and off, MYNN with new
    Tiedtke, YSU with Grell-Freitas, and the unchanged cases with convection
    off;
  - `pbl_cases.sh` gains the key `cu_transport`; `check_pbl_ysu.sh` case
    `gate-convection` expects the new message.
- Commit: `physics: enable convective gas transport for new Tiedtke (#41)`.

### Task 6: capture in the drivers

- Files: `physics/mpas_atmphys_driver_convection.F`,
  `physics/mpas_atmphys_driver.F`, `physics/Makefile`,
  `model_doubles/mpas_atmphys_cu_gas.F`.
- Produces:
  - In the convection driver: module arrays for the wrapper's seven exports,
    allocated and released with the other new-Tiedtke arrays when
    `cu_gas_enabled()`, and passed to `cu_ntiedtke_driver` only then, as
    `driver_pbl` does for `kzq_gas_p`. After the call,
    `cu_gas_store_ntiedtke(its,ite)` stores every column with `qv_p`, and
    stops the model on an invalid export, naming the cell.
  - In `physics_driver`, inside `if(l_conv)` after the threads join:
    `if(cu_gas_enabled()) call cu_gas_cache_refreshed(xtime_s,dt_cu)`.
  - Makefile dependencies of both drivers on `mpas_atmphys_cu_gas.o`.
  - The model double gains mode `capture`: enabled, never active, and its
    `cu_gas_cache_store_ntiedtke_column` writes the raw export. At the
    refreshes listed in `CHEMPAS_TEST_CU_CAPTURE` (ordinals, comma-separated)
    each rank appends to `cu_capture.NNNN.bin` (unformatted stream; the build
    is big-endian): a header `int32 ordinal, nz, ncolumns` and `real64 time`,
    then per column with `ktype /= 0`: `int32 iCell, ktype` and `real64`
    `mfu, mfd, detru, detrd, qtu, qtd, qv, m_d` (`nz` each) and the interface
    pressure (`nz+1`). `m_d` and the pressure come from `rho_p`, `qv_p`,
    `dz_p` and `pres2_hyd_p`.
- Verify:
  - `build_model.sh ~/Data/CheMPAS-A/c3-dev/model` and
    `build_model.sh ~/Data/CheMPAS-A/c3-dev/model-doubles --doubles`.
  - `check_realized_increment.sh B <root> <doubles model>` prints PASS for
    the set `all`.
  - Disabled path: case `off` with the new model equals `base-off` bitwise in
    every field of the history and restart files.
  - `check_pbl_ysu.sh B <root> <new model>` passes, with its new gate.
- Commit: `physics: capture new Tiedtke's plumes for MICM gases (#41)`.

### Task 7: captured columns against independent references

- Files, in `testing/chemistry_transport/`:
  - `columns/ntiedtke_reference.py`: reader of the capture files; the adapter
    written again from this plan's rule, not from the Fortran; the column
    kernel in 50-digit `decimal` arithmetic with `nsub = max(1,
    ceil(courant))`. Exact fractions are not feasible for 55 layers and
    several substeps.
  - `columns/make_ntiedtke_fixtures.py CAPTURE_DIR [OUTDIR]` and
    `columns/ntiedtke_*.txt`; the `.gitignore` exception for them.
  - `measure_cu_ntiedtke.py CAPTURE_DIR --json OUT` (census part).
  - `test_ntiedtke_reference.py`: the Python adapter on Task 3's hand cases,
    and the kernel on two existing `plume_*.txt` fixtures.
  - `unit/test_cu_ntiedtke_column.F90`.
- Capture: case `capture`, the doubles model, `CHEMPAS_TEST_CU_GAS=capture`,
  `CHEMPAS_TEST_CU_CAPTURE=6,18,30`, six hours.
- Census over every captured column, written to the JSON and recorded in
  this plan: counts by type and refresh; columns the Python adapter rejects
  (must be 0); `nclosed` by level (expected only for a downdraft at the
  lowest half level); the distribution of the Courant number and of `nsub`.
  Added after the first census: faces with flux and zero plume water, by
  type, plume and level (expected only in the updraft, at the top face of the
  lowest layer of mid-level columns); and the plume-water convention, as the
  number of faces on which the exported water equals the specific humidity of
  the layer above exactly and the number on which it equals that layer's
  mixing ratio (expected: thousands, and none). Added after Task 9's first
  run: columns with exported detrainment in a layer that touches no face
  with that plume's flux, by type and plume, with the layer's offset from the
  plume's top face and the detrainment over the column's largest flux; and a
  second census, over a capture of all 30 calls.
- Fixtures, chosen by rule from the accepted columns, with a Courant number
  not within `1e-6` of an integer: the deep column with the largest Courant
  number, the deep column at the median, the deep column with the largest
  downdraft flux at the lowest half level, the shallow median, the mid-level
  column with the largest cloud-base flux, and the largest closure if any.
  Added during the stage: the shallow column with the largest Courant number
  (it takes at least five substeps), and, from the capture of all 30 calls,
  the column with the largest detrainment outside the plume over its largest
  flux.
  Format: a comment line; `nz nt nsub ktype`; `dt`; `m_d`; the interface
  pressure; `mfu`, `mfd`, `detru`, `detrd`, `qtu`, `qtd`, `qv`; `q0` rows; reference
  rows. Species as in `plume_*.txt`.
- Tests (`test_cu_ntiedtke_column`), per fixture, through
  `cu_gas_cache_store_ntiedtke_column` and `cu_gas_apply`: the type's census
  count; `nsub`; agreement within `1e-13*max|q0 row|`; mass residual
  `<= 1e-12` per call and `<= 1e-10` over 1,000 calls; the uniform profile
  within `atol 1e-20`, `rtol 1e-12`; the zero species exactly zero; the
  nonnegativity floor; species order bitwise.
- Commit: `testing: captured new Tiedtke columns against independent
  references (#41)`.

### Task 8: cuctracer, the downdraft's start and moist to dry

- Files:
  - `unit/reference/cu_ntiedtke_ctrans.F90`: Fowler's routine, verbatim from
    `PACE-DAAQ/MMM-physics` commit `cde3988` (it has no scavenging code),
    with its license and source noted beside it; `run_unit_tests.sh` compiles
    it for this test only.
  - `unit/test_cu_ctracer_reference.F90`.
  - `columns/ntiedtke_reference.py`: one-step variants of the kernel, chosen
    by switches: detrain the mixed or the entering concentration; start the
    downdraft from the environment or from a mix `a*updraft + (1-a)*env`;
    compensate a downdraft upwind or with the layer above; dry or the
    scheme's moist coordinates; the dry fractions of Task 3, none,
    environment only, or the plume water misread as a mixing ratio
    (`1/(1+qt)`).
  - `columns/make_ntiedtke_fixtures.py`: each fixture also carries a step
    `dt_x` with a Courant number of at most 0.5, so that our kernel does not
    substep and `cuctracer` does not scale the fluxes, and at that step the
    production tendency and the tendency of the variant that reproduces
    `cuctracer` (entering concentration, 10/90 start, layer above, moist).
  - `measure_cu_ntiedtke.py` (measurement part).
- Tests, per fixture except the mid-level one, which `cuctracer` skips:
  - `cu_ntiedtke_ctrans_run` at `dt_x` equals the Python variant within
    `1e-12` of the largest tendency, so each difference from it is
    understood exactly;
  - the production tendency equals its Python value within `1e-13`;
  - both conserve mass in their own coordinates;
  - the mass-weighted L1 difference between the production tendency and
    `cuctracer`'s is within the bound frozen from the measurement below
    (the largest measured value times 1.5, stated in the test).
- Measurements over every captured column, by type and species, in the JSON
  and recorded in this plan as a table of median, 99th percentile and
  largest value:
  - the L1 difference of one-step tendencies that each `cuctracer` switch
    makes on its own;
  - the same for a downdraft started 50/50 and 10/90, on columns with a
    downdraft, with the updraft-to-downdraft transfer each would add;
  - moist to dry: `|fu*(1+qv) - 1|` on faces (the departure from the
    scheme's own exchange), the reconciled entrainment and detrainment over
    the column's largest flux, and the tendency difference against no
    conversion, the environment-only form and the mixing-ratio misreading.

  The humidity terms are expected below 1 percent. A larger value is a
  finding to report before Task 9.
- Commit: `testing: cross-check the convective gas operator against
  cuctracer (#41)`.

### Task 9: qualification on the 120-km case

- Files: `check_cu_ntiedtke.sh CASE_ROOT RUN_ROOT MODEL` and
  `check_cu_ntiedtke.py` (the comparisons below, with `--self-test`).
- Cases, six hours on eight ranks unless noted, with the budget log on:

  | Case | Setting | Required |
  | --- | --- | --- |
  | `off` | no transport | From Task 6. |
  | `cu` | convective on, PBL off | Non-gas fields bitwise equal to `off`. Budget: 30 steps and 3 gases, residual `<= 1e-12` per line, accumulated `<= 1e-8`, `refresh = t`, `dt = 720`, active columns every step. Census: deep, shallow and mid-level each seen; closures only as Task 7 found. Nonnegative. `qNO2` equal to `off` within `atol 1e-20`, `rtol 1e-12`. `qNO` and `qO3` differ from `off` by more than `1e-3` relative somewhere, and the summary records where. |
  | `cu-zero` | as `cu`, `--zero NO2`, one hour | `qNO2` exactly zero at the end. |
  | `cu-ysu` | both on | Non-gas fields bitwise equal to `off`. PBL and CU budgets as above. |
  | `gate-pbl-only` | PBL on, convective off | Stops with the pairing message. |
  | `gate-mynn` | `bl_mynn`, `sf_mynn`, both on | Stops: pair not qualified. |
  | `gate-kf` | `cu_kain_fritsch`, convective on | Stops: no adapter. |
  | `gate-interval` | `config_conv_interval = '00:30:00'`, convective on | Stops: interval not qualified. |

- Then record the stage: tick C3 in [Work and tracking](#work-and-tracking)
  with the commits, the census, the measurement tables, the evidence paths
  and the models' SHA-256; set the status at the top; update the sketches in
  `convective-transport-code.md` §6 that this plan superseded.
- Commit: `testing: qualify convective gas transport with new Tiedtke on the
  120-km case (#41)`, then `docs: record C3 (#41)`.

## Verification and completion criteria

Reuse the shared `testing/chemistry_transport/` layout and checkers. Keep these
under version control: small input generators, inert and reactive mechanisms,
namelists, streams, reference data, commands and checksums. Keep large NetCDF
results in a run-data tree, with a version-controlled manifest and a per-case,
per-species summary.

| Test group | Required evidence |
| --- | --- |
| Species coverage | 0, 1, 3 and 64 transported gases. Reordered mechanisms. Noncontiguous maps with unrelated scalars between them. Bound H2O and prescribed O2 and N2 stay excluded. |
| Column physics | Hand cases and captured operators against independent references. Updraft only, downdraft, mid-level, uniform and zero gases, nonuniform `m_d`, large Courant numbers. New Tiedtke also against `cuctracer`. |
| Real scheme activation | Active columns with nonzero final mass flux and species redistribution, next to inactive columns. Inert gases, no sources, PBL gas transport off. Model completion or rainfall alone is not evidence. |
| Disabled path | With transport off, the run reproduces the same-build baseline bitwise. With it on, non-gas fields are bitwise identical to transport off. |
| Cadence and lifecycle | [Cadence](#cadence-held-operators-and-restart): call counts, stamps, chemistry between convection calls, active-to-inactive transitions, restart. |
| Coupled physics | YSU with new Tiedtke, then MYNN EDMF with Grell-Freitas: inert gases first, then LNOx and Chapman/NOx. Separate transport residuals from chemical production and loss, and check the invariants at operator boundaries. |
| Parallel | 1, 2, 4 and 8 ranks aligned by cell ID; restart against continuous; GCC/gfortran. |

Use the PBL plan's double-precision thresholds:

- closed-column relative mass residual ≤ `1e-12` per call and ≤ `1e-10` over
  1,000 calls;
- full-run accumulated transport-budget residual ≤ `1e-8`;
- uniform and permutation profiles: `atol = 1e-20 kg/kg`, `rtol = 1e-12`;
- nonnegativity allows only `-(1e-20 + 1e-12*max_column(q_initial)) kg/kg` of
  roundoff;
- serial against eight-rank, and restart against continuous:
  `atol = 1e-18 kg/kg`, `rtol = 1e-10`.

A zero species stays exactly zero, and inactive tendencies are exactly zero. Do
not loosen a threshold to hide a systematic budget error.

For every gas and process, the `config_micm_transport_budget` log and the
column tests report:

- the masses before and after, the increment and the residual;
- the extrema and the substep count;
- the active columns, the refresh time and the applied `dt`.

Reject nonfinite output, missing fields, an incomplete run, or an error on any
rank.

#41 is complete when all of the following hold:

- the declared subset passes on GCC eight-rank: new Tiedtke, Grell-Freitas with
  the listed closures, and the qualified intervals;
- unsupported selections stop clearly at initialization;
- every transported species has budget evidence;
- the result manifest and the implementation commits are recorded here.

No implementation or transport test results are claimed by this plan.
