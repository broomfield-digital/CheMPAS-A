# Implementation plan: convective transport of MICM tracers

Status: in progress. C2, the harness, the column kernel and the held operator,
landed on 2026-12-15 with no scheme connected (convective gas transport stays
disabled); see [Work and tracking](#work-and-tracking). The plan was
refreshed on 2026-12-15, after `chempas-a` gained the PBL gas transport (#40,
PR #43) and was merged into this branch. The [refresh](#refresh-2026-12-15)
records what changed since the original audit of 2026-10-18. Of its
[decisions](#decisions-in-this-refresh), the user confirmed seven on
2026-12-15: the scheme order, the scope, the MYNN-EDMF pairing with
Grell-Freitas, the PBL pairing rule, the harness copy, the global test case
and the gas downdraft's starting air. How the export patch is carried and the
MMM-physics pin are still proposed.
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

### Proposed (not yet confirmed)

- **The new-Tiedtke export patch** is carried like the YSU and MYNN patches:
  - hash-checked under `physics/patches/mmm-physics/`;
  - applied by `apply_mmm_patches.sh`;
  - attributed to its author and to the fork commits.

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
- [ ] C3: new Tiedtke ([Scheme stages](#scheme-stages)).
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
