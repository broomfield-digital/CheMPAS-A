# Implementation plan: convective transport of MICM tracers

See the [user guide and supported settings](../convective-transport.md).
The [C8 record](#c8-record) extends the coupled tests to 24 hours and
shows [redistribution by height](#vertical-redistribution).
The [C7 review](#c7-record) addresses the new Tiedtke modeling questions.
The [C6 record](#c6-record) covers coupled LNOx and Chapman/NOx on
the 120-km global case with [per-gas results](convective-transport-c6.csv).
Earlier records
cover [new Tiedtke with YSU](#c3-record), [Grell-Freitas with MYNN
updraft EDMF](#c4-record) and [cadence, restart and MPI](#c5-record).

The plan was refreshed on 2026-12-15, after `chempas-a` gained the PBL gas transport (#40,
PR #43) and was merged into this branch. The [refresh](#refresh-2026-12-15)
records what changed since the original audit of 2026-10-18. The user
confirmed all nine of its [decisions](#decisions-in-this-refresh) on
2026-12-15: the scheme order, the scope, the MYNN-EDMF pairing with
Grell-Freitas, the PBL pairing rule, the harness copy, the global test case,
the gas downdraft's starting air, how the export patch is carried and the
MMM-physics pin.
The qualification applies to the tested configurations on this branch.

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

These findings describe the tree at the December 15 refresh, before
the C2 through C4 changes. Paths are relative to `src/core_atmosphere/`.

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
- [x] C3: new Tiedtke ([Scheme stages](#scheme-stages),
  [C3 plan](#c3-plan-new-tiedtke)), 2026-12-15, commits
  `729c5693..0e63e994` and this record ([C3 record](#c3-record)); after the
  whole-branch review, its fixes `25bee266..3af10ea5`, requalified, and
  their record.
  - `config_micm_convective_transport`, capability table, capture, stamp and
    age check.
  - C3 qualified new Tiedtke at the default convection interval, alone or
    with YSU's PBL gas transport. C4 added the Grell-Freitas pair.
  - Two adapter rules were amended from captured data: zero plume water on
    a face with flux, and detrainment exported outside the plume. The
    executor of the plan (Claude) amended both and accepted the humidity
    terms above 1 percent. [C7](#c7-record) reviews those three decisions
    and the compensation of downdrafts.
  - Evidence (GCC, Orion), with run data in `~/Data/CheMPAS-A/c3-dev/`:
    - the 120-km qualification after the review's fixes, all eight cases
      PASS (186 checks), in `qual-3af10ea`, with the production model
      `model-qual3` (SHA-256
      `163e9f8948f3eb13844c8875e37ce9f76df54b7e365e5be9e56c11191bd9ac0f`),
      built from `3af10ea5`; the stage's run, `qual-0e63e994` with
      `model-qual2` (SHA-256
      `1318bc84e2b8ef75ca9bae4ae69f8f8a694dc49aa8a484bf0b5a84ff8b6349b2`),
      stays recorded;
    - censuses of 3 and of all 30 convection calls, 0 rejected columns, 0
      closures, in `census/ntiedtke_census{,_all}.{json,md}`, made again at
      `3af10ea5` as `census/ntiedtke_census{,_all}.3af10ea.{json,md}`;
    - the cross-check against `cuctracer`, in
      `census/ntiedtke_measurements.{json,md}`, made again at `3af10ea5` as
      `census/ntiedtke_measurements.3af10ea.{json,md}`;
    - at `3af10ea5`: Fortran unit suite 17 of 17, and Python self-tests 7 of
      7 (`test_*.py`) plus the checker's own (66 scenarios).

    The other models are listed under [Models](#models).
  - Carried into C4 from the C3 reviews, none of it blocking:
    - have the convection driver check the scheme's `errflg` after the call.
      It never does, for any scheme. Since `25bee266` the new Tiedtke wrapper
      returns before the scheme runs when only some of its seven plume
      exports are present, so that error would skip convection silently. It
      cannot occur today: the driver allocates all seven together;
    - give the global cell ID in the stop message for a rejected column (the
      convection driver has only the rank-local index at hand);
    - split `measure_cu_ntiedtke.py`, `columns/ntiedtke_reference.py` and
      `check_cu_ntiedtke.py` when C4 extends them, and give the census's
      side and distance logic and the measurement mode a committed test;
    - share one OpenMP reason string between `mpas_atmphys_cu_gas.F` and
      `mpas_atmphys_pbl_gas.F`, one `inert.yaml` rewrite among the three
      harness scripts, and the helpers that `check_cu_ntiedtke.py` nearly
      duplicates from `check_pbl_ysu.py`;
    - small test and harness items: the humid hand case's absolute
      tolerance in `test_cu_gas.F90`; the export test's check that is empty
      in the lowest layer; two duplicated plume-count cases; the fixture
      regeneration test's failure message, which shows only the first 60
      characters of a differing row; `json.dumps(default=int)` in the
      measurement mode; the full `Column` built per record in the maker's
      scan; expected messages printed by two negative-path self-tests.
- [x] C4 completed on 2026-12-16. Grell-Freitas deep and shallow with
  MYNN updraft EDMF passed the [global qualification](#c4-global-qualification).
  C4 also added the new Tiedtke error check and global cell IDs, shared the
  OpenMP message, and separated the common decimal reference and reporting
  code. The C3 measurement and other nonblocking cleanup items remain open.
- [x] C5 completed on 2026-12-16. Both pairs passed the [cadence, chemistry
  interval, restart and MPI checks](#c5-record).
- [x] C6 coupled reactive qualification completed on this branch on
  2026-12-16. Both pairs passed the [eight-rank GCC runs](#c6-record).
  The [user guide](../convective-transport.md) lists supported settings.
- [x] C7 completed on 2026-12-16. The [new Tiedtke review](#c7-record)
  covers all 30 calls and the four modeling choices from C3.
- [x] C8 completed on 2026-12-17. Both suites passed the [24-hour
  runs](#c8-record) with staged NO tolerances. New Tiedtke used 720 s
  and Grell-Freitas used [360 s](#why-the-gf-day-uses-360-seconds).
- [ ] Close [NCAR #41](https://github.com/NCAR/CheMPAS-A/issues/41).
  The upstream branch predates these changes. The issue also lists
  Clang/Flang, which the refreshed qualification plan defers.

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

Written on 2026-12-15 and confirmed by the user the same day; done on
2026-12-15, see the [C3 record](#c3-record).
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
   Not borne out (see the [C3 record](#c3-record)). Over the 30 convection
   calls of six hours, 32 of 80,423 deep columns substep: 31 with two
   substeps, one with four (Courant number 3.18). Substepping is a matter of
   shallow convection: 26,042 of 314,931 shallow columns, Courant numbers up
   to 5.23, up to six substeps. Task 7 also took the shallow column with the
   largest Courant number as a fixture.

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
  tendencies read it only there; a value above that level is never revised
  or read by the scheme, and a layer with no flux on either face has no mass
  to detrain. Task 9's first six-hour run stopped on such a column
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

## C3 record

Recorded on 2026-12-15, on Orion: GCC, double precision, MUSICA on, one
OpenMP thread. Run data are under `~/Data/CheMPAS-A/c3-dev/`, on an external
drive, through an ext4 image. The
[qualification](#qualification-on-the-120-km-case) numbers come from each
run's own `summary.md`. After a rebuild and a new run, the model's row is
added to [Models](#models) and the run, with its date, to the qualification;
earlier rows and runs stay as recorded.

### Commits

| Commit | Subject |
| --- | --- |
| `729c5693` | physics: export new Tiedtke's final plumes (#41) |
| `13e59707` | docs: new Tiedtke's plume water is specific, not a mixing ratio (#41) |
| `7fd36cb3` | physics: new Tiedtke plumes as a dry gas operator (#41) |
| `70a85976` | docs: name the exported detrainment arguments detru and detrd (#41) |
| `45f4cfb2` | physics: store new Tiedtke columns and log a plume census (#41) |
| `1fdba76a` | testing: stage the 120-km global case for convective gas transport (#41) |
| `0ba2c43a` | physics: enable convective gas transport for new Tiedtke (#41) |
| `4da60d2d` | physics: capture new Tiedtke's plumes for MICM gases (#41) |
| `20649344` | testing: captured new Tiedtke columns against independent references (#41) |
| `5cc846f8` | docs: a plume face with flux and no exported water takes the environment's dry fraction (#41) |
| `dcb601c8` | physics: a plume face with flux and no exported water takes the environment's dry fraction (#41) |
| `52d20066` | testing: cross-check the convective gas operator against cuctracer (#41) |
| `12365c16` | testing: the cuctracer variant keeps the routine's masks where flux lies on them (#41) |
| `486b2f2e` | docs: exported detrainment outside the plume is not part of it (#41) |
| `dce5d967` | physics: drop new Tiedtke detrainment exported outside the plume (#41) |
| `0e63e994` | testing: qualify convective gas transport with new Tiedtke on the 120-km case (#41) |
| `25bee266` | physics: state only what the scheme shows, trim the stop message, reject a partial plume export (#41) |
| `3af10ea5` | testing: tie the fixtures to the reference, cover cuctracer's branches and the rejections, record checks not made (#41) |

The `docs` commits amend this plan; the last one before this record is
`486b2f2e`. `e3a70a6f` is this record. `25bee266` and `3af10ea5` fix the
findings of the whole-branch review of `ca54c8cf..e3a70a6f`; the `docs`
commit that follows them brings this record up to date and appends the
[later run](#later-run-after-the-final-reviews-fixes-2026-12-15).

### Models

All are built by `build_model.sh` from tracked files, each with an empty
`source.patch`.

| Build root in `c3-dev/` | Revision | SHA-256 of `atmosphere_model` | Used for |
| --- | --- | --- | --- |
| `model-base` | `ca54c8cf` | `39521c0992f409ecdf88d3873fea5e848da08bb52e4444892f99a8abacdb0c79` | `runs/base-off`, the reference from before the stage |
| `model-doubles` | `4da60d2d` | `239fb22a93fb13f801f8405d58e330eb1ad90682e10abdace8c76073785fc67b` | the captures `runs/capture-6h` and `diag-refresh13/capture-all` |
| `model-qual` | `52d20066` | `1392cba23aba5f0fd48528bf2a4de150eeac667e32f2b166d1f0cf18441a5050` | the first qualification run, which stopped (`qual-trial-12365c16`) |
| `model-qual2` | `dce5d967` | `1318bc84e2b8ef75ca9bae4ae69f8f8a694dc49aa8a484bf0b5a84ff8b6349b2` | the stage's qualification run (`qual-0e63e994`) |
| `model-qual3` | `3af10ea5` | `163e9f8948f3eb13844c8875e37ce9f76df54b7e365e5be9e56c11191bd9ac0f` | the later run after the review's fixes (`qual-3af10ea`) |

The doubles build (`build_model.sh --doubles`) replaces
`mpas_atmphys_cu_gas.F` and `mpas_atmphys_pbl_gas.F` with the test doubles in
`testing/chemistry_transport/model_doubles/`, and appends one prerequisite
line to the build tree's physics `Makefile`. Between the revisions of
`model-doubles`, `model-qual` and `model-qual2` (`4da60d2d`, `52d20066`,
`dce5d967`), the only tracked file under `src/` or the `Makefile` that
differs is `mpas_atmphys_cu_gas.F`, which the doubles build replaces.
Between `dce5d967` and `3af10ea5` (`model-qual3`), five tracked files under
`src/` differ: `Registry.xml` (two option descriptions),
`mpas_atmphys_cu_gas.F` (a comment), `mpas_atmphys_driver_convection.F` (the
stop message), `physics_wrf/module_cu_ntiedtke.F` (an error, before the
scheme runs, when only some of the seven plume exports are present) and the
MMM-physics patch README. None of them changes what the scheme exports when
all seven are present. The capture double records the exports before any
adapter runs, so both captures stay valid after the adapter changed.

`model-qual3`'s `externals-sha256.txt` lists the 41 source files of the
externals; `model-qual2`'s also listed the build products left in them by
earlier builds (`*.o`, `*.mod`), which `make clean` removes. The 41 source
hashes are equal in both.

### Qualification on the 120-km case

Two runs are recorded: the stage's, from `0e63e994`, and a
[later run](#later-run-after-the-final-reviews-fixes-2026-12-15) after the
final review's fixes. Each run's numbers come from its own `summary.md`.

- Command, from `0e63e994`, in the toolchain's environment:
  `testing/chemistry_transport/check_cu_ntiedtke.sh ~/Data/CheMPAS-A/c3-dev/global120 ~/Data/CheMPAS-A/c3-dev/qual-0e63e994 ~/Data/CheMPAS-A/c3-dev/model-qual2/build/atmosphere_model ~/Data/CheMPAS-A/c3-dev/runs/base-off`.
- Model: `model-qual2`, SHA-256 `1318bc84...`, built from `dce5d967`. At
  `0e63e994`, where the run was made, no file under `src/` and not the
  `Makefile` had changed since that build. The review's fixes changed `src/`
  afterwards (`25bee266`); the later run uses a model built after them.
- Run root: `~/Data/CheMPAS-A/c3-dev/qual-0e63e994`, with `summary.json`,
  `summary.md`, `provenance/` and `checks/`.
- Result: PASS for every case, 186 checks, exit status 0. The run took 13
  min 39 s.

| Case | Setting | Checks | Proof from its log | Wall time |
| --- | --- | --- | --- | --- |
| `off` | no transport | 27 of 27 | 30 steps, 30 convection calls; transport `F`, `F` | 4:01.56 |
| `cu` | convective on, PBL off | 43 of 43 | 30 steps, 30 calls; transport `F`, `T`; CU resolved `cu_ntiedtke`, enabled, supported | 4:06.23 |
| `cu-zero` | as `cu`, `gas_init_zero_NO2.nc`, one hour | 31 of 31 | 5 steps, 5 calls; transport `F`, `T` | 0:50.25 |
| `cu-ysu` | both on | 49 of 49 | 30 steps, 30 calls; transport `T`, `T`; both resolved, enabled, supported | 4:09.11 |
| `gate-pbl-only` | PBL on, convective off | 9 of 9 | exit 6, pairing message, no step | 0:03.27 |
| `gate-mynn` | `bl_mynn`, `sf_mynn`, both on | 9 of 9 | exit 6, pair not qualified, no step | 0:03.29 |
| `gate-kf` | `cu_kain_fritsch`, convective on | 9 of 9 | exit 6, no adapter, no step | 0:03.25 |
| `gate-interval` | `config_conv_interval = '00:30:00'`, convective on | 9 of 9 | exit 6, interval not qualified, `DT_CU = 1800`, no step | 0:03.20 |

Every case read its namelist without a record replaced by defaults. Each ran
the intended model and schemes: `cu_ntiedtke`, `bl_ysu` and
`sf_monin_obukhov_rev`, or the gate's own. Each had `DT_CU = 720` except
`gate-interval`. No case left an error log, unless it was a gate meant to
stop. Every floating-point value of every history and restart file is
finite.

Disabled path and non-gas fields:
- `off` is bitwise equal to `runs/base-off`, from the model before the
  stage, in all 14 history and all 299 restart variables.
- In `cu` and `cu-ysu`, every non-gas variable is bitwise equal to `off`:
  11 history and 296 restart variables each.

Budgets, per gas. Per line, |rel| and the column residual must be at most
`1e-12`. The accumulated `sum(|rel|)` over the run must be at most `1e-8`.

| Case | Process | Gas | Lines | max abs(rel) | max column residual | sum abs(rel) |
| --- | --- | --- | --- | --- | --- | --- |
| `cu` | CU | qO3 | 30 | `5.75e-19` | `4.31e-16` | `6.41e-18` |
| `cu` | CU | qNO2 | 30 | `4.36e-19` | `5.03e-16` | `3.65e-18` |
| `cu` | CU | qNO | 30 | `2.75e-18` | `1.19e-15` | `2.85e-17` |
| `cu-zero` | CU | qO3 | 5 | `3.42e-19` | `4.29e-16` | `5.34e-19` |
| `cu-zero` | CU | qNO2 | 5 | 0 | 0 | 0 |
| `cu-zero` | CU | qNO | 5 | `2.75e-18` | `1.16e-15` | `6.54e-18` |
| `cu-ysu` | PBL | qO3 | 30 | `3.25e-18` | `1.15e-15` | `2.89e-17` |
| `cu-ysu` | PBL | qNO2 | 30 | `2.76e-19` | `4.24e-16` | `2.39e-18` |
| `cu-ysu` | PBL | qNO | 30 | `6.14e-18` | `2.27e-15` | `6.12e-17` |
| `cu-ysu` | CU | qO3 | 30 | `5.35e-19` | `6.31e-16` | `7.47e-18` |
| `cu-ysu` | CU | qNO2 | 30 | `2.64e-19` | `4.17e-16` | `3.01e-18` |
| `cu-ysu` | CU | qNO | 30 | `2.83e-18` | `1.26e-15` | `3.36e-17` |

- Every budget line has `refresh = t` and `dt = 720`. Every census line
  has `refresh = t`; census lines carry no `dt`.
- On the CU budget lines, active columns are 16,097 to 26,572 per step. The
  PBL budget lines of `cu-ysu` count all 40,962 columns.
- The census counts deep, shallow and mid-level columns at every step:
  deep from 849 to 3,892, closures 0. At each of the 30 calls, the per-type
  counts equal those of the 30-call capture.
- No gas value falls below the nonnegativity floor at any record or in the
  restart file.
- In `cu-zero`, `qNO2` is exactly zero at both records and in the restart
  file.

Gases against `off` (relative difference `|on - off|/|off|`; level 1 is at
the ground):

| Case | Gas | Check | Result |
| --- | --- | --- | --- |
| `cu` | qNO2 | equal within `atol 1e-20`, `rtol 1e-12` | 0 values outside; largest difference `4.34e-24`, relative `4.34e-15` |
| `cu-ysu` | qNO2 | the same | 0 values outside; largest `4.76e-24`, relative `4.76e-15` |
| `cu` | qNO | differs by more than `1e-3` somewhere | largest 957 at 04:00, cell 23849, level 41 (15.3 km), 4.09 S 137.12 E; 1.02e-9 against 1.06e-12 kg/kg; above `1e-3` in 40,137 of 40,962 columns at 06:00 |
| `cu` | qO3 | the same | largest 0.769 at 06:00, cell 6317, level 41 (16.6 km), 10.08 N 82.62 E; 7.40e-8 against 3.20e-7 kg/kg; in 38,256 columns at 06:00 |
| `cu-ysu` | qNO | the same | largest 901, same place and time as `cu`; in 40,962 columns at 06:00 |
| `cu-ysu` | qO3 | the same | largest 0.768, same place as `cu`; in 40,850 columns at 06:00 |

The largest relative changes lie near 15 to 17 km. There `off` holds NO
near its initial minimum of `1e-12` kg/kg, so air carried up from lower
layers changes it by orders of magnitude. `qNO2` starts uniform at `1e-9`
kg/kg, so transport must leave it unchanged.

#### Later run, after the final review's fixes (2026-12-15)

The review's fixes changed production source (`25bee266`), so `model-qual2`
no longer matched the tree. The model was rebuilt and the qualification run
again; the run above stays as recorded. Numbers from
`qual-3af10ea/summary.md`.

- Command, from `3af10ea5` with nothing uncommitted but four untracked
  files outside the build (`CLAUDE.md`, `scripts/__pycache__/`,
  `testing/chemistry_transport/plot_supercell_baseline.py`,
  `testing/chemistry_transport/results/`), in the toolchain's environment:
  `testing/chemistry_transport/check_cu_ntiedtke.sh ~/Data/CheMPAS-A/c3-dev/global120 ~/Data/CheMPAS-A/c3-dev/qual-3af10ea ~/Data/CheMPAS-A/c3-dev/model-qual3/build/atmosphere_model ~/Data/CheMPAS-A/c3-dev/runs/base-off`.
- Model: `model-qual3`, SHA-256 `163e9f89...`, built from `3af10ea5` by
  `build_model.sh`, with an empty `source.patch`. No file under `src/` or
  the `Makefile` changed since that revision.
- Run root: `~/Data/CheMPAS-A/c3-dev/qual-3af10ea`.
- Result: PASS for every case, 186 checks, exit status 0, no check left
  unmade. The cases ran from 05:52:01 to 06:05:54 UTC on 2026-12-16
  (22:52 to 23:05 local time on 2026-12-15).

| Case | Checks | Wall time |
| --- | --- | --- |
| `off` | 27 of 27 | 4:08.22 |
| `cu` | 43 of 43 | 4:23.37 |
| `cu-zero` | 31 of 31 | 0:51.04 |
| `cu-ysu` | 49 of 49 | 4:15.85 |
| `gate-pbl-only` | 9 of 9 | 0:03.40 |
| `gate-mynn` | 9 of 9 | 0:03.18 |
| `gate-kf` | 9 of 9 | 0:03.49 |
| `gate-interval` | 9 of 9 | 0:03.24 |

Each case ran what it ran in the run above: the same time steps,
convection calls, transport line, schemes, `DT_CU` and no record replaced
by defaults. Each gate stopped with exit status 6 before any step, with the
same message.

- Budgets: every row of the budget table equals the run above, to the
  digits printed, for `cu`, `cu-zero` and `cu-ysu`, CU and PBL. The largest
  `max abs(rel)` is `6.14e-18` (`cu-ysu`, PBL, qNO), the largest column
  residual `2.27e-15`, the largest `sum abs(rel)` `6.12e-17`.
- Census: the census tables of `cu`, `cu-zero` and `cu-ysu` equal the run
  above line by line: deep from 849 to 3,892, closures 0. On the CU budget
  lines, active columns are 16,097 to 26,572 per step; the PBL lines of
  `cu-ysu` count 40,962.
- Against other runs:
  - `off` is bitwise equal to `runs/base-off` in all 14 history and all 299
    restart variables;
  - in `cu` and `cu-ysu`, every non-gas variable is bitwise equal to `off`
    (11 history and 296 restart variables each);
  - `qNO2` equals `off` within `atol 1e-20`, `rtol 1e-12`, with 0 values
    outside: largest difference `4.343e-24` (`cu`) and `4.756e-24`
    (`cu-ysu`);
  - qNO and qO3 differ from `off` by more than `1e-3` with the same largest
    values, places and times as the run above: `cu` qNO 957.1, qO3 0.7687;
    `cu-ysu` qNO 901.2, qO3 0.7684.
- Gases: no value below the nonnegativity floor; in `cu-zero`, `qNO2` is
  exactly zero at both records and in the restart file.

Beyond the summary, `check_cu_ntiedtke.py pair --all-fields` compared each
of `off`, `cu`, `cu-zero` and `cu-ysu` with the same case of
`qual-0e63e994`: every variable of `history.nc` (14) and of the restart
file (299) is bitwise identical. Reports in
`c3-dev/tmp/fixwave/sectionD/`.

### Two rules amended from captured data

Both amendments were decided by the executor of the plan (Claude) during the
run, from the scheme's source and the captured columns. The stage's
constraint is to stop and report a real column that the adapter rejects, and
to change no rule to pass. The second amendment is exactly such a case: the
rule was changed and the run made again under the user's instruction to work
through to completion. The final review checked both readings against
`cu_ntiedtke.F90`. See the [C7 review](#c7-record) for a second capture
and a trace through the scheme.

1. **Zero plume water on a face with flux** (`5cc846f8`, `dcb601c8`).
   - **The scheme.** `cuascn` zeroes the updraft's water at the lowest half
     level in columns that are not convective yet, and never sets it again.
     A mid-level column's sub-cloud ramp puts flux on the top face of its
     lowest layer, so the scheme exports zero water there.
   - **The adapter now.** A face with flux and plume water exactly zero
     takes the dry fraction of the layer the air leaves: `fe(k)` for the
     updraft's face `k+1`, `fe(k+1)` for the downdraft's. Read as water, the
     zero would make that air perfectly dry.
   - **Found by** Task 7's capture. It is the updraft's face at export index
     1 of every mid-level column, one face per column, and no other face:
     33,621 in calls 6, 18 and 30; 339,427 in all 30 calls.
2. **Detrainment exported outside the plume** (`486b2f2e`, `dce5d967`).
   - **The scheme.** It rescales its updraft detrainment rate
     (`cu_ntiedtke.F90:836-843`) and fixes it up (`:944-948`) only for
     `jk >= kctop-1`, and its own tendencies read it only there. A value
     above that level is never revised or read by the scheme, and a layer
     with no flux on either face has no mass to detrain. Where such a value
     comes from was unclear at C3. `cumastrn` calls `cuascn` once (`:618`),
     and `cuascn` zeroes `pmfude_rate` on entry (`:2028`).
     `cuctracer` also copies the rate only for `jk >= kctop-1`. The scheme
     clears the downdraft's rate itself where no flux enters a layer from
     above.
   - **The adapter now.** For both plumes, it drops exported detrainment in
     a layer that touches no face with that plume's flux. It does so before
     the scheme's closing rule, and a dropped value is not a closure.
   - **Found by** the first qualification run (`qual-trial-12365c16`, model
     `model-qual`).
     - `cu` and `cu-ysu` stopped at the 13th convection call
       (2024-10-15_02:24, rank 5, local cell 135). The store rejected
       detrainment outside the plume.
     - Over all 30 calls it occurs in 2 of 734,781 columns. Both are
       shallow, with the detrainment in the second layer above the plume
       top: 6.15 and 0.447 times the column's largest flux.
     - The three-call capture held none, which is why it was missed.
     - The census now also covers all 30 calls. The column with 6.15 is the
       fixture `ntiedtke_detrainment_outside.txt`.
   - **Consequence.** Through this adapter, the store can no longer reject
     detrainment outside the plume. An updraft detrainment exported one
     layer too high would now show only as closures. The stagger rests on
     two guards:
     - against data, the zero closure count over both captures;
     - in model runs, the qualification's `--max-closed 0`.

### Census of the captured plumes

Two captures, both by the doubles model with `CHEMPAS_TEST_CU_GAS=capture` at
`config_dt = 720`, read by `measure_cu_ntiedtke.py`:

- `runs/capture-6h`: calls 6, 18 and 30; data in
  `c3-dev/census/ntiedtke_census.{json,md}`. The six by-rule fixtures and
  every measurement below come from this capture.
- `diag-refresh13/capture-all`: all 30 calls of six hours; data in
  `c3-dev/census/ntiedtke_census_all.{json,md}`. The seventh fixture,
  `ntiedtke_detrainment_outside.txt`, comes from this capture.

Both censuses were made again at `3af10ea5`, beside the earlier files, as
`c3-dev/census/ntiedtke_census.3af10ea.{json,md}` and
`ntiedtke_census_all.3af10ea.{json,md}`. Every value of each JSON equals the
earlier one. Each markdown differs in two lines: the heading of the last
plume-water column, "equal to qv(3) and not to qv(3)/(1+qv(3))" (a match to
the mixing ratio now counts only where it is not also one to the specific
humidity; both counts are 0), and the path of the JSON in its last line. At
`3af10ea5`, `make_ntiedtke_fixtures.py` on both captures writes all seven
fixtures byte for byte as committed. The earlier files stay as the evidence
the stage rests on.

| Columns | calls 6, 18, 30 | all 30 calls |
| --- | --- | --- |
| all | 74,834 | 734,781 |
| deep | 8,599 | 80,423 |
| shallow | 32,614 | 314,931 |
| mid-level | 33,621 | 339,427 |

A call holds from 16,097 typed columns (the first, at t = 0) to 26,572 (the
last). Calls 6, 18 and 30 of the full capture equal the three-call capture
exactly.

| Item | calls 6, 18, 30 | all 30 calls |
| --- | --- | --- |
| columns the adapter rejects | 0 | 0 |
| columns continuity rejects | 0 | 0 |
| closures, updraft and downdraft | 0 and 0 | 0 and 0 |
| typed columns without flux | 0 | 0 |
| largest `|dp/(g*m_d*(1+qv)) - 1|` | `1.87e-14` | `1.95e-14` |
| faces with flux and zero plume water (all: mid-level updraft, export index 1) | 33,621 | 339,427 |
| exported water equal to `qv/(1+qv)` of the layer above within `4e-16`, export index 2: updraft faces | 28,695 of 74,834 | 289,043 of 734,781 |
| the same, downdraft faces with flux | 369 of 7,905 | 3,610 of 74,118 |
| exported water equal to `qv` of the layer above | 0 | 0 |
| columns with detrainment outside the plume (updraft; downdraft) | 0; 0 | 2 shallow; 0 |
| weak mid-level columns, largest updraft flux below `1e-9` | 15,013 | 149,481 |
| mid-level faces with flux below `1e-10`, updraft and downdraft | 218,075 and 3,558 | 2,192,988 and 32,012 |

Deep and shallow columns have no face with flux below `1e-10`. The exported
water is specific humidity, as the adapter reads it.

Courant number (largest outflow over layer mass in one model step) and
substeps:

| Type | Capture | columns | median | p99 | max | nsub: columns |
| --- | --- | --- | --- | --- | --- | --- |
| deep | 3 calls | 8,599 | 0.136 | 0.548 | 1.335 | 1: 8,595; 2: 4 |
| deep | 30 calls | 80,423 | 0.134 | 0.553 | 3.18 | 1: 80,391; 2: 31; 4: 1 |
| shallow | 3 calls | 32,614 | 0.230 | 3.394 | 5.226 | 1: 29,937; 2: 1,383; 3: 395; 4: 884; 5: 13; 6: 2 |
| shallow | 30 calls | 314,931 | 0.235 | 3.394 | 5.226 | 1: 288,889; 2: 13,731; 3: 3,915; 4: 8,257; 5: 135; 6: 4 |
| mid-level | 3 calls | 33,621 | 0.00439 | 0.185 | 0.4999 | 1: 33,621 |
| mid-level | 30 calls | 339,427 | 0.00373 | 0.188 | 0.917 | 1: 339,427 |

Largest updraft flux over the 30 calls, in kg m-2 s-1 (exported, moist):
deep 0.461, shallow 1.34, mid-level 0.188. Columns with a downdraft: deep
59,142, shallow 20,632, mid-level 8,249.

### Measurements against cuctracer

From the three-call capture only (calls 6, 18 and 30 of 30; 74,834 columns).
Data: `c3-dev/census/ntiedtke_measurements.{json,md}`. Made again at
`3af10ea5` as `ntiedtke_measurements.3af10ea.{json,md}`: every measured
value is equal. The JSON's record of each switch no longer holds the
variant's fields `coordinates` and `fractions`, which nothing read and which
are removed; its `flux_set` still names the coordinates. The markdown
differs only in the path of the JSON in its last line.

How to read the tables:
- Each entry is the mass-weighted relative L1 difference of one-step
  tendencies, `sum m_d |R_variant - R_production| / sum m_d |R_production|`,
  per column and species, as median / p99 / max.
- Species: `bottom`, `aloft` and `gradient`, as in `plume_*.txt`.
- Step: `dt_x = dt/n`, with `n` the least whole number that gives a Courant
  number of at most 0.5. Deep `n` goes up to 3, shallow up to 11,
  mid-level 1.
- Mid-level "not weak" means the 18,608 mid-level columns whose largest
  updraft flux is at least `1e-9`.

Each `cuctracer` switch on its own, over every captured column:

| Switch | Type | columns | bottom | aloft | gradient |
| --- | --- | --- | --- | --- | --- |
| detrain the entering concentration | deep | 8,599 | 0.00962 / 0.0499 / 0.180 | 0.00138 / 0.00827 / 0.0344 | 0.0102 / 0.0698 / 0.170 |
| | shallow | 32,614 | 0.0280 / 0.159 / 0.327 | 5.6e-6 / 0.113 / 0.195 | 0.0281 / 0.166 / 0.327 |
| | mid-level | 33,621 | 0.00037 / 0.134 / 0.307 | 3.0e-5 / 0.0691 / 0.156 | 2.9e-5 / 0.149 / 0.307 |
| the scheme's moist coordinates | deep | 8,599 | 0.00403 / 0.00806 / 0.00996 | 0.00093 / 0.00234 / 0.00323 | 0.00464 / 0.00810 / 0.00933 |
| | shallow | 32,614 | 0.00151 / 0.00361 / 0.00740 | 0.00087 / 0.00266 / 0.00573 | 0.00130 / 0.00405 / 0.00789 |
| | mid-level | 33,621 | 0.00178 / 0.00904 / 0.0133 | 0.00047 / 0.00263 / 0.00454 | 0.00060 / 0.00284 / 0.00993 |
| cuctracer's masks (`kctop-1`, `kdtop-1`, top layer) | all | 74,834 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| divide by at least the least flux `1e-10` | deep, shallow | 41,213 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| | mid-level | 33,621 | 0 / 1 / 1 | 0 / 0.311 / 0.315 | 0 / 9.42 / 9.65 |
| | mid-level, not weak | 18,608 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |

The least-flux switch acts only in weak mid-level columns. `cuctracer` does
not transport those: its gate skips every mid-level column.

The next table covers only the columns with a downdraft: deep 6,343, shallow
2,192 and mid-level 876. A switch that is zero without a downdraft would
only dilute the median over the other columns.

| Switch | Type | columns | bottom | aloft | gradient |
| --- | --- | --- | --- | --- | --- |
| compensate a downdraft with the layer above | deep | 6,343 | 0.305 / 0.405 / 0.406 | 0.740 / 0.868 / 0.903 | 0.0327 / 0.0594 / 0.0842 |
| | shallow | 2,192 | 0.202 / 0.390 / 0.405 | 0.500 / 0.790 / 0.847 | 0.0721 / 0.0968 / 0.109 |
| | mid-level | 876 | 0.266 / 0.450 / 0.450 | 0.0597 / 0.772 / 0.836 | 0.0566 / 0.106 / 0.118 |
| the lowest-layer correction at `dt_x` | all three | 9,411 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| downdraft started 0.5 updraft + 0.5 environment | deep | 6,343 | 0.0499 / 0.129 / 0.150 | 0.00324 / 0.103 / 0.115 | 0.0640 / 0.113 / 0.189 |
| | shallow | 2,192 | 0.0757 / 0.139 / 0.150 | 0.00837 / 0.114 / 0.213 | 0.110 / 0.160 / 0.228 |
| | mid-level | 876 | 0.0613 / 0.150 / 0.150 | 0.0200 / 0.123 / 0.142 | 0.0985 / 0.157 / 0.180 |
| downdraft started 0.1 updraft + 0.9 environment | deep | 6,343 | 0.00997 / 0.0259 / 0.0300 | 0.00065 / 0.0206 / 0.0230 | 0.0128 / 0.0226 / 0.0377 |
| | shallow | 2,192 | 0.0151 / 0.0278 / 0.0300 | 0.00167 / 0.0228 / 0.0427 | 0.0220 / 0.0320 / 0.0455 |
| | mid-level | 876 | 0.0123 / 0.0300 / 0.0300 | 0.00401 / 0.0245 / 0.0284 | 0.0197 / 0.0314 / 0.0360 |

- **The "layer above" switch.** It changes the flux by
  `Nd(f)*(q(f) - q(f-1))` on every face `f` with downdraft flux, whether
  the net motion there is ascent or subsidence. Production compensates the
  downdraft upwind, with `q(f-1)`.
- **The "lowest-layer correction" rows.** They are zero by construction at
  the cross-check step: at `dt_x` no layer can be emptied, so the
  correction never fires. Within `cuctracer` it changes no column either.
- **Transfer from a mixed start.** Measured as the updraft-to-downdraft
  transfer over the updraft flux on the start face:
  - 50/50 start: median 0.096 to 0.134, max 0.49;
  - 10/90 start: median 0.019 to 0.027, max 0.098.

`cuctracer` as a whole against production, on the columns it transports.
Its gate skips 3,655 of the 32,614 shallow columns and every mid-level
column:

| Type | columns | bottom | aloft | gradient |
| --- | --- | --- | --- | --- |
| deep | 8,599 | 0.298 / 0.431 / 0.474 | 0.686 / 0.865 / 0.906 | 0.0397 / 0.124 / 0.196 |
| shallow | 28,959 | 0.0385 / 0.350 / 0.457 | 0.00225 / 0.648 / 0.847 | 0.0401 / 0.174 / 0.328 |

The largest value, 0.906478, sets the Fortran cross-check's frozen bound at
1.5 times it, 1.35972.

**The largest difference from `cuctracer` is its compensation of
downdrafts.** On its own that switch gives deep aloft 0.903. Production
compensates upwind and `cuctracer` with the layer above. Which one to use
is an open design question for the user. This stage did not change it.

What `cuctracer` would do at the model step `dt = 720` s, beyond its gate:
- it scales the fluxes (`zmfs < 1`) in 3 of the 8,599 deep columns, down to
  a factor of 0.635;
- it scales them in 2,343 of the 28,959 shallow columns it transports, down
  to 0.267.

Production substeps instead.

### Humidity terms

These come from the three-call capture, measured by Task 8. The plan
expected them below 1 percent and made a larger value a finding to report
before Task 9. Three terms are larger than 1 percent: the face statistic
on weak mid-level faces, the tendency against the environment-only form in a
weak mid-level column, and the tendency against no conversion. The executor
of the plan (Claude) accepted them at that gate, for the reasons given below
the table, and went on. C7 extends this measurement to all 30 calls.

| Term | Largest | Below 1 % |
| --- | --- | --- |
| face statistic `|fu*(1+qv) - 1|`, faces with moist flux `>= 1e-10` | 0.998 % (deep updraft) | yes |
| the same, mid-level faces with moist flux `< 1e-10` | 1.91 % unweighted (downdraft); weighted by the face's flux over the column's largest, 0.772 % (updraft) | no, unweighted |
| reconciled detrainment, over the column's largest moist flux | 0.711 % (mid-level updraft) | yes |
| reconciled entrainment, over the column's largest moist flux | 0.470 % (mid-level updraft) | yes |
| tendency against the environment-only form | mid-level 1.31 % (a weak column, largest flux `1e-10`); mid-level not weak 0.904 %; deep 0.602 %; shallow 0.476 % | no, in a weak mid-level column |
| tendency against plume water misread as a mixing ratio | 0.094 % | yes |
| tendency against no conversion | deep 2.02 %, shallow 2.16 %, mid-level 2.46 % | no |

- The face statistic is the departure from the scheme's own exchange. Its
  deep-updraft maximum, 0.998 %, lies just below the line.
- The tendency against no conversion is the size of the conversion itself:
  the plume's and the environment's dry fractions differ from 1 by the
  specific humidity of the air. At the deep and shallow median it is 1.1 to
  1.6 %; at the largest, 1.8 to 2.5 %. These are the values as measured.

### Modeling questions at C3

The executor of the plan (Claude) took the first three during the stage. The
final review found them sound against the scheme's source. The [C7
review](#c7-record) records the choices retained for this implementation.

1. **The zero plume-water rule**
   ([Two rules amended](#two-rules-amended-from-captured-data), 1). A face
   with flux and plume water exactly zero takes the dry fraction of the
   layer the air leaves.
2. **The rule that drops detrainment outside the plume** (the same
   subsection, 2). For both plumes, exported detrainment in a layer that
   touches no face with that plume's flux is dropped before the closing
   rule. Its cost if wrong: a real detrainment above the plume top would be
   ignored silently. The model neither stops nor counts it; only the
   offline census of a capture (`measure_cu_ntiedtke.py`) counts such
   columns.
3. **The humidity gate** ([Humidity terms](#humidity-terms)). Three terms
   larger than 1 percent were accepted, and the stage went on to its
   qualification.

The fourth question concerned **the compensation of downdrafts**.
Production compensates each plume upwind. `cuctracer`, and
the scheme's own heat and moisture transport, compensate with the net flux
with the layer above. It is the largest difference from `cuctracer`
([Measurements against cuctracer](#measurements-against-cuctracer)). This
stage did not change it.

### Not verified in C3

- No comparison with observations; no physical validation.
- Restart, other rank counts and other convection intervals belong to C5.
- The face that detrained air leaves through (`fuo`, `fdo` in the adapter)
  rests on a reading of the scheme. No data test it.
- The measurement mode of `measure_cu_ntiedtke.py` has no automated test.
- The measurements cover 3 of the 30 calls.

## C4 record

On 2026-12-16, `d0350106` added the Grell-Freitas adapter and MYNN
updraft EDMF pairing. `55205919` added the capture, reference and model
tests. Review led to `5a281924`, which preserves the arithmetic of
the existing new Tiedtke adapter. The
[scheme notes](convective-transport-code.md#67-grell-freitas-export-c4)
describe the faces, limiters and dry-air conversion.

### Scope and choices

- Grell-Freitas uses `config_gfconv_closure_deep = 0` and
  `config_gfconv_closure_shallow = 8`. The convection interval is
  `'none'`. The adapter applies the two updrafts and deep downdraft
  together, once per step. It uses the final feedback mask and both
  factors from `neg_check` for the deep plumes.
- The coupled run uses `bl_mynn`, `sf_mynn`, `config_mynn_edmf = 1`
  and `config_mynn_edmf_dd = 0`. The post-chemistry order stays PBL
  then CU. Gas concentrations are rebuilt from the current environment
  at each substep. Downdrafts start from environmental air. Each plume
  has its own upwind compensating flow, as in C3.
- The first coupled test caught a negative MYNN updraft. In the pinned
  `DMP_mf`, positive virtual heat flux can launch updrafts while
  sensible heat flux is negative. The surface heat limiter can then
  reverse the entire plume area. C4 treats this as zero available
  upward area for passive gases. It reports these columns as
  `reversed` in the budget log. Local diffusion remains available. The
  meteorological fields retain MYNN's signed result. The scheme test
  reproduces this condition with a moist convective column and tests
  the export with and without gas transport. An isolated negative face,
  a mixed-sign profile, or a nonzero mixing fraction in a reversed
  profile fails the gas operator checks.
- This treatment of the heat limiter and the dry conversion are
  modeling choices. The tests establish numerical behavior and
  conservation. Physical validation against observations, the
  [C3 questions](#modeling-questions-at-c3), C5
  cadence and restart comparisons, and C6 reactive chemistry remain
  separate. Scavenging and wet deposition remain out of scope.

### Inputs and builds on this Mac

The local data root is `~/Data/CheMPAS-A/c4-dev`. This run regenerated
the 120-km case on Apple silicon with GCC/gfortran 16.2, double
precision, MUSICA, eight MPICH ranks and OpenMP off.
`environment.sh` in the data root selects the local toolchain, GNU
utilities and the NetCDF library path. Multiple PIO writers stalled at
the first history record on this Mac. The baseline and all comparisons
used one I/O task with all eight compute ranks.

The grid and static archives came from the
[MPAS mesh server](https://www2.mmm.ucar.edu/projects/mpas/atmosphere_meshes/).
The [NOAA GFS analysis](https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.20241015/00/atmos/gfs.t00z.pgrb2.0p25.f000)
is for 2024-10-15 00 UTC. The GRIB file also matched the object ETag
`f021b72dedd709c68be7873ced7d3b42` by MD5. WPS 4.6.0 ungrib and the
MPAS initializer produced 40,962 cells, 55 layers and a 30-km model
top. All 111 floating-point init fields were finite. The interpolation
produced 1,108 negative water-vapor values in 498 cells. The init file
was left intact. As in C3 the physics interface uses
`qv_p = max(0.,qv)`. The seven missing hydrometeor fields in the GFS
initialization were reported on startup in the baseline and test runs.

| Input | SHA-256 |
| --- | --- |
| `x1.40962.tar.gz` | `37a423f0bbb1cfdfdc22bc0ef2fab41218ae9453932f89603a1d18bcbec7675e` |
| `x1.40962_static.tar.gz` | `bbe83893c0cb347f3b6fae497c11cde7bef42e1cd0a6fc7db3a961ca3e4f9266` |
| `gfs.t00z.pgrb2.0p25.f000` | `ef8de6a32fbf68dbca76841f100c7dfa3c0f636dce83d151f423a837ba4129eb` |
| `x1.40962.graph.info.part.8` | `f56e75e1f408b632fd5cd22ad05cc59fdbb54daf1e2f8f3d6298147a1e7f577b` |
| `gas_init.nc` | `fc4b01f623fd4239882a4f41ddce1fac0c27d380b7cf769de96059fe23ff1c20` |
| `gas_init_zero_NO2.nc` | `85f029409694fca4c824a823b012c8a7825a27a78fef8c7f7a547da9e31115c4` |
| `inert.yaml` | `ab272d94e7de78ffafbb7d01492a3a194cab2660a6331baf397b25695a4eca8c` |

The input records are in `global120/provenance/`. The run's
`provenance/thompson-sha256.txt` identifies the four double-precision
Thompson tables. The staging helper runs the build's `build_tables`
once if the model directory lacks the tables. It rejects incomplete
sets.

| Build | Revision | SHA-256 of `atmosphere_model` |
| --- | --- | --- |
| `baseline` | `9d39cf50` | `c4d758291a2204080c63d16bf38a2a90abde4e85084a935e07a99aef6d69eb99` |
| `model-final` | `55205919` | `74911d7964f3cff7cb20f849865fc2c7ff8cf596082c68b05b0db3f71ce845bf` |
| `capture-final` with test doubles | `55205919` | `3cfbc71bd5823baa98c500e7ca0c8b2abb230771c6dc37df107c76a6031c55bc` |
| `model-compat` | `5a281924` | `fe3f19c1ce381b719e257402f57017594760c56a8a8cd6b2f1b255bdcce78c43` |

The first qualification (`qual-gf`) used the `gf2` development build before the
commits. Its `provenance/source.patch` records the changes from
`9d39cf50`. A clean rebuild from `55205919` produced a byte-for-byte
identical production executable (`cmp`). Each build in the table has an
empty `provenance/source.patch`. At the build of `5a281924` only
these two plan documents had uncommitted changes.
The disabled reference was `runs/baseline-1io`. The clean capture build
regenerated all four Thompson tables and all eight rank files in
`runs/capture-final`. They matched the baseline tables and the original
`runs/capture2` rank files byte for byte. The regenerated `gf_columns.txt`
also matched the tracked file byte for byte.

### Review of the existing new Tiedtke pair

For an additional one-hour regression test, `runs/nt-base` and
`runs/nt-current` used the same 120-km inputs with new Tiedtke, YSU
and both gas transports enabled. At `55205919`, replacing the scalar
dry-air calculation with an elemental function changed some gas
values by up to seven units in the last place. The largest relative
change was `1.06e-15`. All other fields matched exactly.

Commit `5a281924` restored the original scalar loop and confined the
elemental calculation to Grell-Freitas. The one-hour repeat
(`runs/nt-compat`) matched all 14 history variables and all 299
restart variables, including gases, bit for bit against `nt-base`.
The checks are in `logs/nt-compat.log` and `logs/nt-compat-pair.log`.
The capture model substitutes a test double for the changed module.

### C4 column verification

The one-hour capture sampled calls 1, 3 and 5 on every rank, including
inactive cells. The reader checked 122,886 column records for finite
fields, valid signs, moist continuity and agreement with the activity
mask. The largest face correction from moist to dry flux was 2.216%.
`make_gf_fixtures.py` selects the strongest flux in each class, ranks
mixed columns by the weaker updraft, and retains one inactive column.
The five gas profiles are a surface pulse, an elevated pulse, a
gradient, a uniform profile and exact zero.

| Column | Rank / call / local cell | Substeps | Max error divided by peak initial value | Mass residual, one call | Mass residual, 1,000 calls |
| --- | --- | ---: | ---: | ---: | ---: |
| Deep only | 1 / 5 / 4620 | 3 | 2.757e-16 | 1.734e-16 | 2.608e-16 |
| Shallow only | 7 / 1 / 1133 | 1 | 1.379e-16 | 1.922e-16 | 4.409e-16 |
| Combined | 0 / 5 / 150 | 1 | 2.757e-16 | 4.759e-16 | 1.189e-15 |
| Strong downdraft | 7 / 3 / 2722 | 3 | 1.551e-16 | 3.013e-16 | 7.532e-16 |
| Inactive | 0 / 1 / 2 | 1 | 0 | 0 | 0 |

The 50-digit reference computes dry entrainment and layer budgets
independently. Fortran reproduced the substeps and stayed within
`1e-13` of each nonzero profile's initial peak. Permuting the gases
was bitwise invariant. The inactive refresh cleared the preceding
active operator. The zero species remained exactly zero.

Before and after the compatibility fix, all 880 checks across 19
Fortran test programs passed (`logs/unit-final.log` and
`logs/unit-compat.log`). The eight Python test scripts passed, including
73 synthetic scenarios for the global checker (`logs/py-compat.log`).
The two eight-rank supercell tests in `check_transport_wiring.sh`
confirmed the three-gas physics map and exclusion of bound H2O
(`logs/wiring-compat.log`).

### C4 global qualification

The final run at `5a281924` passed **296 checks in 11 cases**, with
no comparison omitted. The cases ran from 01:50:56 to 01:58:06 UTC
on 2026-12-17 (December 16 local time). The results are in
`qual-5a281924/summary.json`, `summary.md` and `checks/ledger.tsv`.
The first run (`qual-gf`) passed the same 296 checks. Across the four
completed integrations, every history and restart variable matched
between the runs bit for bit (`logs/c4-repeat.log`). All 380 budget
and census lines matched exactly.

All cases used `convection_permitting` with three inert gases and no
lightning or photolysis. The main runs took 30 steps of 720 s over
six hours. The zero-gas run took five steps. Each step had one
convection call and a fresh operator wherever gas transport was enabled.

| Case | Checks | Result |
| --- | ---: | --- |
| `off` | 27 | All 16 history and 340 restart variables bitwise equal to the pre-C4 baseline |
| `cu` | 74 | Convective transport alone changed NO and O3 |
| `cu-zero` | 37 | NO2 exactly zero in every history record and the restart |
| `cu-mynn` | 95 | Both NO and O3 differed from `off` and from `cu` by more than 0.001 relative somewhere |
| Seven initialization tests | 63 | Each stopped before stepping, with its expected reason |

The seven tests requested PBL transport alone, YSU with Grell-Freitas,
deep closure 1, shallow closure 0, EDMF off, MYNN downdrafts on, and
a 30-minute convection interval. Both transport runs preserved all 13
non-gas history and 337 non-gas restart fields bitwise. The largest
absolute deviation of uniform NO2 from `off` was `4.756e-24 kg/kg`.
All monitored fields were finite and all gases passed the
nonnegativity test.

The two six-hour transport runs had identical plume counts. Over
30 calls, 348,749 of 1,228,860 column visits had convection. Mixed
columns contributed to two plume counts and one gas update. MYNN's
heat limiter reversed the entire area on 11,637 visits (0.95% of
all visits).

| Columns | Minimum per step | Maximum per step | Sum over 30 steps |
| --- | ---: | ---: | ---: |
| Deep only | 244 | 986 | 24,439 |
| Shallow only | 7,357 | 11,397 | 280,557 |
| Both | 1,077 | 1,863 | 43,753 |
| Inactive | 27,354 | 31,748 | 880,111 |
| Positive MYNN updraft | 20,418 | 25,645 | 724,535 |
| Reversed MYNN limiter | 223 | 437 | 11,637 |

The table gives the maximum absolute global relative increment per
step, maximum column mass residual and sum of absolute relative
increments. They remained below the frozen limits of `1e-12`,
`1e-12` and `1e-8`, respectively.

| Case | Process | Gas | Max absolute relative increment | Max column residual | Accumulated residual |
| --- | --- | --- | ---: | ---: | ---: |
| cu | CU | qO3 | 1.55e-18 | 3.54e-16 | 1.33e-17 |
| cu | CU | qNO2 | 4.49e-19 | 3.54e-16 | 5.82e-18 |
| cu | CU | qNO | 3.52e-18 | 1.15e-15 | 3.41e-17 |
| cu-zero | CU | qO3 | 8.86e-19 | 3.29e-16 | 2.29e-18 |
| cu-zero | CU | qNO2 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| cu-zero | CU | qNO | 3.13e-18 | 9.92e-16 | 7.36e-18 |
| cu-mynn | PBL | qO3 | 2.17e-18 | 1.22e-15 | 2.14e-17 |
| cu-mynn | PBL | qNO2 | 2.02e-19 | 2.22e-16 | 1.80e-18 |
| cu-mynn | PBL | qNO | 5.49e-18 | 2.09e-15 | 4.63e-17 |
| cu-mynn | CU | qO3 | 1.38e-18 | 3.57e-16 | 1.17e-17 |
| cu-mynn | CU | qNO2 | 6.13e-19 | 3.38e-16 | 6.16e-18 |
| cu-mynn | CU | qNO | 3.36e-18 | 1.18e-15 | 3.53e-17 |

### Reproducing C4 on this Mac

Run from the repository root with the staged inputs and pre-C4
reference. The commands use the verified binaries above and create a
fresh run directory. The eight binary capture files and the model
outputs stay outside Git.

```bash
set -e
data="$HOME/Data/CheMPAS-A/c4-dev"
source "$data/environment.sh"
tests="$PWD/testing/chemistry_transport"
case_root="$data/global120"
run_root=$(mktemp -d "$data/replay.XXXXXXXX")
model="$data/capture-final/build/atmosphere_model"
source "$tests/cu_cases.sh"
stage capture suite=convection_permitting duration=01:00:00
(
    export CHEMPAS_TEST_CU_GAS=capture CHEMPAS_TEST_CU_CAPTURE=1,3,5
    run_model capture
)
python "$tests/columns/make_gf_fixtures.py" "$run_root/capture" "$run_root/gf_columns.txt"
cmp "$tests/columns/gf_columns.txt" "$run_root/gf_columns.txt"
"$tests/check_cu_gf.sh" "$case_root" "$run_root/qualification" \
    "$data/model-compat/build/atmosphere_model" "$data/runs/baseline-1io"
```

## C5 record

### Convection and chemistry clocks

The production change in `584f0a2b` uses the interval in seconds that
`physics_run_init` already resolved. With convective MICM transport
enabled and an active supported scheme, `config_conv_interval` can be
`'none'` or an interval at least as long as `config_dt`. There is at
most one convection call per model step. The two negative cases at
600 s with a 720 s step stopped at initialization with exit status 6.
The `gate-interval` cases in `check_cu_ntiedtke.sh` and
`check_cu_gf.sh` now check this limit. They replace the historical
1800 s rejection cases in C3 and C4. The closure, pairing and
single-thread rules still apply.

With transport switched off in the C4 build, the first checks followed
`L_CONV`, scheme timers and the full native heating field on every
step. The C5 controls repeat this with both `rthcuten` and `rqvcuten`.
Both tendencies change at every call and hold their bits between calls.
Convective rain matches the paired gas-transport run bitwise at every
common history time.
The table counts steps from 1. New Tiedtke uses `dt_dyn * n_cu` in its
pre- and post-processing, where `n_cu = max(nint(dt_cu/dt_dyn), 1)`.
Grell-Freitas takes `dt_dyn` for the deep and shallow calculations.
A separate local build under `c5-dev/clock-probe` printed `delt`
immediately before `cu_ntiedtke_run` and `dt` before `cup_gf`.
All eight ranks agreed in each of six one-step runs under
`c5-dev/runs/probe-*`. The production build has no probe.

| Convection interval | Native control steps | Calls on steps | New Tiedtke `delt` | Grell-Freitas `dt` | Oldest operator |
| --- | ---: | --- | ---: | ---: | ---: |
| `'none'` | 5 | 1, 2, 3, 4, 5 | 720 s | 720 s | 0 steps |
| `00:36:00` | 10 | 1, 4, 7, 10 | 2160 s | 720 s | 2 steps |
| `00:30:00` | 10 | 1, 4, 6, 9 | 2160 s | 720 s | 2 steps |

The two native integration times are properties of MPAS. Each gas
operator uses **720 s** on every step and takes new gas concentrations
after chemistry and PBL transport. The nominal convection alarm controls
its refresh. For example, the 1800 s alarm rings at 2160 s, then at
3600 s. Rounding the interval once and repeating three steps would drift.

For each coupled suite the six-hour run at 2160 s took 30 model steps,
10 convection calls and 30 chemistry solves. The two-hour default-interval
run solved chemistry on steps 3, 6 and 9. The three-hour run at 1800 s
refreshed on steps 1, 4, 6, 9, 11 and 14 and solved chemistry on steps
7 and 14. The checker reads MICM's completed solve time for each step
and checks the accumulated 2160 or 5040 s on those solves. It requires
one PBL and one CU budget per gas on every step, including skipped
chemistry steps. It also checks the exact refresh stamps, held plume
counts, uniform `qNO2` and nonnegativity. The column test changes the
bottom gas on three successive applications of one cached operator,
then replaces the active plume with a zero operator.

Across 100 coupled model steps per scheme, each process contributed 300
budget lines, one per gas per step. Each row below gives maxima over
all cases and all three gases. The accumulation is over a single case
and gas. The limits are `1e-12` for each step and column and `1e-8`
for the accumulation.

| Process | Active columns | Max absolute relative increment | Max column residual | Max accumulated residual |
| --- | ---: | ---: | ---: | ---: |
| New Tiedtke | 16097–26463 | 2.3135e-18 | 1.5477e-15 | 2.4477e-17 |
| YSU | 40962 | 4.4873e-18 | 2.0699e-15 | 4.4099e-17 |
| Grell-Freitas | 8228–13273 | 3.9290e-18 | 1.1459e-15 | 4.1241e-17 |
| MYNN | 40962 | 4.1764e-18 | 2.1961e-15 | 5.0382e-17 |

### Realized increments

The C5 harness in `9532bac6` passed 109 Python tests and all 886
checks in 19 Fortran programs, including 173 in `test_cu_gas`.
The eight-rank resting supercell used 3 s model steps and a known
source or a fixed plume in the CU double. Ten comparisons passed.
The independent calculation starts from the current profile on every
step and uses the layer dry masses. For the inert runs the table gives
the maximum error across both doubles, every gas, layer, cell and
step. The combined case uses the plume after the PBL diffusion double.

| Advection and operator | Steps | MICM solves on steps | Max absolute increment error (kg/kg) | Max relative column error |
| --- | ---: | --- | ---: | ---: |
| Monotonic, source and plume separately | 3 | 1, 2, 3 | 2.647e-23 | 1.388e-16 |
| Ordinary, source and plume separately | 3 | 1, 2, 3 | 5.294e-23 | 1.388e-16 |
| Monotonic, source and plume separately | 8 | 3, 6 | 2.647e-23 | 3.327e-16 |
| Monotonic, source and plume separately | 8 | 7 | 3.970e-23 | 3.327e-16 |
| Monotonic, PBL then CU | 3 | 1, 2, 3 | 5.294e-23 | 4.165e-16 |

Reversing the process order would exceed the layer tolerance by
1.846e-14 kg/kg. The tenth comparison enables NO2 photolysis and uses
a matching run with both doubles off to obtain the post-chemistry gas
on the first step. Applying the plume to that state passed. A tendency
from the pre-chemistry gas would exceed tolerance by at least
4.69e-16 kg/kg. This isolated test leaves coupled reactive chemistry
to C6.

The saved `c5-dev/realized` histories use lossless NetCDF-4 classic
compression. Dimensions, attributes and every variable's data bits
were compared with the original outputs. Rechecking the compressed
files reproduced the ten JSON reports byte for byte.

### Restart

Each six-hour run wrote checkpoints at 03 and 06 UTC. Starting again at
03 UTC, a common convection and radiation boundary with chemistry every
step, reproduced every history field bitwise at 04, 05 and 06 UTC for
both suites. The first step rebuilt the operator from the checkpoint.
The gas arrays in the checkpoints themselves also matched the hourly
history bitwise.

The one-hour legs that wrote the 01 UTC checkpoints matched the
continuous runs bitwise. Restarting from them moved the convection
calls from 01:12 and 01:48 to 01:00 and 01:36. Radiation was on a
boundary. The table reports the maximum absolute difference from the
continuous run at 02 UTC in kg/kg. Only the aligned restart requires
bitwise equality.

| Restart off the convection boundary | qNO | qNO2 | qO3 |
| --- | ---: | ---: | ---: |
| New Tiedtke and YSU | 5.8214e-10 | 2.2747e-24 | 5.5175e-8 |
| Grell-Freitas and MYNN | 8.5853e-10 | 2.0680e-24 | 7.9494e-8 |

### MPI and evidence

The first hour of the continuous eight-rank run is the reference for
the 1-, 2- and 4-rank runs. These five steps cover the first plume,
two held steps and a second plume with a held step. The checker validates
`indexToCellID` as a permutation of 1 through 40962 and sorts each file
independently before comparing. The gas thresholds are `atol = 1e-18`
kg/kg and `rtol = 1e-10`. For both pairs the maximum absolute
difference was zero for qNO, qNO2 and qO3 at every rank count.

The extra eight-rank case gives rank 7 the 16 southernmost cells and
merges its original partition into rank 0.
The census reduction now includes `inactive_ranks`. For both schemes
exactly one rank had zero active columns on all five steps. The three
gas fields matched the original partition bitwise.

The [case and species manifest](convective-transport-c5.csv) gives the
start time in hours after 00 UTC on 2024-10-15 and each run's length.
`interval_s` is the resolved interval, including 720 for `'none'`.
The six native controls have no gas budget. For each other case
`max_abs_rel` is the largest absolute relative domain increment,
`max_residual` the largest relative column residual and `accumulated`
the sum of the absolute relative domain increments. The last column
reports the maximum absolute gas difference against `main` when the
runs are paired. The full JSON keeps every step's refresh, plume census
and active counts together with the per-species metrics and checksums.
All 994 checks passed across 26 global cases. A second pass over the
saved files reproduced the JSON and CSV byte for byte.

### Reproducing C5 on this Mac

The machine used GNU Fortran 16.2.0, double precision, MPICH 5.0.2,
one PIO writer and one thread per rank. Both builds started from
`584f0a2b`. The double build substituted the PBL and CU test modules.
The C5 input directory links to the checked C4 initial state and mechanism
and the MPAS-GOCART2G partitions. Two exploratory Grell-Freitas launches
ended in MPICH during startup while a build was running. The recorded
cases ran one model at a time and completed cleanly. The updated
`prepare_global_120km.sh` stages all three partition files for a new case.
The instrumented clock check and the double model were separate from
the production executable.

| Input or executable | SHA-256 |
| --- | --- |
| `gas_init.nc` | `fc4b01f623fd4239882a4f41ddce1fac0c27d380b7cf769de96059fe23ff1c20` |
| `inert.yaml` | `ab272d94e7de78ffafbb7d01492a3a194cab2660a6331baf397b25695a4eca8c` |
| `x1.40962.graph.info.part.2` | `073ef8a460ea02be7b184e3d902f3259aeb19dcf7eed75b56e040d093230316d` |
| `x1.40962.graph.info.part.4` | `82a54eb8875b749756e12b49166d84ef1f0ead1892af3e4c9a9181205722bfee` |
| `x1.40962.graph.info.part.8` | `f56e75e1f408b632fd5cd22ad05cc59fdbb54daf1e2f8f3d6298147a1e7f577b` |
| `polar.part.8` | `c330ab2f971d875c8c110939e56855b6b11168b0e663d9a35a75bd9af9e08778` |
| `model/build/atmosphere_model` | `4a7066646e06ace3f897b3ca048331c3c71149525e856624e70cde33828d9e46` |
| `double/build/atmosphere_model` | `cf51caf4b8a07c8a6435b94a4049bd9f62fa94f9c974b5724300d0d8da99f043` |

Run from the repository root. This checks the saved global outputs under
`c5-dev/qual` without overwriting the original report.

```bash
set -e
data="$HOME/Data/CheMPAS-A/c5-dev"
source "$data/environment.sh"
tests="$PWD/testing/chemistry_transport"
work=$(mktemp -d "$data/recheck.XXXXXXXX")
python "$tests/check_cu_cadence.py" "$data/global120" "$data/qual" \
    "$data/model/build/atmosphere_model" --check-only \
    --json "$work/cadence.json" --csv "$work/cadence.csv"
cmp "$work/cadence.csv" docs/plans/convective-transport-c5.csv
```

For a fresh qualification, use the same environment and a new work
directory. The shared runner starts one model at a time.

```bash
set -e
data="$HOME/Data/CheMPAS-A/c5-dev"
source "$data/environment.sh"
tests="$PWD/testing/chemistry_transport"
baseline="$HOME/Data/CheMPAS/lnox_pbl_20261128/baseline"
work=$(mktemp -d "$data/replay.XXXXXXXX")
"$tests/build_model.sh" "$work/model"
"$tests/build_model.sh" "$work/double" --doubles
(cd "$work/model/build" && testing/chemistry_transport/unit/run_unit_tests.sh)
python -m pytest -q -p no:cacheprovider "$tests"/test_*.py
python "$tests/check_cu_cadence.py" "$data/global120" "$work/qual" \
    "$work/model/build/atmosphere_model" --csv "$work/cadence.csv"
CHEMPAS_RI_SET=cu "$tests/check_realized_increment.sh" "$baseline" \
    "$work/realized" "$work/double/build/atmosphere_model"
```

## C6 record

On 2026-12-16 the [two supported physics pairs](../convective-transport.md#enable-a-supported-configuration)
passed the coupled GCC qualification on this branch. There were eight
runs, each on eight MPI ranks. Both LNOx and Chapman/NOx ran with PBL
and CU gas transport disabled together and then enabled together.
The [case and gas manifest](convective-transport-c6.csv) covers all
36 case and species combinations. The final checker passed 500 checks
and verified 180 process budget records across the four enabled cases.

| Commit | Contribution |
| --- | --- |
| `fb20157f` | Log the largest layer change and substep count for each process and gas |
| `dbbb4768` | Prepare the mechanisms, solar forcing and initial conditions, and record dry mass every step |
| `c48de216` | Run the initialization rejections separately, including original Tiedtke |
| `1658a152` | Run and check reactive cases, separate process budgets, and write the manifest |

### Experiments and solver sensitivity

The global case starts at 2024-10-15 00 UTC on x1.40962, with 55 layers
and a 30 km top. Each reactive case covers **one hour**. Five 720 s
steps give five convection calls, five chemistry solves and six complete
history records. The existing six-hour inert tests cover longer transport
and held operators. The reactive tests use `config_conv_interval = 'none'`.
Lightning, emissions and external sinks are off. Each pair differs only
in the PBL and CU gas switches. Both keep native physics active.

- LNOx uses `gas_init.nc` and the reactions in `lnox_o3.yaml`, including
  titration and the solar-zenith fallback for `jNO2` with maximum
  `0.01 s⁻¹`. The solar angle uses the latitude and longitude of each cell.
- Chapman/NOx uses `scripts/init_chapman_nox.py` on the GFS initial
  state and adds zero `qO1D`. The six prognostic gases include O2.
  TUV-x initializes four photolysis rates with grid coordinates and an
  hourly update interval. Its first update supplies this hour. The
  example's 45 km extension failed the top-height check on this mesh.
  The generator instead samples the TUV-x AFGL midlatitude winter
  profile (`profiles/atmosphere/atmmod.afglmw.100`) at 5 km edges from
  30 through 100 km for `legacy_static`. This is a fixed test profile.

**NO absolute tolerance matters as NO approaches zero at night.**
With the distributed mechanisms, the new Tiedtke pilots with grid
coordinates gained `9.79e-9` (LNOx) and `1.57e-6` (Chapman/NOx) in
relative domain nitrogen over the hour. PBL and CU budgets closed.
Every-step history in the LNOx pilot located the gain between the
start of the third step and the PBL input. The linked MICM solver
applies `PostSolveClamp` to negative concentrations, so a small NO
undershoot can alter nitrogen without a host clipping message. These
runs did not measure the internal pre-clamp values.

The test generator changes just the NO `__absolute tolerance` to
`1e-18` mol/m³ in the staged copies, from `1e-12` and `1e-10`
respectively. With that change the drift fell to roundoff. The checker
confirms the effective value in each log. The reaction constants,
distributed mechanisms and acceptance thresholds are unchanged.
The results below apply to those tighter copies. They do not establish
the same conservation for the shipped solver settings.

### Accounting at each boundary

At each saved time the whole-domain mass of a gas is the sum of
`areaCell * (zgrid[k+1] - zgrid[k]) * zz * rho_zz * q`. Each solve
starts from that history state. PBL covers all 40,962 columns, so its
`before` mass measures the output of chemistry. The difference gives
the chemical change in kg. The PBL and CU budgets each compare the
mass on their own active columns before and after mixing. Adding the
CU increment to the PBL output gives the whole-domain post-CU mass.
Each gas must also agree with the next history record to `1e-12`
relative after resolved transport.

For the invariants, divide each gas mass by its molar mass in kg/mol.
Both mechanisms conserve `N = NO + NO2`. LNOx conserves
`Ox = NO2 + O3`. Chapman/NOx conserves oxygen atoms,
`O + O1D + 2 O2 + 3 O3 + NO + 2 NO2`. The checker tests each invariant
across chemistry, PBL, active CU columns, the whole-domain CU update
and resolved transport. Every history record, including those with
both processes off, is also checked against the initial total. The
largest relative history drift over all eight cases was `3.50e-16`.

| Enabled pair and chemistry | Active CU columns per step | Peak CU layer change (kg/kg) | Largest relative column residual, either process | Largest sum of absolute relative increments | Largest relative invariant change at any boundary |
| --- | ---: | ---: | ---: | ---: | ---: |
| New Tiedtke + YSU, LNOx | 16,097–23,116 | 9.3403e-8 | 1.9454e-15 | 9.6505e-18 | 1.2277e-15 |
| New Tiedtke + YSU, Chapman/NOx | 16,097–23,116 | 1.6621e-6 | 2.2146e-15 | 1.0823e-17 | 1.2299e-15 |
| Grell-Freitas + MYNN, LNOx | 9,870–13,273 | 3.7296e-8 | 2.2884e-15 | 9.2032e-18 | 2.1825e-15 |
| Grell-Freitas + MYNN, Chapman/NOx | 9,870–13,273 | 5.3301e-7 | 2.1262e-15 | 6.2672e-18 | 1.1181e-15 |

Each gas moved in both processes. New Tiedtke reached four substeps,
Grell-Freitas nine, YSU one and MYNN two. The largest relative change
for any individual gas between the post-CU total and the next history
was `2.33e-15`. No saved gas was negative. The lowest intermediate CU
value was about `-3.71e-33` kg/kg, within the nonnegativity
allowance. GNU Fortran reported underflow flags on exit. The checker
found no invalid operations, overflow, division by zero, nonfinite or
missing fields, host clipping, incomplete solves or rank errors.
All 16 non-gas variables for new Tiedtke and all 18 for Grell-Freitas
were bitwise identical between each pair at all six records.

In the CSV, `nt` and `gf` identify the suites and `off` rows leave the
operator columns empty. `net_chemistry_kg` sums the separate chemical
changes. `resolved_max_rel` compares post-CU mass to the next history.
`max_on_off_kg_kg` compares each gas profile between the runs. For each
process, `max_abs_rel` is the largest absolute relative increment,
`max_residual` the largest column residual, and `accumulated` the sum
of absolute relative increments. `max_nsub` and `max_dq` are the peak
substeps and peak layer change in kg/kg.

### Regression checks

- 119 Python tests passed, including synthetic failures for the gas map,
  substeps, incomplete records and mass accounting. Review added two tests
  for the standalone budget checker. It now rejects partial or malformed
  `max_dq` and `max_nsub` fields and still accepts older logs that omit
  both throughout. The direct script sweep passed. All 890 checks in
  19 Fortran programs passed.
- The eight-rank initialization tests passed 108 checks across 12
  rejections. These cover PBL-only requests with parameterized convection,
  both crossed PBL pairings, Kain-Fritsch, original Tiedtke, each
  GF closure switch at a nondefault value, both unsupported MYNN settings and a 600 s
  convection interval on each suite. Each stopped before stepping with
  the expected message.
- The 26 archived C5 cases passed again and reproduced their CSV.
  Four fresh one-hour C6 runs reproduced the corresponding C5 histories.
  Both `native-dt` controls matched all five native fields
  at every output time. With `00:36:00` convection, both suites matched
  the `first` histories in every variable (15 and 17 respectively).
  Every previously logged budget field matched too.
- The new test-double build repeated all ten [realized-increment
  checks](#realized-increments). The largest absolute increment error
  in the inert runs was `5.294e-23` kg/kg. The active-photolysis check
  again distinguished post-chemistry application from a stale tendency.
  Rereading the saved output reproduced all ten reports. The C5 values
  agreed exactly after accounting for the changed reference path.

### Evidence and reproduction

The Mac used GNU Fortran 16.2.0, double precision, MPICH 5.0.2, one PIO
writer and one thread per rank. Both builds used `fb20157f` with clean
source and identical external source hashes. The reactive runs took
place from 02:42:39 to 02:49:57 UTC on 2026-12-17. The input preparation
was at `dbbb4768`. The runner was untracked when the runs started.
Commit `1658a152` records it and the reactive checker. The first pass had 496
checks. Review added explicit pairwise namelist checks and detection of
finite NetCDF fill values. The final 500 checks reproduced the original
CSV. Two passes on the losslessly compressed histories produced identical
JSON and CSV. Dimensions, attributes and variable bits were compared
before replacing each uncompressed history.

| Artifact | SHA-256 |
| --- | --- |
| Production model | `62831697f8b33ec8d42f459de1a99f13ace6ffd5bd76c1d19d2f35e4f7009704` |
| Test-double model | `0f7c668320bf874500b53c062e0d261e9501744e930e730bcc122fa38bd3400e` |
| `x1.40962.init.nc` | `66610a888fc9f9214cee21badf49ebbc784b0e07312136639b7ccd1d1a3ec25a` |
| `chapman.nc` | `faeed0e12b24de868a977ef4e758e63f5cba6cb99d2ad2636b89e964db71f697` |
| Staged `lnox_o3.yaml` | `0124048b4371d90994f5a7ecc06f0373ec37630eb194f6024358f9794e9928a2` |
| Staged `chapman_nox.yaml` | `1cf71bb1f41bdccb6e9af19113f645162a02598438bda659bc8737e620bcaeb1` |
| `tuvx_upper_atm.csv` | `82ee946faefb45ede1e406445e8bcf60ed0a1851a0e19a1721bb537eb4256a66` |
| `qual/inputs/sha256.json` including the partition, initial states and TUV-x data | `7bd074b56061a8f82a058c7525f6189ac2da7a8657e484add2d10d0ff28d74c5` |
| `qual/provenance/staged-sha256.txt` including namelists, streams and tables | `eafe648c1e988a315d0460929191dbc7fe27377ac891158f5ee026b84609c399` |
| `convective-transport-c6.csv` | `29fc7762ea1d272123983e8b6ca240e43fb9bfd74375deaac6a5872c9fcc59e2` |

Recheck the archived runs from the repository root on this Mac.

```bash
set -e
data="$HOME/Data/CheMPAS-A/c6-dev"
source "$data/environment.sh"
tests="$PWD/testing/chemistry_transport"
out=$(mktemp -d "$data/recheck.XXXXXXXX")
python "$tests/check_cu_reactive.py" "$data/qual" "$data/model/build/atmosphere_model" \
    --json "$out/summary.json" --csv "$out/reactive.csv"
cmp "$out/summary.json" "$data/qual/recheck.json"
cmp "$out/reactive.csv" docs/plans/convective-transport-c6.csv
```

For a fresh qualification use a new directory, the prepared global
case including `x1.40962.init.nc` and the TUV-x `data` directory.
Each driver runs one MPI job at a time. Allow about 30 GiB of free space
for a fresh run with uncompressed histories. The local paths below use
the C4 global inputs and the PBL supercell installation.

```bash
set -e
data="$HOME/Data/CheMPAS-A/c6-dev"
source "$data/environment.sh"
tests="$PWD/testing/chemistry_transport"
global="$HOME/Data/CheMPAS-A/c4-dev/global120"
baseline="$HOME/Data/CheMPAS/lnox_pbl_20261128/baseline"
work=$(mktemp -d "$data/replay.XXXXXXXX")
"$tests/build_model.sh" "$work/model"
"$tests/build_model.sh" "$work/double" --doubles
model="$work/model/build/atmosphere_model"
(cd "$work/model/build" && testing/chemistry_transport/unit/run_unit_tests.sh)
python -m pytest -q -p no:cacheprovider "$tests"/test_*.py
"$tests/run_cu_qualification.sh" "$global" "$work/qual" "$model" "$baseline/data"
"$tests/check_cu_ntiedtke.sh" "$global" "$work/gate-ntiedtke" "$model" --gates-only
"$tests/check_cu_gf.sh" "$global" "$work/gate-gf" "$model" --gates-only
CHEMPAS_RI_SET=cu "$tests/check_realized_increment.sh" "$baseline" \
    "$work/realized" "$work/double/build/atmosphere_model"
```

The [C3 modeling questions](#modeling-questions-at-c3) were outside C6.
The qualification includes no comparison with observations, threaded execution
or Clang/Flang run. The branch under qualification is the Broomfield
Digital fork. The NCAR branch and issue have a separate integration status.

## C7 record

### New Tiedtke modeling choices

The [four questions from C3](#modeling-questions-at-c3) were reviewed
against the pinned scheme, a fresh six-hour capture and the shared plume
kernel. **Retain the existing operator for the tested configurations.**
The choices below are implementation judgments. Their physical effects
remain open to comparison with observations.

The Mac capture used the [C6 test double](#evidence-and-reproduction),
eight ranks, `config_dt = 720` and all 30 calls. The
[review results](convective-transport-c7.json) include the capture hashes,
per-call census, extrema and locations. There were 80,345 deep, 315,106
shallow and 339,185 midlevel columns, counting a cell anew on each call.
The 734,636 records all passed the adapter and continuity checks with
zero closures. The maximum relative difference between `Δp/g` and
`m_d (1 + qv)` was `1.96e-14` or less. The type counts agree at every
call with the first six hours of the C8 coupled LNOx run. C3 on Orion
had 734,781 records. The two machines selected different fixture values.
All 88 Fortran checks passed on the seven newly selected columns,
including agreement with the 50-digit reference and mass conservation
after 1,000 steps. The original fixtures remain in the repository.

1. **Use the source layer's dry fraction when plume water is unset.**
   The only zero-water faces carrying mass were at export index 1 of
   every midlevel updraft. `cuascn` clears that water before these
   columns become convective. The subsequent subcloud ramp supplies
   mass flux there. Using `1/(1 + qv)` represents the incoming
   environmental air. Interpreting the zero as completely dry air
   would increase dry mass flux on that face by up to 2.09%.
2. **Drop detached detrainment before closing the plume.** The only two
   cases were in the second layer above the final updraft top. No
   mass entered either layer through a plume face. A diagnostic build
   traced the rates after `cuascn`, just before `cuflxn` and immediately
   after it. Both columns left ascent as type 1. The cloud-depth test
   changed them to type 2. Scaling reached the incoming face at
   `kctop - 1` and left the rate at `kctop - 2` unchanged. Then
   `cuflxn` zeroed the flux above the final top. The detached rate
   survived unchanged. Its recipient layer lies outside the final
   cloud. Continue checking for other locations in offline captures.
   Production has no counter for the dropped terms.
3. **Keep the plume-specific moisture conversion and dry continuity
   adjustment.** The one-percent findings below measure differences
   between alternative descriptions of air crossing a face. Removing
   the conversion would mix total-air fluxes with dry mixing ratios.
   Replacing plume water with environmental water would lose the
   distinction between plume and source air.
4. **Keep upwind compensation for each plume.** It preserves the
   individual exchanges assumed by the shared PBL and CU kernel and
   its nonnegative substep construction. The choice adds mixing when
   plumes oppose each other. The magnitude below warrants particular
   attention for tracers with sharp vertical gradients.

The two diagnostic calls reproduced the original captured bytes on
all eight ranks. Fluxes and rates in the table are in kg m⁻² s⁻¹.
The outgoing updraft flux at these layers was zero throughout.
Layer numbers count upward from the ground.

| Call | Rank and local cell | Layer | Detached rate | Incoming after ascent | Incoming after scaling | Incoming after final mask |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 13 | 5, 135 | 20 | 0.156234 | 0.156234 | 0.033650 | 0 |
| 16 | 5, 987 | 16 | 0.132879 | 0.132879 | 0.323972 | 0 |

### Moisture sensitivity across all calls

The face statistic is `abs(f (1 + qv) − 1)` for dry fraction `f`
and source-layer mixing ratio `qv`. Its weighted form multiplies by
the face's moist flux magnitude divided by the largest in that column.
The wider sample found one above-threshold face in the stronger group
that the C3 sample missed. It was a deep updraft on call 20, rank 4,
cell 2852 at export index 17. Its weighted departure was 0.512%.
The maximum reconciliation terms relative to peak moist flux were
0.721% for detrainment and 0.475% for entrainment.

| Moist flux magnitude (kg m⁻² s⁻¹) | Faces | Raw above 1% | Largest raw | Largest weighted |
| --- | ---: | ---: | ---: | ---: |
| At least 1e-10 | 9,923,397 | 1 | 1.048% | 0.929% |
| Below 1e-10 | 2,223,250 | 9,747 | 1.959% | 0.772% |

For tendencies the statistic is
`Σ m_d |R_variant − R_reference| / Σ m_d |R_reference|` at the
initial profile. The three profiles put gas in the lowest two layers,
in layer 9 alone or in a linear gradient. Reference tendencies of zero
remained zero and are excluded from ratios. Replacing plume fractions
with environmental fractions exceeded 1% in four bottom-profile
midlevel columns, all with peak updraft below `1e-9` kg m⁻² s⁻¹.
The largest difference was 1.305%, falling to 0.918% in the remaining
midlevel group. The corresponding maxima were 0.723% deep and 0.516%
shallow. Misreading specific water as a mixing ratio changed tendencies
by at most 0.096%. Omitting conversion altogether changed them by up to
2.60%. The one-percent reporting criterion remains in force.

### Compensation and bounds

At one interface write `M` and `N` for the nonnegative magnitudes of
the updraft and downdraft dry fluxes, and `a` and `b` for the gas mixing
ratios above and below. Upward flux is positive. The compensation is
`−M a + N b`. Changing only the compensation to the form used by
Laura Fowler's `cuctracer` gives `(N − M) a`. A third choice uses the
net flux upwind, substituting `b` where `N > M`. The production flux
minus that last choice is `min(M,N) (b − a)`. Its contribution to
the tendency of half the mass-weighted sum of squared mixing ratios
is `−min(M,N) (b − a)²` at this face.

None of the 87,788 downdraft columns had a face with `N > M`, so the
two net choices agreed here. Each column was tested with a unit pulse
in each of 55 layers for all three rules, holding the dry plumes and
production substep count fixed. The full-step response matrix is the
substep matrix raised to that count. All 4,828,340 pulses per rule
stayed within the bounds tolerance. The largest relative mass error
was `7.78e-16` or less and the uniform error at most `8.89e-16`.
The differences in initial tendencies are much larger.

| Downdraft group | Columns | Bottom | Layer 9 | Gradient |
| --- | ---: | ---: | ---: | ---: |
| Deep | 59,031 | 27.05 / 40.57 | 65.75 / 92.07 | 2.89 / 9.41 |
| Shallow | 20,515 | 16.80 / 40.49 | 42.48 / 93.49 | 6.02 / 10.97 |
| Midlevel | 8,242 | 16.42 / 45.05 | 28.80 / 83.63 | 6.18 / 12.07 |

Each entry gives the aggregate and maximum relative tendency difference
in percent for net versus per-plume compensation. The aggregate divides
summed numerators by summed denominators over columns with nonzero
reference, without horizontal area weighting. These ratios describe
the isolated operator on prescribed gradients. They cannot predict a
percentage change in the atmospheric gas burden.

A hand test also covers opposing flow outside this sample. For three
unit-mass layers, `M = 0.25`, `N = 1` on both interior faces, a middle
pulse `[0,1,0]` and a 0.5 s step, compensation from above gives
`[−0.375,1.375,0]`. Net upwind gives `[0,0.625,0.375]` and per-plume
upwind gives `[0.125,0.375,0.5]`. All conserve mass. The comparison
isolates a single switch. The full `cuctracer` has its own gate,
fluxes and limiting rules.

The study uses `199ea916` for the switches, `f449f69e` for the dry-mass
and face-count checks and `ebf4fc24` for the isolated trace build.
The trace executable had SHA-256
`949450bbffec4250cc99e0e990e90cc96e052a4d1fcb5bd53b49b1381554573f`.

### Reproducing C7 on this Mac

Use the C6 test-double build and C4 global case. Start in the repository
root in Bash. The first block rechecks the archived capture. The fresh
commands below use the same variables.

```bash
set -e
data="$HOME/Data/CheMPAS-A"
source "$data/c6-dev/environment.sh"
tests="$PWD/testing/chemistry_transport"
double="$data/c6-dev/double/build"
archive="$data/c7-dev/runs/capture"
work=$(mktemp -d "$data/c7-dev/recheck.XXXXXXXX")
(cd "$archive" && sha256sum --check --quiet staging.txt && sha256sum --check --quiet capture.txt)
OPENBLAS_NUM_THREADS=1 python "$tests/review_cu_ntiedtke.py" "$archive" --json "$work/review.json"
cmp "$work/review.json" docs/plans/convective-transport-c7.json
```

For a fresh capture and the separate trace, allow space for the MPI
streams, two histories and a private copy of the build.

```bash
source "$tests/cu_cases.sh"
case_root="$data/c4-dev/global120"
run_root="$work"
model="$double/atmosphere_model"
unset CHEMPAS_TEST_PBL_GAS
export CHEMPAS_TEST_CU_GAS=capture
stage capture suite=mesoscale_reference duration=06:00:00 history=day restart_interval=none ranks=8
export CHEMPAS_TEST_CU_CAPTURE=$(seq -s, 1 30)
run_model capture
OPENBLAS_NUM_THREADS=1 python "$tests/review_cu_ntiedtke.py" "$work/capture" --json "$work/fresh.json"
"$tests/build_cu_trace.sh" "$double" "$work/trace-build"
model="$work/trace-build/atmosphere_model"
stage trace suite=mesoscale_reference duration=03:12:00 history=day restart_interval=none ranks=8
export CHEMPAS_TEST_CU_CAPTURE=13,16
run_model trace
unset CHEMPAS_TEST_CU_GAS CHEMPAS_TEST_CU_CAPTURE
grep 'C7 ' "$work/trace/run.out"
```

Read the two selected calls and reconstruct the original three-call
sample with the repository's binary layout. The comparison requires
matching exports on all eight ranks.

```bash
PYTHONPATH="$tests" python - "$work" <<'PY'
from pathlib import Path
import sys
import numpy as np
from measure_cu_ntiedtke import nr

root = Path(sys.argv[1])
(root / "subset").mkdir()
for p in nr.capture_files(root / "capture").values():
    trace = bytearray()
    with (root / "subset" / p.name).open("xb") as out:
        for i, t, nz, columns in nr.blocks(p):
            head = np.array([(i, nz, len(columns), t)], dtype=nr.HEADER).tobytes()
            if i in (13, 16):
                trace.extend(head + columns.tobytes())
            if i in (6, 18, 30):
                out.write(head + columns.tobytes())
    assert trace == (root / "trace" / p.name).read_bytes()
PY
python "$tests/columns/make_ntiedtke_fixtures.py" "$work/subset" "$work/fixtures" --all-calls "$work/capture"
(cd "$double" && CHEMPAS_UNIT_COLUMNS="$work/fixtures" testing/chemistry_transport/unit/run_unit_tests.sh test_cu_ntiedtke_column)
python "$tests/measure_cu_ntiedtke.py" "$work/subset" --measure --json "$work/measure.json"
```

The last command returns 1 for findings. Inspect the list in the JSON.
The Mac replay had 14 flags, all for the three humidity sensitivities
discussed above. The C3 Orion record has its own capture and extrema.

## C8 record

**All eight 24-hour runs passed at the timesteps below.** The eight-rank
GCC runs passed 994 checks with a relative conservation limit of
`1e-12`. The largest relative drift of any conserved family was
`5.28e-14` in the saved histories. The largest relative change at a
checked operator boundary was `5.40e-14`. All saved gas values
were nonnegative. Every gas started bitwise identical to its control
and changed with transport enabled. All 16 non-gas fields for new
Tiedtke and all 18 for Grell-Freitas remained bitwise identical to
their controls at every output.

Two settings limit the scope of this result on the 120 km global case.

- **Timestep.** Use 720 s with new Tiedtke + YSU and 360 s with
  Grell-Freitas + MYNN-EDMF. The [720 s GF pilot](#why-the-gf-day-uses-360-seconds)
  failed nitrogen conservation in resolved advection late on day one.
- **Chemistry.** The staged copies use the [C6 NO absolute
  tolerance](#experiments-and-solver-sensitivity) of `1e-18` mol/m³.
  The [nighttime box tests](#why-the-no-tolerance-matters) measure
  the nitrogen gain at looser settings.

The cases test numerical conservation and vertical redistribution.
The production model and the distributed mechanisms are unchanged.
These experiments do not establish physical accuracy against observations.

### Day-long transport budgets

This extension starts from the [C6 global inputs](#experiments-and-solver-sensitivity)
at 2024-10-15 00 UTC. Each suite ran with both chemistry mechanisms
and with both gas processes on or both off. The grid, eight ranks,
single thread, 55 layers, grid-coordinate solar forcing and mechanisms
match C6. Sources and external sinks remain off. Native physics and
resolved scalar transport run in both members of each pair. The
chemistry, PBL and convection calls run every step. The Chapman/NOx
TUV-x update interval is 3,600 s.

The model writes history at hours 0, 6, 12, 18 and 24. For each gas the
checker uses the [C6 dry mass and molar weights](#accounting-at-each-boundary)
to test both invariants at every output. The enabled cases also supply
the domain inventory after each chemistry solve, the PBL budget on all
40,962 cells, and CU on active cells. Adding the CU increment to the
post-PBL total gives the domain inventory after CU. Every interval
between those totals and the next PBL input tests **resolved transport
and the next chemistry solve together**. The first solve and last
resolved update of each six-hour interval can also be checked in
isolation using the saved histories. The four chemical changes sampled
this way cannot be summed as a daily total.

| Enabled suite | Chemistry | Steps | Active CU columns per call | Peak CU layer change (kg/kg) | Maximum column residual | Largest sum of absolute relative increments | Maximum relative invariant change |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| New Tiedtke + YSU | LNOx | 120 | 16,097–29,588 | 3.1054e-7 | 2.0486e-15 | 2.2084e-16 | 3.9558e-15 |
| New Tiedtke + YSU | Chapman/NOx | 120 | 16,097–29,588 | 5.1929e-6 | 2.4333e-15 | 2.5326e-16 | 5.4047e-14 |
| GF + MYNN | LNOx | 240 | 9,467–16,274 | 3.8707e-8 | 2.0425e-15 | 5.1687e-16 | 3.9558e-15 |
| GF + MYNN | Chapman/NOx | 240 | 9,467–16,274 | 5.9682e-7 | 2.6037e-15 | 5.1514e-16 | 3.4982e-15 |

The two chemistry runs in each suite had identical CU counts and
plume censuses on every step. The most substeps were 6 for new Tiedtke,
7 for GF, 1 for YSU and 2 for MYNN. Each gas moved in each process.
Across 6,480 per-gas PBL and CU records the largest absolute relative
increment was `8.58e-18`. The most negative intermediate value was
about `−3.71e-33` kg/kg, within the frozen roundoff floor. At the
saved boundaries the largest relative difference for a gas across
the isolated resolved step was below `1.91e-15`. The largest family
change was in new Tiedtke Chapman/NOx. The nitrogen change from the
end of CU on step 62 to the next PBL input was `4.85e-14`. The output
interval does not isolate its cause.

The [case and species table](convective-transport-c8-budgets.csv)
uses the [C6 column definitions](#accounting-at-each-boundary).
`sampled_resolved_max_rel` covers the four isolated resolved updates.
Control rows have no operator budgets.

### Vertical redistribution

After 24 hours, turning on PBL and CU gas transport together raised the
mean height of LNOx nitrogen by 152 m with new Tiedtke and 176 m with
Grell-Freitas. The lowest kilometre lost more than 2% of the global
nitrogen inventory in both cases. Ozone moved in the opposite direction
in all four experiments. Its mean height fell by 32 to 46 m.

| Physics | Chemistry | Change in mean N height (m) | N below 1 km (%) | N at or above 10 km (%) | Change in mean O3 height (m) | O3 below 1 km (%) | O3 at or above 10 km (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| New Tiedtke + YSU | LNOx | +151.8 | −2.165 | +0.669 | −44.7 | +0.155 | −0.434 |
| GF + MYNN | LNOx | +175.6 | −2.229 | +0.907 | −38.2 | +0.157 | −0.401 |
| New Tiedtke + YSU | Chapman/NOx | +1.90e-6 | −1.01e-7 | −5.87e-9 | −46.3 | +0.056 | −0.525 |
| GF + MYNN | Chapman/NOx | +9.05e-6 | −1.38e-7 | +4.14e-8 | −32.1 | +0.054 | −0.430 |

Each percentage is the signed difference within a height range, on
minus off, divided by the **global** amount of that tracer in the
corresponding transport-off case at the same time.

![Nitrogen shifts out of the lowest kilometre in LNOx. Ozone increases there in all four pairs.](convective-transport-c8.svg)

LNOx starts with nonuniform NO and uniform NO2. In Chapman/NOx both
start at a uniform 1 ppbv. The Chapman/NOx nitrogen distribution
changed by less than `1.4e-7`% of the global total in every band even
as the partition between NO and NO2 changed. At 24 hours the global
NO amounts were 3.39% and 3.19% lower than the respective controls
for new Tiedtke and GF. NO2 was 0.76% and 0.70% higher. The paired
differences include the subsequent response of chemistry and resolved
transport. They cannot separate CU from PBL or isolate the effect of
changing convection schemes across the two timesteps.

The [104 profiles](convective-transport-c8.csv) give the four output
times after initialization. Species use kg and the conserved families
use mol. For each cell, subtract the terrain height from `zgrid`,
subtract gas mixing ratios before integration, and split a layer's dry
mass in proportion to its thickness in each band. The last band includes
everything at or above 15 km. Each run's mean height is the sum of
layer inventories times their midpoint heights divided by that run's
total inventory. An independent calculation using the overlap of each
layer with each band reproduced all signed band differences within
`4.8e-15` of their global control inventories.

### Why the GF day uses 360 seconds

The first GF LNOx case with transport on **failed** at the C6 timestep
of 720 s. The final relative nitrogen gain was `3.205e-10`, above the
`1e-12` limit. The last resolved step alone added 0.11269 kg of NO
between the post-CU budget and history. The PBL and CU nitrogen changes
were below `4e-16` relative. Ox stayed within `2.32e-15` in history.

A separate diagnostic build traced the `max(0, scalar_new)` in
`atm_advance_scalars_mono_work` in
[MPAS time integration](../../src/core_atmosphere/dynamics/mpas_atm_time_integration.F).
The replay reproduced all 21 history fields bit for bit and all 720
per-gas budget records. The [51 corrections](convective-transport-c8-clip.csv)
above `1e-15` kg all occurred in NO at four cells. They totalled
1.558636 kg. Steps 118, 119 and 120 accounted for 1.011220, 0.434720
and 0.112692 kg respectively. The largest single correction was on step
118 at block 2, local cell 2124, layer 33. The raw mixing ratio was
`−3.854e-13` kg/kg. The associated reset to zero added 1.008584 kg.

The trace multiplies the negative of the raw mixing ratio by
`rho_zz_int / (rdnw × invAreaCell)` to obtain the added mass. It also
records vertical and horizontal outgoing air mass over a step divided
by the starting dry layer mass. Their sum ranged from 1.071 to 1.698
at the affected points. Above one, the upwind update used by the
limiter can export more air than the layer contains. The driver's
three dynamics splits still leave the final resolved scalar update
with the full timestep. Subtracting the measured additions from the
cumulative change across resolved transport and the next chemistry
solve left at most `4.25e-15` of initial N and `3.55e-15` of initial Ox.

This finding is distinct from the MICM clamp in the dark boxes. The
GF retest halves `config_dt` for **both** chemistries and controls.
All other GF namelist settings match the corresponding 720 s setup.
The dynamics, chemistry and convection calls therefore change cadence
together. The thresholds, MPAS advection, chemistry solver and gas
transport operators are unchanged. C6 remains a one-hour result at
720 s. No single timestep is guaranteed safe on other days or meshes.

### Why the NO tolerance matters

The [dark-box experiment](convective-transport-c8-no.csv) isolates the
nighttime chemistry in the C6 pilots. `check_cu_dark_no.cpp` uses the
installed MUSICA mechanism reader and MICM three-stage CPU Rosenbrock
solver. Both mechanisms start with 1 ppb NO and 2 ppb NO2 at 90 kPa,
at 280 or 300 K. Ozone starts at 20, 40, 60, 80 or 100 ppb. Chapman/NOx
also has an O2 mole fraction of 0.2095. Other concentrations and all
photolysis rates start at zero and the box stays dark for five 720 s
solves. Only the NO absolute tolerance varies within each sweep. The
relative tolerance is `1e-6`.

Both boxes reduce to `NO + O3 → NO2 + O2` with O2 implicit in LNOx.
Write `x` and `y` for NO and O3 in mol/m³. Then `D = y₀ − x₀` stays
constant and `dx/dt = −k x (D + x)`. For the mechanisms' rate
`k = 1.084e6 exp(−1370/T)`, the solution is
`x(t) = x₀ D exp(−k D t) / (y₀ − x₀ exp(−k D t))`.

Each step starts two solves from the same state. The internal solve
exposes the concentrations before MICM's nonnegative clamp. The public
solve advances the box. All 600 pairs reached the requested time and
every public concentration equalled `max(0, raw)`. Raw NO2 remained
nonnegative. Raw nitrogen changed by at most `2.21e-15` of initial
nitrogen per step. The sum added when negative NO was reset to zero
accounts for the observed nitrogen gain within the `1e-12` budget.
This directly observes the mechanism in the box. The global chemistry
logs do not expose pre-clamp values.

| NO absolute tolerance (mol/m³) | LNOx max relative N drift | Chapman/NOx max relative N drift | LNOx internal steps | Chapman/NOx internal steps |
| --- | ---: | ---: | ---: | ---: |
| 1e-10 | 3.36e-8 | 9.09e-6 | 740 | 506 |
| 1e-12 | 3.40e-8 | 6.56e-8 | 778 | 707 |
| 1e-14 | 1.03e-10 | 3.92e-10 | 1,663 | 1,527 |
| 1e-16 | 3.03e-12 | 2.75e-11 | 3,075 | 2,783 |
| 1e-18 | 8.45e-14 | 3.03e-13 | 4,513 | 4,058 |
| 1e-20 | 3.91e-15 | 1.83e-15 | 5,943 | 5,326 |

Each row gives the largest absolute final drift and the total solver
steps across ten boxes per mechanism. **Keep 1e-18 mol/m³ for these
qualification runs.** It was the loosest tested value that held both
mechanisms below `1e-12` in every box. At that setting the largest NO
error against the analytic solution was `6.58e-8` of initial NO or less.
There were still five LNOx and six Chapman/NOx steps with negative raw
NO. The extra solver work and the limited range of states tested argue
for leaving the distributed YAML files unchanged until a separate
accuracy and cost study covers their other uses.

### Reproducing C8 on this Mac

The branch used the [C6 models and inputs](#evidence-and-reproduction).
The global jobs used the original production executable and the staged
NO tolerance. Diagnostic builds were separate. MPI jobs ran one at a
time. Lossless compression of the archived histories preserved dimensions,
attributes and every variable bit. Codex assisted with the C7 and C8
checks, runs and records. The box diagnostic follows the CPU solver setup
in the linked MUSICA library and accesses MICM's internal solver for the
before-clamp comparison. Recheck that interface when upgrading MICM.

| Commit | Contribution |
| --- | --- |
| `0e00feb0` | Stage six-hourly output and full-day case pairs |
| `9df02996` | Compare internal and public MICM solutions with analytic dark titration |
| `489d765d` | Check per-step budgets, sampled boundaries and band inventories |
| `fe209093` | Trace the advection clamp, report all invariant failures and check both timesteps |
| `20de7a33` | Record the 51 resolved NO corrections in the pilot |
| `7990a5b8` | Subtract gas fields before integrating small paired changes |
| `240ffdaf` | Publish the budgets, vertical profiles and figure |

The eight accepted runs took place from 03:04:35 to 06:22:27 UTC on
2026-12-17. An edit to the running shell script interrupted the launch
sequence after the new Tiedtke Chapman/NOx enabled run had finished
with exit code zero. The remaining cases ran with the updated launcher.
The archived model and input hashes, staged files, exit statuses,
rank logs and complete histories passed the same checks for all cases.
The two full analyses produced byte-identical reports. The local JSON
contains the model and input hashes and each case's staged manifest,
history and rank-zero log hashes. The [budget CSV](convective-transport-c8-budgets.csv)
covers all 36 case and gas combinations.

| Artifact | SHA-256 |
| --- | --- |
| Advection trace executable | `91dfd6e98543f7bf666b3a863dc32989af613d46bbe2f132248d5755439dcf55` |
| `c8-dev/verify/summary.json` | `11f07414cae42b4ee6f59803106ba989af0a78d75977f5778712ff9fffb42af5` |
| `convective-transport-c8-budgets.csv` | `eaa18e5c0ddc73eb2e4cc5594006612c6726d5e6bf94fae0133ddcdc858b5640` |
| `convective-transport-c8.csv` | `ec3dc89f2c8a6b601afc795683942091f7dcafda1e5565d968c7b57e0d6dd34c` |

The regression suite passed 133 Python tests, 73 checker scenarios
and 890 checks in 19 Fortran programs. The shared checker changes
reproduced the C5 CSV and the C6 CSV and JSON on the archived data.

From the repository root in Bash, recheck the archive and repeat the
dark-box sweep.

```bash
set -e
data="$HOME/Data/CheMPAS-A"
source "$data/c6-dev/environment.sh"
tests="$PWD/testing/chemistry_transport"
inputs="$data/c6-dev/qual/inputs"
build="$data/c6-dev/model/build"
model="$build/atmosphere_model"
archive="$data/c8-dev"
work=$(mktemp -d "$archive/recheck.XXXXXXXX")
g++-16 -std=c++23 -O2 "$tests/check_cu_dark_no.cpp" $(pkg-config --cflags --libs musica) -o "$work/dark"
"$work/dark" micm_configs/lnox_o3.yaml micm_configs/chapman_nox.yaml > "$work/dark.csv"
cmp "$work/dark.csv" docs/plans/convective-transport-c8-no.csv
python "$tests/diagnose_cu_clip.py" "$archive/pilot/gf-lnox-on" "$archive/pilot/trace" --csv "$work/clip.csv"
cmp "$work/clip.csv" docs/plans/convective-transport-c8-clip.csv
python "$tests/check_cu_day.py" "$inputs" "$archive/day" "$model" \
    --json "$work/summary.json" --csv "$work/profiles.csv" --budgets "$work/budgets.csv"
cmp "$work/profiles.csv" docs/plans/convective-transport-c8.csv
cmp "$work/budgets.csv" docs/plans/convective-transport-c8-budgets.csv
cmp "$work/summary.json" "$archive/verify/summary.json"
python "$tests/plot_cu_day.py" "$work/profiles.csv" "$work/redistribution.svg"
cmp "$work/redistribution.svg" docs/plans/convective-transport-c8.svg
```

For a fresh qualification with these inputs, allow 15 GiB for uncompressed
histories and diagnostics. The launcher requires new case directories.

```bash
"$tests/run_cu_day.sh" "$inputs" "$work/day" "$model" \
    nt-lnox-on nt-chapman-on gf-lnox-on gf-chapman-on \
    nt-lnox-off gf-lnox-off nt-chapman-off gf-chapman-off
python "$tests/check_cu_day.py" "$inputs" "$work/day" "$model" \
    --json "$work/fresh.json" --csv "$work/fresh.csv" --budgets "$work/fresh-budgets.csv"
```

To reproduce the failed pilot and its trace, use the original 720 s
step. `diagnose_cu_clip.py` requires the uncorrected history to fail
the nitrogen check. It prints that failure and returns success only
if the separate diagnostic accounts for the discrepancy.

```bash
"$tests/build_cu_clip_trace.sh" "$build" "$work/clip-build"
source "$tests/cu_cases.sh"
case_root="$inputs"
run_root="$work/pilot"
mkdir "$run_root"
for name in gf-lnox-on trace; do
    exe="$model"
    if [[ $name == trace ]]; then exe="$work/clip-build/atmosphere_model"; fi
    stage "$name" suite=convection_permitting chemistry=lnox dt=720 model="$exe" \
        cu_transport=.true. pbl_transport=.true. budget=.true. conv_interval=none \
        history=day duration=1_00:00:00 restart_interval=none ranks=8
    run_model "$name"
done
python "$tests/diagnose_cu_clip.py" "$run_root/gf-lnox-on" "$run_root/trace" --csv "$work/fresh-clip.csv"
```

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
