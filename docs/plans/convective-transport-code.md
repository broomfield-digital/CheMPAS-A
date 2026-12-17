# Convective transport of MICM tracers: code and diagrams

[Plan](convective-transport.md) · branch `chempas-a-convect` · [CheMPAS-A #41](https://github.com/NCAR/CheMPAS-A/issues/41) · companion: [pbl-transport-code.md](https://github.com/broomfield-digital/CheMPAS-A/blob/chempas-a-pbl-complete/docs/plans/pbl-transport-code.md)

Updated 2026-12-16 for C6. Sections 6 and 7 cover the convective
adapters, their supported PBL pairs, the clocks and the tests. See the
[user guide](../convective-transport.md), [cadence, restart and MPI
results](convective-transport.md#c5-record) and [reactive qualification](convective-transport.md#c6-record).

## 1 · Legend

```mermaid
flowchart LR
    E["⚪ ON chempas-a<br/>landed with PR #43<br/>(PBL gas transport)"]:::existing
    C["🟢 ON chempas-a-convect · #41<br/>C2 through C6 implemented"]:::cu
    X["🟥 REJECTED AT INIT<br/>while gas transport is on"]:::bad
    classDef existing fill:#f3f4f6,stroke:#6b7280,color:#111827
    classDef cu fill:#dcfce7,stroke:#15803d,stroke-width:2px,color:#052e16
    classDef bad fill:#fee2e2,stroke:#b91c1c,color:#450a0a
```

## 2 · History and plan

```mermaid
%%{init: {'gitGraph': {'mainBranchName': 'chempas-a', 'showCommitLabel': true, 'rotateCommitLabel': true}} }%%
gitGraph
    commit id: "89008ed base"
    branch chempas-a-convect
    commit id: "4dac8be plan"
    commit id: "f432912 sketches"
    commit id: "3a16dd8 owns PBL gate"
    commit id: "f86a42b links"
    checkout chempas-a
    commit id: "9c7c0a3 PBL gas transport (PR #43)"
    checkout chempas-a-convect
    merge chempas-a id: "c59bb86 merge"
    commit id: "plan refresh"
    commit id: "C2 harness + kernel"
    commit id: "C3 new Tiedtke"
    commit id: "C4 Grell-Freitas + MYNN EDMF"
    commit id: "C5 cadence/restart/MPI"
    commit id: "C6 coupled + GCC qualification"
```

Each C-stage is one or more reviewable commits. The planned commits follow the
`chempas-a` convention: Fortran comments and namelist descriptions do not refer
to plan documents or the harness.

## 3 · Module map

```mermaid
flowchart TB
    subgraph chem["libchem · chemistry/musica"]
        MAP["mpas_chem_transport_map.F<br/>gas n → scalar index"]:::existing
        CI["mpas_atm_chemistry.F<br/>publishes nMicmTransport · micmTransportIndex"]:::existing
    end
    DIMS[("block % dimensions")]:::existing
    subgraph phys["libphys · physics"]
        TT["mpas_atmphys_tracer_transport.F<br/>q0 → PBL → CU · add_tend · budgets"]:::existing
        COL["mpas_atmphys_tracer_column.F<br/>m_d · budgets · capability log"]:::existing
        PG["mpas_atmphys_pbl_gas.F<br/>YSU · MYNN · stamp/age · CU gate"]:::existing
        EDMF["mpas_atmphys_pbl_edmf.F<br/>pbl_edmf_column (generic)"]:::existing
        CG["mpas_atmphys_cu_gas.F<br/>stub → capability · cache · stamp/age · apply"]:::cu
        DC["mpas_atmphys_driver_convection.F<br/>+ capture after each scheme call"]:::cu
        NTW["physics_wrf/cu_ntiedtke_pre · module_cu_ntiedtke · _post<br/>+ export pass-through, flip"]:::cu
        GF["physics_wrf/module_cu_gf.mpas.F<br/>+ CUP_gf / CUP_gf_sh exports"]:::cu
        KF["module_cu_kfeta.F · module_cu_tiedtke.F"]:::bad
    end
    MMM["physics_mmm/cu_ntiedtke.F90 @ 20250616-MPASv8.3<br/>+ hash-checked export patch (Fowler 051364f, 2da4b02)"]:::cu
    REG["Registry.xml<br/>+ config_micm_convective_transport"]:::cu

    MAP --> CI -->|add_dimension| DIMS -->|get_dimension| TT
    TT --> PG
    TT --> CG
    COL --> TT
    PG --> EDMF
    CG --> EDMF
    DC --> NTW --> MMM
    DC --> GF
    DC --> KF
    DC -->|"final Mu, Eu, Nd, Ed · active"| CG
    REG -.-> CG
    classDef existing fill:#f3f4f6,stroke:#6b7280,color:#111827
    classDef cu fill:#dcfce7,stroke:#15803d,stroke-width:2px,color:#052e16
    classDef bad fill:#fee2e2,stroke:#b91c1c,color:#450a0a
```

## 4 · One model step

```mermaid
sequenceDiagram
    autonumber
    participant CORE as atm_do_timestep
    participant PBL as driver_pbl ⚪
    participant CU as driver_convection
    participant CG as 🟢 cu_gas cache
    participant CHEM as chemistry_step
    participant GT as physics_get_tend
    participant TT as ⚪ tracer_transport
    participant ADV as advance_scalars

    CORE->>PBL: physics_driver
    opt l_pbl
        PBL->>PBL: store PBL operator · pbl_gas_cache_refreshed
    end
    CORE->>CU: physics_driver
    opt l_conv (convection alarm)
        CU->>CU: native θ, qv, qc, qi tendencies (unchanged)
        CU->>CG: capture final Mu, Eu, Nd, Ed per owned column (zero if inactive)
        CU->>CG: cu_gas_cache_refreshed(time, dt_cu)
    end
    CORE->>CHEM: chemistry_step
    Note over CHEM: scalars(:,:,:,1) now post-chemistry
    CORE->>GT: physics_get_tend(…, dt), once per step
    GT->>TT: tracer_transport_assemble
    TT->>TT: pbl_gas_begin_step(dt) · 🟢 cu_gas_begin_step(dt): stop if stale
    TT->>TT: q1 = PBL(q0, dt)
    TT->>CG: q2 = CU(q1, dt): held operator on fresh gases
    TT-->>GT: R_pbl = (q1−q0)/dt · R_cu = (q2−q1)/dt
    GT->>GT: tend_scalars(map(n)) += (R_pbl + R_cu)·rho_zz
    CORE->>ADV: RK3 · the scalar advance alone changes gas state
```

## 5 · ⚪ Landed foundation (read the code)

| File | What it provides to convection |
| --- | --- |
| `chemistry/musica/mpas_chem_transport_map.F`, `mpas_atm_chemistry.F` | `build_transport_map`: the map of independently transported gases to scalar indices, published through `block % dimensions` (`nMicmTransport`, `micmTransportIndex`). It excludes host-bound H2O and prescribed O2/N2, and rejects out-of-range, non-chemistry and duplicate indices. |
| `physics/mpas_atmphys_tracer_transport.F` | `tracer_transport_assemble_columns`: q0 → `pbl_gas_apply` → `cu_gas_apply` on scratch copies, `R_cu = (q2 − q1)/dt`, per-process budgets (`TRANSPORT_CU`). `tracer_transport_add_tend` adds `(R_pbl + R_cu)*rho_zz` once. |
| `physics/mpas_atmphys_tracer_column.F` | `column_dry_mass` (`zz*rho_zz*dz`), `column_flux_divergence`, `transport_budget_t` with `budget_accumulate`, and `tracer_transport_check_capability`, which logs and stops the model. |
| `physics/mpas_atmphys_cu_gas.F` | Landed as a disabled stub with `cu_gas_init(block, nTransport)`, `cu_gas_enabled()`, `cu_gas_active(iCell)`, `cu_gas_apply(iCell, dt, m_d, q)` and `cu_gas_finalize()`. C2 and C3 replaced its body and kept these entry points (§6.2, §6.3, §6.5). |
| `physics/mpas_atmphys_pbl_edmf.F` | `pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, q, nsub, ok)`: generic plume transport with compensation and substeps (§6.5). |
| `physics/mpas_atmphys_pbl_gas.F` | The pattern to mirror: module-memory cache per owned column, `pbl_gas_cache_refreshed(time_s, interval_s)`, `pbl_gas_begin_step(dt)`, and `pbl_gas_operator_valid(age, dt, interval)`. Its convection gate is lifted per qualified pair (§6.2). |
| `physics/apply_mmm_patches.sh`, `physics/patches/mmm-physics/` | Hash-checked MMM-physics patches (`MANIFEST`, `LICENSE`). Revert them before `checkout_externals`, which skips every external while any one has local changes. |
| `Registry.xml` | `config_micm_pbl_transport` and `config_micm_transport_budget`. C3 added `config_micm_convective_transport` next to them (§6.1). |

## 6 · 🟢 Convective code

The [C3 record](convective-transport.md#c3-record) covers new Tiedtke.
The [C4 record](convective-transport.md#c4-record) covers Grell-Freitas
and MYNN. Both use the same closed-column operator.

### 6.1 Namelist option

```xml
                <nml_option name="config_micm_convective_transport" type="logical" default_value="false" in_defaults="false"
                     units="-"
                     description="Transport every independently transported MICM gas by the final convective plumes with compensating environmental motion. Select cu_ntiedtke or cu_grell_freitas (config_gfconv_closure_deep = 0, config_gfconv_closure_shallow = 8) with one OpenMP thread. Set config_conv_interval to 'none' or at least one model step. The operator is refreshed at convection calls and applied to the current gases every model step. Convection off gives zero convective transport. Required for PBL gas transport with active parameterized convection. Unsupported configurations stop at initialization."
                     possible_values=".true. or .false."/>
```

The physics manager resolves `none` to the model step and sets the
convection alarm for explicit intervals. `cu_gas_init` uses the same
`dt_cu` and `dt_dyn` in seconds. With active convection, gas transport
requires `dt_cu >= dt_dyn`. C5 tested 720, 1800 and 2160 s at a model
step of 720 s.

### 6.2 Initialization gate

`tracer_transport_init` calls `pbl_gas_init` and then `cu_gas_init`. Both run
after `physics_init` has resolved the suite. Each checks its capability
through `tracer_transport_check_capability`, which logs
`[transport] PROCESS: resolved scheme = SCHEME, enabled = T|F, supported = T|F`.
It stops an unsupported request with
`[transport] MICM gas PROCESS transport is not supported with SCHEME: REASON`.

```mermaid
flowchart TD
    S["physics_namelist_check<br/>resolves suite → convection_scheme"]:::existing --> A{"config_micm_convective_transport"}
    A -->|".false."| Z["baseline path · R_cu ≡ 0 · bitwise"]:::existing
    A -->|".true."| B{"nMicmTransport == 0"}
    B -->|"yes"| Z2["logged no-op"]:::existing
    B -->|"no"| C{"convection_scheme"}
    C -->|"off"| Z3["supported · nothing transported"]:::cu
    C -->|"cu_ntiedtke"| I{"dt_cu ≥ dt_dyn"}
    C -->|"cu_grell_freitas"| G{"deep = 0 and shallow = 8"}
    G -->|"yes"| I
    G -->|"no"| F1["fatal · unsupported closure"]:::bad
    C -->|"any other"| F2["fatal · no adapter"]:::bad
    I -->|"no"| F4["fatal · interval shorter than a model step"]:::bad
    I -->|"yes"| T{"OpenMP threads > 1"}
    T -->|"yes"| F3["fatal"]:::bad
    T -->|"no"| OK1["enabled · one or two updrafts and one downdraft"]:::cu
    classDef existing fill:#f3f4f6,stroke:#6b7280,color:#111827
    classDef cu fill:#dcfce7,stroke:#15803d,stroke-width:2px,color:#052e16
    classDef bad fill:#fee2e2,stroke:#b91c1c,color:#450a0a
```

`cu_gas_capability` checks the two Registry closure options for
`cu_grell_freitas`. The separate `pbl_gas_capability` gate requires
convective gas transport whenever a parameterized convection scheme and
PBL gas transport are both active.

| Convection | PBL gas transport | Configuration |
| --- | --- | --- |
| `cu_ntiedtke` | `bl_ysu` | C3 |
| `cu_grell_freitas` | `bl_mynn` | C4 with `config_mynn_edmf = 1` and `config_mynn_edmf_dd = 0` |

Either convection scheme can also transport gases with PBL gas transport
off. With convection off the existing PBL settings still apply. The
global tests check the initialization errors for unsupported combinations,
nondefault closures and an interval shorter than the model step.

### 6.3 Operator cache, store, stamp and age

```fortran
! C4 · mpas_atmphys_cu_gas.F, module memory (excerpt)
 logical,save:: enabled = .false.
 logical,dimension(:),allocatable,save:: mask_cache            ! (nCellsSolve)
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: mu_cache ! (nVertLevels+1,nup,nCellsSolve) updraft flux
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: eu_cache ! (nVertLevels,nup,nCellsSolve) its entrainment
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: nd_cache ! (nVertLevels+1,ndown,nCellsSolve) downdraft flux
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: ed_cache ! (nVertLevels,ndown,nCellsSolve) its entrainment
 logical,dimension(:),allocatable,save:: stored_cache          ! (nCellsSolve)
 integer,dimension(:),allocatable,save:: ktype_cache           ! (nCellsSolve)
 integer,dimension(:),allocatable,save:: nclosed_cache         ! (nCellsSolve)
 integer,dimension(5),save:: census_last = 0
 integer,save:: refresh_age = -1
 real(kind=RKIND),save:: refresh_time = -1._RKIND
 real(kind=RKIND),save:: refresh_interval = 0._RKIND

!any scheme: one column's dry plumes (fluxes on faces, detrainment in layers); entrainment from continuity
!(cu_gas_operator, §6.4); the column is active only when its plumes are valid and carry flux
 subroutine cu_gas_cache_store_column(iCell,Mu,Du,Nd,Dd,ok)
!new Tiedtke: the adapter (cu_gas_ntiedtke_plumes, §6.8), then cu_gas_cache_store_column; keeps ktype and closures
 subroutine cu_gas_cache_store_ntiedtke_column(iCell,ktype,mfu,mfd,detru,detrd,qtu,qtd,qv,ok)
!Grell-Freitas packs deep up, shallow up and deep down into the second dimension
 subroutine cu_gas_cache_store_gf_column(iCell,flux,detrainment,water,qv,ok)
!after the convection call: fatal unless every column was stored; keeps the census, stamps time and interval
 subroutine cu_gas_cache_refreshed(time_s,interval_s)
!once per assembly before any cu_gas_apply: fatal if never refreshed or older than the interval; then age += 1
 subroutine cu_gas_begin_step(dt)
!the last refresh's census: columns stored, deep, shallow, mid-level, closures
 subroutine cu_gas_census(counts)
```

The driver and transport assembly use these entry points in order.

- `driver_convection` checks `errflg` after new Tiedtke. It
  stores every owned column through the selected adapter, including the
  environmental `qv_p` that the scheme received. An invalid export
  stops the model with both the local index and the global cell ID.
- `physics_driver`, after the convection threads join, calls
  `if(cu_gas_enabled()) call cu_gas_cache_refreshed(xtime_s,dt_cu)`.
- `tracer_transport_assemble_columns` calls `cu_gas_begin_step(dt)` and
  records `cu_gas_refresh_time()` in `bud_cu`. With
  `config_micm_transport_budget`, it writes one census line per step, summed
  over ranks. The last field counts ranks with no active column for any gas.

  `[transport] census CU t=... refresh=... columns=... deep=... shallow=... midlevel=... closed=... inactive_ranks=...`

The store derives entrainment by continuity and marks a column active
only after validating its fluxes. In the Grell-Freitas census a mixed
column counts toward both deep and shallow. The species budget counts
each active column once. Thus `both = deep + shallow - active`.

### 6.4 Plume, environment and faces

```text
🟢 C2 · MPAS k = 1 at the ground; face k is the lower interface of layer k; dry air [kg m-2 s-1]

   face k+1 ───────────────────────────────────────────────────────────────────────────
              ↑ Mu(k+1)·cu(k)            ↓ compensation ↑                 ↓ Nd(k+1)·cd(k+1)
           ┌───────────┐  Eu(k)    ┌──────────────────┐   Ed(k)    ┌───────────┐
  layer k  │ updraft   │ ◀─ q(k) ─ │   environment    │ ─ q(k) ──▶ │ downdraft │
           │  cu(k)    │ ─ cu(k) ▶ │   m_d(k) · q(k)  │ ◀─ cd(k) ─ │  cd(k)    │
           └───────────┘  Du(k)    └──────────────────┘   Dd(k)    └───────────┘
   face k   ───────────────────────────────────────────────────────────────────────────
              ↑ Mu(k)·cu(k−1)                                       ↓ Nd(k)·cd(k)

   Du(k) = Mu(k) + Eu(k) − Mu(k+1) ≥ 0        Dd(k) = Nd(k+1) + Ed(k) − Nd(k) ≥ 0
   F(k)  = Mu(k)·cu(k−1) − Mu(k)·q(k) − Nd(k)·cd(k) + Nd(k)·q(k−1)      (upwind compensation)
   F(1)  = F(nz+1) = 0           m_d(k)·R(k) = F(k) − F(k+1)           uniform q ⇒ R ≡ 0
```

This is the convention of `mpas_atmphys_pbl_edmf.F`, which already implements
it. A scheme adapter has to deliver `Mu`, `Nd ≥ 0` on faces and `Eu`, `Ed` per
layer, with `Du`, `Dd ≥ 0`. When a scheme exports detrainment, take `Eu` and
`Ed` from continuity and check both signs.

### 6.5 Apply: reuse `pbl_edmf_column`

```fortran
! 🟢 C2 · mpas_atmphys_cu_gas.F :: cu_gas_apply (the module uses pbl_edmf_column from mpas_atmphys_pbl_edmf)
 subroutine cu_gas_apply(iCell,dt,m_d,q,substeps)
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in):: dt                       ! model time step [s]
 real(kind=RKIND),intent(in),dimension(:):: m_d         ! dry layer mass [kg m-2]
 real(kind=RKIND),intent(inout),dimension(:,:):: q      ! (nTransport,nVertLevels), after PBL transport
 integer,optional,intent(out):: substeps
 logical:: ok
 integer:: nsub

 call pbl_edmf_column(dt,m_d,mu_cache(:,:,iCell),eu_cache(:,:,iCell),nd_cache(:,:,iCell),ed_cache(:,:,iCell), &
                      q,nsub,ok)
 if(present(substeps)) substeps = nsub
 if(.not.ok) call physics_error_fatal('[transport] CU: convective mass-flux operator for MICM gases needs more '// &
                                      'than 1e4 substeps (non-finite or implausible plume mass flux), or a dry '// &
                                      'layer mass m_d is not positive')

 end subroutine cu_gas_apply
```

`tracer_transport_assemble_columns` calls `cu_gas_apply` only for a column
with `cu_gas_active(iCell)`. A failure stops the model. The gas operators
never clip or floor concentrations. C6 returns the substep count from both
adapters. The budget reduction includes the maximum count (`max_nsub`) and
the largest absolute change in any layer (`max_dq`, kg/kg) for each gas
and process. A diffusion-only column contributes one step.

`pbl_edmf_column` takes any number of plumes, so the deep and shallow
Grell-Freitas plumes can stay separate (`np = 2`) instead of being summed.
Summing faces is exact for `Mu`, but rebuilds a single mixed plume
concentration, which is a different operator.

### 6.6 New Tiedtke export (C3)

The MMM-physics patch is Laura Fowler's change to `cu_ntiedtke.F90` on
`PACE-DAAQ/MMM-physics` `gocart2G/cu_ntiedtke` (`051364f`, `2da4b02`). It
applies to our pin unchanged: the pinned file is byte-identical to that
branch's base `0cfab11`. CheMPAS-A's part of the patch adds three arrays for
the plume water. It is kept alone, for reference, in
`cu_ntiedtke-export-plumes.chempas-part.diff`.

```fortran
! C3, landed · physics_mmm/cu_ntiedtke.F90 after the patch
      subroutine cu_ntiedtke_run(pu,pv,pt,pqv,pqc,pqi,pqvf,ptf,poz,pzz,pomg,pap,paph,evap,hfx, &
                            zprecc,lndj,lq,km,km1,dt,dx,ldcum,lddraf,kctype,kcbot,kctop,kdtop, &
                            pmfu,pmfd,pmfu_detr,pmfd_detr,pmfu_entr,pmfd_entr,pqu,plu,pqd,errmsg,errflg)
      logical,intent(out),dimension(:),optional:: ldcum,lddraf
      integer,intent(out),dimension(:),optional:: kctype,kcbot,kctop,kdtop
      real(kind=kind_phys),intent(out),dimension(:,:),optional:: pmfu,pmfd
      real(kind=kind_phys),intent(out),dimension(:,:),optional:: pmfu_detr,pmfd_detr
      real(kind=kind_phys),intent(out),dimension(:,:),optional:: pmfu_entr,pmfd_entr
!     CheMPAS-A: updraft vapor, updraft condensate and downdraft vapor on half levels, specific (kg per kg
!     of moist air).
      real(kind=kind_phys),intent(out),dimension(:,:),optional:: pqu,plu,pqd
```

The in-tree wrapper `physics_wrf/module_cu_ntiedtke.F` exports seven
optional arrays. It fills them only when all seven are present, and flips
them to MPAS levels (`kk = kte+kts-k`):

```fortran
! C3, landed · physics_wrf/module_cu_ntiedtke.F
!-- ktype_gas   convection type: 0 none, 1 deep, 2 shallow, 3 mid-level.
!-- mfu_gas     updraft mass flux on the top face of layer k, >= 0 (kg m-2 s-1).
!-- mfd_gas     downdraft mass flux on the top face of layer k, <= 0 (kg m-2 s-1).
!-- detru_gas   updraft detrainment in layer k (kg m-2 s-1).
!-- detrd_gas   downdraft detrainment in layer k+1 (kg m-2 s-1).
!-- qtu_gas     updraft vapor plus condensate on the top face of layer k (kg/kg).
!-- qtd_gas     downdraft vapor on the top face of layer k (kg/kg).
             qtu_gas(i,k,j)   = qu_hv(i,kk) + lu_hv(i,kk)
             qtd_gas(i,k,j)   = qd_hv(i,kk)
```

The conventions the sketch left to verify, as C3 found them (in the source,
by running the patched scheme offline, and on the captured columns):

- **Staggering.** Tiedtke counts layers from the top. `pmfu(jk) >= 0` and
  `pmfd(jk) <= 0` sit on the top face of layer `jk`. `pmfu_detr(jk)` is the
  updraft's detrainment in layer `jk`. `pmfd_detr(jk)` is the downdraft's in
  layer `jk-1`, the layer it crosses to reach that face. There is no value
  for the lowest layer: what reaches its top face detrains there. Through
  the adapter, a shifted detrainment shows as closures, and the 30 captured
  calls (734,781 columns) have none.
- **Every plume reaches the ground.** Below cloud base the flux ramps to
  zero at the surface: linearly in pressure, and quadratically for
  mid-level convection. Entrainment there comes from continuity, so
  Fowler's exported entrainment, which omits it, is not used. The flux that
  leaves layer `kctop` detrains wholly in the layer above it.
- **The exports are passive.** With and without the optional arguments, the
  scheme's own outputs are bitwise equal, and an inactive column exports
  zeros. With transport off, the driver passes none of them. The 120-km run
  without transport is bitwise equal to the stage's base model in every
  history and restart variable.
- **Plume water is specific.** It is in kg per kg of moist air: on the
  captured faces it equals `qv/(1+qv)` of the layer above, never `qv`.
- **Moist fluxes.** The fluxes are moist air over total-pressure layers of
  mass `m_d*(1+qv)` (§6.8).
- **Two export details the adapter handles** (§6.8):
  - the zero plume water on the lowest face of every mid-level column;
  - the stale updraft detrainment above `kctop-1`.

### 6.7 Grell-Freitas export (C4)

The in-tree `module_cu_gf.mpas.F` returns an optional array of
`gf_gas_level`. Its axes are level, plume, cell and tile row.
The driver allocates it only when convective gas transport is enabled.
Each call starts with zero flux, detrainment and water.

| Plume | Moist mass flux across face k | Where the plume ends |
| --- | --- | --- |
| Deep up | `xmb * zuo(k)` after the ensemble closure and scale factor | All incoming air detrains in `ktop` |
| Shallow up | `xmb_out * zuo(k)` after both temperature bounds and the moisture limit | All incoming air detrains in its own `ktop` |
| Deep down | `xmb * edto * zdo(k)` from `jmin` down to face 2 | All air from face 2 detrains in layer 1 |

The scheme advances its normalized upward flux from k to k+1 with
entrainment and detrainment in layer k. Cup level k therefore lies at
the lower face of model layer k. The first internal face takes gas from
layer 1. The terminal top and ground faces are closed. The downdraft
starts from environmental gas in `jmin`. The adapter keeps both
updrafts separate throughout an update.

`neg_check` applies two additional factors to deep heat and moisture
feedback. The export uses their product on the deep updraft and
downdraft fluxes and detrainment, then honors the same final `cuten`
mask as the scheme. Shallow feedback is independent. `xmb_total` alone
misses these limits.

Grell-Freitas supplies water mixing ratios, including condensate in
`qco` and vapor in `qrcdo`. The dry fraction is `1/(1+water)`
on each carrying face, including a fraction of one at zero water.
The adapter first checks moist continuity, then uses the same dry
continuity calculation as new Tiedtke. In the direction of travel,
`E = max(E_m/(1+qv), F_out - F_in + D_m/(1+water_detrained))`,
where F is dry flux. Detrained air has the departing plume's water, or
the incoming plume's water at its end. The independent decimal reference
computes E directly. Production computes dry detrainment and recovers E
with `cu_gas_operator`.

#### MYNN updrafts in the coupled case

The pinned MYNN scheme launches updrafts based on virtual heat flux.
A moist surface can have positive virtual heat flux and negative sensible
heat flux. At a nonzero first-face flux the heat limiter then multiplies
the whole plume area by a negative factor. The gas adapter recognizes this
case only under surface cooling and positive moisture flux, with finite,
nonpositive velocities throughout, negative flux at the first internal
face, a closed top and zero exported mixing fractions. It counts the
column as `reversed` and transports no gas by that updraft. Local
diffusion remains active wherever the scheme supplies exchange. Mixed
signs and invalid plume data still fail validation. The host meteorology
retains the scheme's signed fields.

Each budget step logs counts of positive and reversed MYNN updraft
columns. The coupled run requires actual positive updrafts every step.
PBL transport precedes the convective update.

### 6.8 New Tiedtke moist to dry

`cu_gas_ntiedtke_plumes` turns one column of new Tiedtke's moist exports into
the dry plumes that `cu_gas_operator` takes (§6.4). It converts face by face,
with the humidity of the air that crosses each face, and never applies one
column-wide factor:

```fortran
! C3, landed · mpas_atmphys_cu_gas.F :: cu_gas_ntiedtke_plumes (header, abridged)
!The moist faces are Mm(k+1) = mfu(k) and Nm(k+1) = -mfd(k), with Mm(1) = Nm(1) = 0, and the moist detrainment
!Dum(k) = detru(k) and Ddm(k) = detrd(k-1), with Ddm(1) = Nm(2): what reaches the top face of layer 1 detrains
!there. Exported detrainment in a layer that touches no face with that plume's flux is not part of the final
!plume and is dropped: Dum(k) = 0 where Mm(k) = Mm(k+1) = 0, and Ddm(k) = 0 where Nm(k) = Nm(k+1) = 0. As in the
!scheme's own closure, each detrainment is then raised until its plume's moist entrainment by continuity is not
!negative,
!
!   Dum(k) = max(Dum(k), Mm(k) - Mm(k+1)),   Ddm(k) = max(Ddm(k), Nm(k+1) - Nm(k)),
!   Eum(k) = Mm(k+1) - Mm(k) + Dum(k),       Edm(k) = Nm(k) - Nm(k+1) + Ddm(k),
!
!and nclosed counts the detrainments, of either plume, raised by more than 1e-12 times the column's largest flux
!(a dropped detrainment is not raised, and is not counted).
!Entrained air carries the environment's dry fraction, fe(k) = 1/(1+qv(k)). Air crossing a face carries the dry
!fraction of the plume there, fu = 1 - qtu or fd = 1 - qtd (1 on a face without flux), except where the plume
!water on a face with flux is exactly zero: the scheme never set it, and the air crossing that face carries the
!dry fraction of the layer it leaves, fu(k+1) = fe(k) for the updraft and fd(k+1) = fe(k+1) for the downdraft.
!Detrained air carries the plume's dry fraction on the face it leaves through, fuo(k) = fu(k+1) and fdo(k) = fd(k),
!or the plume's other face where that one has no flux. Then
!
!   Mu(k) = fu(k)*Mm(k),   Nd(k) = fd(k)*Nm(k),
!   Du(k) = fuo(k)*Dum(k) + max(0, fe(k)*Eum(k) - fuo(k)*Dum(k) - (Mu(k+1) - Mu(k))),
!   Dd(k) = fdo(k)*Ddm(k) + max(0, fe(k)*Edm(k) - fdo(k)*Ddm(k) - (Nd(k) - Nd(k+1))).
!
!The max terms reconcile dry continuity: cu_gas_operator then finds Eu(k) = max(fe*Eum, Mu(k+1) - Mu(k) +
!fuo*Dum) >= 0, and likewise Ed(k).
```

What differs from the sketch:
- **Specific plume water.** The plume's dry fraction is `1 - qt`, because
  the exported water is specific. The environment's is `1/(1+qv)`, because
  MPAS's `qv` is a mixing ratio.
- **Two amendments from captured data**
  ([C3 record](convective-transport.md#c3-record)):
  - zero plume water on a face with flux takes the dry fraction of the
    layer the air leaves;
  - exported detrainment outside the plume is dropped.
- **Dry continuity is reconciled.** The water a plume gains or loses
  between its faces appears as dry detrainment or entrainment.

The sketch asked C3 to measure `|1 - dry/moist|` before choosing a simpler
form. On calls 6, 18 and 30 of the 120-km case, the face statistic
`|fu*(1+qv) - 1|` reaches 0.998 % on faces with moist flux `>= 1e-10`. The
tendency differs from no conversion by 1.8 to 2.5 % at the largest. C3
keeps the face-by-face rule. Plume water misread as a mixing ratio would
change the tendency by at most 0.094 %.

### 6.9 Cadence: held operator × fresh gas × model dt

```text
🟢 C5 · config_conv_interval = 3·dt

model step            1    2    3    4    5    6    7    8    9   10
convection alarm      ●              ●              ●              ●     ● scheme called, operator refreshed
operator age          0    1    2    0    1    2    0    1    2    0     fatal if age·dt ≥ interval
chemistry every 1     c    c    c    c    c    c    c    c    c    c
chemistry every 3               c              c              c
chemistry every 7                                   c
R_cu, active cell     r    r    r    r    r    r    r    r    r    r     r = operator(q_fresh, dt)
R_cu, inactive cell   0    0    0    0    0    0    0    0    0    0     zero operator stored at refresh

Restart on a common clock boundary → alarm rings at restart → operator rebuilt
```

Chemistry accumulates the elapsed model time first. With a seven-step
interval its first solve is on step 7. Convective transport applies the
current plumes to the current gases once on **every** step, including
steps between solves. Only the operator persists between convection calls.

At an interval of 1800 s and `dt = 720 s` the convection calls in the
first ten steps occur on 1, 4, 6 and 9. The first call after an alarm
crossing keeps the nominal phase for the following alarm. At restart
the phase begins again. The checkpoint test uses a boundary common to
convection and radiation, with chemistry every step.

### 6.10 Stages

```mermaid
flowchart LR
    C1["⚪ C1 foundation<br/>on chempas-a"]:::existing --> C2["C2 harness + kernel<br/>column references"]:::cu
    C2 --> C3["C3 new Tiedtke<br/>+ YSU · mesoscale_reference"]:::cu
    C3 --> C4["C4 Grell-Freitas deep + shallow<br/>+ MYNN EDMF · convection_permitting"]:::cu
    C4 --> C5["C5 cadence · chemistry intervals<br/>restart · MPI"]:::cu
    C5 --> C6["C6 reactive coupled<br/>GCC 8-rank qualification"]:::cu
    C2 -.-> R["Kain-Fritsch · original Tiedtke<br/>fatal at init"]:::bad
    classDef existing fill:#f3f4f6,stroke:#6b7280,color:#111827
    classDef cu fill:#dcfce7,stroke:#15803d,stroke-width:2px,color:#052e16
    classDef bad fill:#fee2e2,stroke:#b91c1c,color:#450a0a
```

## 7 · Verification harness

The shared harness lives in `testing/chemistry_transport/` on this branch.

```text
testing/chemistry_transport/
├── check_budget.py                      ⚪ frozen thresholds (plan, Verification)
├── check_transport_budget.py            ⚪ parses the config_micm_transport_budget log (PBL and CU lines)
├── check_realized_increment.{sh,py}     🟢 C5 CU increments on solve and skipped steps, active photolysis
├── make_resting_init.py                 ⚪ resting dry base state for the increment proof
├── make_pbl_init.py                     ⚪ vertically varying gases (pattern for the 120-km case)
├── qualification_record.py              ⚪ provenance and manifests
├── model_doubles/
│   ├── mpas_atmphys_pbl_gas.F           ⚪
│   └── mpas_atmphys_cu_gas.F            🟢 C2: source / plume / off modes; C3/C4 capture of raw scheme exports
├── columns/
│   ├── diffusion_*.txt                  ⚪
│   ├── plume_*.txt                      🟢 C2: hand plume cases, exact rational references
│   ├── ntiedtke_*.txt                   🟢 C3: seven captured new Tiedtke columns, references, cuctracer cross-check
│   ├── plume_reference.py               🟢 shared 50-digit layer budget and gas profiles
│   ├── make_gf_fixtures.py, gf_columns.txt  🟢 C4 five captured columns with independent profiles
│   ├── ntiedtke_reference.py            🟢 C3 capture reader, adapter, one-step variants
│   ├── make_ntiedtke_fixtures.py        🟢 C3: the seven fixtures from the captures
│   └── make_cuctracer_hand.py, cuctracer_hand.txt   🟢 C3: hand columns for cuctracer's other branches
├── unit/
│   ├── test_pbl_edmf.F90 …              ⚪
│   ├── test_cu_gas.F90                  🟢 C2/C3: operator, held operator, new Tiedtke's adapter and store, capability
│   ├── test_cu_gf_export.F90            🟢 C4 real scheme, masks, levels, limits and passive export
│   ├── test_cu_gf_column.F90            🟢 C4 captured operators, census and 1000-call budgets
│   ├── ntiedtke_column.F90              🟢 C3: synthetic columns through the wrapper and cu_ntiedtke_run
│   ├── test_cu_ntiedtke_export.F90      🟢 C3: the patched scheme's exports, passive and consistent, through the wrapper; the adapter on them
│   ├── test_cu_ntiedtke_column.F90      🟢 C3: the stored operator on the captured fixtures vs. their references
│   ├── test_cu_ctracer_reference.F90    🟢 C3: Fowler's cuctracer (reference/, verbatim) vs. the Python variant
│   │                                       that reproduces it, within 1e-12; production vs. cuctracer, frozen L1 bound
│   └── reference/cu_ntiedtke_ctrans.F90 🟢 C3: cuctracer, verbatim, with its LICENSE and README
├── test_ntiedtke_reference.py           🟢 C3: the reference, and the fixtures made again from their inputs
├── build_model.sh                       🟢 C3: model build from tracked files, with provenance (--doubles)
├── prepare_global_120km.sh              🟢 C3: stage MPAS-GOCART2G inputs, checksums, init regeneration
├── make_global_gas_init.py              🟢 C3: MICM gas profiles in a global init file
├── measure_cu_ntiedtke.py               🟢 C3: census and measurements of a capture
├── cu_cases.sh                          🟢 C3: shared helpers that stage and run the 120-km cases
├── check_cu_ntiedtke.{sh,py}            🟢 C3 off, cu, cu-zero, cu-ysu and four gates, plus original Tiedtke in C6
├── test_check_cu_ntiedtke.py            🟢 C3: the checker's self-test in the test_*.py sweep
├── cu_qualification.sh                 🟢 shared case checks, including the baseline
├── cu_qualification_report.py          🟢 ledger, summaries and plume counts
├── test_gf_reference.py                🟢 C4 reproduce the five references
├── check_cu_gf.sh                      🟢 C4 Grell-Freitas, MYNN EDMF and seven gates
├── check_cu_cadence.py                 🟢 C5 clocks, held operators, chemistry, restart, MPI and CSV
├── test_check_cu_cadence.py            🟢 C5 alarm, tendency, census and cell alignment tests
├── prepare_cu_reactive.py               🟢 C6 mechanisms, initial states, upper column and input hashes
├── check_cu_reactive.py                 🟢 C6 chemistry, transport and history balances with per-gas CSV
├── test_check_cu_reactive.py            🟢 C6 synthetic mass, mapping and input tests
└── run_cu_qualification.sh              🟢 C6 eight coupled runs on eight ranks
```

The thresholds stay those of the PBL plan, frozen in `check_budget.py`: the
closed-column relative residual is ≤ 1e-12 per call and ≤ 1e-10 over 1,000
calls; the full-run residual is ≤ 1e-8; uniform profiles use `atol = 1e-20`
and `rtol = 1e-12`; MPI comparisons use `atol = 1e-18` and
`rtol = 1e-10`. Aligned restarts must match bitwise and zero species stay
exactly zero.
