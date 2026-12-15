# Convective transport of MICM tracers: code and diagrams

[Plan](convective-transport.md) · branch `chempas-a-convect` · [CheMPAS-A #41](https://github.com/NCAR/CheMPAS-A/issues/41) · companion: [pbl-transport-code.md](https://github.com/broomfield-digital/CheMPAS-A/blob/chempas-a-pbl-complete/docs/plans/pbl-transport-code.md)

Refreshed on 2026-12-15, after the merge of `chempas-a` (`c59bb862`). The shared
foundation that the first version sketched is now code on `chempas-a`, so §5
points to it rather than sketching it. Sections 6 and 7 sketch the planned
convective code. Sketches are proposals: names and signatures may change in
review.

## 1 · Legend

```mermaid
flowchart LR
    E["⚪ ON chempas-a<br/>landed with PR #43<br/>(PBL gas transport)"]:::existing
    C["🟢 PLANNED<br/>chempas-a-convect · #41"]:::cu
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
| `physics/mpas_atmphys_cu_gas.F` | The stub to replace: `cu_gas_init(block, nTransport)`, `cu_gas_enabled()`, `cu_gas_active(iCell)`, `cu_gas_apply(iCell, dt, m_d, q)`, `cu_gas_finalize()`. |
| `physics/mpas_atmphys_pbl_edmf.F` | `pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, q, nsub, ok)`: generic plume transport with compensation and substeps (§6.5). |
| `physics/mpas_atmphys_pbl_gas.F` | The pattern to mirror: module-memory cache per owned column, `pbl_gas_cache_refreshed(time_s, interval_s)`, `pbl_gas_begin_step(dt)`, and `pbl_gas_operator_valid(age, dt, interval)`. Its convection gate is lifted per qualified pair (§6.2). |
| `physics/apply_mmm_patches.sh`, `physics/patches/mmm-physics/` | Hash-checked MMM-physics patches (`MANIFEST`, `LICENSE`). Revert them before `checkout_externals`, which skips every external while any one has local changes. |
| `Registry.xml` | `config_micm_pbl_transport` and `config_micm_transport_budget`, next to which `config_micm_convective_transport` goes. |

## 6 · 🟢 Planned convective code

C2 has landed, and the [C3 plan](convective-transport.md#c3-plan-new-tiedtke)
fixes the new-Tiedtke interfaces: the store routine, the capability table,
the export's plume water and the moist-to-dry rule. Where a sketch below
differs, the plan governs until C3 is recorded here.

### 6.1 Namelist option

```xml
<!-- 🟢 C3 · Registry.xml, nml_record "physics", next to config_micm_pbl_transport -->
                <nml_option name="config_micm_convective_transport" type="logical" default_value="false" in_defaults="false"
                     units="-"
                     description="Redistribute every independently transported MICM gas with the selected convection scheme's final plume transport: new Tiedtke (and Grell-Freitas once qualified), at any config_conv_interval (the operator from the last convection call is applied every step), with one OpenMP thread. Unsupported configurations stop at initialization."
                     possible_values=".true. or .false."/>
```

No restart fields are needed. The convection alarm starts at `startTime`, so
the first step after a restart rebuilds the operator (plan, Refresh 4).

### 6.2 Initialization gate

```mermaid
flowchart TD
    S["physics_namelist_check<br/>resolves suite → convection_scheme"]:::existing --> A{"config_micm_convective_transport"}
    A -->|".false."| Z["baseline path · R_cu ≡ 0 · bitwise"]:::existing
    A -->|".true."| B{"nMicmTransport == 0"}
    B -->|"yes"| Z2["logged no-op"]:::existing
    B -->|"no"| C{"convection_scheme"}
    C -->|"off"| Z3["zero-transport case"]:::cu
    C -->|"cu_ntiedtke"| OK1["C3: enabled"]:::cu
    C -->|"cu_grell_freitas"| D{"listed closures?"}
    D -->|"yes"| OK2["C4: enabled<br/>(MYNN EDMF allowed)"]:::cu
    D -->|"no"| F1["fatal"]:::bad
    C -->|"cu_kain_fritsch · cu_tiedtke"| F2["fatal · not scheduled"]:::bad
    OK1 --> T{"OpenMP threads > 1"}
    OK2 --> T
    T -->|"yes"| F3["fatal"]:::bad
    T -->|"no"| G["log scheme, closure, interval"]:::cu
    classDef existing fill:#f3f4f6,stroke:#6b7280,color:#111827
    classDef cu fill:#dcfce7,stroke:#15803d,stroke-width:2px,color:#052e16
    classDef bad fill:#fee2e2,stroke:#b91c1c,color:#450a0a
```

The PBL side changes with it. In `pbl_gas_capability`, an active convection
scheme no longer fails outright. Each pair becomes supported once its stage
passes, and gas PBL transport with a convection scheme also requires
`config_micm_convective_transport`. PBL-mixed gases must not be left
unconvected where the meteorology is convected.

```fortran
! 🟢 C3/C4 · mpas_atmphys_cu_gas.F (mirrors pbl_gas_capability)
 pure subroutine cu_gas_capability(convection_scheme,pbl_scheme,gf_closure_deep,gf_closure_shallow, &
                                   nthreads,supported,reason)
 character(len=*),intent(in):: convection_scheme,pbl_scheme
 integer,intent(in):: gf_closure_deep,gf_closure_shallow,nthreads
 logical,intent(out):: supported
 character(len=*),intent(out):: reason

 supported = .false.
 reason    = ''
 select case(trim(convection_scheme))
    case('off')
       supported = .true.
    case('cu_ntiedtke')                                    ! C3
       supported = .true.
    case('cu_grell_freitas')                               ! C4: flip when the closures listed in the plan pass
       supported = .false.
       reason    = 'Grell-Freitas gas transport is not qualified yet'
    case default
       reason    = 'no MICM gas adapter for this convection scheme'
 end select
 if(supported .and. nthreads > 1) then
    supported = .false.
    reason    = 'OpenMP threading is not qualified for MICM gas transport; run with one thread'
 endif

 end subroutine cu_gas_capability
```

### 6.3 Operator cache, capture, stamp and age

```fortran
! 🟢 C3 · mpas_atmphys_cu_gas.F, module memory as in mpas_atmphys_pbl_gas.F
 logical,save:: enabled = .false.
 integer,save:: nup = 1, ndown = 1                                     ! plumes per column: GF deep + shallow = 2 updrafts
 logical,dimension(:),allocatable,save:: active_cache                  ! (nCellsSolve)
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: mu_cache          ! (nVertLevels+1,nup,nCellsSolve)   updrafts, faces
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: eu_cache          ! (nVertLevels,nup,nCellsSolve)     their entrainment
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: nd_cache          ! (nVertLevels+1,ndown,nCellsSolve) downdrafts, faces
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: ed_cache          ! (nVertLevels,ndown,nCellsSolve)   their entrainment
 integer,save:: refresh_age = -1
 real(kind=RKIND),save:: refresh_time = -1._RKIND, refresh_interval = 0._RKIND

!called by the scheme adapter for each owned column after a convection call, inactive columns included:
 subroutine cu_gas_cache_store_column(iCell,active,Mu,Eu,Nd,Ed)        ! Mu(nz+1,nup), Eu(nz,nup), Nd(nz+1,ndown), Ed(nz,ndown)
!called once by driver_convection after every owned column is stored (all threads joined):
 subroutine cu_gas_cache_refreshed(time_s,interval_s)
!once per assembly before any cu_gas_apply: fatal if never refreshed or age*dt >= interval; then age += 1
 subroutine cu_gas_begin_step(dt)
```

`tracer_transport_assemble_columns` calls `cu_gas_begin_step(dt)` next to
`pbl_gas_begin_step(dt)`, and records `cu_gas_refresh_time()` in `bud_cu`.
These are the two lines that change in the shared driver.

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
! 🟢 C2/C3 · mpas_atmphys_cu_gas.F :: cu_gas_apply (replaces the stub body)
 subroutine cu_gas_apply(iCell,dt,m_d,q)
 use mpas_atmphys_pbl_edmf,only: pbl_edmf_column      ! or a shared home for it: builder's call, PBL bitwise unchanged
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in):: dt                     ! model dt, never dt_cu
 real(kind=RKIND),intent(in),dimension(:):: m_d       ! dry layer mass [kg m-2]
 real(kind=RKIND),intent(inout),dimension(:,:):: q    ! (nTransport,nz): q1 from PBL in, q2 out
 integer:: nsub
 logical:: ok

 if(.not.active_cache(iCell)) return
 call pbl_edmf_column(dt,m_d,mu_cache(:,:,iCell),eu_cache(:,:,iCell), &
                      nd_cache(:,:,iCell),ed_cache(:,:,iCell),q,nsub,ok)
 if(.not.ok) call cu_gas_operator_failure(iCell)      ! fatal: never clip or floor
 end subroutine cu_gas_apply
```

`pbl_edmf_column` takes any number of plumes, so the deep and shallow
Grell-Freitas plumes can stay separate (`np = 2`) instead of being summed.
Summing faces is exact for `Mu`, but rebuilds a single mixed plume
concentration, which is a different operator.

### 6.6 New Tiedtke export (C3)

The MMM-physics patch is Laura Fowler's change to `cu_ntiedtke.F90` on
`PACE-DAAQ/MMM-physics` `gocart2G/cu_ntiedtke` (`051364f`, `2da4b02`). It
applies to our pin unchanged: the pinned file is byte-identical to that
branch's base `0cfab11`.

```fortran
! 🟢 C3 · physics_mmm/cu_ntiedtke.F90 after the patch (signature as on the fork)
      subroutine cu_ntiedtke_run(pu,pv,pt,pqv,pqc,pqi,pqvf,ptf,poz,pzz,pomg,pap,paph,evap,hfx, &
                            zprecc,lndj,lq,km,km1,dt,dx,ldcum,lddraf,kctype,kcbot,kctop,kdtop, &
                            pmfu,pmfd,pmfu_detr,pmfd_detr,pmfu_entr,pmfd_entr,errmsg,errflg)
      logical,intent(out),dimension(:),optional:: ldcum,lddraf
      integer,intent(out),dimension(:),optional:: kctype,kcbot,kctop,kdtop
      real(kind=kind_phys),intent(out),dimension(:,:),optional:: pmfu,pmfd
      real(kind=kind_phys),intent(out),dimension(:,:),optional:: pmfu_detr,pmfd_detr
      real(kind=kind_phys),intent(out),dimension(:,:),optional:: pmfu_entr,pmfd_entr
```

Conventions to verify in C3, from `cumastrn` and `cuctracer`:

- Tiedtke indexes from the top: layer `jk` lies between `paph(jk)` and
  `paph(jk+1)`, and `pmfu(jk)` and `pmfd(jk)` sit on half level `paph(jk)`, the
  top of layer `jk`. `pmfd <= 0`. There is no flux through the surface half
  level `paph(klev+1)`.
- Map to MPAS: layer `k = klev+1-jk`, and face `k = klev+2-jk`. So
  `Mu(klev+2-jk) = pmfu(jk)` and `Nd(klev+2-jk) = -pmfd(jk)`, with
  `Mu(1) = Nd(1) = 0`, and `Mu(nz+1) = Nd(nz+1) = 0` checked.
- The exported updraft entrainment is diagnosed only above cloud base. Below
  cloud base `pmfu` ramps linearly in pressure from the surface; take `Eu` there
  from continuity. The downdraft rates cover every level below `kdtop`.
- The fluxes are moist air over `dp/g` (§6.8).
- The in-tree wrapper `physics_wrf/module_cu_ntiedtke.F` passes the optional
  arrays through only when gas transport is enabled. With transport off, the
  call and results are bitwise the same as today.

### 6.7 Grell-Freitas export (C4)

```fortran
! ⚪ module_cu_gf.mpas.F:1222 (deep; shallow at :4592), normalized updraft continuity on cup levels
          zuo(i,k)=zuo(i,k-1)+up_massentro(i,k-1)-up_massdetro(i,k-1)
! ⚪ module_cu_gf.mpas.F:3721, final scale-aware cloud-base mass flux
         xmb(i)=sig(i)*xmb_ave(i)
```

```fortran
! 🟢 C4 · CUP_gf, after the final closure and xmb; the same block in CUP_gf_sh without downdrafts.
!Physical flux = xmb · normalized profile; downdraft also × edto. Moist air on GF's cup levels: stagger and
!units to be verified against GF's own tendency assembly before converting (§6.8).
 do i = its, itf
    if(ierr(i) /= 0) cycle
    do k = kts, ktf
       cuop_mu(i,k) = xmb(i)*zuo(i,k)
       cuop_nd(i,k) = xmb(i)*edto(i)*zdo(i,k)
       cuop_du(i,k) = xmb(i)*up_massdetro(i,k)
       cuop_dd(i,k) = xmb(i)*edto(i)*dd_massdetro(i,k)
    enddo
 enddo
!entrainment from continuity in the adapter (§6.4); WRF-Chem ctrans_gf (cup_up_tracer_gf, cup_dd_tracer_gf) is the
!reference for which cup level each quantity sits on.
```

### 6.8 Moist to dry

```fortran
! 🟢 C3/C4 · per face, with the humidity of the air that crosses it; never one column-wide factor
 do k = 2, nz
    mu_dry(k) = mu_moist(k)*(1._RKIND - qt_plume_up(k))    ! plume vapor + condensate (specific) at face k
    nd_dry(k) = nd_moist(k)*(1._RKIND - qt_plume_dn(k))
 enddo
!the environmental compensation then follows from the dry plume fluxes, so net dry air through each face is zero.
!C3 first measures |1 - dry/moist| on the 120-km case; a simpler form needs that evidence.
```

### 6.9 Cadence: held operator × fresh gas × model dt

```text
🟢 C5 · config_conv_interval = 3·dt

model step            1    2    3    4    5    6    7    8    9   10
convection alarm      ●              ●              ●              ●     ● scheme called, operator refreshed
operator age          0    1    2    0    1    2    0    1    2    0     fatal if age·dt ≥ interval
chemistry every 1     c    c    c    c    c    c    c    c    c    c
chemistry every 3     c              c              c              c
chemistry every 7     c                                  c
R_cu, active cell     r    r    r    r    r    r    r    r    r    r     r = operator(q_fresh, dt)
R_cu, inactive cell   0    0    0    0    0    0    0    0    0    0     zero operator stored at refresh

never: R_cu reused across steps · anything × dt_cu · an operator used past its interval
restart at step 7: the alarm rings at the restart time → refresh → bitwise equal to the continuous run
```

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

The harness is on `chempas-a-pbl-complete` under `testing/chemistry_transport/`.
C2 copies it here without `results/`. What convection reuses, and what it adds:

```text
testing/chemistry_transport/
├── check_budget.py                      ⚪ frozen thresholds (plan, Verification)
├── check_transport_budget.py            ⚪ parses the config_micm_transport_budget log (PBL and CU lines)
├── check_realized_increment.{sh,py}     ⚪ requested vs. applied increment; add a CU test double
├── make_resting_init.py                 ⚪ resting dry base state for the increment proof
├── make_pbl_init.py                     ⚪ vertically varying gases (pattern for the 120-km case)
├── qualification_record.py              ⚪ provenance and manifests
├── model_doubles/
│   ├── mpas_atmphys_pbl_gas.F           ⚪
│   └── mpas_atmphys_cu_gas.F            🟢 C2: source / plume / off modes
├── columns/
│   ├── diffusion_*.txt                  ⚪
│   └── plume_*.txt, ntiedtke_*.txt      🟢 C2/C3: hand cases and captured operators, exact references
├── unit/
│   ├── test_pbl_edmf.F90 …              ⚪
│   ├── test_cu_gas.F90                  🟢 capability, cache, stamp/age, apply
│   ├── test_cu_ntiedtke_export.F90      🟢 C3: patched cu_ntiedtke_run exports vs. its own tendencies
│   └── test_cu_ctracer_reference.F90    🟢 C3: pbl_edmf_column vs. cuctracer, scavenging off, one step
├── prepare_global_120km.sh              🟢 C3: stage MPAS-GOCART2G inputs, checksums, init regeneration
├── check_cu_ntiedtke.sh                 🟢 C3: on/off pairs, conservation, redistribution, YSU coupled
├── check_cu_gf.sh                       🟢 C4: deep/shallow/combined, MYNN EDMF
├── check_cu_{intervals,restart,mpi,chemistry_intervals}.sh   🟢 C5
└── run_cu_qualification.sh              🟢 C6
```

The thresholds stay those of the PBL plan, frozen in `check_budget.py`: the
closed-column relative residual is ≤ 1e-12 per call and ≤ 1e-10 over 1,000
calls; the full-run residual is ≤ 1e-8; uniform profiles use `atol = 1e-20`
and `rtol = 1e-12`; parallel and restart comparisons use `atol = 1e-18` and
`rtol = 1e-10`; and zero species stay exactly zero.
