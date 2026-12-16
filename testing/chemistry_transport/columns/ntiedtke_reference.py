#!/usr/bin/env python3
"""Independent references for new Tiedtke's plumes as a dry gas operator, on the columns a model run captured.

Four parts, each written from its rule and not from the Fortran:

1. The reader of the capture files that the model double mpas_atmphys_cu_gas (mode capture) writes, one per
   MPI rank, cu_capture.NNNN.bin: unformatted stream, big-endian. Per captured refresh a header
   int32 ordinal, nz, ncolumns; real64 time [s]; then per column with convection int32 iCell, ktype and real64
   mfu, mfd, detru, detrd, qtu, qtd, qv, m_d (nz values each, k = 1 at the ground) and the interface pressure
   p (nz+1 values). m_d = rho_p/(1+qv_p)*dz_p is the dry layer mass of the physics state at the convection
   call. The capture holds no time step: the reader takes it as an argument.

2. The adapter from new Tiedtke's moist exports to the dry operator (Mu, Du, Nd, Dd), in 50-digit decimal
   arithmetic. Fluxes and plume water sit on the top face of layer k, the updraft's detrainment in layer k and
   the downdraft's in layer k+1; qtu and qtd are specific (dry fraction 1 - qt), qv a mixing ratio (dry
   fraction 1/(1+qv)). With faces f = 1..nz+1 (face k the lower interface of layer k):

       moist faces        Mm(1) = 0, Mm(k+1) = mfu(k);    Nm(1) = 0, Nm(k+1) = -mfd(k)
       moist detrainment  Dum(k) = du(k);    Ddm(1) = Nm(2), Ddm(k) = dd(k-1) for k = 2..nz
                          but Dum(k) = 0 where Mm(k) = Mm(k+1) = 0, and Ddm(k) = 0 where Nm(k) = Nm(k+1) = 0
       the scheme's rule  Dum(k) = max(Dum(k), Mm(k) - Mm(k+1));    Ddm(k) = max(Ddm(k), Nm(k+1) - Nm(k))
                          a closure is a raise by more than 1e-12*max(max(Mm), max(Nm)), counted per plume
       moist entrainment  Eum(k) = Mm(k+1) - Mm(k) + Dum(k);    Edm(k) = Nm(k) - Nm(k+1) + Ddm(k)
       dry fractions      fe(k) = 1/(1+qv(k));    fu = fd = 1 on faces without flux;    on faces with flux:
                          fu(k+1) = 1 - qtu(k) where qtu(k) > 0, else fe(k);
                          fd(k+1) = 1 - qtd(k) where qtd(k) > 0, else fe(k+1)
       dry faces          Mu(k) = fu(k)*Mm(k);    Nd(k) = fd(k)*Nm(k)
       detrained air      fuo(k) = fu(k+1) where Mm(k+1) > 0, else fu(k);
                          fdo(k) = fd(k) where Nm(k) > 0, else fd(k+1)
       dry detrainment    Du(k) = fuo(k)*Dum(k) + max(0, fe(k)*Eum(k) - fuo(k)*Dum(k) - (Mu(k+1) - Mu(k)))
                          Dd(k) = fdo(k)*Ddm(k) + max(0, fe(k)*Edm(k) - fdo(k)*Ddm(k) - (Nd(k) - Nd(k+1)))

   A plume water of exactly zero on a face with flux is a value the scheme never set (new Tiedtke leaves it on
   the top face of the lowest layer of every mid-level column), so that face takes the dry fraction of the layer
   the air leaves: the layer below the face for the updraft, the layer above it for the downdraft (mfd(nz) = 0,
   so that layer exists).

   Exported detrainment in a layer that touches no face with that plume's flux is not part of the final plume
   and is dropped before the scheme's rule, which then raises it to max(0, 0) = 0: a dropped value is not a
   closure. A layer with no flux on either face has no mass to detrain. New Tiedtke rescales and fixes up its
   updraft detrainment only from the layer just above the updraft's top face down, and its own tendencies read it
   only there; a value higher up is never revised or read by the scheme. It clears the downdraft's detrainment
   itself where no flux enters a layer from above.

   The export is rejected, with zero outputs, unless the seven arrays have one size; mfu, mfd, du, dd and qv
   are finite; mfu >= 0, mfd <= 0, du >= 0, dd >= 0, qv >= 0; mfu(nz) = mfd(nz) = dd(nz) = 0; and qtu (qtd) is
   finite and in [0, 1) wherever mfu > 0 (mfd < 0). Plume water is read only on a face with flux.

   For measurement only, the dry fractions can be taken otherwise: none (fe = fu = fd = 1, no conversion),
   environment only (every plume face takes the fe of the layer the air leaves), or the plume water misread as
   a mixing ratio (1/(1+qt) where qt > 0). The adapter records each layer's reconciliation term X, the argument
   of the max above: X > 0 raises the dry detrainment by X, X < 0 the dry entrainment by -X.

   The dry plumes then get their entrainment by continuity, Eu(k) = Mu(k+1) - Mu(k) + Du(k) and
   Ed(k) = Nd(k) - Nd(k+1) + Dd(k): a value in [-1e-12*max(plume flux), 0) is roundoff and taken as 0, and
   the plumes are rejected if any value is negative or not finite, a flux crosses the ground or top face, a
   plume detrains in a layer with no flux through either face, or an entrainment is more negative.

3. The column kernel in 50-digit decimal arithmetic, the layer-budget form of make_plume_fixtures.py: nsub =
   max(1, ceil(courant)) explicit substeps of dt/nsub, courant = dt*max((sum Eu + Mtot(1:nz) + sum Ed +
   Ntot(2:nz+1))/m_d), the plume concentrations rebuilt from the current gases in each substep, and

       m_d(k) dq(k)/dt = sum over plumes [D(k) c(k) - E(k) q(k)]
                         - (Mtot(k) + Ntot(k+1)) q(k) + Mtot(k+1) q(k+1) + Ntot(k) q(k-1),

   with D(k) = M(k) + E(k) - M(k+1) for an updraft and N(k+1) + E(k) - N(k) for a downdraft. Exact fractions
   are not feasible for 55 layers and several substeps; 50 digits round to the same double.

4. One-step variants of the kernel, for comparison with Laura Fowler's cuctracer (cu_ntiedtke_ctrans.F90) and
   for measurement: the tendency dq/dt = (F(k) - F(k+1))/m(k) at the initial gases, in double precision and
   in flux form, F(f) = M(f) cu(f) - N(f) cd(f) + compensation, with the plume gas cu (cd) crossing face f
   rebuilt from the current gases. Switches (Variant), the production operator first:
     detrain     the mixed concentration, cu(k+1) = (M(k) cu(k) + Eu q)/(M(k) + Eu), or the entering one,
                 cu(k+1) = (M(k) cu(k) + Eu q - Du cu(k))/M(k+1); likewise the downdraft;
     start       a downdraft leaves its top layer s as a*cu(s) + (1-a)*q(s), a in [0, 1], a = 0 (the
                 environment);
     compensate  upwind per plume, -M(f) q(f) + N(f) q(f-1), or the net flux with the layer above,
                 -(M(f) - N(f)) q(f);
   an unknown value of a switch raises on construction. The coordinates are those of the plumes passed
   (column_fluxes): dry (the adapter's plumes with its dry fractions, part 2, entrainment by continuity, on m_d)
   or the scheme's moist ones (the exports as they are, with no closure, the entrainment by continuity
   unclipped, on dp/g = (p(k) - p(k+1))/g); the gases are passed as they are in both. And what else cuctracer
   does: gate (it transports only ktype 1 and 2 with kcbot - kctop >= 1), masks (fluxes
   only from half level kctop-1, kdtop-1 for the downdraft, down; on those two half levels the plume gas is
   never rebuilt and stays that of the layer above, so a plume carries no gas there net of its compensation
   with the layer above; the downdraft starts on half level kdtop whatever flows into it; no tendency above
   half level kctop-1 or in the top layer), lowest (where the lowest layer would go negative within dt, the
   downdraft gas on its top face is reset so that it ends at exactly zero), least_flux (no plume concentration
   divides by less than new Tiedtke's least flux, 1e-10). cuctracer (CUCTRACER) is: entering, a = 0.1, layer
   above, on the moist plumes, and all four; it also scales every flux when the updraft flux on a half level
   exceeds 0.8 of the layer above's moist mass per step (moist_courant), which a step chosen by cross_check_step
   avoids. Its indices come from the fluxes (scheme_indices). Half level jk, counted from the top, is face
   nz + 2 - jk. Two differences from cuctracer remain where indices from the fluxes never lead: with masks on,
   the gate off and kctop = klev+1 set by hand, the masks give the updraft on face 2 (half level klev) the gas of
   layer 2, where cuctracer gives it that of layer 1; and below kdtop, a face with outflow but no inflow restarts
   the downdraft as the mix, where cuctracer goes on with its recursion from the face above (only with a gap in
   the downdraft, or kdtop set by hand on a half level without flux).

Also: the five species of the plume fixtures on nz layers, the cloud-base face of a captured updraft, and a
vectorized scan of the raw exports for the detrainment that the adapter drops.
"""
import math
from dataclasses import dataclass, field
from decimal import Context, Decimal, localcontext
from pathlib import Path

import numpy as np

PRECISION = 50
CONTEXT = Context(prec=PRECISION)
CLOSURE_FRACTION = Decimal("1e-12")     # a closure is a raise by more than this times the column's largest flux
ROUNDOFF_FRACTION = Decimal("1e-12")    # negative entrainment within this times the plume's largest flux is 0
NEAR_INTEGER = Decimal("1e-6")          # a Courant number this close to an integer may round to another nsub
RAMP_RTOL = 1e-12                       # new Tiedtke's sub-cloud ramp, reproduced to roundoff
GRAVITY = 9.80616                       # MPAS gravity [m s-2]
FIELDS = ("mfu", "mfd", "detru", "detrd", "qtu", "qtd", "qv", "m_d")
ZERO, ONE = Decimal(0), Decimal(1)


def dec(value):
    """A value as an exact Decimal (a double converts exactly)."""
    return value if isinstance(value, Decimal) else Decimal(float(value))


# ---------------------------------------------------------------- reader

@dataclass(frozen=True, eq=False)
class Column:
    """One captured column: the rank's file, the refresh ordinal and model time [s], the rank's local cell
    index, new Tiedtke's type (1 deep, 2 shallow, 3 mid-level), the model time step dt [s], the eight arrays of
    nz values (k = 1 at the ground) and the interface pressure p [Pa] (nz+1 values from the ground)."""
    rank: int
    ordinal: int
    time: float
    iCell: int
    ktype: int
    dt: float
    mfu: np.ndarray
    mfd: np.ndarray
    detru: np.ndarray
    detrd: np.ndarray
    qtu: np.ndarray
    qtd: np.ndarray
    qv: np.ndarray
    m_d: np.ndarray
    p: np.ndarray

    @property
    def nz(self):
        return self.mfu.size

    @property
    def label(self):
        return f"rank {self.rank} refresh {self.ordinal} cell {self.iCell}"


HEADER = np.dtype([("ordinal", ">i4"), ("nz", ">i4"), ("ncolumns", ">i4"), ("time", ">f8")])


def record_dtype(nz):
    return np.dtype([("iCell", ">i4"), ("ktype", ">i4"), ("v", ">f8", (len(FIELDS), nz)), ("p", ">f8", (nz + 1,))])


def capture_files(capture_dir):
    """{rank: path} of the capture files in capture_dir."""
    files = {}
    for path in sorted(Path(capture_dir).glob("cu_capture.*.bin")):
        stem = path.name[len("cu_capture."):-len(".bin")]
        if not stem.isdigit():
            raise ValueError(f"{path}: not a capture file name cu_capture.NNNN.bin")
        files[int(stem)] = path
    if not files:
        raise ValueError(f"no cu_capture.NNNN.bin in {capture_dir}")
    return dict(sorted(files.items()))


def blocks(path):
    """(ordinal, time, nz, records) of each refresh in one capture file; the file must end after the last one."""
    data = Path(path).read_bytes()
    pos = 0
    while pos < len(data):
        if len(data) - pos < HEADER.itemsize:
            raise ValueError(f"{path}: {len(data) - pos} trailing bytes, not a refresh header")
        head = np.frombuffer(data, HEADER, 1, pos)[0]
        pos += HEADER.itemsize
        nz, ncolumns = int(head["nz"]), int(head["ncolumns"])
        if nz < 1 or ncolumns < 0:
            raise ValueError(f"{path}: refresh header with nz = {nz}, ncolumns = {ncolumns}")
        rec = record_dtype(nz)
        if len(data) - pos < ncolumns * rec.itemsize:
            raise ValueError(f"{path}: refresh {int(head['ordinal'])} is truncated")
        records = np.frombuffer(data, rec, ncolumns, pos)
        pos += ncolumns * rec.itemsize
        yield int(head["ordinal"]), float(head["time"]), nz, records


def refreshes(capture_dir):
    """{rank: [(ordinal, time, ncolumns), ...]} as the capture files hold them."""
    return {rank: [(o, t, len(r)) for o, t, _, r in blocks(path)] for rank, path in capture_files(capture_dir).items()}


def iter_capture(capture_dir, dt):
    """Every captured column, by rank, then in file order; dt is the model time step [s]."""
    for rank, path in capture_files(capture_dir).items():
        for ordinal, time, nz, records in blocks(path):
            for r in records:
                arrays = {name: np.array(r["v"][i], dtype=np.float64) for i, name in enumerate(FIELDS)}
                yield Column(rank=rank, ordinal=ordinal, time=time, iCell=int(r["iCell"]), ktype=int(r["ktype"]),
                             dt=float(dt), p=np.array(r["p"], dtype=np.float64), **arrays)


def read_capture(capture_dir, dt):
    return list(iter_capture(capture_dir, dt))


# ---------------------------------------------------------------- adapter

@dataclass
class Plumes:
    """Dry plumes of one column: Mu, Nd on the nz+1 faces, Du, Dd in the nz layers (Decimal, kg m-2 s-1), the
    closures of the scheme's rule as (layer k from the ground, raise in kg m-2 s-1) per plume, and each layer's
    reconciliation term X per plume (kg m-2 s-1)."""
    ok: bool
    reason: str
    Mu: list
    Du: list
    Nd: list
    Dd: list
    closed_up: list = field(default_factory=list)
    closed_down: list = field(default_factory=list)
    reconcile_up: list = field(default_factory=list)
    reconcile_down: list = field(default_factory=list)

    @property
    def nclosed(self):
        return len(self.closed_up) + len(self.closed_down)


def _rejected(nz, reason):
    return Plumes(False, reason, [ZERO] * (nz + 1), [ZERO] * nz, [ZERO] * (nz + 1), [ZERO] * nz)


FRACTIONS = ("plume", "none", "environment", "mixing_ratio")


def _plume_fraction(qt, fe_left, fractions):
    """Dry fraction of the plume air on a face with flux: qt is its exported water, fe_left the environment's
    dry fraction of the layer the air leaves."""
    if fractions == "none":
        return ONE
    if fractions == "environment" or not qt > 0:
        return fe_left
    return ONE - dec(qt) if fractions == "plume" else ONE / (ONE + dec(qt))


def adapt(mfu, mfd, du, dd, qtu, qtd, qv, fractions="plume"):
    """new Tiedtke's moist exports of one column -> dry Plumes, by the rule in the module docstring; fractions
    other than "plume" are the measured alternatives."""
    if fractions not in FRACTIONS:
        raise ValueError(f"dry fractions {fractions!r} are not one of {FRACTIONS}")
    arrays = [np.asarray(a, dtype=np.float64) for a in (mfu, mfd, du, dd, qtu, qtd, qv)]
    mfu, mfd, du, dd, qtu, qtd, qv = arrays
    nz = mfu.size
    if nz < 1 or any(a.ndim != 1 or a.size != nz for a in arrays):
        return _rejected(max(nz, 0), "the seven inputs do not have one size")
    for name, a in (("mfu", mfu), ("mfd", mfd), ("detru", du), ("detrd", dd), ("qv", qv)):
        if not np.all(np.isfinite(a)):
            return _rejected(nz, f"{name} is not finite")
    for name, bad in (("mfu < 0", mfu < 0), ("mfd > 0", mfd > 0), ("detru < 0", du < 0), ("detrd < 0", dd < 0),
                      ("qv < 0", qv < 0)):
        if np.any(bad):
            return _rejected(nz, name)
    if mfu[-1] != 0 or mfd[-1] != 0 or dd[-1] != 0:
        return _rejected(nz, "flux or downdraft detrainment at the model top")
    up, down = mfu > 0, mfd < 0
    for name, q, crossed in (("qtu", qtu, up), ("qtd", qtd, down)):
        water = q[crossed]
        if not (np.all(np.isfinite(water)) and np.all(water >= 0) and np.all(water < 1)):
            return _rejected(nz, f"{name} not finite or outside [0, 1) on a face with flux")

    with localcontext(CONTEXT):
        Mm = [ZERO] + [dec(v) for v in mfu]
        Nm = [ZERO] + [-dec(v) for v in mfd]
        Dum = [dec(v) for v in du]
        Ddm = [Nm[1]] + [dec(v) for v in dd[:-1]]
        for k in range(nz):              # layer k + 1 lies between faces k + 1 and k + 2, Mm[k] and Mm[k + 1]
            if Mm[k] == 0 and Mm[k + 1] == 0:
                Dum[k] = ZERO
            if Nm[k] == 0 and Nm[k + 1] == 0:
                Ddm[k] = ZERO
        tol = CLOSURE_FRACTION * max(max(Mm), max(Nm))
        closed_up, closed_down = [], []
        for k in range(nz):
            need = Mm[k] - Mm[k + 1]
            if need > Dum[k]:
                if need - Dum[k] > tol:
                    closed_up.append((k + 1, need - Dum[k]))
                Dum[k] = need
            need = Nm[k + 1] - Nm[k]
            if need > Ddm[k]:
                if need - Ddm[k] > tol:
                    closed_down.append((k + 1, need - Ddm[k]))
                Ddm[k] = need
        Eum = [Mm[k + 1] - Mm[k] + Dum[k] for k in range(nz)]
        Edm = [Nm[k] - Nm[k + 1] + Ddm[k] for k in range(nz)]
        fe = [ONE] * nz if fractions == "none" else [ONE / (ONE + dec(v)) for v in qv]
        fu, fd = [ONE] * (nz + 1), [ONE] * (nz + 1)
        for k in range(nz):              # export index k + 1 is face k + 2, the top face of layer k + 1
            if up[k]:
                fu[k + 1] = _plume_fraction(qtu[k], fe[k], fractions)
            if down[k]:
                fd[k + 1] = _plume_fraction(qtd[k], fe[k + 1], fractions)
        Mu = [fu[f] * Mm[f] for f in range(nz + 1)]
        Nd = [fd[f] * Nm[f] for f in range(nz + 1)]
        Du, Dd, Xu, Xd = [], [], [], []
        for k in range(nz):
            fuo = fu[k + 1] if Mm[k + 1] > 0 else fu[k]
            fdo = fd[k] if Nm[k] > 0 else fd[k + 1]
            Xu.append(fe[k] * Eum[k] - fuo * Dum[k] - (Mu[k + 1] - Mu[k]))
            Xd.append(fe[k] * Edm[k] - fdo * Ddm[k] - (Nd[k] - Nd[k + 1]))
            Du.append(fuo * Dum[k] + max(ZERO, Xu[k]))
            Dd.append(fdo * Ddm[k] + max(ZERO, Xd[k]))
    return Plumes(True, "", Mu, Du, Nd, Dd, closed_up, closed_down, Xu, Xd)


# ---------------------------------------------------------------- entrainment by continuity

@dataclass
class Operator:
    ok: bool
    reason: str
    Eu: list
    Ed: list


def _plume_entrainment(F, D, upward):
    """Entrainment of one plume by continuity, or (None, reason)."""
    nz = len(D)
    if len(F) != nz + 1:
        return None, "flux and detrainment sizes do not match"
    if not all(v.is_finite() for v in F + D):
        return None, "not finite"
    if any(v < 0 for v in F + D):
        return None, "negative flux or detrainment"
    if F[0] != 0 or F[nz] != 0:
        return None, "flux through the ground or top face"
    for k in range(nz):
        if D[k] > 0 and not (F[k] > 0 or F[k + 1] > 0):
            return None, f"detrainment outside the plume in layer {k + 1}"
    tol = ROUNDOFF_FRACTION * max(F)
    E = []
    for k in range(nz):
        e = F[k + 1] - F[k] + D[k] if upward else F[k] - F[k + 1] + D[k]
        if e < -tol:
            return None, f"negative entrainment {e:.3e} in layer {k + 1}"
        E.append(max(e, ZERO))
    return E, ""


def entrainment(Mu, Du, Nd, Dd):
    """Entrainment of one updraft and one downdraft by continuity, with the validity conditions above."""
    with localcontext(CONTEXT):
        Mu, Du, Nd, Dd = ([dec(v) for v in a] for a in (Mu, Du, Nd, Dd))
        Eu, reason = _plume_entrainment(Mu, Du, upward=True)
        if Eu is None:
            return Operator(False, f"updraft: {reason}", [ZERO] * len(Du), [ZERO] * len(Dd))
        Ed, reason = _plume_entrainment(Nd, Dd, upward=False)
        if Ed is None:
            return Operator(False, f"downdraft: {reason}", [ZERO] * len(Du), [ZERO] * len(Dd))
    return Operator(True, "", Eu, Ed)


# ---------------------------------------------------------------- kernel

def _decimal_plumes(plumes):
    return [([dec(v) for v in F], [dec(v) for v in E]) for F, E in plumes]


def courant_number(dt, m_d, ups, downs):
    """dt*max((sum Eu + Mtot(1:nz) + sum Ed + Ntot(2:nz+1))/m_d) for plumes given as (flux, entrainment)."""
    with localcontext(CONTEXT):
        ups, downs = _decimal_plumes(ups), _decimal_plumes(downs)
        m = [dec(v) for v in m_d]
        nz = len(m)
        mtot = [sum((M[f] for M, _ in ups), ZERO) for f in range(nz + 1)]
        ntot = [sum((N[f] for N, _ in downs), ZERO) for f in range(nz + 1)]
        return max(dec(dt) * (sum((E[k] for _, E in ups), ZERO) + mtot[k] + sum((E[k] for _, E in downs), ZERO)
                              + ntot[k + 1]) / m[k] for k in range(nz))


def near_integer(courant):
    """True when the Courant number is within 1e-6 of an integer."""
    return abs(courant - courant.to_integral_value()) < NEAR_INTEGER


def substeps(courant):
    return max(1, math.ceil(courant))


def _layer_budget(m_d, ups, downs):
    """(m, mtot, ntot, up, down) of the layer-budget form, each plume as (flux, entrainment, detrainment);
    called in CONTEXT."""
    ups, downs = _decimal_plumes(ups), _decimal_plumes(downs)
    m = [dec(v) for v in m_d]
    nz = len(m)
    mtot = [sum((M[f] for M, _ in ups), ZERO) for f in range(nz + 1)]
    ntot = [sum((N[f] for N, _ in downs), ZERO) for f in range(nz + 1)]
    if any(t[0] != 0 or t[nz] != 0 for t in (mtot, ntot)):
        raise ValueError("the ground and top faces must be closed")
    up = [(M, E, [M[k] + E[k] - M[k + 1] for k in range(nz)]) for M, E in ups]
    down = [(N, E, [N[k + 1] + E[k] - N[k] for k in range(nz)]) for N, E in downs]
    if any(d < 0 for _, _, D in up + down for d in D):
        raise ValueError("negative detrainment")
    return m, mtot, ntot, up, down


def _rhs(q, mtot, ntot, up, down):
    """m_d dq/dt of the layer-budget form for one species' gases q; called in CONTEXT."""
    nz = len(q)
    rhs = [ZERO] * nz
    for M, E, D in up:
        c = [ZERO] * nz
        for k in range(nz):
            below = c[k - 1] if k > 0 else ZERO
            if M[k] + E[k] > 0:
                c[k] = (M[k] * below + E[k] * q[k]) / (M[k] + E[k])
            rhs[k] += D[k] * c[k] - E[k] * q[k]
    for N, E, D in down:
        c = [ZERO] * nz
        for k in range(nz - 1, -1, -1):
            above = c[k + 1] if k < nz - 1 else ZERO
            if N[k + 1] + E[k] > 0:
                c[k] = (N[k + 1] * above + E[k] * q[k]) / (N[k + 1] + E[k])
            rhs[k] += D[k] * c[k] - E[k] * q[k]
    for k in range(nz):
        rhs[k] -= (mtot[k] + ntot[k + 1]) * q[k]
        if k < nz - 1:
            rhs[k] += mtot[k + 1] * q[k + 1]
        if k > 0:
            rhs[k] += ntot[k] * q[k - 1]
    return rhs


def kernel(dt, m_d, ups, downs, q0, check_integer=True):
    """(nsub, q after dt as doubles, courant) for q0 (nt, nz) under updrafts ups and downdrafts downs, each
    given as (flux on the nz+1 faces, entrainment in the nz layers). A Courant number within 1e-6 of an
    integer is rejected (ValueError) when check_integer is set: a double-precision count could differ."""
    with localcontext(CONTEXT):
        m, mtot, ntot, up, down = _layer_budget(m_d, ups, downs)
        nz = len(m)
        courant = courant_number(dt, m_d, ups, downs)
        if check_integer and near_integer(courant):
            raise ValueError(f"courant number {courant:.10e} is within 1e-6 of an integer")
        nsub = substeps(courant)
        dts = dec(dt) / nsub

        out = np.empty((len(q0), nz))
        for row in range(len(q0)):
            q = [dec(v) for v in q0[row]]
            for _ in range(nsub):
                rhs = _rhs(q, mtot, ntot, up, down)
                q = [q[k] + dts * rhs[k] / m[k] for k in range(nz)]
            out[row] = [float(v) for v in q]
    return nsub, out, courant


def tendency(m_d, ups, downs, q0):
    """The one-step tendency dq/dt [s-1] of q0 (nt, nz) in the layer-budget form, rounded once to double."""
    with localcontext(CONTEXT):
        m, mtot, ntot, up, down = _layer_budget(m_d, ups, downs)
        return np.array([[float(r / mk) for r, mk in zip(_rhs([dec(v) for v in row], mtot, ntot, up, down), m)]
                         for row in q0])


# ---------------------------------------------------------------- one captured column

@dataclass
class Analysis:
    """A captured column through the adapter and continuity: accepted when both accept it; then its Courant
    number at the column's dt and m_d, and nsub."""
    column: Column
    plumes: Plumes
    operator: Operator = None
    courant: Decimal = None
    nsub: int = None

    @property
    def accepted(self):
        return self.plumes.ok and self.operator is not None and self.operator.ok


def analyze(column):
    plumes = adapt(column.mfu, column.mfd, column.detru, column.detrd, column.qtu, column.qtd, column.qv)
    if not plumes.ok:
        return Analysis(column, plumes)
    op = entrainment(plumes.Mu, plumes.Du, plumes.Nd, plumes.Dd)
    if not op.ok:
        return Analysis(column, plumes, op)
    courant = courant_number(column.dt, column.m_d, [(plumes.Mu, op.Eu)], [(plumes.Nd, op.Ed)])
    return Analysis(column, plumes, op, courant, substeps(courant))


def reference(analysis, q0):
    """(nsub, q after dt, courant) of an accepted column."""
    p, op, c = analysis.plumes, analysis.operator, analysis.column
    return kernel(c.dt, c.m_d, [(p.Mu, op.Eu)], [(p.Nd, op.Ed)], q0)


def summary(column):
    """What the census and the fixture rules need of one captured column, as plain numbers. Fluxes are the
    exported moist ones [kg m-2 s-1]; the downdraft flux at the lowest half level is -mfd(1), on the top face of
    layer 1. pressure_error is max |(p(k) - p(k+1))/(GRAVITY*m_d(k)*(1 + qv(k))) - 1|, the scheme's layer mass
    against the captured dry layer mass."""
    a = analyze(column)
    c = column
    down = 0.0 - c.mfd                                   # the downdraft flux, downward (+0 where mfd is 0)
    base_face, base_flux = cloud_base(c.mfu, c.p, c.ktype)
    return dict(
        rank=c.rank, ordinal=c.ordinal, time=c.time, iCell=c.iCell, ktype=c.ktype,
        adapter_ok=a.plumes.ok, adapter_reason=a.plumes.reason,
        continuity_ok=a.accepted, continuity_reason=a.operator.reason if a.operator else "",
        closed_up=[(k, float(r)) for k, r in a.plumes.closed_up],
        closed_down=[(k, float(r)) for k, r in a.plumes.closed_down],
        largest_flux=float(max(c.mfu.max(), down.max(), 0.0)),
        courant=float(a.courant) if a.accepted else None,
        near_integer=bool(near_integer(a.courant)) if a.accepted else None,
        nsub=a.nsub,
        max_mfu=float(c.mfu.max()), max_mfd=float(down.max()), mfd_lowest=float(down[0]),
        zero_flux=bool(np.all(c.mfu == 0) and np.all(c.mfd == 0)),
        cloud_base_face=base_face, cloud_base_flux=base_flux,
        detrains_below_base=bool(base_face > 1 and np.any(c.detru[:base_face - 1] != 0)),
        pressure_error=float(np.max(np.abs((c.p[:-1] - c.p[1:]) / (GRAVITY * c.m_d * (1.0 + c.qv)) - 1.0))),
    )


# ---------------------------------------------------------------- one-step variants (part 4)

LEAST_FLUX = 1e-10                      # new Tiedtke's least flux, cmfcmin [kg m-2 s-1]
CROSS_CHECK_COURANT = 0.5               # our Courant number at the cross-check step is at most this
CUCTRACER_LIMIT = 0.8                   # cuctracer scales its fluxes above this moist Courant number


@dataclass(frozen=True)
class Variant:
    """The switches of one_step (module docstring, part 4); the defaults are the production operator. The plumes'
    coordinates are not a switch: they are those of the Fluxes passed to one_step."""
    detrain: str = "mixed"              # or "entering"
    start: float = 0.0                  # a: a downdraft starts as a*updraft + (1-a)*environment
    compensate: str = "upwind"          # or "above"
    gate: bool = False
    masks: bool = False
    lowest: bool = False
    least_flux: bool = False

    def __post_init__(self):
        if self.detrain not in ("mixed", "entering"):
            raise ValueError(f"detrain {self.detrain!r} is neither 'mixed' nor 'entering'")
        if self.compensate not in ("upwind", "above"):
            raise ValueError(f"compensate {self.compensate!r} is neither 'upwind' nor 'above'")
        if isinstance(self.start, bool) or not isinstance(self.start, (int, float)) or not 0 <= self.start <= 1:
            raise ValueError(f"start {self.start!r} is not a number in [0, 1]")
        for name in ("gate", "masks", "lowest", "least_flux"):
            if not isinstance(getattr(self, name), bool):
                raise ValueError(f"{name} {getattr(self, name)!r} is not True or False")


PRODUCTION = Variant()
CUCTRACER = Variant(detrain="entering", start=0.1, compensate="above", gate=True, masks=True, lowest=True,
                    least_flux=True)                    # on the moist plumes, column_fluxes(c, "moist")


@dataclass
class Fluxes:
    """The plumes of nc columns for one_step (float64, leading axis over columns): M, N (downward) on the nz+1
    faces; Eu, Du, Ed, Dd and the layer mass m in the nz layers."""
    M: np.ndarray
    Eu: np.ndarray
    Du: np.ndarray
    N: np.ndarray
    Ed: np.ndarray
    Dd: np.ndarray
    m: np.ndarray

    @staticmethod
    def stack(items):
        return Fluxes(*(np.concatenate([getattr(f, name) for f in items]) for name in Fluxes.__annotations__))


@dataclass
class Indices:
    """new Tiedtke's indices of nc columns, counted from the top as cuctracer takes them."""
    ktype: np.ndarray
    kcbot: np.ndarray
    kctop: np.ndarray
    kdtop: np.ndarray
    lddraf: np.ndarray

    @staticmethod
    def stack(items):
        return Indices(*(np.concatenate([getattr(x, name) for x in items]) for name in Indices.__annotations__))


def scheme_indices(mfu, mfd, p, ktype):
    """new Tiedtke's indices of one column, from its exported fluxes: kctop the highest half level with updraft
    flux, kdtop the highest with downdraft flux (klev + 1 without one, the scheme's value then), lddraf whether
    the downdraft has flux, and kcbot the cloud base of cloud_base (face b is half level nz + 2 - b; -1 when the
    updraft has no flux on face 2)."""
    mfu, mfd = np.asarray(mfu, dtype=np.float64), np.asarray(mfd, dtype=np.float64)
    nz = mfu.size
    up, down = np.nonzero(mfu > 0)[0], np.nonzero(mfd < 0)[0]
    base, _ = cloud_base(mfu, p, ktype)
    return Indices(ktype=np.array([ktype]), kcbot=np.array([nz + 2 - base if base else -1]),
                   kctop=np.array([nz - up.max() if up.size else -1]),
                   kdtop=np.array([nz - down.max() if down.size else nz + 1]), lddraf=np.array([down.size > 0]))


def column_fluxes(column, coordinates="dry", fractions="plume"):
    """One captured column's Fluxes: in dry coordinates the adapter's plumes with these dry fractions and their
    entrainment by continuity, on m_d; in moist coordinates the scheme's plumes as exported, with no closure
    (detrainment Dum(k) = detru(k), Ddm(k) = detrd(k-1), Ddm(1) = Nm(2)) and the entrainment by continuity
    unclipped, on dp/g."""
    c = column
    if coordinates == "moist":
        M, N = np.concatenate([[0.0], c.mfu]), np.concatenate([[0.0], 0.0 - c.mfd])
        Du, Dd = c.detru.copy(), np.concatenate([[N[1]], c.detrd[:-1]])
        Eu, Ed, m = M[1:] - M[:-1] + Du, N[:-1] - N[1:] + Dd, (c.p[:-1] - c.p[1:]) / GRAVITY
    elif coordinates == "dry":
        p = adapt(c.mfu, c.mfd, c.detru, c.detrd, c.qtu, c.qtd, c.qv, fractions=fractions)
        return dry_fluxes(Analysis(c, p, entrainment(p.Mu, p.Du, p.Nd, p.Dd) if p.ok else None))
    else:
        raise ValueError(f"coordinates {coordinates!r} are neither dry nor moist")
    return Fluxes(*(a[None, :] for a in (M, Eu, Du, N, Ed, Dd, m)))


def dry_fluxes(analysis):
    """The Fluxes of a column's dry plumes (an Analysis the adapter and continuity accepted), on m_d."""
    p, op = analysis.plumes, analysis.operator
    if not analysis.accepted:
        raise ValueError(f"{analysis.column.label}: {p.reason or op.reason}")
    arrays = [np.array([float(v) for v in a]) for a in (p.Mu, op.Eu, p.Du, p.Nd, op.Ed, p.Dd)]
    return Fluxes(*(a[None, :] for a in arrays + [analysis.column.m_d.copy()]))


def cross_check_step(courant, dt):
    """(dt_x, n): dt/n for the least whole n >= 1 that brings the Courant number courant (at dt) to 0.5 or less."""
    n = max(1, math.ceil(float(courant) / CROSS_CHECK_COURANT))
    return dt / n, n


def moist_courant(mfu, p, dt, kctop):
    """cuctracer's Courant number at step dt: the largest updraft flux on half level jk, for max(2, kctop) <= jk
    <= klev, times g*dt over the moist mass of the layer above that half level; mfu(k) is on half level
    nz + 1 - k, and the layer above it has dp = p(k+1) - p(k+2)."""
    mfu, p = np.asarray(mfu, dtype=np.float64), np.asarray(p, dtype=np.float64)
    k = np.arange(mfu.size - 1)
    ratio = mfu[k] * GRAVITY * dt / (p[k + 1] - p[k + 2])
    return float(np.max(np.where(mfu.size - k >= kctop, ratio, 0.0), initial=0.0))


def _divide(num, den, least_flux):
    if least_flux:
        den = np.maximum(den, LEAST_FLUX)
    return num / np.where(den != 0, den, 1.0)


def one_step(fl, q, v, dt=None, ix=None):
    """The one-step tendency dq/dt [s-1], (nc, nt, nz), of the gases q ((nt, nz) or (nc, nt, nz)) under the
    plumes fl of nc columns in variant v (module docstring, part 4). v.lowest needs the step dt [s] (nc values),
    v.masks and v.gate the scheme's indices ix. Arrays are 0-based: face f is the lower face of layer f."""
    M, N, m = fl.M.copy(), fl.N.copy(), fl.m
    nc, nz = m.shape
    q = np.broadcast_to(np.asarray(q, dtype=np.float64), (nc,) + np.shape(q)[-2:])
    nt = q.shape[1]
    face = np.arange(nz + 1)[None, :]
    if v.masks:
        if np.any(ix.kctop < 4) or np.any(ix.lddraf & (ix.kdtop < 3)):
            raise ValueError("cuctracer reads values it never sets when kctop < 4 or kdtop < 3")
        up_top, down_top = nz + 2 - ix.kctop, nz + 2 - ix.kdtop     # the faces of half levels kctop-1, kdtop-1
        M[face > up_top[:, None]] = 0.0
        N[(face > down_top[:, None]) | ~ix.lddraf[:, None]] = 0.0

    cu = np.zeros((nc, nt, nz + 1))                            # updraft gas crossing face f
    for k in range(nz):
        inflow, out, E = M[:, k, None], M[:, k + 1, None], fl.Eu[:, k, None]
        if v.detrain == "mixed":
            c = _divide(inflow * cu[:, :, k] + E * q[:, :, k], inflow + E, v.least_flux)
        else:
            c = _divide(inflow * cu[:, :, k] + E * q[:, :, k] - fl.Du[:, k, None] * cu[:, :, k], out, v.least_flux)
        cu[:, :, k + 1] = np.where(out > 0, np.where(inflow > 0, c, q[:, :, k]), 0.0)
        if v.masks and k + 1 < nz:                             # half level kctop-1 keeps the layer above's gas
            cu[:, :, k + 1] = np.where((up_top == k + 1)[:, None], q[:, :, k + 1], cu[:, :, k + 1])
    cd = np.zeros((nc, nt, nz + 1))                            # downdraft gas crossing face f
    for k in range(nz - 1, 0, -1):
        inflow, out, E = N[:, k + 1, None], N[:, k, None], fl.Ed[:, k, None]
        if v.detrain == "mixed":
            c = _divide(inflow * cd[:, :, k + 1] + E * q[:, :, k], inflow + E, v.least_flux)
        else:
            c = _divide(inflow * cd[:, :, k + 1] + E * q[:, :, k] - fl.Dd[:, k, None] * cd[:, :, k + 1], out,
                        v.least_flux)
        updraft = np.where(M[:, k, None] > 0, cu[:, :, k], q[:, :, k])
        start = v.start * updraft + (1.0 - v.start) * q[:, :, k]
        cd[:, :, k] = np.where(out > 0, np.where(inflow > 0, c, start), 0.0)
        if v.masks:                     # the downdraft starts on half level kdtop, whatever flows into it, and
            draft = ix.lddraf[:, None]  # half level kdtop-1 keeps the layer above's gas
            cd[:, :, k] = np.where(draft & (down_top - 1 == k)[:, None], start, cd[:, :, k])
            cd[:, :, k] = np.where(draft & (down_top == k)[:, None], q[:, :, k], cd[:, :, k])

    Mi, Ni = M[:, None, 1:nz], N[:, None, 1:nz]
    if v.compensate == "upwind":
        comp = -Mi * q[:, :, 1:nz] + Ni * q[:, :, :nz - 1]
    else:
        comp = -(Mi - Ni) * q[:, :, 1:nz]
    F = np.zeros((nc, nt, nz + 1))
    F[:, :, 1:nz] = Mi * cu[:, :, 1:nz] - Ni * cd[:, :, 1:nz] + comp
    if v.lowest:
        dt = np.asarray(dt, dtype=np.float64)[:, None]
        empties = (q[:, :, 0] - dt * F[:, :, 1] / m[:, 0, None] < 0) & np.any(N > 0, axis=1)[:, None]
        cd1 = _divide(M[:, 1, None] * cu[:, :, 1] + comp[:, :, 0] - q[:, :, 0] * m[:, 0, None] / dt, N[:, 1, None],
                      v.least_flux)
        reset = M[:, 1, None] * cu[:, :, 1] - N[:, 1, None] * cd1 + comp[:, :, 0]
        F[:, :, 1] = np.where(empties & ((N[:, 1, None] > 0) | v.least_flux), reset, F[:, :, 1])
    if v.masks:
        keep = face <= np.minimum(nz - 1, nz + 2 - ix.kctop)[:, None]
        F = np.where(keep[:, None, :], F, 0.0)
    R = (F[:, :, :-1] - F[:, :, 1:]) / m[:, None, :]
    if v.masks:
        keep = face[:, :nz] <= np.minimum(nz - 2, nz + 1 - ix.kctop)[:, None]
        R = np.where(keep[:, None, :], R, 0.0)
    if v.gate:
        transported = (ix.ktype != 0) & (ix.ktype != 3) & (ix.kcbot - ix.kctop >= 1)
        R = np.where(transported[:, None, None], R, 0.0)
    return R


# ---------------------------------------------------------------- species, cloud base, detrainment outside the plume

def species(nz):
    """The five species of the plume fixtures on nz layers [kg/kg]: two bottom layers, a pulse in layer 9, a
    gradient, a uniform profile and a zero species."""
    k = np.arange(nz)
    bottom = np.zeros(nz)
    bottom[:2] = [5e-9, 2.5e-9]
    aloft = np.where(k == 8, 4e-9, 0.0)
    gradient = 6e-9 * (nz - k) / nz
    uniform = np.full(nz, 3e-9)
    zero = np.zeros(nz)
    return np.vstack([bottom, aloft, gradient, uniform, zero])


def cloud_base(mfu, p, ktype):
    """(face, flux) of the updraft's cloud base, faces counted from 1 at the ground (mfu(k) is on face k+1).

    Below its cloud-base face b, new Tiedtke sets the updraft flux on every face g to
    mfu_b*((p(1) - p(g))/(p(1) - p(b)))**e, linear in pressure (e = 1), or quadratic for mid-level convection
    (ktype 3, e = 2), from the interface pressure p it receives. The cloud base is the highest face with flux
    from which this ramp reproduces the flux on every face below it within 1e-12 relative; it is face 2 when
    no ramp lies below. (0, 0.0) when the updraft has no flux on face 2."""
    mfu, p = np.asarray(mfu, dtype=np.float64), np.asarray(p, dtype=np.float64)
    if not mfu.size or not mfu[0] > 0:
        return 0, 0.0
    e = 2 if ktype == 3 else 1
    base = (0, 0.0)
    for b in range(2, mfu.size + 1):
        flux = mfu[b - 2]
        if not flux > 0:
            continue
        g = np.arange(2, b)
        ramp = flux * ((p[0] - p[g - 1]) / (p[0] - p[b - 1])) ** e
        if np.all(np.abs(mfu[g - 2] - ramp) <= RAMP_RTOL * flux):
            base = (b, float(flux))
    return base


def detrainment_outside(mfu, mfd, detru, detrd):
    """(updraft, downdraft): the exported detrainment in each layer that touches no face with that plume's flux,
    the detrainment the adapter drops, and 0 in every other layer. The exports may have leading axes over
    columns; the last axis is over layers k = 1..nz from the ground, and the results have the exports' shape.
    Layer k lies between faces k and k+1, which carry mfu(k-1) and mfu(k) (the ground face carries none); the
    updraft's detrainment there is detru(k), the downdraft's detrd(k-1) (in layer 1 the adapter takes what
    reaches face 2, which is never outside the downdraft)."""
    mfu, mfd, detru, detrd = (np.asarray(a, dtype=np.float64) for a in (mfu, mfd, detru, detrd))
    pad = [(0, 0)] * (mfu.ndim - 1) + [(1, 0)]           # a face without flux below the lowest layer
    up, down = np.pad(mfu > 0, pad), np.pad(mfd < 0, pad)
    up_touches = up[..., :-1] | up[..., 1:]
    down_touches = down[..., :-1] | down[..., 1:]
    down_detrainment = np.pad(detrd[..., :-1], pad)
    return np.where(up_touches, 0.0, detru), np.where(down_touches, 0.0, down_detrainment)
