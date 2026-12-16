#!/usr/bin/env python3
"""Independent references for new Tiedtke's plumes as a dry gas operator, on the columns a model run captured.

Three parts, each written from its rule and not from the Fortran:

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

   The export is rejected, with zero outputs, unless the seven arrays have one size; mfu, mfd, du, dd and qv
   are finite; mfu >= 0, mfd <= 0, du >= 0, dd >= 0, qv >= 0; mfu(nz) = mfd(nz) = dd(nz) = 0; and qtu (qtd) is
   finite and in [0, 1) wherever mfu > 0 (mfd < 0). Plume water is read only on a face with flux.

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

Also: the five species of the plume fixtures on nz layers, and the cloud-base face of a captured updraft.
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
    """Dry plumes of one column: Mu, Nd on the nz+1 faces, Du, Dd in the nz layers (Decimal, kg m-2 s-1), and
    the closures of the scheme's rule as (layer k from the ground, raise in kg m-2 s-1) per plume."""
    ok: bool
    reason: str
    Mu: list
    Du: list
    Nd: list
    Dd: list
    closed_up: list = field(default_factory=list)
    closed_down: list = field(default_factory=list)

    @property
    def nclosed(self):
        return len(self.closed_up) + len(self.closed_down)


def _rejected(nz, reason):
    return Plumes(False, reason, [ZERO] * (nz + 1), [ZERO] * nz, [ZERO] * (nz + 1), [ZERO] * nz)


def adapt(mfu, mfd, du, dd, qtu, qtd, qv):
    """new Tiedtke's moist exports of one column -> dry Plumes, by the rule in the module docstring."""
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
        fe = [ONE / (ONE + dec(v)) for v in qv]
        fu, fd = [ONE] * (nz + 1), [ONE] * (nz + 1)
        for k in range(nz):              # export index k + 1 is face k + 2, the top face of layer k + 1
            if up[k]:
                fu[k + 1] = ONE - dec(qtu[k]) if qtu[k] > 0 else fe[k]
            if down[k]:
                fd[k + 1] = ONE - dec(qtd[k]) if qtd[k] > 0 else fe[k + 1]
        Mu = [fu[f] * Mm[f] for f in range(nz + 1)]
        Nd = [fd[f] * Nm[f] for f in range(nz + 1)]
        Du, Dd = [], []
        for k in range(nz):
            fuo = fu[k + 1] if Mm[k + 1] > 0 else fu[k]
            fdo = fd[k] if Nm[k] > 0 else fd[k + 1]
            Du.append(fuo * Dum[k] + max(ZERO, fe[k] * Eum[k] - fuo * Dum[k] - (Mu[k + 1] - Mu[k])))
            Dd.append(fdo * Ddm[k] + max(ZERO, fe[k] * Edm[k] - fdo * Ddm[k] - (Nd[k] - Nd[k + 1])))
    return Plumes(True, "", Mu, Du, Nd, Dd, closed_up, closed_down)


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


def kernel(dt, m_d, ups, downs, q0, check_integer=True):
    """(nsub, q after dt as doubles, courant) for q0 (nt, nz) under updrafts ups and downdrafts downs, each
    given as (flux on the nz+1 faces, entrainment in the nz layers). A Courant number within 1e-6 of an
    integer is rejected (ValueError) when check_integer is set: a double-precision count could differ."""
    with localcontext(CONTEXT):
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
        courant = courant_number(dt, m_d, ups, downs)
        if check_integer and near_integer(courant):
            raise ValueError(f"courant number {courant:.10e} is within 1e-6 of an integer")
        nsub = substeps(courant)
        dts = dec(dt) / nsub

        out = np.empty((len(q0), nz))
        for row in range(len(q0)):
            q = [dec(v) for v in q0[row]]
            for _ in range(nsub):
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
                q = [q[k] + dts * rhs[k] / m[k] for k in range(nz)]
            out[row] = [float(v) for v in q]
    return nsub, out, courant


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


# ---------------------------------------------------------------- species and cloud base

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
