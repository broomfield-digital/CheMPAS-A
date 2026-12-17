"""Independent 50-digit layer budget shared by the convective column tests.

Plumes are (face mass flux, layer entrainment) pairs in dry-air units. The reference
computes mixing and detrainment explicitly in each layer, then adds compensating
environmental transport and updates the layer mass. Each adapter supplies its own plumes.
"""
import math
from decimal import Context, Decimal, localcontext

import numpy as np

PRECISION = 50
CONTEXT = Context(prec=PRECISION)
NEAR_INTEGER = Decimal("1e-6")          # a Courant number this close to an integer may round to another nsub
ZERO, ONE = Decimal(0), Decimal(1)


def dec(value):
    """A value as an exact Decimal (a double converts exactly)."""
    return value if isinstance(value, Decimal) else Decimal(float(value))


HEADER = np.dtype([("ordinal", ">i4"), ("nz", ">i4"), ("ncolumns", ">i4"), ("time", ">f8")])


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
