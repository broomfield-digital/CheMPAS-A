#!/usr/bin/env python3
"""Generate reference fixtures for the convective (plume) gas operator.

The reference is independent of the Fortran flux form: it integrates the
layer-budget form in exact rational arithmetic (fractions.Fraction) and rounds
the result once to double. A convection scheme exports, per plume, its dry
mass flux on faces and its detrainment in layers; MPAS level k = 1 is at the
ground and face k is the lower interface of layer k. The entrainment comes from
continuity on the exported detrainment,

    Eu(k) = Mu(k+1) - Mu(k) + Du(k),   Ed(k) = Nd(k) - Nd(k+1) + Dd(k),

and each of nsub explicit substeps of dt/nsub, with the plume concentrations
rebuilt from the current gases, applies

    m_d(k) dq(k)/dt = sum over plumes [D(k) c(k) - E(k) q(k)]
                      - (Mtot(k) + Ntot(k+1)) q(k) + Mtot(k+1) q(k+1) + Ntot(k) q(k-1),

where an updraft's concentration in layer k is
c(k) = (Mu(k) c(k-1) + Eu(k) q(k)) / (Mu(k) + Eu(k)) and a downdraft's is
c(k) = (Nd(k+1) c(k+1) + Ed(k) q(k)) / (Nd(k+1) + Ed(k)). nsub is
max(1, ceil(courant)), courant = dt*max((sum Eu + Mtot(1:nz) + sum Ed +
Ntot(2:nz+1))/m_d); a case whose courant number is within 1e-6 of an integer
is rejected, so the double-precision count cannot differ. Fluxes and layer
masses are dyadic, so the double-precision entrainment is exact too.

Usage: make_plume_fixtures.py [OUTDIR]   (default: this directory)
Each case is written to plume_<name>.txt:
    # comment
    nz nt nup ndown nsub
    dt
    m_d(1:nz)
    Mu rows (nup lines of nz+1 values), then Du rows (nup lines of nz)
    Nd rows (ndown lines of nz+1 values), then Dd rows (ndown lines of nz)
    q0 rows (nt lines of nz values)
    reference rows (nt lines)
"""
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

NZ = 12
UNIT = 1.0 / 1024.0          # fluxes are multiples of 2**-10 kg m-2 s-1


def frac(v):
    return Fraction(float(v))


def updraft(faces, extra=None):
    """Mu (NZ+1) from {face: flux} (1-based faces) and Du (NZ) for entrainment
    max(0, Mu(k+1)-Mu(k)) + extra(k) in each layer the plume crosses."""
    M = np.zeros(NZ + 1)
    for f, v in faces.items():
        M[f - 1] = v * UNIT
    E = np.zeros(NZ)
    for k in range(NZ):
        if M[k] > 0 or M[k + 1] > 0:
            E[k] = max(0.0, M[k + 1] - M[k]) + (extra or {}).get(k + 1, 0) * UNIT
    D = M[:NZ] + E - M[1:]
    assert np.all(D >= 0), "updraft detrainment must be >= 0"
    return M, D


def downdraft(faces, extra=None):
    """Nd (NZ+1) from {face: downward flux} and Dd (NZ) for entrainment
    max(0, Nd(k)-Nd(k+1)) + extra(k) in each layer the downdraft crosses."""
    N = np.zeros(NZ + 1)
    for f, v in faces.items():
        N[f - 1] = v * UNIT
    E = np.zeros(NZ)
    for k in range(NZ):
        if N[k] > 0 or N[k + 1] > 0:
            E[k] = max(0.0, N[k] - N[k + 1]) + (extra or {}).get(k + 1, 0) * UNIT
    D = N[1:] + E - N[:NZ]
    assert np.all(D >= 0), "downdraft detrainment must be >= 0"
    return N, D


def species():
    k = np.arange(NZ)
    bottom = np.zeros(NZ)
    bottom[:2] = [5e-9, 2.5e-9]
    aloft = np.where(k == 8, 4e-9, 0.0)
    gradient = 6e-9 * (NZ - k) / NZ
    uniform = np.full(NZ, 3e-9)
    zero = np.zeros(NZ)
    return np.vstack([bottom, aloft, gradient, uniform, zero])


def reference(dt, m_d, Mu, Du, Nd, Dd, q0):
    """nsub and the exact layer-budget solution after dt."""
    nz = m_d.size
    m = [frac(v) for v in m_d]
    up = []
    for M, D in zip(Mu, Du):
        M = [frac(v) for v in M]
        D = [frac(v) for v in D]
        up.append((M, D, [M[k + 1] - M[k] + D[k] for k in range(nz)]))
    dn = []
    for N, D in zip(Nd, Dd):
        N = [frac(v) for v in N]
        D = [frac(v) for v in D]
        dn.append((N, D, [N[k] - N[k + 1] + D[k] for k in range(nz)]))
    for _, _, E in up + dn:
        assert all(e >= 0 for e in E), "entrainment from continuity must be >= 0"
    mtot = [sum((M[f] for M, _, _ in up), Fraction(0)) for f in range(nz + 1)]
    ntot = [sum((N[f] for N, _, _ in dn), Fraction(0)) for f in range(nz + 1)]
    for tot in (mtot, ntot):
        assert tot[0] == 0 and tot[nz] == 0, "the ground and top faces must be closed"

    dt_f = frac(dt)
    courant = max(dt_f * (sum(E[k] for _, _, E in up) + mtot[k] + sum(E[k] for _, _, E in dn) + ntot[k + 1]) / m[k]
                  for k in range(nz))
    nearest = round(courant)
    if nearest > 0 and abs(courant - nearest) < Fraction(1, 10**6):
        raise ValueError(f"courant number {float(courant)} is within 1e-6 of an integer")
    nsub = max(1, math.ceil(courant))
    dts = dt_f / nsub

    out = np.empty_like(q0)
    for row in range(q0.shape[0]):
        q = [frac(v) for v in q0[row]]
        for _ in range(nsub):
            rhs = [Fraction(0)] * nz
            for M, D, E in up:
                c = [Fraction(0)] * nz
                for k in range(nz):
                    below = c[k - 1] if k > 0 else Fraction(0)
                    if M[k] + E[k] > 0:
                        c[k] = (M[k] * below + E[k] * q[k]) / (M[k] + E[k])
                    rhs[k] += D[k] * c[k] - E[k] * q[k]
            for N, D, E in dn:
                c = [Fraction(0)] * nz
                for k in range(nz - 1, -1, -1):
                    above = c[k + 1] if k < nz - 1 else Fraction(0)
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
    return nsub, out


def cases():
    rng = np.random.default_rng(20261215)
    uniform_m = np.full(NZ, 128.0)
    nonuniform_m = np.round((80.0 + 400.0 * rng.random(NZ)) * 16.0) / 16.0
    none = (np.zeros((0, NZ + 1)), np.zeros((0, NZ)))

    # rooted in layer 3, rising to layer 10 and detraining mostly over layers 7-10; the environment subsides
    deep = updraft({4: 20, 5: 36, 6: 48, 7: 56, 8: 50, 9: 30, 10: 12}, extra={5: 4, 6: 2, 8: 3, 9: 2})
    yield "deep", 600.0, uniform_m, deep, none

    # an updraft rooted in layer 1 and a downdraft from layer 6 that ends, detraining, in layer 1
    up = updraft({2: 24, 3: 40, 4: 52, 5: 60, 6: 44, 7: 20}, extra={3: 2, 5: 4})
    down = downdraft({2: 18, 3: 16, 4: 14, 5: 10, 6: 6}, extra={3: 2, 5: 1})
    yield "updown", 600.0, uniform_m, up, down

    # rooted in layer 5 over nonuniform layer masses, and a downdraft from layer 9 that ends in layer 4
    mid = updraft({6: 16, 7: 28, 8: 34, 9: 22, 10: 8}, extra={7: 3, 8: 2})
    mid_down = downdraft({5: 6, 6: 10, 7: 12, 8: 9, 9: 4}, extra={7: 1})
    yield "midlevel", 900.0, nonuniform_m, mid, mid_down

    # the updown plumes over light layers at a long step: at least five substeps
    yield "courant", 2700.0, np.full(NZ, 32.0), up, down

    # a deep plume from layer 1 to layer 11 and a shallow one from layer 2 to layer 4, in two substeps
    deep1 = updraft({2: 12, 3: 20, 4: 28, 5: 34, 6: 38, 7: 40, 8: 36, 9: 26, 10: 14, 11: 6}, extra={4: 2, 7: 3})
    shallow = updraft({3: 24, 4: 16}, extra={3: 4})
    two = (np.vstack([deep1[0], shallow[0]]), np.vstack([deep1[1], shallow[1]]))
    yield "twoplumes", 3000.0, uniform_m, two, none


def as_rows(pair):
    M, D = pair
    return np.atleast_2d(M), np.atleast_2d(D)


def main():
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    q0 = species()
    for name, dt, m_d, upd, dnd in cases():
        Mu, Du = as_rows(upd)
        Nd, Dd = as_rows(dnd)
        nsub, ref = reference(dt, m_d, Mu, Du, Nd, Dd, q0)
        if name == "courant":
            assert nsub >= 5, f"courant case needs at least 5 substeps, has {nsub}"
        rows = lambda a: [" ".join(f"{v:.17e}" for v in r) for r in a]
        lines = [f"# plume fixture '{name}', exact rational layer-budget form, {nsub} substeps",
                 f"{NZ} {q0.shape[0]} {Mu.shape[0]} {Nd.shape[0]} {nsub}", f"{dt:.17e}",
                 " ".join(f"{v:.17e}" for v in m_d)]
        lines += rows(Mu) + rows(Du) + rows(Nd) + rows(Dd) + rows(q0) + rows(ref)
        (outdir / f"plume_{name}.txt").write_text("\n".join(lines) + "\n")
        print(f"wrote plume_{name}.txt (nsub = {nsub})")


if __name__ == "__main__":
    main()
