#!/usr/bin/env python3
"""Hand columns for the cross-check against Laura Fowler's cuctracer (unit/test_cu_ctracer_reference.F90) on the
branches of the routine that the captured fixtures do not reach.

Ten layers of dp = 5000 Pa from 1000 hPa, an updraft rooted at the ground on new Tiedtke's sub-cloud ramp, and
four gases, one nearly empty in the lowest layer. The fluxes are moist exports as the wrapper gives them (k = 1 at
the ground; mfu, mfd on the top face of layer k, detru in layer k, detrd in layer k+1), with no plume water and
no vapour. The indices come from the fluxes (ntiedtke_reference.scheme_indices), never set by hand, and the
downdraft has no gap, so the two known differences between the variant and cuctracer (ntiedtke_reference, part 4)
do not arise. Each column runs one branch, and the script checks that it does: the variant that reproduces
cuctracer (ntiedtke_reference.CUCTRACER) differs from the same variant with that branch switched off by more than
1e-3 of its largest tendency, or, for the gate, is zero where the ungated variant is not.

    lowest        a downdraft stronger than the updraft at the lowest half level empties the lowest layer of the
                  first gas within dt: the routine resets the downdraft gas on its top face (lowest)
    least_flux    the plumes of the lowest case scaled by 1e-9, so that every flux is below new Tiedtke's least
                  flux, 1e-10 kg m-2 s-1, and every plume concentration divides by it (least_flux)
    above_ground  a downdraft that detrains all of its flux in layer 2, with no flux on the top face of layer 1;
                  it starts no lowest-layer correction (lowest switched off changes nothing)
    gate          an updraft that is only the sub-cloud ramp, so that kcbot = kctop: the routine transports
                  nothing (gate)

Usage: make_cuctracer_hand.py [OUTDIR]   (OUTDIR default: this directory)
Writes cuctracer_hand.txt:
    # comment
    ncases
    then per case:
    # comment (the case and its branch)
    nz nt
    dt
    ktype kcbot kctop kdtop lddraf   (counted from the top; lddraf 1 or 0)
    p(1:nz+1)       interface pressure from the ground [Pa]
    mfu, mfd, detru, detrd   (one line of nz values each)
    q rows (nt lines of nz values)
    cuctracer variant tendency rows at dt [s-1] (nt lines)
Running it twice gives byte-identical files.
"""
import dataclasses
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ntiedtke_reference as nr  # noqa: E402
from make_ntiedtke_fixtures import rows  # noqa: E402

NZ = 10
DT = 720.0
P = 1e5 - 5000.0 * np.arange(NZ + 1)
Q = np.array([[1e-12, 1e-9] + [0.0] * 8, [5e-9, 2.5e-9] + [0.0] * 8, np.linspace(6e-9, 1e-9, NZ), np.full(NZ, 3e-9)])
UPDRAFT = [0.01, 0.02, 0.03, 0.03, 0.025, 0.02, 0, 0, 0, 0]
UPDRAFT_DETR = [0, 0, 0, 0.005, 0.01, 0.01, 0.02, 0, 0, 0]
DOWNDRAFT = [-0.02, -0.015, -0.01, -0.006, 0, 0, 0, 0, 0, 0]
MARGIN = 1e-3

# (name, branch switched off to show that it runs, description, mfu, mfd, detru, detrd, ktype)
CASES = [
    ("lowest", "lowest", "a downdraft stronger than the updraft at the lowest half level empties the lowest layer",
     UPDRAFT, DOWNDRAFT, UPDRAFT_DETR, [0] * NZ, 1),
    ("least_flux", "least_flux", "the lowest case's plumes times 1e-9, every flux below the least flux",
     [1e-9 * v for v in UPDRAFT], [1e-9 * v for v in DOWNDRAFT], [1e-9 * v for v in UPDRAFT_DETR], [0] * NZ, 1),
    ("above_ground", None, "a downdraft that detrains all of its flux in layer 2, none on the top face of layer 1",
     UPDRAFT, [0, -0.01, -0.008, -0.006, 0, 0, 0, 0, 0, 0], UPDRAFT_DETR, [0.01, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1),
    ("gate", "gate", "an updraft that is only the sub-cloud ramp, so that kcbot = kctop",
     [0.01, 0.02, 0.03, 0, 0, 0, 0, 0, 0, 0], [0] * NZ, [0, 0, 0, 0.03, 0, 0, 0, 0, 0, 0], [0] * NZ, 1),
]


def column(mfu, mfd, detru, detrd, ktype):
    zero = np.zeros(NZ)
    return nr.Column(rank=0, ordinal=0, time=0.0, iCell=0, ktype=ktype, dt=DT, mfu=np.array(mfu, dtype=float),
                     mfd=np.array(mfd, dtype=float), detru=np.array(detru, dtype=float),
                     detrd=np.array(detrd, dtype=float), qtu=zero, qtd=zero, qv=zero, m_d=(P[:-1] - P[1:]) / nr.GRAVITY,
                     p=P)


def case_lines(name, off, description, mfu, mfd, detru, detrd, ktype):
    """The fixture lines of one case; raises ValueError unless the case runs its branch."""
    c = column(mfu, mfd, detru, detrd, ktype)
    ix = nr.scheme_indices(c.mfu, c.mfd, c.p, c.ktype)
    fl = nr.column_fluxes(c, coordinates="moist")
    if nr.moist_courant(c.mfu, c.p, DT, ix.kctop[0]) > nr.CUCTRACER_LIMIT:
        raise ValueError(f"{name}: cuctracer would scale the fluxes")
    if not np.all(fl.Eu >= 0) or not np.all(fl.Ed >= 0):
        raise ValueError(f"{name}: the exports do not close by continuity")
    variant = nr.one_step(fl, Q, nr.CUCTRACER, dt=np.array([DT]), ix=ix)[0]
    others = {switch: nr.one_step(fl, Q, dataclasses.replace(nr.CUCTRACER, **{switch: False}), dt=np.array([DT]),
                                  ix=ix)[0] for switch in ("lowest", "least_flux", "gate")}
    scale = np.max(np.abs(variant))
    if off == "gate":
        runs = scale == 0 and np.max(np.abs(others["gate"])) > 0
    elif off is None:
        runs = (ix.lddraf[0] and c.mfd[0] == 0 and np.array_equal(variant, others["lowest"]) and scale > 0)
    else:
        runs = scale > 0 and np.max(np.abs(variant - others[off])) > MARGIN * scale
    if not runs:
        raise ValueError(f"{name}: the column does not run its branch")
    if off == "gate":
        what = "the routine transports nothing (gate)"
    elif off is None:
        what = "no lowest-layer correction"
    else:
        what = (f"branch {off}: the variant differs from the one with it switched off by more than {MARGIN:g} of its "
                f"largest tendency")
    return ([f"# case '{name}': {description}; {what}", f"{NZ} {Q.shape[0]}", f"{DT:.17e}",
             f"{ktype} {ix.kcbot[0]} {ix.kctop[0]} {ix.kdtop[0]} {int(ix.lddraf[0])}"]
            + rows(c.p) + rows(c.mfu) + rows(c.mfd) + rows(c.detru) + rows(c.detrd) + rows(Q) + rows(variant))


def text():
    lines = [f"# cuctracer hand columns (make_cuctracer_hand.py): {len(CASES)} cases on {NZ} layers of dp = 5000 Pa, "
             f"dt = {DT:g} s, indices from the fluxes, the tendency of the variant reproducing cuctracer [s-1]",
             f"{len(CASES)}"]
    for case in CASES:
        lines += case_lines(*case)
    return "\n".join(lines) + "\n"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    outdir = Path(argv[0]) if argv else Path(__file__).resolve().parent
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "cuctracer_hand.txt").write_text(text())
    print(f"wrote {outdir / 'cuctracer_hand.txt'}")


if __name__ == "__main__":
    main()
