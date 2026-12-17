#!/usr/bin/env python3
"""Make the C4 column fixtures from the eight ranks of a one-hour GF capture.

Capture with CHEMPAS_TEST_CU_GAS=capture CHEMPAS_TEST_CU_CAPTURE=1,3,5.
The double writes all owned columns (even inactive ones) at each selected call.
Rows in the text file are in the export's bottom-up order, read by test_cu_gf_column.
"""
import argparse
from decimal import localcontext
from pathlib import Path

import numpy as np

from plume_reference import CONTEXT, HEADER, ONE, ZERO, dec, kernel, species

NZ, DT = 55, 720
CALLS = (1, 3, 5)
CASES = ("deep", "shallow", "combined", "downdraft", "inactive")
RECORD = np.dtype([("cell", ">i4"), ("mask", ">i4"), ("values", ">f8", (11, NZ)), ("p", ">f8", (NZ + 1,))])


def reference(v):
    """Independently find the minimum dry entrainment satisfying both water corrections.

    Each entering parcel has environmental water, while detrained parcels have
    the departing plume's water (the incoming plume's at its end). Work in
    the direction of travel. The two constraints are E >= E_m/(1+qv) and
    E >= Fout - Fin + D_m/(1+q_plume). No inversion of rounded dry D.
    """
    with localcontext(CONTEXT):
        plumes = []
        for j in range(3):
            moist = [dec(x) for x in v[j]] + [ZERO]
            water = [dec(x) for x in v[j + 6]] + [ZERO]
            dry = [f/(ONE + w) for f, w in zip(moist, water)]
            entrain = []
            for k in range(NZ):
                a, b = (k, k+1) if j < 2 else (k+1, k)
                dm = dec(v[j + 3, k])
                em = moist[b] - moist[a] + dm
                if em < -dec(1e-12)*max(moist):
                    raise ValueError(f"negative entrainment in plume {j+1}, layer {k+1}")
                wp = water[b] if moist[b] else water[a]
                entrain.append(max(ZERO, em/(ONE + dec(v[9, k])), dry[b] - dry[a] + dm/(ONE + wp)))
            plumes.append((dry, entrain))
        return kernel(DT, v[10], plumes[:2], plumes[2:], species(NZ), check_integer=bool(v[:3].any()))


def blocks(path):
    with path.open("rb") as f:
        for call in CALLS:
            header = np.fromfile(f, dtype=HEADER, count=1)
            if (not len(header) or header["ordinal"][0] != call or header["nz"][0] != NZ
                    or header["time"][0] != (call-1)*DT):
                raise ValueError(f"{path}: unexpected header at call {call}")
            n = int(header["ncolumns"][0])
            if not 0 < n <= 40962:
                raise ValueError(f"{path}: invalid column count {n}")
            rows = np.fromfile(f, dtype=RECORD, count=n)
            if not np.array_equal(np.sort(rows["cell"]), np.arange(1, n+1)):
                raise ValueError(f"{path}: missing or duplicate cells at call {call}")
            yield call, rows
        if f.read(1):
            raise ValueError(f"{path}: unexpected trailing data")


def select(directory):
    """Take the largest flux in each class, using the weaker plume to rank mixed columns."""
    best = {}
    counts = {call: np.zeros(4, dtype=int) for call in CALLS}
    correction = 0.
    for rank in range(8):
        for call, rows in blocks(directory / f"gf_capture.{rank:04d}.bin"):
            v = rows["values"]
            flux, det = v[:, :3], v[:, 3:6]
            if (not np.isfinite(v).all() or (v < 0).any() or (v[:, 10] <= 0).any() or flux[:, :, 0].any()):
                raise ValueError(f"rank {rank}, call {call}: invalid export")
            upper = np.zeros_like(flux)
            upper[:, :, :-1] = flux[:, :, 1:]
            delta = upper - flux
            delta[:, 2] *= -1
            if ((delta + det < -1e-12*flux.max(axis=2, keepdims=True)).any()
                    or ((det > 0) & (upper + flux == 0)).any()):
                raise ValueError(f"rank {rank}, call {call}: moist plume continuity")
            water = v[:, 6:9]
            correction = max(correction, np.where(flux > 0, water/(1 + water), 0.).max())
            deep, shallow, down = flux.max(axis=2).T
            mask = rows["mask"]
            if (not np.array_equal(mask, (deep > 0) + 2*(shallow > 0))
                    or ((down > 0) & (deep == 0)).any()):
                raise ValueError(f"rank {rank}, call {call}: inconsistent activation")
            counts[call] += np.bincount(mask, minlength=4)
            scores = (deep*(mask == 1), shallow*(mask == 2), np.minimum(deep, shallow), down, mask == 0)
            for name, score in zip(CASES, scores):
                i = score.argmax()
                if score[i] > best.get(name, (0,))[0]:
                    best[name] = (score[i], rank, call, int(rows["cell"][i]), int(mask[i]), v[i].copy())
    if any(c.sum() != 40962 for c in counts.values()) or len(best) != len(CASES):
        raise ValueError("incomplete capture or missing activity class")
    for call, c in counts.items():
        print(f"call {call} inactive/deep/shallow/both {c.tolist()}")
    print(f"largest relative dry correction {correction:.8g}")
    return best


def render(best):
    out = [f"{len(CASES)} {NZ} {len(species(NZ))}"]
    for name in CASES:
        _, rank, call, cell, mask, v = best[name]
        nsub, qref, courant = reference(v)
        print(f"{name}: rank {rank} call {call} cell {cell}, Courant {courant:.5g}, {nsub} substeps")
        out.append(f"{name} {mask} {DT} {nsub} {rank} {call} {cell}")
        for row in np.vstack([v, species(NZ), qref]).T:
            out.append(" ".join(f"{x:.17g}" for x in row))
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(render(select(args.capture)))
