"""Attribute the 720 s GF LNOx pilot's excess nitrogen to resolved transport.

The trace is a second integration using build_cu_clip_trace.sh. Require the
two histories and the budget rows to agree before using its pre-clamp data.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

from check_cu_day import cu, reactive, day_settings


def read_clips(text, mapping, steps):
    """Per-cell corrections greater than 1e-15 kg in the diagnostic build."""
    result = []
    for line in text.splitlines():
        if "C8 clip " not in line:
            continue
        values = line.split("C8 clip ", 1)[1].split()
        step, slot, block, cell, level = map(int, values[:5])
        q, kg, vertical, horizontal = map(float, values[5:])
        if (not 1 <= step <= steps or not 1 <= level <= 55 or cell < 1 or slot not in mapping
                or not np.isfinite([q, kg, vertical, horizontal]).all() or q >= 0. or kg <= 0.
                or min(vertical, horizontal) < 0):
            raise ValueError(f"invalid correction: {line}")
        result.append(dict(step=step, gas=mapping[slot], block=block, cell=cell, layer=level,
                           raw_kg_kg=q, added_kg=kg, vertical_out=vertical, horizontal_out=horizontal))
    return sorted(result, key=lambda x: (x["step"], x["gas"], x["block"], x["cell"], x["layer"]))


def account(rows, clips, final, steps):
    """Compare the resolved plus next chemistry change with the known positive corrections."""
    before, after, added = {}, {}, {}
    for g in reactive.GASES["lnox"]:
        before[g] = np.array([x["after"] for x in rows["PBL", g]]) + np.array(
            [x["increment"] for x in rows["CU", g]])
        after[g] = np.array([x["before"] for x in rows["PBL", g][1:]] + [final[g]])
        added[g] = np.zeros(steps)
    for row in clips:
        added[row["gas"]][row["step"] - 1] += row["added_kg"]
    errors = {}
    for family, terms in reactive.INVARIANTS["lnox"].items():
        start = reactive.moles(before, terms)
        residual = reactive.moles(after, terms) - start - reactive.moles(added, terms)
        errors[family] = float(np.max(np.abs(np.cumsum(residual))) / start[0])
    return errors


def diagnose(pilot, trace):
    steps = 120
    nml = (pilot / "namelist.atmosphere").read_text()
    if nml != (trace / "namelist.atmosphere").read_text() or day_settings(nml, "lnox", 720):
        raise ValueError("expected matching GF LNOx pilot settings at 720 s")
    count, missing, changed = cu.compare_variables(pilot / "history.nc", trace / "history.nc")
    if not count or missing or changed:
        raise ValueError(f"history mismatch: {missing} {changed}")
    log = cu.rank0_log(pilot)
    traced = cu.rank0_log(trace)
    if (any(cu.FINISHED not in t for t in (log, traced))
            or reactive.budget.parse(log) != reactive.budget.parse(traced)
            or cu.MAPPED.findall(log) != cu.MAPPED.findall(traced)):
        raise ValueError("incomplete runs or different gas budgets")
    mapping = [("q" + name, int(i)) for name, i in cu.MAPPED.findall(log)]
    if dict(mapping) != {"qO3": 9, "qNO2": 10, "qNO": 11}:
        raise ValueError("expected GF LNOx scalar slots")
    r = cu.Report(pilot.name, "pilot")
    rows = reactive.checked_rows(r, log, "lnox", mapping, steps)
    if r.data["failures"]:
        raise ValueError("invalid pilot budget rows")
    history = reactive.check_history(r, pilot, "lnox", True, steps, 30)
    # The uncorrected pilot must still trip the original invariant check.
    if len(r.data["failures"]) != 1 or "history N maximum" not in r.data["failures"][0]:
        raise ValueError("expected the pilot's isolated history N drift")
    clips = read_clips((trace / "run.out").read_text(), {i: g for g, i in mapping}, steps)
    errors = account(rows, clips, {g: v[-1] for g, v in history.items()}, steps)
    print(f"{count} identical fields, {len(clips)} corrections, maximum cumulative relative residual {errors}")
    if not clips or not all(e <= cu.MASS_RESID_PER_CALL for e in errors.values()):
        raise ValueError("unexplained drift in the pilot")
    return clips


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("trace", type=Path)
    parser.add_argument("--csv", type=Path, required=True)
    args = parser.parse_args()
    rows = diagnose(args.pilot, args.trace)
    with args.csv.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
