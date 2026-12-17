"""Review all thirty new Tiedtke calls from the six-hour 120 km capture.

Reuse the decimal plume adapter and the C3 measurement switches. For each
column with a downdraft, integrate a pulse from *each* layer. Rows of the
resulting matrix are responses to individual unit mixing ratio pulses.
Keep only counts and extrema, so the full capture need not fit in memory.
"""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

import check_budget as limits
import measure_cu_ntiedtke as measure
from measure_cu_ntiedtke import nr
from qualification_record import sha256

DT = 720
NZ = 55
CALLS = 30
RULES = ("upwind", "above", "net_upwind")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def peak(group, name, value, where):
    value = float(value)
    require(np.isfinite(value), f"nonfinite {name} at {where}")
    if name not in group or value > group[name]["max"]:
        group[name] = {"max": value, "where": where}


def check_layout(directory):
    files = nr.capture_files(directory)
    expected = {f"cu_capture.{rank:04d}.bin" for rank in range(8)}
    require({p.name for p in directory.glob("cu_capture.*.bin")} == expected, "expected one file per rank")
    census = [dict(t=t * DT, **dict.fromkeys(measure.TYPES.values(), 0)) for t in range(CALLS)]
    pressure_error = 0.
    for path in files.values():
        calls = []
        for ordinal, time, nz, records in nr.blocks(path):
            calls.append(ordinal)
            require(1 <= ordinal <= CALLS and nz == NZ and time == (ordinal - 1) * DT,
                    f"{path} wrong grid or time at {ordinal}")
            ids = records["iCell"]
            require(np.all(ids > 0) and len(np.unique(ids)) == len(ids), f"{path} invalid cells at {ordinal}")
            for ktype, label in measure.TYPES.items():
                census[ordinal - 1][label] += int(np.count_nonzero(records["ktype"] == ktype))
            v = records["v"]
            moist = v[:, nr.FIELDS.index("m_d")] * (1 + v[:, nr.FIELDS.index("qv")])
            require(np.isfinite(moist).all() and (moist > 0).all(), f"{path} invalid mass at {ordinal}")
            error = np.abs(-np.diff(records["p"], axis=1) / (nr.GRAVITY * moist) - 1)
            require((error <= limits.MASS_RESID_PER_CALL).all(), f"{path} inconsistent dry mass at {ordinal}")
            pressure_error = max(pressure_error, float(error.max(initial=0.)))
        require(calls == list(range(1, CALLS + 1)), f"{path} incomplete or unordered capture")
    return dict(sha256={path.name: sha256(path) for path in files.values()},
                census=census, max_pressure_mass_error=pressure_error)


def inspect_column(c, report):
    require(c.ktype in measure.TYPES and np.all(np.isfinite(c.m_d)) and np.all(c.m_d > 0),
            f"{c.label} invalid type or layer mass")
    rec = measure.column_record(c)
    require(rec is not None and rec["nclosed"] == 0, f"{c.label} rejected or closed")
    where = rec["where"]
    name = measure.type_name(c.ktype)
    counts = report["counts"]
    counts[name] += 1
    counts["downdrafts"] += int(rec["lddraf"])
    counts["weak"] += int(c.mfu.max() < measure.WEAK_FLUX)
    zeros = measure.plume_water(c)["zero_water"]
    require(zeros == ([("updraft", 1)] if c.ktype == 3 else []), f"{c.label} unexpected zero water {zeros}")
    counts["zero_water"] += len(zeros)
    if zeros:
        face = rec["fluxes"]["plume"].M[0, 1]
        require(np.isclose(face, c.mfu[0] / (1 + c.qv[0]), rtol=1e-15, atol=0), f"{c.label} dry fraction")
        peak(report, "zero_water_dry_flux_change", c.mfu[0] / face - 1, where)
    for plume, k, side, distance, amount in measure.outside_layers(c)["outside"]:
        require(plume == "updraft" and side == "above", f"{c.label} unexpected outside {plume} {k} {side}")
        require(rec["fluxes"]["plume"].Du[0, k - 1] == 0, f"{c.label} retained stray detrainment")
        report["outside"].append(dict(where, k=k, distance=distance, ratio=amount / where["largest_flux"]))
    for plume, weak, raw, weighted in rec["faces"]:
        key = "below_1e-10" if weak else "at_or_above_1e-10"
        report["faces"][key] += 1
        for metric, value in (("raw", raw), ("weighted", weighted)):
            peak(report["humidity"], key + "_" + metric, value, dict(where, plume=plume))
            report["faces"][key + "_" + metric + "_above_one_percent"] += int(value > measure.LINE)
    for plume, terms in rec["reconcile"].items():
        for label, value in terms.items():
            peak(report["humidity"], "reconciled_" + label, value, dict(where, plume=plume))
    return rec


def pulse_response(fl, nsub, rule, dt=DT):
    """Columns share the operator during a step. Apply its substep matrix nsub times."""
    eye = np.eye(fl.m.shape[1])
    tendency = nr.one_step(fl, eye, nr.Variant(compensate=rule))
    return np.linalg.matrix_power(eye + (dt / nsub) * tendency, nsub)


def check_pulses(records, report):
    """Test the full update on all basis vectors, holding the plume and substep count fixed."""
    for n in sorted({r["nsub"] for r in records}):
        rows = [r for r in records if r["nsub"] == n]
        fl = nr.Fluxes.stack([r["fluxes"]["plume"] for r in rows])
        counts = report["counts"]
        counts["net_downward_plume_columns"] += int(np.sum(np.any(fl.N > fl.M, axis=1)))
        counts["net_downward_plume_faces"] += int(np.sum(fl.N > fl.M))
        for rule in RULES:
            matrix = pulse_response(fl, n, rule)
            mass_error = np.abs((matrix @ fl.m[:, :, None])[:, :, 0] / fl.m - 1)
            uniform = np.abs(matrix.sum(axis=1) - 1)
            negative = -matrix.min(axis=(1, 2))
            excess = matrix.max(axis=(1, 2)) - 1
            stats = report["pulses"].setdefault(rule, {"negative_columns": 0, "overshoot_columns": 0})
            for label, values in (("mass_residual", mass_error.max(axis=1)), ("uniform_error", uniform.max(axis=1)),
                                  ("undershoot", negative), ("overshoot", excess)):
                i = np.argmax(values)
                peak(stats, label, values[i], rows[i]["where"])
            stats["negative_columns"] += int(np.sum(negative > limits.UNIFORM_RTOL + limits.UNIFORM_ATOL))
            stats["overshoot_columns"] += int(np.sum(excess > limits.UNIFORM_RTOL + limits.UNIFORM_ATOL))


def compare(records, report, q0):
    """One-step tendencies, with C3's three nonuniform profiles and dry mass weights."""
    base = nr.Fluxes.stack([r["fluxes"]["plume"] for r in records])
    original = nr.one_step(base, q0, nr.PRODUCTION)
    downdraft = np.array([r["lddraf"] for r in records])
    for switch in (*measure.CONVERSIONS, "above", "net_upwind"):
        if switch in measure.CONVERSIONS:
            fl = nr.Fluxes.stack([r["fluxes"][switch] for r in records])
            other = nr.one_step(fl, q0, nr.PRODUCTION)
        else:
            other = nr.one_step(base, q0, nr.Variant(compensate=switch))
        num, den = measure.l1_terms(other, original, base.m)
        for group in measure.GROUPS:
            mask = np.array([group in r["groups"] for r in records])
            if switch in RULES:
                mask &= downdraft
            if not mask.any():
                continue
            key = f"{switch}/{group}"
            for j, species in enumerate(measure.SPECIES):
                stat = report["tendencies"].setdefault(key + "/" + species, dict(
                    compared=0, zero_reference=0, changed_zero=0, numerator=0., denominator=0., above_one_percent=0))
                selected = mask & (den[:, j] > 0)
                stat["zero_reference"] += int((mask & ~selected).sum())
                stat["changed_zero"] += int((mask & ~selected & (num[:, j] > 0)).sum())
                if selected.any():
                    ratio = num[selected, j] / den[selected, j]
                    stat["compared"] += len(ratio)
                    stat["above_one_percent"] += int(np.sum(ratio > measure.LINE))
                    stat["numerator"] += float(num[selected, j].sum())
                    stat["denominator"] += float(den[selected, j].sum())
                    i = np.flatnonzero(selected)[ratio.argmax()]
                    peak(stat, "relative", ratio.max(), records[i]["where"])
    down = [r for r in records if r["lddraf"]]
    for start in range(0, len(down), 64):
        check_pulses(down[start:start + 64], report)


def review(columns, batch=1024):
    report = dict(counts=Counter(), outside=[], faces=Counter(), humidity={}, tendencies={}, pulses={})
    records = []
    q0 = nr.species(NZ)
    for c in columns:
        records.append(inspect_column(c, report))
        if len(records) == batch:
            compare(records, report, q0)
            records.clear()
    if records:
        compare(records, report, q0)
    for stats in report["tendencies"].values():
        if stats["compared"]:
            stats["aggregate_relative"] = stats["numerator"] / stats["denominator"]
    for rule, stats in report["pulses"].items():
        require(stats["mass_residual"]["max"] <= limits.MASS_RESID_PER_CALL, f"{rule} mass residual")
        require(stats["uniform_error"]["max"] <= limits.UNIFORM_RTOL, f"{rule} uniform gas")
        if rule != "above":
            require(not (stats["negative_columns"] or stats["overshoot_columns"]), f"{rule} pulse bounds")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--json", required=True, type=Path)
    args = parser.parse_args()
    if args.json.exists():
        parser.error("use a new JSON path")
    layout = check_layout(args.capture)
    report = review(nr.iter_capture(args.capture, DT))
    require(all(report["counts"][kind] for kind in (*measure.TYPES.values(), "downdrafts")),
            "capture missing a required plume population")
    report.update(layout)
    with args.json.open("x") as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")
    print(report["counts"])


if __name__ == "__main__":
    main()
