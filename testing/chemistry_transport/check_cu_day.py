"""Check the C8 24-hour pairs and tabulate vertical redistribution above ground.

The profile CSV compares cases with gas PBL and CU together on and off. Species are
in kg and conserved families in mol. Each d_* field is the signed on-minus-off
inventory of that height band, in the same units as the whole-domain amounts.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import numpy as np
from netCDF4 import Dataset

import check_cu_reactive as reactive
from check_cu_reactive import cu, cadence
from qualification_record import sha256

DAY_DT = {"nt": 720, "gf": 360}
HOURS = (6, 12, 18, 24)
BANDS = [f"d_{k}_{k+1}km" for k in range(15)] + ["d_ge15km"]


class HeightBins:
    """Interpolate cumulative inventory assuming constant density within a layer."""

    def __init__(self, zgrid):
        z = zgrid - zgrid[:, :1]
        dz = np.diff(z, axis=1)
        if not np.isfinite(z).all() or not np.all(dz > 0):
            raise ValueError("invalid vertical grid")
        self.mid = z[:, :-1] + dz / 2
        cells = np.arange(z.shape[0])
        self.edges = []
        for height in range(1000, 16000, 1000):
            k = np.minimum((z <= height).sum(axis=1) - 1, z.shape[1] - 2)
            fraction = np.minimum(1., (height - z[cells, k]) / dz[cells, k])
            self.edges.append((cells, k, fraction))

    def inventory(self, amount):
        """Band totals followed by the unnormalized first moment in amount m."""
        cumulative = np.cumsum(amount, axis=1)
        below = [(cumulative[c, k] - (1. - f) * amount[c, k]).sum() for c, k, f in self.edges]
        return np.r_[np.diff([0., *below, amount.sum()]), (self.mid * amount).sum()]


def profiles(on, off, kind):
    """Use the bitwise-identical dry mass after the pair comparison.

    Subtract gas mixing ratios before integrating the differences. In
    particular, a small O2 signal can be lost between two global sums.
    """
    with Dataset(on / "history.nc") as a, Dataset(off / "history.nc") as b:
        a.set_auto_mask(False)
        b.set_auto_mask(False)
        z = a["zgrid"][:]
        bins = HeightBins(z)
        weight = a["areaCell"][:][:, None] * np.diff(z, axis=1) * a["zz"][:]
        for t in range(1, len(HOURS) + 1):
            mass = weight * a["rho_zz"][t]
            states = ({}, {}, {})
            for g in reactive.GASES[kind]:
                left, right = a[g][t], b[g][t]
                for values, q in zip(states, (left, right, left - right)):
                    values[g] = bins.inventory(q * mass)
            for values in states:
                for name, terms in reactive.INVARIANTS[kind].items():
                    values[name] = reactive.moles(values, terms)
            yield states


def redistribution(case, hour, species, on, off, delta):
    """Use the source run's own total for each centroid, including reactive species."""
    if any(x.shape != (len(BANDS) + 1,) for x in (on, off, delta)):
        raise ValueError("expected all height bands and one first moment")
    total_on, total_off = on[:-1].sum(), off[:-1].sum()
    if (not np.isfinite([on, off, delta]).all() or min(total_on, total_off) <= 0
            or min(on.min(), off.min()) < -cu.MASS_RESID_PER_CALL * max(total_on, total_off)):
        raise ValueError(f"invalid inventory in {case} hour {hour} for {species}")
    change = delta[:-1]
    tol = cu.MASS_RESID_PER_CALL * max(total_on, total_off)
    if (abs(change.sum() - (total_on - total_off)) > tol
            or not np.allclose(change, on[:-1] - off[:-1], atol=tol, rtol=0.)):
        raise ValueError("band differences do not account for domain change")
    return dict(case=case, hour=hour, tracer=species, unit="kg" if species.startswith("q") else "mol",
                total_on=total_on, total_off=total_off, centroid_on_m=on[-1] / total_on,
                centroid_off_m=off[-1] / total_off, **dict(zip(BANDS, change)))


def day_settings(text, kind, dt):
    """Check the experiments' generated single-assignment namelists, including solar forcing."""
    settings = {}
    for line in text.splitlines():
        if "=" in line:
            key, value = map(str.strip, line.split("=", 1))
            settings.setdefault(key.lower(), []).append(value)
    expected = dict(config_run_duration="'1_00:00:00'", config_dt=f"{dt}.0", config_conv_interval="'none'",
                    config_chemistry_use_grid_coords="true", config_lnox_source_rate="0.0",
                    config_chemistry_interval="0.0", config_chem_substeps="1",
                    config_micm_file=f"'{reactive.MECHANISMS[kind]}'", config_micm_transport_budget=".true.")
    if kind == "chapman":
        expected.update(config_tuvx_update_interval="3600.0", config_tuvx_top_extension="true",
                        config_tuvx_upper_column_mode="'legacy_static'", config_j_no2_max="0.0",
                        config_tuvx_config_file="'tuvx_chapman_nox.json'",
                        config_tuvx_extension_file="'tuvx_upper_atm.csv'")
    else:
        expected.update(config_tuvx_config_file="''", config_j_no2_max="0.01")
    return [k for k, v in expected.items() if settings.get(k) != [v]]


def check_case(directory, scheme, kind, enabled, inputs, model, hashes):
    if json.loads((directory / "input-hashes.json").read_text()) != hashes:
        raise ValueError(f"changed model or inputs for {directory}")
    subprocess.run(["sha256sum", "--quiet", "--check", "staged-sha256.txt"], cwd=directory, check=True)
    dt = DAY_DT[scheme]
    r = reactive.check_case(directory, model, scheme, kind, enabled, inputs=inputs,
                            steps=86400 // dt, stride=21600 // dt, dt=dt)
    wrong = day_settings((directory / "namelist.atmosphere").read_text(), kind, dt)
    r.check(not wrong, f"one day, grid coordinates and reaction settings (mismatches {wrong})")
    r.metrics["sha256"] = {name: sha256(directory / name) for name in
                           ("staged-sha256.txt", "history.nc", "log.atmosphere.0000.out")}
    return r


def compare_pair(on, off, kind, scheme, results):
    reactive.compare(results[True], on / "history.nc", off / "history.nc", kind)
    if results[True].data["failures"]:
        return []
    rows = []
    for t, (hour, (a, b, delta)) in enumerate(zip(HOURS, profiles(on, off, kind)), 1):
        for name in a:
            row = redistribution(f"{scheme}-{kind}", hour, name, a[name], b[name], delta[name])
            for mode, key in ((True, "total_on"), (False, "total_off")):
                gases = results[mode].metrics["gases"]
                totals = {g: x["history_kg"][t] for g, x in gases.items()}
                expected = totals[name] if name in totals else reactive.moles(totals, reactive.INVARIANTS[kind][name])
                if abs(row[key] - expected) > cu.MASS_RESID_PER_CALL * expected:
                    raise ValueError(f"band inventory disagrees with {key} history for {name}")
            rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("run_root", type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("--json", required=True, type=Path)
    parser.add_argument("--csv", required=True, type=Path)
    parser.add_argument("--budgets", required=True, type=Path, help="per-species transport budget CSV")
    args = parser.parse_args()
    outputs = (args.csv, args.json, args.budgets)
    if any(p.exists() for p in outputs) or len({p.resolve() for p in outputs}) != len(outputs):
        parser.error("use three distinct new report paths")
    inputs = args.inputs.resolve()
    hashes = reactive.input_hashes(inputs, args.model)
    if hashes != json.loads((inputs / "sha256.json").read_text()):
        parser.error("the model or a C6 input has changed")
    cases, rows = {}, []
    for scheme in cadence.SCHEMES:
        for kind in reactive.MECHANISMS:
            dirs = {flag: args.run_root / f"{scheme}-{kind}-{mode}" for flag, mode in ((False, "off"), (True, "on"))}
            pair = {flag: check_case(d, scheme, kind, flag, inputs, args.model, hashes) for flag, d in dirs.items()}
            if not any(r.data["failures"] for r in pair.values()):
                rows.extend(compare_pair(dirs[True], dirs[False], kind, scheme, pair))
            cases.update({r.case: r.data for r in pair.values()})
    failed = [k for k, v in cases.items() if v["failures"]]
    with args.json.open("x") as out:
        json.dump(dict(sha256=hashes, cases=cases, failures=failed), out, indent=2, allow_nan=False)
    if failed:
        raise SystemExit(f"FAIL {failed}")
    if len(cases) != 8 or len(rows) != 104:
        raise SystemExit("incomplete set of C8 pairs or profiles")
    reactive.write_csv(args.budgets, cases, sparse=True)
    with args.csv.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.12e}" if isinstance(v, float) else v for k, v in row.items()})
    print(f"PASS {len(cases)} full-day cases, {len(rows)} profiles")


if __name__ == "__main__":
    main()
