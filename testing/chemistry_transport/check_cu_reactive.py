#!/usr/bin/env python3
"""Verify the eight coupled C6 cases from run_cu_qualification.sh.

History is the authoritative dry mixing ratio just before each chemistry step.
The PBL sees the complete domain immediately after chemistry. CU sees only
active columns, so only its increment can be added to the post-PBL total.
"""
import argparse
import csv
import json
from pathlib import Path
import re
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
from netCDF4 import Dataset

import check_cu_cadence as cadence
import check_cu_ntiedtke as cu
import check_transport_budget as budget
from prepare_cu_reactive import MECHANISMS, PARTITION, NO_ATOL, input_hashes

STEPS = 5
MOLAR_MASS = {"qNO": .030, "qNO2": .046, "qO3": .048, "qO2": .032, "qO": .016, "qO1D": .016}
GASES = {"lnox": cu.GASES, "chapman": tuple(MOLAR_MASS)}
N = {"qNO": 1, "qNO2": 1}
OX = {"qNO2": 1, "qO3": 1}
O = {"qNO": 1, "qNO2": 2, "qO3": 3, "qO2": 2, "qO": 1, "qO1D": 1}
INVARIANTS = {"lnox": {"N": N, "Ox": OX}, "chapman": {"N": N, "O": O}}
PROCESSES = ("PBL", "CU")
ERROR = re.compile(r"clipped negative|rollback|keeping previous chemistry state|consecutive failures|"
                   r"MUSICA Error|MPI_Abort|IEEE_INVALID|IEEE_OVERFLOW|IEEE_DIVIDE_BY_ZERO|\bERROR:", re.I)


def moles(masses, terms):
    return sum(masses[g] * n / MOLAR_MASS[g] for g, n in terms.items())


def max_relative(before, after):
    """All invariants and post-chemistry whole-domain masses in C6 are positive."""
    if not np.all(np.isfinite(before) & (before > 0)) or not np.all(np.isfinite(after)):
        raise ValueError("invalid mass at operator boundary")
    return float(np.max(np.abs((after - before) / before)))


def check_invariants(r, kind, boundary, before, after):
    drifts = r.metrics.setdefault("invariants", {}).setdefault(boundary, {})
    for label, terms in INVARIANTS[kind].items():
        drift = max_relative(moles(before, terms), moles(after, terms))
        drifts[label] = drift
        r.check(drift <= cu.MASS_RESID_PER_CALL, f"{boundary} {label} maximum relative change {drift:.3e}")


def check_operators(r, kind, history, rows, stride=1):
    """Check every transport step and both sides of each saved history.

    At stride > 1, no intermediate history exists to separate resolved
    transport from chemistry. Only the first solve and final resolved step
    in each output interval admit direct comparisons to saved fields.
    """
    def values(process, key):
        return {g: np.array([row[key] for row in rows[process, g]]) for g in GASES[kind]}

    initial = {g: v[:-1] for g, v in history.items()}
    final = {g: v[1:] for g, v in history.items()}
    post_chem = values("PBL", "before")
    post_pbl = values("PBL", "after")
    cu_increment = values("CU", "increment")
    post_cu = {g: post_pbl[g] + cu_increment[g] for g in post_pbl}
    first = {g: v[::stride] for g, v in post_chem.items()}
    last = {g: v[stride - 1::stride] for g, v in post_cu.items()}
    check_invariants(r, kind, "chemistry", initial, first)
    if stride > 1:
        check_invariants(r, kind, "all_post_chemistry", {g: v[0] for g, v in history.items()}, post_chem)
        check_invariants(r, kind, "resolved_and_chemistry", {g: v[:-1] for g, v in post_cu.items()},
                         {g: v[1:] for g, v in post_chem.items()})
    check_invariants(r, kind, "PBL", post_chem, post_pbl)
    check_invariants(r, kind, "CU_active", values("CU", "before"), values("CU", "after"))
    check_invariants(r, kind, "CU_domain", post_pbl, post_cu)
    check_invariants(r, kind, "resolved", last, final)
    for g in GASES[kind]:
        change = first[g] - initial[g]
        drift = max_relative(last[g], final[g])
        r.metrics["gases"][g].update(chemistry_kg=change.tolist(), resolved_max_rel=drift)
        r.check(drift <= cu.MASS_RESID_PER_CALL, f"{g} post-CU to next history maximum relative change {drift:.3e}")
    r.check(np.any(np.abs(first["qNO"] - initial["qNO"]) > 1e-3 * initial["qNO"]),
            "chemistry changes domain NO by more than 0.1% on at least one step")


def checked_rows(r, text, kind, mapping, steps=STEPS, dt=cu.DT):
    """Guard the identity, coverage and order of every mass used for chemistry accounting."""
    parsed = budget.parse(text)
    gases = GASES[kind]
    expected_times = [i * dt for i in range(steps)]
    if not r.check(len(parsed) == text.count("[transport] budget ") == 2 * steps * len(gases),
                   "all expected budget records parsed"):
        return {}
    result = {}
    for process in PROCESSES:
        counts = set()
        for index, (g, scalar) in enumerate(mapping, 1):
            rows = [x for x in parsed if x["process"] == process and x["gas"] == index]
            complete = ([x["t"] for x in rows] == expected_times and
                        all(x["scalar"] == scalar and (process != "PBL" or x["columns"] == cadence.NCELLS)
                            and 1 <= x.get("max_nsub", 0) <= budget.MAX_NSUB and np.isfinite(x["max_dq"])
                            and x["max_dq"] >= 0 and x["qmax"] >= x["qmin"] >= -cu.FLOOR_ATOL
                            and x["before"] > 0 and x["after"] > 0 and x["residual"] >= 0
                            and x["rel"] == x["increment"] / x["before"] for x in rows))
            if not r.check(complete, f"{process} {g} scalar {scalar}, times, columns, extrema and substeps"):
                return {}
            result[process, g] = rows
            counts.add(tuple(x["max_nsub"] for x in rows))
            peak = max(x["max_dq"] for x in rows)
            r.check(peak > 0, f"{process} redistributes {g}, peak layer change {peak:.3e} kg/kg")
        r.check(len(counts) == 1, f"{process} substep counts agree across gases")
    return result


def invalid_fields(ds):
    """NetCDF fill values can be finite even in an incomplete final record."""
    bad = []
    for name, var in ds.variables.items():
        if var.dtype.kind == "f":
            data = var[:]
            if np.ma.is_masked(data) or not np.isfinite(data).all():
                bad.append(name)
    return bad


def check_history(r, directory, kind, gf, steps=STEPS, stride=1, dt=cu.DT):
    path = directory / "history.nc"
    fields = {"xtime", "indexToCellID", "areaCell", "zgrid", "zz", "rho_zz", "theta", "rho",
              "qv", "qc", "qr", "qi", "qs", "qg", "rainc", "rainnc", *GASES[kind]}
    if gf:
        fields.update(("ni", "nr"))
    with Dataset(path) as ds:
        missing = sorted(fields - set(ds.variables))
        if not r.check(not missing, f"history contains all required fields (missing {missing})"):
            return {}
        times = [cu.model_time(i * dt) for i in range(0, steps + 1, stride)]
        message = ("history includes every step from initialization through one hour" if steps == STEPS and stride == 1
                   else f"history every {stride} steps through step {steps}")
        if not r.check(steps % stride == 0 and cu.xtimes(ds) == times, message):
            return {}
        cadence.cell_order(ds)
        bad = invalid_fields(ds)
        if not r.check(not bad, f"all floating-point fields complete and finite (invalid {bad})"):
            return {}
        ds.set_auto_mask(False)
        weight = ds["areaCell"][:][:, None] * np.diff(ds["zgrid"][:], axis=1) * ds["zz"][:]
        mass = weight[None] * ds["rho_zz"][:]
        if not r.check(mass.shape == (len(times), cadence.NCELLS, 55) and np.all(mass > 0),
                       "positive dry mass on the entire global grid"):
            return {}
        history = {}
        r.metrics["gases"] = {}
        for g in GASES[kind]:
            q = ds[g][:]
            if not r.check(q.shape == mass.shape and not cu.below_floor(q, q[0]),
                           f"{g} conforms to the dry grid and passes the column nonnegativity floor"):
                return {}
            history[g] = (q * mass).sum(axis=(1, 2))
            r.metrics["gases"][g] = dict(minimum=float(q.min()), maximum=float(q.max()),
                                         history_kg=history[g].tolist())
        no2 = ds["qNO2"][:2]
        r.check(no2[1].min() < .9 * no2[0].min() and no2[1].max() > 1.1 * no2[0].max(),
                "initially uniform NO2 shows both production and loss on step one" if stride == 1
                else f"initially uniform NO2 shows production and loss after {stride} steps")
        if kind == "chapman":
            r.check(history["qO1D"][0] == 0 and np.all(history["qO1D"][1:] > 0),
                    "photolysis produces excited oxygen from an initially zero field")
    check_invariants(r, kind, "history", {g: v[0] for g, v in history.items()}, history)
    return history


def check_case(directory, model, scheme, kind, enabled, *, inputs=None, steps=STEPS, stride=1, dt=cu.DT):
    r = cu.Report(directory.name, "reactive")
    text = cu.rank0_log(directory)
    if inputs is None:
        inputs = directory.parent / "inputs"
    _, convection, pbl, surface = cadence.SCHEMES[scheme]
    flag = "T" if enabled else "F"
    gases = GASES[kind]
    args = SimpleNamespace(model=model, convection=convection, pbl=pbl, sfclayer=surface, dt_cu=dt,
                           pbl_transport=flag, cu_transport=flag, budget=PROCESSES if enabled else (),
                           exit_status=int((directory / "exit-status").read_text()))
    cu.check_run_log(r, directory, text, args, steps, len(gases), dt)
    r.check(cu.counted(r"Output Log File for task\s+0 of\s+(\d+)", text) == 8, "eight MPI ranks")
    expected_init = "chapman.nc" if kind == "chapman" else "gas_init.nc"
    links = {"init.nc": expected_init, PARTITION: PARTITION}
    if kind == "chapman":
        links.update({n: n for n in ("data", "tuvx_chapman_nox.json", "tuvx_upper_atm.csv")})
    r.check(all((directory / name).samefile(inputs / target) for name, target in links.items())
            and (directory / MECHANISMS[kind]).read_bytes() == (inputs / MECHANISMS[kind]).read_bytes(),
            "run uses the staged inputs")
    logs = "\n".join(p.read_text(errors="replace") for p in cu.log_paths(directory))
    errors = [line for line in logs.splitlines() if ERROR.search(line)]
    r.check(not errors, f"no clipping, failed chemistry, invalid arithmetic or abort ({errors[:2]})")
    blocks = cu.STEP.split(text)[2::2]
    r.check([[float(t) for t in cadence.SOLVE.findall(b)] for b in blocks] == [[dt]] * steps,
            f"one complete {dt:g} s MICM solve per step")
    r.check("lightning source disabled" in text and
            [float(v) for v in re.findall(r"Effective absolute tolerance for NO: (\S+)", text)] == [NO_ATOL],
            "lightning disabled and effective NO tolerance verified")
    if kind == "chapman":
        rates = re.findall(r"\[TUV-x\] Photolysis reaction (\S+) index", text)
        r.check(sorted(rates) == sorted(("jO2", "jO3_O1D", "jO3_O", "jNO2"))
                and "[TUV-x] Initialized: n_photo=4" in text, "all four Chapman/NOx TUV-x rates initialized")
    else:
        r.check("using Phase 1 fallback" in text and "Cached PHOTO.jNO2" in text, "LNOx jNO2 enabled")
    mapping = [("q" + name, int(i)) for name, i in cu.MAPPED.findall(text)]
    valid = r.check(sorted(n for n, i in mapping) == sorted(gases) and len({i for n, i in mapping}) == len(gases),
                    f"unique gas map {mapping}")
    history = check_history(r, directory, kind, scheme == "gf", steps, stride, dt)
    if enabled:
        # A failed history invariant is precisely when the individual
        # boundaries matter most. Still require intact budgets before use.
        previous = len(r.data["failures"])
        for process in PROCESSES:
            cu.check_budget_lines(r, text, process, steps, scheme == "gf", ngases=len(gases), dt=dt)
        cadence.check_held(r, text, [i * dt for i in range(steps)], 8, False, scheme == "gf", dt=dt)
        if valid and history and len(r.data["failures"]) == previous:
            rows = checked_rows(r, text, kind, mapping, steps, dt)
            if rows:
                for (process, gas), records in rows.items():
                    r.metrics["budgets"][process]["gases"][gas].update(
                        max_dq=max(x["max_dq"] for x in records), max_nsub=max(x["max_nsub"] for x in records))
                check_operators(r, kind, history, rows, stride)
    else:
        r.check("[transport] budget " not in text, "no transport budget when both processes are disabled")
    return r


def compare(r, on, off, kind):
    gases = GASES[kind]
    namelist = (off.parent / "namelist.atmosphere").read_text()
    for option in ("pbl", "convective"):
        key = f"config_micm_{option}_transport"
        namelist = namelist.replace(f"{key} = .false.", f"{key} = .true.")
    r.check(namelist == (on.parent / "namelist.atmosphere").read_text(),
            "namelists match apart from the two transport switches")
    count, missing, different = cu.compare_variables(on, off, exclude=gases)
    r.check(count > 0 and not missing and not different,
            f"{count} non-gas fields bitwise identical, missing {missing}, differences {different}")
    with Dataset(on) as a, Dataset(off) as b:
        for ds in (a, b):
            ds.set_auto_mask(False)
        for g in gases:
            left, right = a[g][:], b[g][:]
            change = float(np.max(np.abs(left[1:] - right[1:])))
            r.check(not cu.bitwise_differences(left[0], right[0]) and change > 0,
                    f"{g} bitwise identical at start, maximum difference {change:.3e} kg/kg")
            r.metrics["gases"][g]["max_difference"] = change


def write_csv(path, results, *, sparse=False):
    """Only step-by-step histories support summing the isolated chemistry increments."""
    fields = ("max_abs_rel", "max_residual", "accumulated", "max_nsub", "max_dq")
    boundaries = ["sampled_resolved_max_rel"] if sparse else ["net_chemistry_kg", "resolved_max_rel"]
    with path.open("x", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["case", "ranks", "steps", "gas", "min_kg_kg", "max_kg_kg", "initial_kg", "final_kg",
                         *boundaries, "max_on_off_kg_kg", "min_active", "max_active",
                         *[p + "_" + k for p in PROCESSES for k in fields]])
        for name, case in results.items():
            m = case["metrics"]
            for gas, g in m["gases"].items():
                values = [g["minimum"], g["maximum"], g["history_kg"][0], g["history_kg"][-1]]
                if "budgets" in m:
                    active = m["budgets"]["CU"]["active_columns"]
                    if not sparse:
                        values.append(sum(g["chemistry_kg"]))
                    values += [g["resolved_max_rel"], g["max_difference"], min(active), max(active)]
                    values += [m["budgets"][p]["gases"][gas][k] for p in PROCESSES for k in fields]
                else:
                    values += [""] * (len(boundaries) + 3 + len(PROCESSES) * len(fields))
                writer.writerow([name, 8, m["time_steps"], gas,
                                 *[f"{v:.8e}" if isinstance(v, float) else v for v in values]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_root", type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("--json", required=True, type=Path)
    parser.add_argument("--csv", required=True, type=Path)
    args = parser.parse_args()
    if args.json.exists() or args.csv.exists() or args.json.resolve() == args.csv.resolve():
        parser.error("use two distinct new report paths")
    root = args.run_root.resolve()
    inputs = root / "inputs"
    hashes = json.loads((inputs / "sha256.json").read_text())
    if input_hashes(inputs, args.model) != hashes:
        parser.error("input or executable changed since staging")
    subprocess.run(["sha256sum", "--check", "--quiet", "provenance/staged-sha256.txt"], cwd=root, check=True)
    results = {}
    for scheme in cadence.SCHEMES:
        for kind in MECHANISMS:
            off = root / f"{scheme}-{kind}-off"
            on = root / f"{scheme}-{kind}-on"
            for case in (off, on):
                r = check_case(case, args.model, scheme, kind, case == on)
                if case == on and not r.data["failures"] and not results[off.name]["failures"]:
                    compare(r, on / "history.nc", off / "history.nc", kind)
                results[case.name] = r.data
    failed = [name for name, case in results.items() if case["failures"]]
    with args.json.open("x") as out:
        json.dump({"sha256": hashes, "cases": results, "failures": failed}, out, indent=2, allow_nan=False)
    if failed:
        print(f"FAIL {failed}")
        return 1
    write_csv(args.csv, results)
    print(f"PASS {len(results)} coupled reactive cases")
    return 0


if __name__ == "__main__":
    sys.exit(main())
