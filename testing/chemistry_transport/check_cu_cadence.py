#!/usr/bin/env python3
"""Run and verify the 120-km C5 cadence, restart and MPI cases (#41).

Source the model environment first. Use a new RUN_ROOT, or --check-only to
check existing output. The input tree needs the 2-, 4- and 8-rank partitions.
The separate check_realized_increment.sh exercises chemistry with a known CU
operator at rest. Here both production schemes run with their paired PBL.
"""
import argparse
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
from netCDF4 import Dataset

import check_cu_ntiedtke as cu
import check_transport_budget as budget
from check_budget import PARALLEL_ATOL, PARALLEL_RTOL, UNIFORM_ATOL, UNIFORM_RTOL

HERE = Path(__file__).resolve().parent
DT = int(cu.DT)
NCELLS = 40962
SCHEMES = {
    "nt": ("mesoscale_reference", "cu_ntiedtke", "bl_ysu", "sf_monin_obukhov_rev"),
    "gf": ("convection_permitting", cu.GF, "bl_mynn", "sf_mynn"),
}
ALARM = re.compile(r"\bL_CONV\s*=\s*([TF])")
SOLVE = re.compile(r"MICM final time \(s\):\s*(\S+)")


@dataclass(frozen=True)
class Case:
    tag: str
    hours: int
    interval: int = 2160
    chemistry: int = 1                  # solve every N steps, accumulating dt
    ranks: int = 8
    restart_hour: int = 0               # write checkpoints this often
    start: int = 0                      # resume at this hour
    parent: str = ""

    @property
    def steps(self):
        return self.hours * 3600 // DT

    @property
    def native(self):
        return self.tag.startswith("native-")

    def options(self, scheme, root):
        interval = "none" if self.interval == DT else f"00:{self.interval // 60:02d}:00"
        restart = f"{self.restart_hour:02d}:00:00" if self.restart_hour else "none"
        args = [f"suite={SCHEMES[scheme][0]}", f"duration={self.hours:02d}:00:00",
                f"conv_interval={interval}", f"restart_interval={restart}", f"ranks={self.ranks}"]
        if self.native:
            return args + ["history=native"]
        args += ["cu_transport=.true.", "pbl_transport=.true.", "budget=.true.", "history=cadence"]
        if self.chemistry > 1:
            args.append(f"chemistry_interval={self.chemistry * DT}")
        if self.parent:
            path = root / f"{scheme}-{self.parent}" / cu.restart_name(self.start * 3600)
            args.append(f"restart_from={path}")
        if self.tag == "polar":
            args.append(f"partition={root / 'polar.part.8'}")
        return args


CASES = (
    Case("native-dt", 1, DT), Case("native-three", 2), Case("native-frac", 2, 1800),
    Case("main", 6, restart_hour=3), Case("aligned", 3, start=3, parent="main"),
    Case("first", 1, restart_hour=1), Case("shifted", 1, start=1, parent="first"),
    Case("dt", 2, DT, chemistry=3), Case("frac", 3, 1800, chemistry=7),
    Case("mpi1", 1, ranks=1), Case("mpi2", 1, ranks=2), Case("mpi4", 1, ranks=4), Case("polar", 1),
)


def polar_partition(case_root, destination):
    """Give rank 7 a small Antarctic cap, merging its former cells into rank 0."""
    parts = np.loadtxt(case_root / "x1.40962.graph.info.part.8", dtype=int)
    with Dataset(case_root / "gas_init.nc") as ds:
        south = np.argsort(ds["latCell"][:], kind="stable")[:16]
    parts[parts == 7] = 0
    parts[south] = 7
    if parts.shape != (NCELLS,) or set(parts) != set(range(8)):
        raise ValueError("invalid polar decomposition")
    with destination.open("x") as out:
        np.savetxt(out, parts, fmt="%d")


def launch(case, scheme, args):
    # Pass each stage argument separately, including absolute paths containing spaces.
    name = f"{scheme}-{case.tag}"
    print(f"== {name}", flush=True)
    subprocess.run(["bash", "-ec", '''
        case_root=$1 run_root=$2 model=$3
        source "$4"
        shift 4
        stage "$@"
        run_model "$1"
    ''', "cadence", args.case_root, args.run_root, args.model, HERE / "cu_cases.sh", name,
                    *case.options(scheme, args.run_root)], check=True)


def schedule(steps, interval):
    """First model step at or past each nominal alarm, relative to this start."""
    times = np.arange(steps) * DT
    nominal = (times // interval) * interval
    return ((nominal + DT - 1) // DT * DT).tolist()


def check_clock(r, text, case, convection):
    expected = [cu.model_time(case.start * 3600 + i * DT) for i in range(case.steps)]
    r.check(cu.STEP.findall(text) == expected, f"{case.steps} steps from {expected[0]} through {expected[-1]}")
    blocks = cu.STEP.split(text)[2::2]
    stamps = schedule(case.steps, case.interval)
    calls = [i for i, t in enumerate(stamps) if i * DT == t]
    rings = [ALARM.findall(block) for block in blocks]
    r.check(rings == [["T" if i in calls else "F"] for i in range(case.steps)],
            f"L_CONV true on steps {[i + 1 for i in calls]}")
    timer = cu.TIMERS[convection]
    count = cu.counted(rf"^\s*\d+\s+{re.escape(timer)}\s+\S+\s+(\d+)\s", text)
    r.check(count == len(calls), f"{timer} timer counted {count} calls, expected {len(calls)}")
    solves = [[float(t) for t in SOLVE.findall(block)] for block in blocks]
    wanted = [[case.chemistry * DT] if (i + 1) % case.chemistry == 0 else [] for i in range(case.steps)]
    r.check(solves == wanted, f"MICM solves every {case.chemistry} steps with the accumulated timestep")
    ages = [i - t // DT for i, t in enumerate(stamps)]
    r.check(max(ages) * DT < case.interval, "all scheduled ages below the interval")
    r.metrics.update(calls=[i + 1 for i in calls], max_age=max(ages),
                     chemistry_steps=[i + 1 for i, row in enumerate(solves) if row])
    return stamps


def check_native(r, ds, stamps):
    for name in ("rthcuten", "rqvcuten"):
        field = ds[name]
        previous = field[0]
        changes = []
        for step, stamp in enumerate(stamps):
            current = field[step + 1]
            changes.append(cu.bitwise_differences(previous, current))
            previous = current
        r.check([bool(n) for n in changes] == [i * DT == t for i, t in enumerate(stamps)],
                f"{name} changes on every call and is held bitwise on all intervening steps")
        r.metrics[name] = changes


def check_held(r, text, stamps, ranks, polar, gf=False, dt=DT):
    census = budget.parse_census(text)
    rows = [row for row in budget.parse(text) if row["process"] == "CU"]
    active = {}
    for row in rows:
        active.setdefault(row["t"], set()).add(row["columns"])
    previous = None
    populations = set()
    bad = []
    for i, c in enumerate(census):
        counts = active.get(c["t"], set())
        state = ({k: v for k, v in c.items() if k != "t"}, counts)
        populations.add((c["deep"], c["shallow"], c["midlevel"]))
        if (i >= len(stamps) or c["t"] != i * dt or c["refresh"] != stamps[i]
                or c["columns"] != NCELLS or len(counts) != 1 or not 0 < min(counts) < NCELLS
                or (not gf and counts != {c["deep"] + c["shallow"] + c["midlevel"]})
                or not 0 <= c.get("inactive_ranks", -1) < ranks
                or (c["refresh"] != c["t"] and state != previous)):
            bad.append(i + 1)
        previous = state
    r.check(len(census) == len(stamps) and not bad,
            f"full census and identical active counts for all gases throughout each hold (bad steps {bad})")
    r.check(len(populations) > 1, "plume populations change on refresh")
    if polar:
        r.check(census and all(c.get("inactive_ranks", 0) >= 1 for c in census),
                "at least one MPI rank has no active column on every step")


def cell_order(ds):
    ids = np.asarray(ds["indexToCellID"][:])
    order = np.argsort(ids)
    if not np.array_equal(ids[order], np.arange(1, NCELLS + 1)):
        raise ValueError("indexToCellID must contain each global cell ID exactly once")
    return order


def check_checkpoints(r, directory, case, ds, times):
    """Each written checkpoint contains the gases of that model time, including the one read on restart."""
    for hour in range(case.restart_hour, case.hours + 1, case.restart_hour):
        seconds = hour * 3600
        path = directory / cu.restart_name(seconds)
        if not r.check(path.is_file(), f"wrote {path.name}"):
            continue
        with Dataset(path) as checkpoint:
            checkpoint.set_auto_mask(False)
            missing = set(cu.RESTART_FIELDS) - set(checkpoint.variables)
            if not r.check(not missing and cu.xtimes(checkpoint) == [cu.model_time(seconds)],
                           f"checkpoint fields and time in {path.name}"):
                continue
            r.check(not cu.nonfinite(checkpoint), f"finite checkpoint values in {path.name}")
            i = times.index(cu.model_time(seconds))
            a, b = cell_order(ds), cell_order(checkpoint)
            r.check(all(not cu.bitwise_differences(ds[g][i][a], checkpoint[g][0][b]) for g in cu.GASES),
                    f"checkpoint gases match history bitwise in {path.name}")


def compare(r, ds, reference, case):
    """Compare every resumed record or every decomposition record to the same clock time."""
    order, base = cell_order(ds), cell_order(reference)
    times, actual = cu.xtimes(reference), cu.xtimes(ds)
    differences, gases = {}, {}
    if not r.check(set(ds.variables) == set(reference.variables), "matching history fields"):
        return
    if not r.check(actual and all(t in times for t in actual), "matching comparison times"):
        return
    indices = [times.index(t) for t in actual]
    for name, field in ds.variables.items():
        if name in ("xtime", "indexToCellID"):
            continue
        if field.dimensions[:2] != ("Time", "nCells"):
            raise ValueError(f"{name}: unexpected history dimensions {field.dimensions}")
        peak, outside = 0., 0
        for i, j in enumerate(indices):
            x, y = field[i][order], reference[name][j][base]
            n = cu.bitwise_differences(x, y)
            if isinstance(n, str):
                r.check(False, f"{name}: incompatible history arrays ({n})")
                return
            if n:
                differences[name] = differences.get(name, 0) + n
            if name in cu.GASES:
                peak = max(peak, float(np.max(np.abs(x - y))))
                outside += int(np.count_nonzero(np.abs(x - y) > PARALLEL_ATOL + PARALLEL_RTOL * np.abs(y)))
        if name in cu.GASES:
            gases[name] = {"max_abs": peak, "outside_tolerance": outside}
    r.metrics.update(bitwise_differences=differences, gas_differences=gases)
    if case.tag == "shifted":
        print(f"INFO {r.case} off-boundary differences {gases}")
    elif case.tag in ("aligned", "first"):
        r.check(not differences, f"bitwise continuous history (differing values {differences})")
    else:
        r.check(not any(g["outside_tolerance"] for g in gases.values()), f"cell-aligned MPI gases {gases}")


def check_history(r, directory, case, stamps, main):
    cadence = DT if case.native else 3600
    # MPAS skips the initial history write when reading the restart stream.
    first = cadence if case.parent else 0
    times = [cu.model_time(case.start * 3600 + t) for t in range(first, case.hours * 3600 + 1, cadence)]
    with Dataset(directory / "history.nc") as ds:
        ds.set_auto_mask(False)
        required = ({"xtime", "rainc", "rthcuten", "rqvcuten", "indexToCellID"} if case.native
                    else {*cu.HISTORY_FIELDS, "indexToCellID"})
        if not r.check(required <= set(ds.variables) and cu.xtimes(ds) == times, "complete history fields and times"):
            return
        bad = cu.nonfinite(ds)
        r.check(not bad, f"all history values finite (nonfinite {bad})")
        order = cell_order(ds)
        if case.native:
            check_native(r, ds, stamps)
            return
        if case.restart_hour:
            check_checkpoints(r, directory, case, ds, times)
        control = {"dt": "native-dt", "main": "native-three", "frac": "native-frac"}.get(case.tag)
        if control:
            native = directory.with_name(directory.name.split("-")[0] + "-" + control)
            with Dataset(native / "history.nc") as ref:
                base = cell_order(ref)
                common = [(times.index(t), i) for i, t in enumerate(cu.xtimes(ref)) if t in times]
                same_rain = all(not cu.bitwise_differences(ds["rainc"][i][order], ref["rainc"][j][base])
                                for i, j in common)
                r.check(len(common) >= 2 and same_rain,
                        "convective rain is bitwise equal to transport off at common output times")
        for name in cu.GASES:
            q = ds[name][:]
            r.check(cu.below_floor(q, q[0]) == 0, f"{name} nonnegative within roundoff")
            if name == "qNO2":
                r.check(np.allclose(q, 1.e-9, atol=UNIFORM_ATOL, rtol=UNIFORM_RTOL), "uniform qNO2 preserved")
        if case.parent or case.tag in ("first", "polar") or case.ranks != 8:
            with Dataset(main / "history.nc") as ref:
                ref.set_auto_mask(False)
                compare(r, ds, ref, case)


def check_case(directory, scheme, case, model):
    r = cu.Report(directory.name, "cadence")
    text = cu.rank0_log(directory)
    _, convection, pbl, surface = SCHEMES[scheme]
    cu.check_intent(r, directory, text, SimpleNamespace(model=model, convection=convection, pbl=pbl,
                                                       sfclayer=surface, dt_cu=case.interval))
    r.check(cu.FINISHED in text and not list(directory.glob("log.atmosphere.*.err"))
            and cu.counted(r"^\s*Error messages =\s*(\d+)", text) == 0
            and cu.counted(r"^\s*Critical error messages =\s*(\d+)", text) == 0, "clean model completion")
    r.check(cu.counted(r"Output Log File for task\s+0 of\s+(\d+)", text) == case.ranks, f"{case.ranks} MPI ranks")
    if case.parent:
        filename = cu.restart_name(case.start * 3600)
        parent = directory.parent / f"{scheme}-{case.parent}" / filename
        r.check("Reading initial state from 'restart' stream" in text and (directory / filename).samefile(parent),
                f"read {case.parent}/{filename}")
    enabled = "F" if case.native else "T"
    r.check(cu.TRANSPORT.findall(text) == [("3", enabled, enabled)], f"CU and PBL gas transport enabled = {enabled}")
    stamps = check_clock(r, text, case, convection)
    if not case.native:
        cu.check_budget_lines(r, text, "CU", case.steps, convection == cu.GF, stamps)
        cu.check_budget_lines(r, text, "PBL", case.steps, convection == cu.GF)
        check_held(r, text, stamps, case.ranks, case.tag == "polar", convection == cu.GF)
        for process in ("PBL", "CU"):
            gases = r.metrics["budgets"][process]["gases"]
            r.check(set(gases) == set(cu.GASES) and all(g["min_qmin"] >= -cu.FLOOR_ATOL for g in gases.values()),
                    f"{process} budgets cover all three gases without negative concentrations beyond roundoff")
    check_history(r, directory, case, stamps, directory.parent / f"{scheme}-main")
    return r.data


def write_csv(path, results):
    """Compact, reproducible manifest without local paths or elapsed wall times."""
    with path.open("x", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        measures = ("max_abs_rel", "max_residual", "accumulated")
        writer.writerow(["case", "ranks", "start_hour", "hours", "interval_s", "calls", "max_age_steps",
                         "chemistry_steps_per_solve", "solves", "gas", "min_active", "max_active",
                         "max_inactive_ranks", *[p + "_" + k for p in ("CU", "PBL") for k in measures],
                         "vs_main_max_abs_kg_kg"])
        for scheme in SCHEMES:
            for case in CASES:
                name = f"{scheme}-{case.tag}"
                m = results[name]["metrics"]
                common = [name, case.ranks, case.start, case.hours, case.interval, len(m["calls"]),
                          m["max_age"], case.chemistry, len(m["chemistry_steps"])]
                if case.native:
                    writer.writerow(common + [""] * 11)
                    continue
                budgets = m["budgets"]
                counts = budgets["CU"]["active_columns"]
                idle = max(row["inactive_ranks"] for row in budgets["CU"]["census"])
                for gas in cu.GASES:
                    values = [f"{budgets[p]['gases'][gas][k]:.6e}" for p in ("CU", "PBL") for k in measures]
                    delta = m.get("gas_differences", {}).get(gas, {}).get("max_abs")
                    writer.writerow(common + [gas, min(counts), max(counts), idle, *values,
                                              "" if delta is None else f"{delta:.6e}"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_root", type=Path)
    parser.add_argument("run_root", type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--json", type=Path, help="new report file, defaults to RUN_ROOT/cadence.json")
    parser.add_argument("--csv", type=Path, help="also write a compact case and gas manifest on success")
    args = parser.parse_args()
    args.case_root, args.run_root, args.model = [p.resolve() for p in (args.case_root, args.run_root, args.model)]
    report = args.json or args.run_root / "cadence.json"
    if report.exists() or (args.csv and args.csv.exists()) or (not args.check_only and args.run_root.exists()):
        parser.error("use a new report and, unless checking existing cases, a new run root")
    if not args.check_only:
        args.run_root.mkdir(parents=True)
        polar_partition(args.case_root, args.run_root / "polar.part.8")
    inputs = [args.model, args.case_root / "inert.yaml", args.case_root / "gas_init.nc",
              *(args.case_root / f"x1.40962.graph.info.part.{i}" for i in (2, 4, 8)), args.run_root / "polar.part.8"]
    checksums = {}
    for path in inputs:
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        checksums[str(path)] = digest.hexdigest()
    results = {}
    for scheme in SCHEMES:
        for case in CASES:
            name = f"{scheme}-{case.tag}"
            if not args.check_only:
                launch(case, scheme, args)
            results[name] = check_case(args.run_root / name, scheme, case, args.model)
    with report.open("x") as out:
        json.dump({"sha256": checksums, "cases": results}, out, indent=2, allow_nan=False)
    failures = [name for name, r in results.items() if r["failures"]]
    if not failures and args.csv:
        write_csv(args.csv, results)
    print(f"FAIL {failures}" if failures else f"PASS {len(results)} cadence cases")
    return int(bool(failures))


if __name__ == "__main__":
    sys.exit(main())
