#!/usr/bin/env python3
"""Checks of the qualification of convective MICM gas transport with new Tiedtke on the 120-km case.

Called by check_cu_ntiedtke.sh (#41). The run, pair and gate commands print PASS or FAIL lines, write their
checks and numbers to --json, and exit 0 when every check passed and 1 otherwise. An existing JSON is never
overwritten: the command then exits 2 before reading the run.

  run CASE_DIR --case NAME --exit-status RC --model MODEL --hours H --pbl-transport {T,F}
      --cu-transport {T,F} --convection S --pbl S --sfclayer S [--nonnegative] [--zero-gas GAS]...
      [--budget {PBL,CU}]... --json OUT
      A case that completed as intended:
      - exit status 0, no error log on any rank, and "Finished running the atmosphere core" with no error
        or critical error message counted;
      - the case ran MODEL and read its options: no record of its namelist.atmosphere replaced by defaults
        (MPAS does that, and carries on, when a record names an option the model lacks), the resolved
        schemes, and DT_CU (default 720 s: the convection interval 'none');
      - 3600*H/720 time steps from 2024-10-15_00:00:00, and as many convection calls ("L_CONV = T" lines and
        the cu_ntiedtke timer);
      - the line "nMicmTransport = 3; PBL gas transport enabled = P; convective gas transport enabled = C",
        and "resolved scheme = S, enabled = T, supported = T" for each enabled process;
      - history.nc with a record every hour from the start to the end, and the restart file at the end, each
        with the required fields and every floating-point value finite;
      - --nonnegative: each gas at or above -(1e-20 + 1e-12*max_column(q0)) kg/kg at every record and in the
        restart file, q0 the gas at the initial record;
      - --zero-gas: that gas exactly zero at every record and in the restart file;
      - --budget P, from the config_micm_transport_budget lines of process P (check_transport_budget.py):
        a line for each of the 3 gases at every step, dt = 720 s, and |rel| and the largest column residual
        at most 1e-12 on each line; the operator refreshed at the step itself (refresh = t, as at the
        default interval) and active columns on every line; and per gas the accumulated residual, the sum
        of |rel| over the run, at most 1e-8: an upper bound of the net relative mass change the process
        made over the run. For CU also the census: one line per step, refresh = t on each, deep, shallow
        and mid-level columns each counted, and no closure.
  pair ON_DIR OFF_DIR --case NAME [--label NAME] [--all-fields] [--equal-gas GAS]... [--differ-gas GAS]...
       --json OUT
      history.nc and the restart file of the two runs have the same variables, and every variable but the
      gases (every variable with --all-fields) is bitwise identical, compared variable by variable: MPAS
      writes a random file_id into each file. --equal-gas: |on - off| <= 1e-20 + 1e-12*|off| at every record
      and in the restart file. --differ-gas: |on - off|/|off| > 1e-3 somewhere in the history; the largest
      difference, over the run and at the last record, is located by time, cell ID, level (1 at the ground),
      the height of the layer's middle above the ground, latitude and longitude, from ON's restart file.
  gate CASE_DIR --case NAME --exit-status RC --model MODEL --message TEXT --convection S --pbl S
       --sfclayer S [--dt-cu S] --json OUT
      The model stopped at initialization: a nonzero exit status, TEXT in a log of the case, and no time
      step; and it had run MODEL and read the case's options, as for run.
  summary RUN_ROOT --cases NAME...
      Reads RUN_ROOT/checks/ledger.tsv (case, check and exit status per line), each check's JSON
      (RUN_ROOT/checks/CASE.CHECK.json) and the files in RUN_ROOT/provenance; prints a verdict per case and
      writes RUN_ROOT/summary.json and RUN_ROOT/summary.md. A case passes when it has checks and each of
      them exited 0 and wrote its JSON with no failure. Exit status 0 only when every case passes. A ledger
      line whose status is "not-made" records a check that was not made (the comparison of off with a base
      run when no BASE_RUN is given): it is listed as not made, in summary.json ("not_made"), in the verdict
      line and a section of summary.md, and on standard output, and it counts as neither passed nor failed.
  --self-test
      Every comparison on synthetic runs, logs and ledgers that should pass and that should fail.

Thresholds are the frozen ones of check_budget.py.
"""
import argparse
import contextlib
import io
import json
import re
import sys
import tempfile
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_transport_budget as ctb  # noqa: E402
from check_budget import FULL_RUN_RESID, MASS_RESID_PER_CALL, UNIFORM_ATOL, UNIFORM_RTOL  # noqa: E402

GASES = ("qNO", "qNO2", "qO3")
NGASES = len(GASES)
START = datetime(2024, 10, 15)
DT = 720.0                               # config_dt [s]
NOT_MADE = "not-made"                    # ledger status of a check that was not made
DIFFER_MIN_REL = 1e-3                    # transport changes qNO and qO3 by more than this, somewhere
FLOOR_ATOL, FLOOR_RTOL = 1e-20, 1e-12    # nonnegativity floor, as check_budget.nonnegative
HISTORY_FIELDS = ("xtime", "qv", *GASES, "rainc", "rainnc", "theta", "rho")
RESTART_FIELDS = ("xtime", *GASES, "indexToCellID", "latCell", "lonCell", "zgrid")
FINISHED = "Finished running the atmosphere core"
TRANSPORT = re.compile(r"\[transport\] nMicmTransport = (\d+); PBL gas transport enabled = ([TF]); "
                       r"convective gas transport enabled = ([TF]);")
RESOLVED = re.compile(r"\[transport\] (PBL|CU): resolved scheme = (\S+), enabled = ([TF]), supported = ([TF])")
FALLBACK = re.compile(r"Encountered an issue while attempting to read namelist record (\S+)")
STEP = re.compile(r"^\s*Begin timestep (\S+)", re.M)
LCONV = re.compile(r"time to run the convection scheme L_CONV\s*=\s*T")
TIMER = re.compile(r"^\s*\d+\s+cu_ntiedtke\s+\S+\s+(\d+)\s", re.M)
DT_CU = re.compile(r"^\s*DT_CU\s*=\s*(\S+)", re.M)
MAPPED = re.compile(r"\[MUSICA\] transport: (\S+) -> scalars\((\d+)\)")


def model_time(seconds):
    return (START + timedelta(seconds=seconds)).strftime("%Y-%m-%d_%H:%M:%S")


def restart_name(seconds):
    return "restart." + model_time(seconds).replace(":", ".") + ".nc"


class Report:
    """The PASS/FAIL lines of one check of one case, and its results for the summary."""

    def __init__(self, case, kind):
        self.case = case
        self.data = {"case": case, "kind": kind, "checks": [], "failures": [], "metrics": {}}

    @property
    def metrics(self):
        return self.data["metrics"]

    def check(self, ok, text):
        ok = bool(ok)
        print(f"{'PASS' if ok else 'FAIL'} {self.case}: {text}")
        self.data["checks"].append({"check": text, "passed": ok})
        if not ok:
            self.data["failures"].append(text)
        return ok


# ---------------------------------------------------------------------------------------------------------------
# logs and files

def rank0_log(case_dir):
    path = case_dir / "log.atmosphere.0000.out"
    return path.read_text(errors="replace") if path.is_file() else ""


def log_paths(case_dir):
    """Every log of a case: the ranks' logs and error logs, and the launcher's output."""
    return sorted(case_dir.glob("log.atmosphere.*")) + [p for p in [case_dir / "run.out"] if p.is_file()]


def counted(pattern, text):
    m = re.search(pattern, text, re.M)
    return int(m.group(1)) if m else None


def wall_time(case_dir):
    path = case_dir / "run-time.txt"
    m = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", path.read_text()) \
        if path.is_file() else None
    return m.group(1) if m else None


def xtimes(ds):
    return ["".join(c.decode() for c in row).strip() for row in ds["xtime"][:]]


def records(ds, name):
    """A variable's data with a leading record axis (one is added to a variable without Time)."""
    v = ds[name]
    data = v[:]
    return data if v.dimensions[:1] == ("Time",) else data[None]


def nonfinite(ds):
    """{variable: count} of the nonfinite values of every floating-point variable."""
    out = {}
    for name, var in ds.variables.items():
        if var.dtype.kind == "f":
            n = int(np.count_nonzero(~np.isfinite(var[:])))
            if n:
                out[name] = n
    return out


def below_floor(q, q0):
    """Values of q (records, cells, levels) below -(1e-20 + 1e-12*max_column(q0)), q0 (cells, levels)."""
    floor = -(FLOOR_ATOL + FLOOR_RTOL * np.max(q0, axis=-1))
    return int(np.count_nonzero(q < floor[None, :, None]))


def bitwise_differences(a, b):
    """Values whose bytes differ; when the shapes or types differ, a description of the mismatch instead (a
    truncated run's history has fewer records)."""
    a, b = np.ascontiguousarray(a), np.ascontiguousarray(b)
    if a.shape != b.shape or a.dtype != b.dtype:
        return f"shape {a.shape} {a.dtype} against {b.shape} {b.dtype}"
    if a.dtype.itemsize not in (1, 2, 4, 8):
        return int(a.tobytes() != b.tobytes())
    width = f"u{a.dtype.itemsize}"
    return int(np.count_nonzero(a.view(width) != b.view(width)))


def compare_variables(path_a, path_b, exclude=()):
    """(variables compared, variables in one file only, {variable: values differing, or the shape mismatch}),
    every variable of both files but those in exclude, by raw bytes."""
    with Dataset(path_a) as da, Dataset(path_b) as db:
        da.set_auto_mask(False)
        db.set_auto_mask(False)
        names_a, names_b = set(da.variables), set(db.variables)
        common = sorted((names_a & names_b) - set(exclude))
        differing = {}
        for name in common:
            n = bitwise_differences(da[name][:], db[name][:])
            if n:
                differing[name] = n
    return len(common), sorted(names_a ^ names_b), differing


def relative_difference(a, b):
    """|a - b|/|b|; infinite where b = 0 and a differs from it, 0 where both are 0."""
    diff = np.abs(a - b)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b != 0, diff / np.abs(b), np.where(diff == 0, 0.0, np.inf))


def outside_tolerance(a, b, atol, rtol):
    """(values with |a - b| > atol + rtol*|b|, or not finite; the largest |a - b|; the largest |a - b|/|b|)."""
    diff = np.abs(a - b)
    n = int(np.count_nonzero(~(diff <= atol + rtol * np.abs(b))))
    return n, float(diff.max()), float(relative_difference(a, b).max())


def cell_locator(ds):
    """Cell IDs, latitude and longitude [degrees] and the height of each layer's middle above the ground [m],
    from a restart file, in its cell order (that of every MPAS output file)."""
    z = records(ds, "zgrid")[-1]
    lon = np.degrees(ds["lonCell"][:])
    return {"id": ds["indexToCellID"][:], "lat": np.degrees(ds["latCell"][:]), "lon": (lon + 180.0) % 360.0 - 180.0,
            "height": 0.5 * (z[:, 1:] + z[:, :-1]) - z[:, :1]}


def locate(index, rel, on, off, times, cells):
    t, c, k = (int(i) for i in index)
    return {"relative": float(rel[index]), "time": times[t], "cell": int(cells["id"][c]), "level": k + 1,
            "height_m": float(cells["height"][c, k]), "lat": float(cells["lat"][c]),
            "lon": float(cells["lon"][c]), "on": float(on[index]), "off": float(off[index])}


def describe(w):
    return (f"{w['time']}, cell {w['cell']}, level {w['level']} ({w['height_m']:.0f} m above the ground), "
            f"lat {w['lat']:.2f}, lon {w['lon']:.2f}: {w['on']:.4e} against {w['off']:.4e}")


def accumulated(rows):
    """Per gas, the sum over the run of |rel| = |increment|/before: an upper bound of the net relative mass
    change the process made over the run (the frozen full-run accumulated budget residual)."""
    acc = {}
    for row in rows:
        acc[row["gas"]] = acc.get(row["gas"], 0.0) + abs(row["rel"])
    return acc


def accumulated_check(rows, process, names=None):
    """(passed, text) of the accumulated residual of one process's budget rows; names: {gas: name}."""
    acc = accumulated(rows)
    ok = bool(acc) and all(v <= FULL_RUN_RESID for v in acc.values())
    names = names or {}
    shown = ", ".join(f"{names.get(g, f'gas {g}')} {v:.2e}" for g, v in sorted(acc.items())) or "no lines"
    return ok, f"{process} accumulated residual sum(|rel|) over the run <= {FULL_RUN_RESID:g} for every gas ({shown})"


# ---------------------------------------------------------------------------------------------------------------
# checks

def check_intent(r, case_dir, text, args):
    """The case ran MODEL and read its options: no namelist record replaced by defaults, the resolved schemes and
    the convection interval (DT_CU)."""
    target = (case_dir / "atmosphere_model").resolve()
    r.check(target == Path(args.model).resolve(), f"ran {target}")
    nml = case_dir / "namelist.atmosphere"
    groups = {g.lower() for g in re.findall(r"^&(\w+)", nml.read_text(), re.M)} if nml.is_file() else set()
    replaced = sorted({rec for rec in FALLBACK.findall(text) if rec.lower() in groups})
    r.check(groups and not replaced, f"no record of the case's namelist replaced by defaults "
                                     f"(replaced: {', '.join(replaced) or 'none'})")
    schemes = {}
    for key in ("convection", "pbl", "sfclayer"):
        m = re.search(rf"^\s*config_{key}_scheme\s*=\s*(\S+)\s*$", text, re.M)
        schemes[key] = m.group(1) if m else None
        r.check(schemes[key] == getattr(args, key),
                f"config_{key}_scheme = {schemes[key]} (expected {getattr(args, key)})")
    m = DT_CU.search(text)
    dt_cu = float(m.group(1)) if m else None
    r.check(dt_cu == args.dt_cu, f"DT_CU = {dt_cu} s (expected {args.dt_cu:g})")
    r.metrics.update(model=str(target), schemes=schemes, dt_cu=dt_cu, records_replaced=replaced,
                     records_with_defaults=sorted(set(FALLBACK.findall(text))), wall_time=wall_time(case_dir))


def check_outputs(r, case_dir, args, steps):
    """history.nc and the restart file: records, fields, finite values, and the gases' sign and zeros."""
    times = [model_time(h * 3600) for h in range(args.hours + 1)]
    history, restart = case_dir / "history.nc", case_dir / restart_name(steps * DT)
    for path in (history, restart):
        r.check(path.is_file(), f"{path.name} written")
    if not (history.is_file() and restart.is_file()):
        return
    with Dataset(history) as h, Dataset(restart) as s:
        h.set_auto_mask(False)
        s.set_auto_mask(False)
        found = xtimes(h)
        r.check(found == times, f"history records every hour, {times[0]} .. {times[-1]} "
                                f"(found {len(found)}: {', '.join(found)})")
        r.check(xtimes(s) == times[-1:], f"restart file at {times[-1]} (found {', '.join(xtimes(s))})")
        present = True
        for ds, name, fields in ((h, history.name, HISTORY_FIELDS), (s, restart.name, RESTART_FIELDS)):
            missing = [f for f in fields if f not in ds.variables]
            present = present and not missing
            r.check(not missing, f"{name} has {', '.join(fields)} (missing: {', '.join(missing) or 'none'})")
            bad = nonfinite(ds)
            r.check(not bad, f"every floating-point value of {name} finite (nonfinite: {bad or 'none'})")
        if not present:
            return
        gases = {}
        for g in GASES:
            qh, qs = records(h, g), records(s, g)
            gases[g] = {"initial_min": float(qh[0].min()), "initial_max": float(qh[0].max()),
                        "final_min": float(qh[-1].min()), "final_max": float(qh[-1].max()),
                        "restart_min": float(qs.min()), "restart_max": float(qs.max())}
            if args.nonnegative:
                n = below_floor(qh, qh[0]) + below_floor(qs, qh[0])
                gases[g]["below_floor"] = n
                r.check(n == 0, f"{g} nonnegative: at or above -(1e-20 + 1e-12*max_column(q0)) kg/kg at every "
                                f"record and in the restart file ({n} values below; least "
                                f"{min(qh.min(), qs.min()):.3e})")
            if g in args.zero_gas:
                nonzero = [int(np.count_nonzero(q)) for q in qh] + [int(np.count_nonzero(qs))]
                gases[g]["nonzero_per_record_and_restart"] = nonzero
                r.check(not any(nonzero), f"{g} exactly zero at every record and in the restart file "
                                          f"(nonzero values per record, then the restart file: {nonzero})")
        r.metrics.update(history_records=found, restart=restart.name, gases=gases)


def check_budget_lines(r, text, process, steps):
    """The per-step budget of one process and, for CU, the plume census (see the module docstring)."""
    argv = ["-", "--process", process, "--expect-gases", str(NGASES), "--expect-steps", str(steps),
            "--dt", repr(DT), "--max-rel", repr(MASS_RESID_PER_CALL), "--max-residual", repr(MASS_RESID_PER_CALL)]
    if process == "CU":
        argv += ["--expect-types", "--max-closed", "0"]
    census = ctb.parse_census(text)
    all_rows = ctb.parse(text)
    rows = [row for row in all_rows if row["process"] == process]
    failures, summary = ctb.check(all_rows, ctb.build_parser().parse_args(argv), census)
    r.check(not failures, f"{process} budget (check_transport_budget.py): {summary['lines']} lines over "
                          f"{summary['steps']} steps, each of the {NGASES} gases once per step, dt = {DT:g} s, "
                          f"|rel| and column residual <= {MASS_RESID_PER_CALL:g} on each line"
                          + (", deep, shallow and mid-level columns counted, no closure" if process == "CU" else "")
                          + f" ({'; '.join(failures[:3]) if failures else 'no failure'})")
    times = sorted({row["t"] for row in rows})
    expected = [k * DT for k in range(steps)]
    r.check(len(times) == steps and np.allclose(times, expected, rtol=0.0, atol=ctb.TIME_TOL),
            f"{process} budget lines at t = 0 .. {expected[-1]:g} s every {DT:g} s")
    stale = [row for row in rows if abs(row["t"] - row["refresh"]) > ctb.TIME_TOL]
    r.check(rows and not stale, f"{process} operator refreshed at the step itself on every line (refresh = t; "
                                f"{len(stale)} of {len(rows)} lines differ)")
    fewest = min((row["columns"] for row in rows), default=0)
    r.check(rows and fewest > 0, f"{process} active columns on every line (fewest {fewest})")
    scalars = {int(i): f"q{name}" for name, i in MAPPED.findall(text)}
    names = {row["gas"]: scalars.get(row["scalar"], f"gas {row['gas']}") for row in rows}
    r.check(*accumulated_check(rows, process, names))
    acc = accumulated(rows)
    gases = {}
    for g in sorted(acc):
        gr = [row for row in rows if row["gas"] == g]
        gases[names[g]] = {
            "gas": g, "lines": len(gr), "max_abs_rel": max(abs(row["rel"]) for row in gr),
            "max_residual": max(row["residual"] for row in gr), "accumulated": acc[g],
            "net_increment_kg": sum(row["increment"] for row in gr), "first_before_kg": gr[0]["before"],
            "min_qmin": min(row["qmin"] for row in gr), "max_qmax": max(row["qmax"] for row in gr)}
    budget = {"summary": summary, "gases": gases,
              "active_columns": [row["columns"] for row in rows if row["gas"] == min(acc, default=0)]}
    if process == "CU":
        stale = [c for c in census if abs(c["t"] - c["refresh"]) > ctb.TIME_TOL]
        r.check(census and not stale, f"CU census: every line's operator refreshed at the step itself "
                                      f"({len(stale)} of {len(census)} lines differ)")
        budget["census"] = census
    r.metrics.setdefault("budgets", {})[process] = budget


def cmd_run(args):
    r = Report(args.case, "run")
    d = Path(args.case_dir)
    text = rank0_log(d)
    steps = int(round(args.hours * 3600 / DT))
    errors = sorted(p.name for p in d.glob("log.atmosphere.*.err"))
    r.check(args.exit_status == 0, f"exit status {args.exit_status}")
    r.check(not errors, f"no error log on any rank (error logs: {', '.join(errors) or 'none'})")
    nerr = counted(r"^\s*Error messages =\s*(\d+)", text)
    ncrit = counted(r"^\s*Critical error messages =\s*(\d+)", text)
    r.check(FINISHED in text and nerr == 0 and ncrit == 0,
            f"the run finished ('{FINISHED}' {'found' if FINISHED in text else 'missing'}; "
            f"error messages {nerr}, critical error messages {ncrit})")
    check_intent(r, d, text, args)
    expected = [model_time(k * DT) for k in range(steps)]
    found = STEP.findall(text)
    r.check(found == expected, f"{len(found)} time steps, {found[0] if found else '-'} .. {found[-1] if found else '-'} "
                               f"(expected {steps}, {expected[0]} .. {expected[-1]})")
    lconv = len(LCONV.findall(text))
    calls = counted(TIMER.pattern, text)
    r.check(lconv == steps and calls == steps,
            f"{steps} convection calls ({lconv} 'L_CONV = T' lines; cu_ntiedtke timer: {calls} calls)")
    m = TRANSPORT.search(text)
    line = m.groups() if m else None
    shown = (f"nMicmTransport = {line[0]}; PBL gas transport enabled = {line[1]}; convective gas transport "
             f"enabled = {line[2]}" if line else "missing")
    r.check(line == (str(NGASES), args.pbl_transport, args.cu_transport),
            f"transport line: {shown} (expected {NGASES} gases, PBL {args.pbl_transport}, CU {args.cu_transport})")
    resolved = {p: (s, e, sup) for p, s, e, sup in RESOLVED.findall(text)}
    for process, enabled, scheme in (("PBL", args.pbl_transport, args.pbl), ("CU", args.cu_transport,
                                                                             args.convection)):
        if enabled == "T":
            r.check(resolved.get(process) == (scheme, "T", "T"),
                    f"{process}: resolved scheme = {scheme}, enabled = T, supported = T "
                    f"(found: {', '.join(resolved[process]) if process in resolved else 'none'})")
    r.metrics.update(exit_status=args.exit_status, error_logs=errors, time_steps=len(found),
                     first_step=found[0] if found else None, last_step=found[-1] if found else None,
                     convection_calls={"L_CONV": lconv, "timer": calls}, transport_line=shown,
                     resolved={p: list(v) for p, v in resolved.items()})
    check_outputs(r, d, args, steps)
    for process in args.budget:
        check_budget_lines(r, text, process, steps)
    return r


def cmd_pair(args):
    r = Report(args.case, "pair")
    on, off = Path(args.on), Path(args.off)
    label = args.label or off.name
    restarts = sorted(p.name for p in on.glob("restart.*.nc"))
    r.check(len(restarts) == 1, f"one restart file in {on.name} ({', '.join(restarts) or 'none'})")
    exclude = () if args.all_fields else GASES
    what = "every variable" if args.all_fields else "every variable but the gases"
    r.metrics.update(on=str(on), off=str(off), label=label, all_fields=args.all_fields, files={})
    present = len(restarts) == 1
    for name in ["history.nc", *restarts[:1]]:
        a, b = on / name, off / name
        if not r.check(a.is_file() and b.is_file(), f"{name} in both runs"):
            present = False
            continue
        compared, unmatched, differing = compare_variables(a, b, exclude)
        r.check(not unmatched, f"{name}: the same variables in both runs (in one only: {', '.join(unmatched) or 'none'})")
        r.check(compared and not differing, f"{name}: {what} bitwise identical to {label} ({compared} compared; "
                                            f"differing: {differing or 'none'})")
        r.metrics["files"][name] = {"compared": compared, "excluded": list(exclude), "unmatched": unmatched,
                                    "differing": differing}
    if not present or not (args.equal_gas or args.differ_gas):
        return r
    with Dataset(on / "history.nc") as h1, Dataset(off / "history.nc") as h0, \
            Dataset(on / restarts[0]) as s1, Dataset(off / restarts[0]) as s0:
        for ds in (h1, h0, s1, s0):
            ds.set_auto_mask(False)
        times = xtimes(h1)
        r.metrics["equal"] = {}
        for g in args.equal_gas:
            a = np.concatenate([records(h1, g), records(s1, g)])
            b = np.concatenate([records(h0, g), records(s0, g)])
            if not r.check(a.shape == b.shape, f"{g}: the same records and cells in both runs ({a.shape[0]} "
                                               f"against {b.shape[0]} records with the restart file)"):
                continue
            n, largest_abs, largest_rel = outside_tolerance(a, b, UNIFORM_ATOL, UNIFORM_RTOL)
            r.metrics["equal"][g] = {"atol": UNIFORM_ATOL, "rtol": UNIFORM_RTOL, "outside": n,
                                     "largest_abs": largest_abs, "largest_rel": largest_rel}
            r.check(n == 0, f"{g} equal to {label} within atol {UNIFORM_ATOL:g} kg/kg, rtol {UNIFORM_RTOL:g} at "
                            f"every record and in the restart file ({n} values outside; largest |diff| "
                            f"{largest_abs:.3e}, relative {largest_rel:.3e})")
        r.metrics["differences"] = {}
        cells = cell_locator(s1) if args.differ_gas else None
        for g in args.differ_gas:
            a, b = records(h1, g), records(h0, g)
            if not r.check(a.shape == b.shape, f"{g}: the same history records and cells in both runs "
                                               f"({a.shape[0]} against {b.shape[0]} records)"):
                continue
            rel = relative_difference(a, b)
            largest = locate(np.unravel_index(np.argmax(rel), rel.shape), rel, a, b, times, cells)
            last = (len(rel) - 1, *np.unravel_index(np.argmax(rel[-1]), rel[-1].shape))
            at_end = locate(last, rel, a, b, times, cells)
            above = int(np.count_nonzero(rel > DIFFER_MIN_REL))
            columns_at_end = int(np.count_nonzero((rel[-1] > DIFFER_MIN_REL).any(axis=-1)))
            r.metrics["differences"][g] = {"threshold": DIFFER_MIN_REL, "largest": largest, "largest_at_end": at_end,
                                           "values_above": above, "values": int(rel.size),
                                           "columns_above_at_end": columns_at_end, "columns": int(rel.shape[1])}
            r.check(largest["relative"] > DIFFER_MIN_REL,
                    f"{g} differs from {label} by more than {DIFFER_MIN_REL:g} relative somewhere (largest "
                    f"{largest['relative']:.3e} at {describe(largest)}; {above} values above {DIFFER_MIN_REL:g})")
    return r


def cmd_gate(args):
    r = Report(args.case, "gate")
    d = Path(args.case_dir)
    text = rank0_log(d)
    r.check(args.exit_status != 0, f"the model stopped (exit status {args.exit_status})")
    holders = [p.name for p in log_paths(d) if args.message in p.read_text(errors="replace")]
    shown = ", ".join(holders[:3]) + (f" and {len(holders) - 3} more" if len(holders) > 3 else "")
    r.check(holders, f"the stop message in {shown or 'no log'}: {args.message}")
    steps = STEP.findall(text)
    r.check(not steps, f"no time step taken ({len(steps)} 'Begin timestep' lines)")
    check_intent(r, d, text, args)
    r.metrics.update(exit_status=args.exit_status, message=args.message, found_in=holders, time_steps=len(steps),
                     error_logs=sorted(p.name for p in d.glob("log.atmosphere.*.err")))
    return r


# ---------------------------------------------------------------------------------------------------------------
# summary

PROVENANCE = (("chempas_revision", "Revision of this checkout"), ("source-status", "Tracked and untracked changes"),
              ("model-sha256.txt", "Model and its SHA-256"), ("model-build-revision", "Revision the model was built from"),
              ("model-build-source-patch-bytes", "Size of the model build's source.patch [bytes]"),
              ("src-changes-since-model-build", "Files under src/ and the Makefile changed since that revision"),
              ("case-root", "Case root"), ("case-inputs-sha256.txt", "Case inputs and their SHA-256"),
              ("base-run", "Base run for the disabled path"), ("started-utc", "Started (UTC)"),
              ("finished-utc", "Cases finished (UTC)"))


def read_provenance(root):
    d = root / "provenance"
    return {p.name: p.read_text().strip() for p in sorted(d.iterdir()) if p.is_file()} if d.is_dir() else {}


def summarize(run_root, cases):
    """Verdict per case from the ledger and the checks' JSON, with the provenance."""
    root = Path(run_root)
    ledger_path = root / "checks" / "ledger.tsv"
    ledger = [line.split("\t") for line in ledger_path.read_text().splitlines() if line.strip()] \
        if ledger_path.is_file() else []
    out = {"run_root": str(root), "provenance": read_provenance(root), "cases": {}, "not_made": []}
    for case in cases:
        problems, checks = [], {}
        not_made = [check for c, check, rc in ledger if c == case and rc == NOT_MADE]
        rows = [(check, int(rc)) for c, check, rc in ledger if c == case and rc != NOT_MADE]
        if not rows:
            problems.append("no check ran")
        out["not_made"] += [f"{case} {check}" for check in not_made]
        for check, rc in rows:
            path = root / "checks" / f"{case}.{check}.json"
            if not path.is_file():
                problems.append(f"{check}: no result (exit status {rc})")
                continue
            report = json.loads(path.read_text())
            checks[check] = report
            problems += [f"{check}: {f}" for f in report["failures"]]
            if rc != 0 and not report["failures"]:
                problems.append(f"{check}: exit status {rc}")
        out["cases"][case] = {"verdict": "FAIL" if problems else "PASS", "problems": problems, "checks": checks,
                              "not_made": not_made}
    out["verdict"] = "PASS" if cases and all(v["verdict"] == "PASS" for v in out["cases"].values()) else "FAIL"
    return out


def table(header, rows):
    return ["| " + " | ".join(header) + " |", "| " + " | ".join("---" for _ in header) + " |",
            *("| " + " | ".join(str(c) for c in row) + " |" for row in rows), ""]


def render_markdown(s):
    cases = s["cases"]
    reports = [(case, kind, rep) for case, v in cases.items() for kind, rep in v["checks"].items()]
    not_made = s.get("not_made", [])
    lines = ["# Convective gas transport with new Tiedtke on the 120-km case", "",
             f"Verdict: **{s['verdict']}**"
             + (f" of the checks made; {len(not_made)} check{'s' if len(not_made) > 1 else ''} NOT MADE "
                f"({', '.join(not_made)}), neither passed nor failed" if not_made else "")
             + f". Written by `check_cu_ntiedtke.py summary` from `checks/` in "
             f"`{s['run_root']}`; every number below is in `summary.json`.", "", "## Provenance", ""]
    lines += table(("Item", "Value"), [(label, "`" + "`; `".join(s["provenance"][key].splitlines()) + "`")
                                       for key, label in PROVENANCE if s["provenance"].get(key)])
    lines += ["## Cases", ""]
    lines += table(("Case", "Verdict", "Checks passed", "Checks not made", "Wall time"),
                   [(case, v["verdict"], f"{sum(c['passed'] for rep in v['checks'].values() for c in rep['checks'])}"
                                         f" of {sum(len(rep['checks']) for rep in v['checks'].values())}",
                     ", ".join(v.get("not_made", [])) or "none",
                     next((rep["metrics"].get("wall_time") for rep in v["checks"].values()
                           if rep["metrics"].get("wall_time")), "-")) for case, v in cases.items()])
    if not_made:
        lines += ["## Checks not made", "",
                  *(f"- {item}: NOT MADE. This check did not run, so nothing was compared; it is neither passed "
                    f"nor failed." + (" (No BASE_RUN was given: the disabled path was not compared with a run of "
                                      "the base model.)" if item.endswith(" base-off") else "")
                    for item in not_made), ""]
    lines += ["## What each case ran", ""]
    lines += table(("Case", "Exit status", "Time steps", "Convection calls (L_CONV, timer)", "Transport line",
                    "Convection, PBL, surface layer", "DT_CU [s]", "Records replaced by defaults"),
                   [(case, m.get("exit_status"), m.get("time_steps"),
                     ", ".join(str(x) for x in m["convection_calls"].values()) if "convection_calls" in m else "-",
                     m.get("transport_line", "-"), ", ".join(str(x) for x in m.get("schemes", {}).values()),
                     m.get("dt_cu"), ", ".join(m.get("records_replaced", [])) or "none")
                    for case, kind, rep in reports if rep["kind"] in ("run", "gate") for m in [rep["metrics"]]])
    budgets = [(case, p, name, g) for case, kind, rep in reports if rep["kind"] == "run"
               for p, b in rep["metrics"].get("budgets", {}).items() for name, g in b["gases"].items()]
    if budgets:
        lines += ["## Budgets", "", "Per line: |rel| = |increment|/before and the largest column relative residual, "
                  f"each at most {MASS_RESID_PER_CALL:g}; over the run: sum(|rel|), at most {FULL_RUN_RESID:g}.", ""]
        lines += table(("Case", "Process", "Gas", "Lines", "max abs(rel)", "max column residual", "sum abs(rel)",
                        "net increment [kg]", "min qmin [kg/kg]"),
                       [(case, p, name, g["lines"], f"{g['max_abs_rel']:.2e}", f"{g['max_residual']:.2e}",
                         f"{g['accumulated']:.2e}", f"{g['net_increment_kg']:.2e}", f"{g['min_qmin']:.3e}")
                        for case, p, name, g in budgets])
    for case, kind, rep in reports:
        census = rep["metrics"].get("budgets", {}).get("CU", {}).get("census")
        if census:
            lines += [f"## Census of `{case}` (CU, one line per step)", ""]
            lines += table(("t [s]", "refresh [s]", "columns", "deep", "shallow", "midlevel", "closed"),
                           [(f"{c['t']:g}", f"{c['refresh']:g}", c["columns"], c["deep"], c["shallow"], c["midlevel"],
                             c["closed"]) for c in census])
    gases = [(case, g, v) for case, kind, rep in reports if rep["kind"] == "run"
             for g, v in rep["metrics"].get("gases", {}).items()]
    if gases:
        lines += ["## Gases [kg/kg]", ""]
        lines += table(("Case", "Gas", "initial min / max", "final min / max", "restart min",
                        "values below the floor", "nonzero values (zero gas)"),
                       [(case, g, f"{v['initial_min']:.4e} / {v['initial_max']:.4e}",
                         f"{v['final_min']:.4e} / {v['final_max']:.4e}", f"{v['restart_min']:.4e}",
                         v.get("below_floor", "not checked"), v.get("nonzero_per_record_and_restart", "not checked"))
                        for case, g, v in gases])
    pairs = [(case, rep["metrics"]) for case, kind, rep in reports if rep["kind"] == "pair"]
    if pairs:
        lines += ["## Against another run, variable by variable", ""]
        lines += table(("Case", "Against", "File", "Compared", "Excluded", "Differing", "In one run only"),
                       [(case, m["label"], name, f["compared"], ", ".join(f["excluded"]) or "none",
                         f["differing"] or "none", ", ".join(f["unmatched"]) or "none")
                        for case, m in pairs for name, f in m["files"].items()])
        equal = [(case, m["label"], g, e) for case, m in pairs for g, e in m.get("equal", {}).items()]
        if equal:
            lines += table(("Case", "Against", "Gas", f"values outside atol {UNIFORM_ATOL:g}, rtol {UNIFORM_RTOL:g}",
                            "largest abs diff", "largest rel diff"),
                           [(case, label, g, e["outside"], f"{e['largest_abs']:.3e}", f"{e['largest_rel']:.3e}")
                            for case, label, g, e in equal])
        diffs = [(case, m["label"], g, d) for case, m in pairs for g, d in m.get("differences", {}).items()]
        if diffs:
            lines += [f"Largest relative difference |on - off|/|off|, over the run and at the last record "
                      f"(level 1 at the ground; height of the layer's middle above the ground):", ""]
            lines += table(("Case", "Gas", "Where", "Relative", "Time", "Cell", "Level", "Height [m]", "Lat",
                            "Lon", "On", "Off", f"values above {DIFFER_MIN_REL:g}", "columns above at the end"),
                           [(case, g, where, f"{w['relative']:.3e}", w["time"], w["cell"], w["level"],
                             f"{w['height_m']:.0f}", f"{w['lat']:.2f}", f"{w['lon']:.2f}", f"{w['on']:.4e}",
                             f"{w['off']:.4e}", f"{d['values_above']} of {d['values']}",
                             f"{d['columns_above_at_end']} of {d['columns']}")
                            for case, label, g, d in diffs
                            for where, w in (("run", d["largest"]), ("last record", d["largest_at_end"]))])
    gates = [(case, rep["metrics"]) for case, kind, rep in reports if rep["kind"] == "gate"]
    if gates:
        lines += ["## Gate cases", ""]
        lines += table(("Case", "Exit status", "Time steps", "Message found in", "Message"),
                       [(case, m["exit_status"], m["time_steps"], ", ".join(m["found_in"]) or "none",
                         f"`{m['message']}`") for case, m in gates])
    failed = [(case, p) for case, v in cases.items() for p in v["problems"]]
    lines += ["## Failures", ""] + ([f"- {case}: {p}" for case, p in failed] or ["None."]) + [""]
    return "\n".join(lines)


def cmd_summary(args):
    root = Path(args.run_root)
    existing = [p for p in (root / "summary.json", root / "summary.md") if p.exists()]
    if existing:
        print(f"{existing[0]} exists; a summary is never overwritten", file=sys.stderr)
        return 2
    s = summarize(root, args.cases)
    (root / "summary.json").write_text(json.dumps(s, indent=1) + "\n")
    (root / "summary.md").write_text(render_markdown(s))
    for case, v in s["cases"].items():
        n = sum(len(rep["checks"]) for rep in v["checks"].values())
        print(f"{v['verdict']} {case}: {n} checks ({', '.join(v['checks']) or 'none'})")
        for p in v["problems"]:
            print(f"    {p}")
        for check in v["not_made"]:
            print(f"NOT MADE {case}: {check} (not compared; neither passed nor failed)")
    print(f"{s['verdict']}: convective gas transport with new Tiedtke on the 120-km case ({root / 'summary.md'})")
    return 0 if s["verdict"] == "PASS" else 1


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="command", required=True)

    def common(p, case_dir=True):
        if case_dir:
            p.add_argument("case_dir")
        p.add_argument("--case", required=True)
        p.add_argument("--json")

    def intent(p):
        p.add_argument("--exit-status", type=int, required=True)
        p.add_argument("--model", required=True)
        p.add_argument("--convection", required=True)
        p.add_argument("--pbl", required=True)
        p.add_argument("--sfclayer", required=True)
        p.add_argument("--dt-cu", type=float, default=DT)

    p = sub.add_parser("run")
    common(p)
    intent(p)
    p.add_argument("--hours", type=int, required=True)
    p.add_argument("--pbl-transport", choices=("T", "F"), required=True)
    p.add_argument("--cu-transport", choices=("T", "F"), required=True)
    p.add_argument("--nonnegative", action="store_true")
    p.add_argument("--zero-gas", action="append", choices=GASES, default=[])
    p.add_argument("--budget", action="append", choices=("PBL", "CU"), default=[])
    p.set_defaults(func=cmd_run)
    p = sub.add_parser("pair")
    p.add_argument("on")
    p.add_argument("off")
    common(p, case_dir=False)
    p.add_argument("--label")
    p.add_argument("--all-fields", action="store_true")
    p.add_argument("--equal-gas", action="append", choices=GASES, default=[])
    p.add_argument("--differ-gas", action="append", choices=GASES, default=[])
    p.set_defaults(func=cmd_pair)
    p = sub.add_parser("gate")
    common(p)
    intent(p)
    p.add_argument("--message", required=True)
    p.set_defaults(func=cmd_gate)
    p = sub.add_parser("summary")
    p.add_argument("run_root")
    p.add_argument("--cases", nargs="+", required=True)
    p.set_defaults(func=None)
    return ap


def evaluate(argv):
    """Run a check command (run, pair, gate) on argv and return its Report, printing its lines."""
    args = build_parser().parse_args(argv)
    return args.func(args)


# ---------------------------------------------------------------------------------------------------------------
# self-test: synthetic runs, logs and ledgers

NC, NZ = 4, 3


def _write_nc(path, times, fields):
    """fields: name -> (dims, array); xtime from times."""
    with Dataset(path, "w") as ds:
        ds.createDimension("Time", None)
        ds.createDimension("StrLen", 64)
        ds.createDimension("nCells", NC)
        ds.createDimension("nVertLevels", NZ)
        ds.createDimension("nVertLevelsP1", NZ + 1)
        x = ds.createVariable("xtime", "S1", ("Time", "StrLen"))
        for t, s in enumerate(times):
            x[t] = np.array(list(s.ljust(64)), dtype="S1")
        for name, (dims, value) in fields.items():
            value = np.asarray(value)
            ds.createVariable(name, value.dtype, dims)[:] = value


def _fields(hours, seed=3):
    """history and restart fields of a synthetic run (NC cells, NZ levels, a record every hour)."""
    rng = np.random.default_rng(seed)
    nt = hours + 1
    d3, d2 = ("Time", "nCells", "nVertLevels"), ("Time", "nCells")
    hist = {"qv": (d3, 1e-3 * rng.uniform(1, 2, (nt, NC, NZ))), "qc": (d3, np.zeros((nt, NC, NZ))),
            "theta": (d3, rng.uniform(280, 300, (nt, NC, NZ))), "rho": (d3, rng.uniform(0.5, 1.2, (nt, NC, NZ))),
            "rainc": (d2, rng.uniform(0, 1, (nt, NC))), "rainnc": (d2, rng.uniform(0, 1, (nt, NC))),
            "qNO": (d3, 1e-9 * rng.uniform(1, 2, (nt, NC, NZ))), "qNO2": (d3, np.full((nt, NC, NZ), 1e-9)),
            "qO3": (d3, 3e-8 * rng.uniform(1, 2, (nt, NC, NZ)))}
    rst = {name: (dims, value[-1:]) for name, (dims, value) in hist.items() if dims == d3}
    rst["u"] = (d3, rng.uniform(-10, 10, (1, NC, NZ)))
    rst["indexToCellID"] = (("nCells",), np.arange(1, NC + 1, dtype=np.int32))
    rst["latCell"] = (("nCells",), np.radians([10.0, -20.0, 30.0, -40.0]))
    rst["lonCell"] = (("nCells",), np.radians([5.0, 95.0, 200.0, 350.0]))
    rst["zgrid"] = (("nCells", "nVertLevelsP1"), np.array([[0.0, 100.0, 300.0, 600.0]] * NC) + 50.0)
    return hist, rst


def _budget_line(process, t, gas, edit):
    f = {"before": 1.0e9, "after": 1.0e9, "increment": 0.0, "rel": 0.0, "residual": 1e-16, "qmin": 1e-12,
         "qmax": 1e-9, "columns": 10, "refresh": t, "dt": DT}
    edit(f)
    if f.get("drop"):
        return None
    return (f" [transport] budget {process} t={t:.16E} gas={gas} scalar={6 + gas} before={f['before']:.16E} "
            f"after={f['after']:.16E} increment={f['increment']:.16E} rel={f['rel']:.16E} "
            f"residual={f['residual']:.16E} qmin={f['qmin']:.16E} qmax={f['qmax']:.16E} columns={f['columns']} "
            f"refresh={f['refresh']:.16E} dt={f['dt']:.16E}")


def _census_line(t, edit):
    f = {"refresh": t, "columns": 40, "deep": 2, "shallow": 5, "midlevel": 4, "closed": 0}
    edit(f)
    return (f" [transport] census CU t={t:.16E} refresh={f['refresh']:.16E} columns={f['columns']} "
            f"deep={f['deep']} shallow={f['shallow']} midlevel={f['midlevel']} closed={f['closed']}")


def _log(hours, pbl="F", cu="T", schemes=("cu_ntiedtke", "bl_ysu", "sf_monin_obukhov_rev"), dt_cu=DT,
         budget=("CU",), fallback=("assimilation",), steps=None, lconv=None, timer=None, finished=True,
         budget_edit=None, census_edit=None, transport=True, gate_message=None, budget_t0=0.0):
    """rank 0's log of a synthetic case; budget_edit(process, step, gas, fields), census_edit(step, fields);
    budget_t0 shifts the times of the budget and census lines (not the time steps)."""
    steps = int(hours * 3600 / DT) if steps is None else steps
    conv, pbl_scheme, sfclayer = schemes
    lines = [f" *** Encountered an issue while attempting to read namelist record {r}" for r in fallback]
    lines += [f"     config_convection_scheme   = {conv}", f"     config_pbl_scheme          = {pbl_scheme}",
              f"     config_sfclayer_scheme     = {sfclayer}", f" DT_CU     = {dt_cu:.12f}"]
    if pbl == "T":
        lines.append(f" [transport] PBL: resolved scheme = {pbl_scheme}, enabled = T, supported = T")
    if cu == "T":
        lines.append(f" [transport] CU: resolved scheme = {conv}, enabled = T, supported = T")
    if gate_message:
        return "\n".join(lines + [f"ERROR: {gate_message}", "CRITICAL ERROR: MPAS core_physics abort"]) + "\n"
    if transport:
        lines.append(f" [transport] nMicmTransport = 3; PBL gas transport enabled = {pbl}; convective gas transport "
                     f"enabled = {cu}; tendency buffer size = 1")
    for k in range(steps):
        t = budget_t0 + k * DT
        lines.append(f" Begin timestep {model_time(k * DT)}")
        if lconv is None or k < lconv:
            lines.append(" --- time to run the convection scheme L_CONV    = T")
        for process in budget:
            for gas in (1, 2, 3):
                line = _budget_line(process, t, gas, lambda f: budget_edit and budget_edit(process, k, gas, f))
                if line:
                    lines.append(line)
            if process == "CU":
                lines.append(_census_line(t, lambda f: census_edit and census_edit(k, f)))
    lines.append(f"  4    cu_ntiedtke    1.40287    {steps if timer is None else timer}    0.15870    0.28714")
    if finished:
        lines += ["    Finished running the atmosphere core", "    Error messages =                     0",
                  "    Critical error messages =            0"]
    return "\n".join(lines) + "\n"


def _make_case(d, model, hours=1, hist=None, rst=None, log=None, groups=("nhyd_model", "physics"), restart=True):
    d.mkdir()
    (d / "namelist.atmosphere").write_text("".join(f"&{g}\n/\n" for g in groups))
    (d / "atmosphere_model").symlink_to(model)
    times = [model_time(h * 3600) for h in range(hours + 1)]
    if hist is not None:
        _write_nc(d / "history.nc", times[:len(next(iter(hist.values()))[1])], hist)
    if rst is not None and restart:
        _write_nc(d / restart_name(hours * 3600), times[-1:], rst)
    (d / "log.atmosphere.0000.out").write_text(_log(hours) if log is None else log)
    return d


def self_test():
    problems = []
    scenarios = 0

    def expect(name, failures, fragment):
        """fragment None: the check passes; otherwise a failure names fragment."""
        nonlocal scenarios
        scenarios += 1
        ok = not failures if fragment is None else any(fragment in f for f in failures)
        if not ok:
            problems.append(f"{name}: expected {'no failure' if fragment is None else repr(fragment)}; "
                            f"failures: {failures}")

    def run(argv):
        with contextlib.redirect_stdout(io.StringIO()):
            return evaluate([str(a) for a in argv])

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        model = tmp / "atmosphere_model"
        model.write_text("")
        other_model = tmp / "other_model"
        other_model.write_text("")
        hist, rst = _fields(1)
        n = 0

        def case(**kw):
            nonlocal n
            n += 1
            return _make_case(tmp / f"case{n}", kw.pop("model", model), **kw)

        def run_args(d, *extra, rc=0, pbl="F", cu="T", schemes=("cu_ntiedtke", "bl_ysu", "sf_monin_obukhov_rev")):
            return ["run", d, "--case", "t", "--exit-status", rc, "--model", model, "--hours", 1,
                    "--pbl-transport", pbl, "--cu-transport", cu, "--convection", schemes[0], "--pbl", schemes[1],
                    "--sfclayer", schemes[2], *extra]

        def run_failures(log=None, hist_=hist, rst_=rst, extra=(), rc=0, restart=True, model_=None, pbl="F",
                         groups=("nhyd_model", "physics"), error_log=False):
            d = case(hist=hist_, rst=rst_, log=log, restart=restart, model=model_ or model, groups=groups)
            if error_log:
                (d / "log.atmosphere.0003.err").write_text("ERROR: something\n")
            return run(run_args(d, *extra, rc=rc, pbl=pbl)).data["failures"]

        def with_value(fields, name, index, value):
            out = {k: (dims, v.copy()) for k, (dims, v) in fields.items()}
            out[name][1][index] = value
            return out

        # run: a good case, then each departure
        good = ("--nonnegative", "--budget", "CU")
        expect("run: good case", run_failures(extra=good), None)
        expect("run: nonzero exit status", run_failures(rc=1), "exit status")
        expect("run: error log on a rank", run_failures(error_log=True), "error log")
        expect("run: not finished", run_failures(log=_log(1, finished=False)), "finished")
        expect("run: physics record replaced", run_failures(log=_log(1, fallback=("physics",))), "replaced")
        expect("run: other model", run_failures(model_=other_model), "ran ")
        expect("run: convective transport off", run_failures(log=_log(1, cu="F")), "transport line")
        expect("run: CU not resolved", run_failures(log=_log(1).replace(" [transport] CU: resolved", " x")),
               "CU: resolved scheme")
        expect("run: PBL transport on", run_failures(log=_log(1, pbl="T")), "transport line")
        expect("run: other convection scheme",
               run_failures(log=_log(1, schemes=("cu_kain_fritsch", "bl_ysu", "sf_monin_obukhov_rev"))),
               "config_convection_scheme")
        expect("run: other PBL scheme", run_failures(log=_log(1, schemes=("cu_ntiedtke", "bl_mynn",
                                                                           "sf_monin_obukhov_rev"))),
               "config_pbl_scheme")
        expect("run: DT_CU", run_failures(log=_log(1, dt_cu=1800.0)), "DT_CU")
        expect("run: a step missing", run_failures(log=_log(1, steps=4)), "time steps")
        expect("run: a convection call missing", run_failures(log=_log(1, lconv=4)), "convection calls")
        expect("run: timer calls", run_failures(log=_log(1, timer=4)), "convection calls")
        expect("run: no transport line", run_failures(log=_log(1, transport=False)), "transport line")
        expect("run: history record missing", run_failures(hist_={k: (dims, v[:1]) for k, (dims, v) in hist.items()}),
               "history records")
        expect("run: restart missing", run_failures(restart=False), "restart")
        expect("run: NaN in history", run_failures(hist_=with_value(hist, "theta", (1, 2, 0), np.nan)), "finite")
        expect("run: NaN in restart", run_failures(rst_=with_value(rst, "u", (0, 1, 1), np.inf)), "finite")
        expect("run: field missing", run_failures(hist_={k: v for k, v in hist.items() if k != "qO3"}), "missing")
        floor = 1e-20 + 1e-12 * hist["qNO"][1][0, 2].max()
        expect("run: negative beyond the floor",
               run_failures(hist_=with_value(hist, "qNO", (1, 2, 1), -1.5 * floor), extra=good), "below")
        expect("run: negative in the restart file",
               run_failures(rst_=with_value(rst, "qO3", (0, 0, 0), -1e-15), extra=good), "below")
        expect("run: negative within the floor",
               run_failures(hist_=with_value(hist, "qNO", (1, 2, 1), -0.5 * floor), extra=good), None)
        zero_h = with_value(hist, "qNO2", slice(None), 0.0)
        zero_r = with_value(rst, "qNO2", slice(None), 0.0)
        expect("run: zero gas", run_failures(hist_=zero_h, rst_=zero_r, extra=("--zero-gas", "qNO2")), None)
        expect("run: zero gas nonzero at the end",
               run_failures(hist_=with_value(zero_h, "qNO2", (1, 3, 2), 1e-30), rst_=zero_r,
                            extra=("--zero-gas", "qNO2")), "exactly zero")
        expect("run: zero gas nonzero in the restart file",
               run_failures(hist_=zero_h, rst_=with_value(zero_r, "qNO2", (0, 0, 0), 1e-300),
                            extra=("--zero-gas", "qNO2")), "exactly zero")

        def budget_failures(**kw):
            return run_failures(log=_log(1, **kw), extra=("--budget", "CU"))

        def at(process, step, gas, **values):
            return lambda p, k, g, f: f.update(values) if (p, k, g) == (process, step, gas) else None

        expect("budget: residual", budget_failures(budget_edit=at("CU", 2, 1, residual=2e-12)), "CU budget")
        expect("budget: rel", budget_failures(budget_edit=at("CU", 3, 3, rel=-2e-12, increment=-2e-3)), "CU budget")
        expect("budget: dt", budget_failures(budget_edit=at("CU", 1, 2, dt=360.0)), "CU budget")
        expect("budget: a gas missing", budget_failures(budget_edit=at("CU", 4, 3, drop=True)), "CU budget")
        expect("budget: refresh not at the step", budget_failures(budget_edit=at("CU", 4, 1, refresh=720.0)),
               "refresh")
        expect("budget: no active columns", budget_failures(budget_edit=at("CU", 0, 2, columns=0)), "active columns")
        expect("budget: closure", budget_failures(census_edit=lambda k, f: f.update(closed=1) if k == 2 else None),
               "CU budget")
        expect("budget: no mid-level column", budget_failures(census_edit=lambda k, f: f.update(midlevel=0)),
               "CU budget")
        expect("budget: census refresh", budget_failures(census_edit=lambda k, f: f.update(refresh=-1.0)),
               "census")
        shifted = budget_failures(budget_t0=DT)       # every line one step late, all else consistent
        expect("budget: the time grid alone", [] if len(shifted) == 1 and "CU budget lines at t = 0" in shifted[0]
               else [f"failures {shifted}"], None)
        expect("budget: PBL lines missing", run_failures(extra=("--budget", "PBL")), "PBL budget")
        expect("budget: PBL and CU", run_failures(log=_log(1, pbl="T", budget=("PBL", "CU")), pbl="T",
                                                  extra=("--budget", "PBL", "--budget", "CU")), None)
        rows = [{"gas": g, "rel": 4e-10} for g in (1, 2, 3) for _ in range(30)]
        for name, rows_, fragment in (("budget: accumulated", rows, "accumulated"),
                                      ("budget: accumulated within", rows[:3], None),
                                      ("budget: accumulated without lines", [], "accumulated")):
            ok, text = accumulated_check(rows_, "CU")
            expect(name, [] if ok else [text], fragment)

        # pair: transport against off
        def pair_case(hist_, rst_):
            return case(hist=hist_, rst=rst_)

        def pair_failures(on_h, on_r, extra=(), off_h=hist, off_r=rst):
            on, off = pair_case(on_h, on_r), pair_case(off_h, off_r)
            return run(["pair", on, off, "--case", "t", *extra]).data

        def scaled(fields, factor):
            return {k: (dims, v * factor if k in ("qNO", "qO3") else v) for k, (dims, v) in fields.items()}

        moved_h, moved_r = scaled(hist, 1.0 + 1e-2), scaled(rst, 1.0 + 1e-2)
        moved_h = with_value(moved_h, "qNO", (1, 2, 1), hist["qNO"][1][1, 2, 1] * 1.5)
        gas = ("--equal-gas", "qNO2", "--differ-gas", "qNO", "--differ-gas", "qO3")
        result = pair_failures(moved_h, moved_r, gas)
        expect("pair: good", result["failures"], None)
        where = result["metrics"].get("differences", {}).get("qNO", {}).get("largest", {})
        located = (where.get("time"), where.get("cell"), where.get("level"),
                   *(round(where.get(k, 0.0), 9) for k in ("lat", "lon", "height_m", "relative")))
        expect("pair: location of the largest difference",       # record 1, cell index 2, level index 1
               [] if located == (model_time(3600), 3, 2, 30.0, -160.0, 200.0, round(0.5, 9))
               else [f"located {located}"], None)
        expect("pair: one ULP in history",
               pair_failures(with_value(moved_h, "theta", (1, 0, 0), np.nextafter(hist["theta"][1][1, 0, 0], 1e9)),
                             moved_r, gas)["failures"], "bitwise")
        expect("pair: one ULP in the restart file",
               pair_failures(moved_h, with_value(moved_r, "u", (0, 3, 2), np.nextafter(rst["u"][1][0, 3, 2], 1e9)),
                             gas)["failures"], "bitwise")
        expect("pair: a variable in one run only",
               pair_failures({**moved_h, "qr": hist["qc"]}, moved_r, gas)["failures"], "same variables")
        truncated = {k: (dims, v[:1]) for k, (dims, v) in moved_h.items()}
        expect("pair: a truncated history is a shape mismatch",
               pair_failures(truncated, moved_r, gas)["failures"], "'theta': 'shape (1,")
        # at 1e-9 kg/kg the tolerance is 1e-20 + 1e-12*1e-9 = 1.1e-20
        expect("pair: equal gas outside the tolerance",
               pair_failures(with_value(moved_h, "qNO2", (1, 1, 1), 1e-9 + 1.2e-20), moved_r, gas)["failures"],
               "qNO2 equal")
        expect("pair: equal gas outside the tolerance in the restart file",
               pair_failures(moved_h, with_value(moved_r, "qNO2", (0, 2, 0), 1e-9 - 1.2e-20), gas)["failures"],
               "qNO2 equal")
        expect("pair: equal gas within the tolerance",
               pair_failures(with_value(moved_h, "qNO2", (1, 1, 1), 1e-9 + 1.0e-20), moved_r, gas)["failures"],
               None)
        expect("pair: gases that barely differ",
               pair_failures(scaled(hist, 1.0 + 5e-4), scaled(rst, 1.0 + 5e-4), gas)["failures"], "qNO differs")
        barely_o3 = {**moved_h, "qO3": (moved_h["qO3"][0], hist["qO3"][1] * (1.0 + 5e-4))}
        o3 = pair_failures(barely_o3, moved_r, gas)["failures"]
        expect("pair: only qO3 barely differs", [] if o3 and all("qO3 differs" in f for f in o3)
               else [f"failures {o3}"], None)
        expect("pair: all fields", pair_failures(moved_h, moved_r, ("--all-fields",))["failures"], "bitwise")
        expect("pair: all fields of identical runs", pair_failures(hist, rst, ("--all-fields",))["failures"], None)

        # gate
        message = "[transport] MICM gas CU transport is not supported with cu_kain_fritsch: no adapter"
        schemes = ("cu_kain_fritsch", "bl_ysu", "sf_monin_obukhov_rev")

        def gate_failures(log, rc=1, err=True, message_=message):
            d = case(log=log)
            if err:
                (d / "log.atmosphere.0005.err").write_text(f"ERROR: {message}\n")
            return run(["gate", d, "--case", "t", "--exit-status", rc, "--model", model, "--message", message_,
                        "--convection", schemes[0], "--pbl", schemes[1], "--sfclayer", schemes[2]]).data["failures"]

        stopped = _log(1, cu="T", schemes=schemes, gate_message=message)
        expect("gate: good", gate_failures(stopped), None)
        expect("gate: message only in rank 0's log", gate_failures(stopped, err=False), None)
        expect("gate: the model ran", gate_failures(stopped, rc=0), "stopped")
        expect("gate: another message", gate_failures(stopped.replace("no adapter", "other"), err=False),
               "stop message")
        expect("gate: a time step taken", gate_failures(stopped + f" Begin timestep {model_time(0)}\n"), "time step")
        expect("gate: scheme not resolved", gate_failures(stopped.replace("cu_kain_fritsch", "cu_ntiedtke", 1)),
               "config_convection_scheme")

        # summary
        root = tmp / "root"
        (root / "checks").mkdir(parents=True)
        for name, failures in (("a.run", []), ("b.run", ["x"])):
            (root / "checks" / f"{name}.json").write_text(json.dumps({"case": name.split(".")[0], "kind": "run",
                                                                       "checks": [], "failures": failures,
                                                                       "metrics": {}}))
        (root / "checks" / "e.run.json").write_text(json.dumps({"case": "e", "kind": "run", "checks": [],
                                                                  "failures": [], "metrics": {}}))
        (root / "checks" / "ledger.tsv").write_text("a\trun\t0\nb\trun\t1\nc\tpair\t1\ne\trun\t1\n"
                                                    f"a\tbase-off\t{NOT_MADE}\n")
        with contextlib.redirect_stdout(io.StringIO()):
            s = summarize(root, ["a", "b", "c", "d", "e"])
        verdicts = {c: v["verdict"] for c, v in s["cases"].items()}
        expect("summary: verdicts", [] if verdicts == {"a": "PASS", "b": "FAIL", "c": "FAIL", "d": "FAIL",
                                                       "e": "FAIL"}
               else [f"verdicts {verdicts}"], None)
        expect("summary: overall", [] if s["verdict"] == "FAIL" else ["overall PASS"], None)
        expect("summary: a nonzero exit status with a clean JSON", s["cases"]["e"]["problems"], "run: exit status 1")
        md = render_markdown(s)
        expect("summary: a check not made", [] if s["not_made"] == ["a base-off"]
               and s["cases"]["a"]["not_made"] == ["base-off"] and "NOT MADE (a base-off)" in md
               and "- a base-off: NOT MADE." in md and "No BASE_RUN was given" in md
               else [f"not made {s['not_made']}"], None)
        with contextlib.redirect_stdout(io.StringIO()):
            full = summarize(root, ["b"])
        expect("summary: every check made", [] if full["not_made"] == [] and "NOT MADE" not in render_markdown(full)
               else [f"not made {full['not_made']}"], None)

    for p in problems:
        print(f"self-test: {p}")
    if problems:
        print(f"check_cu_ntiedtke self-test: FAIL ({len(problems)} of {scenarios} scenarios)")
        return 1
    print(f"check_cu_ntiedtke self-test: PASS ({scenarios} scenarios)")
    return 0


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv == ["--self-test"]:
        return self_test()
    args = build_parser().parse_args(argv)
    if args.command == "summary":
        return cmd_summary(args)
    if args.json and Path(args.json).exists():
        print(f"{args.json} exists; check results are never overwritten", file=sys.stderr)
        return 2
    report = args.func(args)
    if args.json:
        Path(args.json).write_text(json.dumps(report.data, indent=1) + "\n")
    return 1 if report.data["failures"] else 0


if __name__ == "__main__":
    sys.exit(main())
