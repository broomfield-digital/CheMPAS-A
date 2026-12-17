#!/usr/bin/env python3
"""Check the per-step MICM gas transport budget that the model logs with
config_micm_transport_budget = .true. (docs/plans/pbl-transport.md, P5).

Rank 0 writes one line per process, gas and model step, with the domain totals
reduced over ranks:

  [transport] budget PBL t=<s> gas=<n> scalar=<idx> before=<kg> after=<kg>
      increment=<kg> rel=<increment/before> residual=<largest column relative
      residual> qmin=<kg/kg> qmax=<kg/kg> columns=<active columns> refresh=<s>
      dt=<s> max_dq=<kg/kg> max_nsub=<count>

t is the model time since the start of the run, refresh the model time of the
PBL call that built the operator, dt the time step the tendency used. CU lines
have the same form. max_dq is the largest absolute layer change and max_nsub
the largest substep count over active columns. Both were added in C6.
With convective transport the model also writes one census
line per step, with the plume census of the held operator's refresh summed over
ranks:

  [transport] census CU t=<s> refresh=<s> columns=<columns stored> deep=<n>
      shallow=<n> midlevel=<n> closed=<detrainments the adapter closed>
      inactive_ranks=<ranks with no active column, absent before C5>

Checks on the lines of --process (PBL by default):
  - every numeric field is finite (gfortran's MAX/MIN reductions drop NaN, so
    a NaN may show only in the masses, the increment and rel);
  - max_dq and max_nsub appear together on every line or are both absent
    throughout a pre-C6 log. With no active columns both are zero;
  - |after - before - increment| <= --max-rel * max(|before|, |after|): the
    increment is summed column by column, independently of the two totals;
  - |rel| <= --max-rel and residual <= --max-residual (closed columns conserve);
  - with --expect-gases, every step has exactly that many gases, each once;
  - with --expect-steps, that many distinct steps appear;
  - with --dt, every line used that time step;
  - with --interval, the operator was refreshed less than one interval ago
    (0 <= t - refresh < interval), at a model step time (with --dt), and no
    more often than the interval allows (the pbl alarm rings at the first step
    at or after each interval, so the interval need not be a multiple of dt);
  - with --min-q, qmin >= that floor.

Checks on the census lines, with --process CU:
  - every step with CU budget lines has exactly one census line, and every
    census line is at a step with CU budget lines;
  - with --expect-types, each of deep, shallow and mid-level convection is
    counted on at least one census line of the run;
  - with --max-closed N, no census line counts more than N closures.

Usage: check_transport_budget.py LOG [--process {PBL,CU}] [--expect-gases N]
           [--expect-steps N] [--dt S] [--interval S] [--max-rel 1e-12]
           [--max-residual 1e-12] [--min-q Q] [--expect-types] [--max-closed N]
           [--json OUT]
"""
import argparse
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

LINE = re.compile(
    r"\[transport\] budget (?P<process>PBL|CU) t=(?P<t>\S+) gas=(?P<gas>\d+) scalar=(?P<scalar>\d+) "
    r"before=(?P<before>\S+) after=(?P<after>\S+) increment=(?P<increment>\S+) rel=(?P<rel>\S+) "
    r"residual=(?P<residual>\S+) qmin=(?P<qmin>\S+) qmax=(?P<qmax>\S+) columns=(?P<columns>\d+) "
    r"refresh=(?P<refresh>\S+) dt=(?P<dt>\S+)(?P<diagnostics>.*)")
DIAGNOSTICS = re.compile(r"max_dq=(\S+)\s+max_nsub=(\d+)")
MAX_NSUB = 10000  # max_outgoing in mpas_atmphys_pbl_edmf.F
CENSUS = re.compile(
    r"\[transport\] census CU t=(?P<t>\S+) refresh=(?P<refresh>\S+) columns=(?P<columns>\d+) deep=(?P<deep>\d+) "
    r"shallow=(?P<shallow>\d+) midlevel=(?P<midlevel>\d+) closed=(?P<closed>\d+)"
    r"(?: inactive_ranks=(?P<inactive_ranks>\d+))?")
TIME_TOL = 1.0e-6   # [s]; model times are exact multiples of the step
NUMERIC = ("t", "before", "after", "increment", "rel", "residual", "qmin", "qmax", "refresh", "dt")
TYPES = {"deep": "deep", "shallow": "shallow", "midlevel": "mid-level"}


def parse(text):
    """Budget records (dicts) of every budget line in the log text, in order."""
    rows = []
    for m in LINE.finditer(text):
        row = {k: float(m[k]) for k in NUMERIC}
        row["process"] = m["process"]
        for key in ("gas", "scalar", "columns"):
            row[key] = int(m[key])
        # Only an empty suffix is a legacy record. Keep malformed lines in
        # the budget so the checker can identify the affected gas and step.
        suffix = m["diagnostics"].strip()
        if suffix:
            pair = DIAGNOSTICS.fullmatch(suffix)
            try:
                if pair is None:
                    raise ValueError
                row["max_dq"], row["max_nsub"] = float(pair[1]), int(pair[2])
            except ValueError:
                row["invalid_diagnostics"] = suffix
        rows.append(row)
    return rows


def parse_census(text):
    """Census records (dicts) of every CU census line in the log text, in order."""
    return [{k: (float(v) if k in ("t", "refresh") else int(v)) for k, v in m.groupdict().items() if v is not None}
            for m in CENSUS.finditer(text)]


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("log", type=Path)
    ap.add_argument("--process", default="PBL", choices=("PBL", "CU"))
    ap.add_argument("--expect-gases", type=int)
    ap.add_argument("--expect-steps", type=int)
    ap.add_argument("--dt", type=float)
    ap.add_argument("--interval", type=float)
    ap.add_argument("--max-rel", type=float, default=1.0e-12)
    ap.add_argument("--max-residual", type=float, default=1.0e-12)
    ap.add_argument("--min-q", type=float)
    ap.add_argument("--expect-types", action="store_true",
                    help="each of deep, shallow and mid-level convection seen at least once (--process CU)")
    ap.add_argument("--max-closed", type=int, help="at most N closures on every census line (--process CU)")
    ap.add_argument("--json", type=Path)
    return ap


def check_census(census, steps, args):
    """(failures, summary) for the CU census records, given the model times of the CU budget steps."""
    failures = []
    times = [c["t"] for c in census]
    for t in sorted(steps):
        n = sum(abs(s - t) <= TIME_TOL for s in times)
        if n != 1:
            failures.append(f"t={t:g}: {n} census lines, expected one")
    for t in times:
        if not any(abs(s - t) <= TIME_TOL for s in steps):
            failures.append(f"t={t:g}: a census line at a time with no CU budget lines")
    for option, wanted in (("--expect-types", args.expect_types), ("--max-closed", args.max_closed is not None)):
        if wanted and not census:
            failures.append(f"{option}: no CU census lines in the log")
    if args.expect_types:
        for key, name in TYPES.items():
            if census and not any(c[key] > 0 for c in census):
                failures.append(f"no {name} convection on any census line")
    if args.max_closed is not None:
        for c in census:
            if c["closed"] > args.max_closed:
                failures.append(f"t={c['t']:g}: census closed={c['closed']} exceeds --max-closed {args.max_closed}")
    summary = {"lines": len(census)}
    if census:
        summary.update(max={key: max(c[key] for c in census) for key in TYPES},
                       max_closed=max(c["closed"] for c in census),
                       columns=sorted({c["columns"] for c in census}))
    return failures, summary


def check(rows, args, census=()):
    """(failures, summary) for the budget rows of args.process and, for CU, the census records."""
    diagnostics = any("max_dq" in r for r in rows)
    rows = [r for r in rows if r["process"] == args.process]
    failures = []
    if args.process != "CU" and (args.expect_types or args.max_closed is not None):
        failures.append("--expect-types and --max-closed apply to the census of --process CU")
    if not rows:
        return failures + [f"no {args.process} budget lines in the log"], {"lines": 0, "steps": 0}
    by_step = defaultdict(list)
    for r in rows:
        by_step[r["t"]].append(r["gas"])
        where = f"t={r['t']:g} gas={r['gas']}"
        bad = [k for k in NUMERIC if not math.isfinite(r[k])]
        if bad:
            failures.append(f"{where}: {', '.join(bad)} not finite")
            continue
        if "invalid_diagnostics" in r:
            failures.append(f"{where}: malformed max_dq/max_nsub fields: {r['invalid_diagnostics']}")
        elif diagnostics and "max_dq" not in r:
            failures.append(f"{where}: missing max_dq and max_nsub")
        elif "max_dq" in r:
            if not math.isfinite(r["max_dq"]) or r["max_dq"] < 0 or (not r["columns"] and r["max_dq"] != 0):
                failures.append(f"{where}: invalid max_dq {r['max_dq']}")
            if r["max_nsub"] > MAX_NSUB:
                failures.append(f"{where}: max_nsub {r['max_nsub']} exceeds {MAX_NSUB}")
            elif (r["columns"] > 0) != (r["max_nsub"] > 0):
                failures.append(f"{where}: max_nsub {r['max_nsub']} inconsistent with active column count")
        scale = max(abs(r["before"]), abs(r["after"]))
        if abs(r["after"] - r["before"] - r["increment"]) > args.max_rel * scale:
            failures.append(f"{where}: after - before = {r['after'] - r['before']:.6e} differs from the "
                            f"increment {r['increment']:.6e}")
        if abs(r["rel"]) > args.max_rel:
            failures.append(f"{where}: rel {r['rel']:.3e} exceeds {args.max_rel:g}")
        if r["residual"] > args.max_residual:
            failures.append(f"{where}: column residual {r['residual']:.3e} exceeds {args.max_residual:g}")
        if args.dt is not None and abs(r["dt"] - args.dt) > TIME_TOL:
            failures.append(f"{where}: dt {r['dt']:g} is not {args.dt:g}")
        if args.min_q is not None and r["qmin"] < args.min_q:
            failures.append(f"{where}: qmin {r['qmin']:.3e} is below {args.min_q:g}")
        if args.interval is not None:
            if r["refresh"] < 0:
                failures.append(f"{where}: the operator was never refreshed")
            elif args.dt is not None:
                k = r["refresh"] / args.dt
                if abs(k - round(k)) * args.dt > TIME_TOL:
                    failures.append(f"{where}: refresh {r['refresh']:g} is not a model step time")
            age = r["t"] - r["refresh"]
            if age < -TIME_TOL or age > args.interval - TIME_TOL:
                failures.append(f"{where}: the operator from {r['refresh']:g} s is older than the "
                                f"{args.interval:g} s interval")
    if args.expect_gases is not None:
        for t, gases in sorted(by_step.items()):
            if sorted(gases) != list(range(1, args.expect_gases + 1)):
                failures.append(f"t={t:g}: gas lines {sorted(gases)}, expected 1..{args.expect_gases} once each")
    if args.interval is not None:
        # the pbl alarm rings at the first step at or after each interval, so a run spanning [t0, t1] has at
        # most floor((t1-t0)/interval)+1 refreshes; more means the PBL ran more often than its interval
        refreshes = {r["refresh"] for r in rows}
        times = [r["t"] for r in rows]
        allowed = int((max(times) - min(times) + TIME_TOL) // args.interval) + 1
        if len(refreshes) > allowed:
            failures.append(f"{len(refreshes)} operator refreshes in {min(times):g}-{max(times):g} s, at most "
                            f"{allowed} expected with a {args.interval:g} s interval")
    if args.expect_steps is not None and len(by_step) != args.expect_steps:
        failures.append(f"{len(by_step)} steps logged, expected {args.expect_steps}")
    summary = {
        "lines": len(rows), "steps": len(by_step),
        "max_abs_rel": max(abs(r["rel"]) for r in rows),
        "max_residual": max(r["residual"] for r in rows),
        "min_qmin": min(r["qmin"] for r in rows),
        "columns": sorted({r["columns"] for r in rows}),
        "dt": sorted({r["dt"] for r in rows}),
        "refresh_times": sorted({r["refresh"] for r in rows}),
    }
    if args.process == "CU":
        census_failures, summary["census"] = check_census(list(census), by_step, args)
        failures += census_failures
    return failures, summary


def main(argv=None):
    args = build_parser().parse_args(argv)
    text = args.log.read_text()
    failures, summary = check(parse(text), args, parse_census(text))
    summary["failures"] = failures
    if args.json:
        args.json.write_text(json.dumps(summary, indent=1) + "\n")
    for f in failures[:20]:
        print(f"FAIL {f}")
    if len(failures) > 20:
        print(f"FAIL ... {len(failures) - 20} more")
    census = summary.get("census", {})
    census_text = (f", {census['lines']} census lines, at most {census.get('max_closed', 0)} closures"
                   if census else "")
    print(f"{'PASS' if not failures else 'FAIL'}: transport budget, {summary['lines']} lines over "
          f"{summary['steps']} steps, max |rel| {summary.get('max_abs_rel', 0):.2e}, "
          f"max column residual {summary.get('max_residual', 0):.2e}{census_text}")
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
