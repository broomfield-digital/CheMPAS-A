"""Qualification ledger and Markdown report for the global convective transport runs."""
import json
import sys
from pathlib import Path

from check_budget import FULL_RUN_RESID, MASS_RESID_PER_CALL, UNIFORM_ATOL, UNIFORM_RTOL

NOT_MADE = "not-made"                    # ledger status of a check that was not made
DIFFER_MIN_REL = 1e-3                    # transport changes qNO and qO3 by more than this, somewhere

PROVENANCE = (("thompson-sha256.txt", "Thompson tables and their SHA-256"),
              ("chempas_revision", "Revision of this checkout"), ("source-status", "Tracked and untracked changes"),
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
    lines = ["# Convective gas transport on the 120-km case", "",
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
        mynn = rep["metrics"].get("mynn")
        if mynn:
            lines += [f"### {case} MYNN updraft columns", ""]
            lines += table(("t [s]", "positive", "reversed by heat limiter"),
                           [(f"{v['t']:g}", v["updraft"], v["reversed"]) for v in mynn])
        cu = rep["metrics"].get("budgets", {}).get("CU", {})
        census = cu.get("census")
        if census and "populations" in cu:
            lines += [f"## Grell-Freitas columns in {case}", ""]
            lines += table(("t [s]", "deep only", "shallow only", "both", "inactive"),
                           [(f"{c['t']:g}", row["deep_only"], row["shallow_only"], row["both"], row["inactive"])
                            for c, row in zip(census, cu["populations"])])
        elif census:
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
    print(f"{s['verdict']}: convective gas transport on the 120-km case ({root / 'summary.md'})")
    return 0 if s["verdict"] == "PASS" else 1
