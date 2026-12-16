#!/usr/bin/env python3
"""Census of new Tiedtke's captured plumes (#41): every column that the model double's capture mode wrote
(cu_capture.NNNN.bin, see columns/ntiedtke_reference.py) through the independent Python adapter and the
entrainment by continuity, at the model time step dt.

Usage: measure_cu_ntiedtke.py CAPTURE_DIR --json OUT [--dt 720]

Writes the census to OUT and its tables (markdown) to standard output:
  - columns by type (1 deep, 2 shallow, 3 mid-level) and refresh;
  - columns the adapter rejects, and columns whose dry plumes continuity rejects (both must be 0);
  - closures of the scheme's rule by plume and layer (k from the ground), with the largest. The adapter places
    the downdraft's detrainment exported at the lowest half level (detrd(1)) in layer 2, which the scheme's
    own fix-up does not reach: a downdraft closure there is expected, any other closure is a finding;
  - columns with ktype /= 0 whose fluxes mfu and mfd are all zero;
  - the Courant number and nsub = max(1, ceil(courant)), overall and by type, and the columns whose Courant
    number is within 1e-6 of an integer;
  - by type and refresh, the column's largest exported (moist) updraft flux and largest downdraft flux
    [kg m-2 s-1]: median, 90th and 99th percentile (numpy's linear interpolation) and largest, and the columns
    whose largest updraft flux is below 1e-9 kg m-2 s-1 (weak plumes: the scheme's least flux is 1e-10);
  - by type, the cloud-base flux (ntiedtke_reference.cloud_base) and the scheme's layer mass against the
    captured dry layer mass, max |dp/(g*m_d*(1+qv)) - 1|;
  - faces with flux and zero plume water, by type, plume and export index k (mfu(k), qtu(k) on face k+1), which
    the adapter gives the dry fraction of the layer the air leaves. New Tiedtke never sets the updraft's water on
    the top face of the lowest layer of a mid-level column: zero water there (updraft, export index 1, mid-level)
    is expected, anywhere else it is a finding;
  - the plume-water convention: where export index 2 lies below a plume's departure level, the scheme leaves the
    environment's half-level humidity in the plume array, and on that face it is the humidity of layer 3. By
    type, the faces at export index 2 on which qtu (and, on faces with downdraft flux, qtd) equals the specific
    humidity qv(3)/(1+qv(3)) within 4e-16 relative, and on which it equals the mixing ratio qv(3). A match to the
    mixing ratio, or no match to the specific humidity, is a finding;
  - faces with flux below the scheme's least flux, 1e-10 kg m-2 s-1, by type and plume (a count: there the
    scheme divides the water flux by 1e-10, not by the flux, so the plume water means nothing).
Exits 1 when there is a finding: a rejected column, a closure other than the expected one, zero plume water on a
face with flux other than the expected one, or plume water that does not follow the specific convention.
"""
import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / "columns"))
import ntiedtke_reference as nr  # noqa: E402

TYPES = {1: "deep", 2: "shallow", 3: "midlevel"}
PLUMES = ("updraft", "downdraft")
EXPECTED_CLOSURE = ("downdraft", 2)
EXPECTED_ZERO_WATER = ("midlevel", "updraft", 1)     # type, plume, export index
WEAK_FLUX = 1e-9                     # kg m-2 s-1; a column whose largest updraft flux is below this is weak
LEAST_FLUX = 1e-10                   # kg m-2 s-1; new Tiedtke's least flux, cmfcmin
CONVENTION_INDEX = 2                 # export index of the plume-water convention check (face 3)
CONVENTION_RTOL = 4e-16


def type_name(ktype):
    return TYPES.get(ktype, f"ktype{ktype}")


def equal_within(q, ref):
    """q equals ref within 4e-16 relative (of ref, or of 1e-30 where ref is smaller)."""
    return bool(abs(float(q) - ref) <= CONVENTION_RTOL * max(ref, 1e-30))


def plume_water(column):
    """What the plume-water rows need of one captured column: the faces with flux and zero plume water, as
    (plume, export index); at export index 2, (equals qv(3)/(1+qv(3)), equals qv(3)) for qtu, and for qtd where
    there is downdraft flux (else None); and the faces with flux below 1e-10, by plume."""
    c = column
    flux = {"updraft": c.mfu > 0, "downdraft": c.mfd < 0}
    water = {"updraft": c.qtu, "downdraft": c.qtd}
    zero = [(plume, int(k) + 1) for plume in PLUMES for k in np.nonzero(flux[plume] & (water[plume] == 0))[0]]
    convention = None
    if c.nz > CONVENTION_INDEX:
        k = CONVENTION_INDEX - 1                         # export index 2 in a 0-based array; layer 3 is k + 1
        mixing = float(c.qv[k + 1])
        specific = mixing / (1.0 + mixing)
        convention = {plume: (equal_within(water[plume][k], specific), equal_within(water[plume][k], mixing))
                      for plume in PLUMES}
        if not flux["downdraft"][k]:
            convention["downdraft"] = None
    weak = {"updraft": c.mfu, "downdraft": -c.mfd}
    return dict(zero_water=zero, convention=convention,
                below_least_flux={plume: int(np.sum(flux[plume] & (weak[plume] < LEAST_FLUX))) for plume in PLUMES})


def stats(values):
    v = np.asarray(values, dtype=np.float64)
    if not v.size:
        return {"n": 0}
    return {"n": int(v.size), "min": float(v.min()), "median": float(np.median(v)),
            "p90": float(np.percentile(v, 90)), "p99": float(np.percentile(v, 99)), "max": float(v.max())}


def where(s):
    return {"rank": s["rank"], "refresh": s["ordinal"], "time": s["time"], "iCell": s["iCell"], "ktype": s["ktype"]}


def census(summaries, capture_dir, dt):
    refresh_list = sorted({(s["ordinal"], s["time"]) for s in summaries})
    types = sorted({s["ktype"] for s in summaries})
    names = [type_name(t) for t in types]
    out = {"capture_dir": str(Path(capture_dir).resolve()), "dt": dt,
           "files": {str(r): [{"refresh": o, "time": t, "ncolumns": n} for o, t, n in blocks]
                     for r, blocks in nr.refreshes(capture_dir).items()},
           "columns": len(summaries)}

    counts = {}
    for ordinal, time in refresh_list:
        rows = [s for s in summaries if s["ordinal"] == ordinal]
        counts[str(ordinal)] = {"time": time, "columns": len(rows),
                                **{type_name(t): sum(s["ktype"] == t for s in rows) for t in types}}
    counts["all"] = {"columns": len(summaries), **{type_name(t): sum(s["ktype"] == t for s in summaries)
                                                   for t in types}}
    out["counts"] = counts

    out["adapter_rejected"] = [dict(where(s), reason=s["adapter_reason"]) for s in summaries if not s["adapter_ok"]]
    out["continuity_rejected"] = [dict(where(s), reason=s["continuity_reason"]) for s in summaries
                                  if s["adapter_ok"] and not s["continuity_ok"]]
    accepted = [s for s in summaries if s["continuity_ok"]]
    out["accepted"] = len(accepted)

    closures = [(plume, k, r, s) for s in summaries for plume, key in (("updraft", "closed_up"),
                                                                       ("downdraft", "closed_down"))
                for k, r in s[key]]
    out["closures"] = {
        "total": len(closures),
        "columns": sum(1 for s in summaries if s["closed_up"] or s["closed_down"]),
        "by_plume_and_layer": {plume: {str(k): n for k, n in sorted(Counter(k for p, k, _, _ in closures
                                                                            if p == plume).items())}
                               for plume in ("updraft", "downdraft")},
        "by_type": {name: sum(1 for _, _, _, s in closures if s["ktype"] == t) for t, name in zip(types, names)},
        "expected": {"plume": EXPECTED_CLOSURE[0], "layer": EXPECTED_CLOSURE[1]},
        "unexpected": [dict(where(s), plume=p, layer=k, amount=r) for p, k, r, s in closures
                       if (p, k) != EXPECTED_CLOSURE],
    }
    if closures:
        p, k, r, s = max(closures, key=lambda c: (c[2], c[3]["rank"], c[3]["ordinal"], c[3]["iCell"]))
        out["closures"]["largest"] = dict(where(s), plume=p, layer=k, amount=r,
                                          relative_to_largest_flux=r / s["largest_flux"])

    out["zero_flux"] = {"count": sum(s["zero_flux"] for s in summaries),
                        "by_type": {name: sum(s["zero_flux"] for s in summaries if s["ktype"] == t)
                                    for t, name in zip(types, names)},
                        "columns": [where(s) for s in summaries if s["zero_flux"]]}

    groups = [("all", accepted)] + [(name, [s for s in accepted if s["ktype"] == t]) for t, name in zip(types, names)]
    out["courant"] = {name: stats([s["courant"] for s in rows]) for name, rows in groups}
    out["nsub"] = {name: {str(n): c for n, c in sorted(Counter(s["nsub"] for s in rows).items())}
                   for name, rows in groups}
    out["courant_near_integer"] = {
        name: {"count": sum(s["near_integer"] for s in rows),
               "nearest": {str(n): c for n, c in sorted(Counter(round(s["courant"]) for s in rows
                                                                if s["near_integer"]).items())}}
        for name, rows in groups}

    flux = {}
    for t, name in zip(types, names):
        flux[name] = {}
        for label, rows in [(str(o), [s for s in summaries if s["ktype"] == t and s["ordinal"] == o])
                            for o, _ in refresh_list] + [("all", [s for s in summaries if s["ktype"] == t])]:
            flux[name][label] = {"updraft": stats([s["max_mfu"] for s in rows]),
                                 "downdraft": stats([s["max_mfd"] for s in rows]),
                                 "with_downdraft": sum(s["max_mfd"] > 0 for s in rows),
                                 "weak_updraft": sum(s["max_mfu"] < WEAK_FLUX for s in rows)}
    out["largest_flux"] = flux

    out["cloud_base"] = {name: {"flux": stats([s["cloud_base_flux"] for s in summaries if s["ktype"] == t]),
                                "face": {str(f): c for f, c in sorted(Counter(s["cloud_base_face"] for s in summaries
                                                                              if s["ktype"] == t).items())},
                                "updraft_detrainment_below": sum(s["detrains_below_base"] for s in summaries
                                                                 if s["ktype"] == t)}
                         for t, name in zip(types, names)}
    out["pressure_error"] = max((s["pressure_error"] for s in summaries), default=0.0)

    zero = Counter((type_name(s["ktype"]), p, k) for s in summaries for p, k in s["zero_water"])
    out["zero_plume_water"] = {
        "total": sum(zero.values()),
        "by_type_plume_and_index": {name: {plume: {str(k): n for (t, p, k), n in sorted(zero.items())
                                                   if t == name and p == plume}
                                           for plume in PLUMES}
                                    for name in names},
        "expected": dict(zip(("type", "plume", "export_index"), EXPECTED_ZERO_WATER)),
        "unexpected": [dict(where(s), plume=p, export_index=k) for s in summaries for p, k in s["zero_water"]
                       if (type_name(s["ktype"]), p, k) != EXPECTED_ZERO_WATER],
    }

    def convention_counts(rows):
        return {"faces": len(rows), "specific": sum(m[0] for m in rows), "mixing_ratio": sum(m[1] for m in rows)}

    convention = {"export_index": CONVENTION_INDEX, "rtol": CONVENTION_RTOL,
                  "specific": f"qv({CONVENTION_INDEX + 1})/(1+qv({CONVENTION_INDEX + 1}))",
                  "mixing_ratio": f"qv({CONVENTION_INDEX + 1})"}
    for plume in PLUMES:
        found = [(s["ktype"], s["convention"][plume]) for s in summaries
                 if s["convention"] is not None and s["convention"][plume] is not None]
        convention[plume] = {"all": convention_counts([m for _, m in found]),
                             **{name: convention_counts([m for t2, m in found if t2 == t])
                                for t, name in zip(types, names)}}
    out["plume_water_convention"] = convention

    out["flux_below_least"] = {"threshold": LEAST_FLUX,
                               "by_type": {name: {plume: sum(s["below_least_flux"][plume] for s in summaries
                                                             if s["ktype"] == t)
                                                  for plume in PLUMES}
                                           for t, name in zip(types, names)}}

    findings = []
    if out["adapter_rejected"]:
        findings.append(f"{len(out['adapter_rejected'])} columns rejected by the adapter")
    if out["continuity_rejected"]:
        findings.append(f"{len(out['continuity_rejected'])} columns rejected by continuity")
    if out["closures"]["unexpected"]:
        findings.append(f"{len(out['closures']['unexpected'])} closures other than a downdraft's in layer 2")
    if out["zero_plume_water"]["unexpected"]:
        findings.append(f"{len(out['zero_plume_water']['unexpected'])} faces with flux and zero plume water other "
                        f"than the updraft's at export index 1 of a mid-level column")
    for plume in PLUMES:
        counts = convention[plume]["all"]
        if counts["mixing_ratio"]:
            findings.append(f"{plume} plume water equals the mixing ratio {convention['mixing_ratio']} on "
                            f"{counts['mixing_ratio']} faces at export index {CONVENTION_INDEX}")
        if not counts["specific"]:
            findings.append(f"{plume} plume water equals the specific humidity {convention['specific']} on no face "
                            f"at export index {CONVENTION_INDEX}")
    out["findings"] = findings
    return out


def g(x):
    return f"{x:.4g}"


def tables(c):
    refs = [k for k in c["counts"] if k != "all"]
    names = [k for k in c["counts"]["all"] if k != "columns"]
    lines = ["## Columns by type and refresh", "",
             "| Refresh | t [s] | columns | " + " | ".join(names) + " |",
             "| --- " * (3 + len(names)) + "|"]
    for r in refs:
        row = c["counts"][r]
        lines.append(f"| {r} | {row['time']:g} | {row['columns']} | " + " | ".join(str(row[n]) for n in names) + " |")
    row = c["counts"]["all"]
    lines.append(f"| all | | {row['columns']} | " + " | ".join(str(row[n]) for n in names) + " |")

    cl = c["closures"]
    lines += ["", "## Rejections, closures, empty columns", "",
              "| Item | Count |", "| --- | --- |",
              f"| columns the adapter rejects | {len(c['adapter_rejected'])} |",
              f"| columns continuity rejects | {len(c['continuity_rejected'])} |",
              f"| accepted columns | {c['accepted']} |",
              f"| closures, updraft | {sum(cl['by_plume_and_layer']['updraft'].values())} |",
              f"| closures, downdraft | {sum(cl['by_plume_and_layer']['downdraft'].values())} |",
              f"| closures other than a downdraft's in layer 2 | {len(cl['unexpected'])} |",
              f"| columns with ktype /= 0 and mfu = mfd = 0 everywhere | {c['zero_flux']['count']} |",
              f"| max abs(dp/(g*m_d*(1+qv)) - 1) | {c['pressure_error']:.3g} |"]
    for plume in ("updraft", "downdraft"):
        for k, n in cl["by_plume_and_layer"][plume].items():
            lines.append(f"| closures, {plume}, layer {k} | {n} |")
    if "largest" in cl:
        big = cl["largest"]
        lines.append(f"| largest closure | {big['plume']} layer {big['layer']}, raise {big['amount']:.3e} "
                     f"({big['relative_to_largest_flux']:.3e} of the column's largest flux), rank {big['rank']} "
                     f"refresh {big['refresh']} cell {big['iCell']} |")

    lines += ["", "## Courant number and nsub (accepted columns)", "",
              "| Group | n | min | median | p90 | p99 | max | within 1e-6 of an integer | nsub: columns |",
              "| --- " * 9 + "|"]
    for name, s in c["courant"].items():
        near = c["courant_near_integer"][name]
        near_text = f"{near['count']}" + (f" (nearest {near['nearest']})" if near["count"] else "")
        hist = ", ".join(f"{n}: {k}" for n, k in c["nsub"][name].items())
        lines.append(f"| {name} | {s['n']} | " + " | ".join(g(s[k]) for k in ("min", "median", "p90", "p99", "max"))
                     + f" | {near_text} | {hist} |" if s["n"] else f"| {name} | 0 | | | | | | | |")

    for plume in ("updraft", "downdraft"):
        lines += ["", f"## Largest {plume} flux of each column [kg m-2 s-1] (exported, moist)", "",
                  "| Type | Refresh | n | median | p90 | p99 | max |" +
                  (" columns with a downdraft |" if plume == "downdraft" else " largest flux < 1e-9 |"),
                  "| --- " * 8 + "|"]
        for name, by_ref in c["largest_flux"].items():
            for r, row in by_ref.items():
                s = row[plume]
                if not s["n"]:
                    continue
                extra = f" {row['with_downdraft']} |" if plume == "downdraft" else f" {row['weak_updraft']} |"
                lines.append(f"| {name} | {r} | {s['n']} | " +
                             " | ".join(g(s[k]) for k in ("median", "p90", "p99", "max")) + " |" + extra)

    lines += ["", "## Cloud base (top of the sub-cloud ramp)", "",
              "| Type | n | median flux | p90 | p99 | max | columns with ramp faces below (face > 2) |"
              " updraft detrainment below cloud base |", "| --- " * 8 + "|"]
    for name, row in c["cloud_base"].items():
        s = row["flux"]
        ramp = sum(n for f, n in row["face"].items() if int(f) > 2)
        lines.append(f"| {name} | {s['n']} | " + " | ".join(g(s[k]) for k in ("median", "p90", "p99", "max")) +
                     f" | {ramp} | {row['updraft_detrainment_below']} |")

    zw, low = c["zero_plume_water"], c["flux_below_least"]
    lines += ["", "## Plume water on faces with flux", "",
              "| Item | Count |", "| --- | --- |",
              f"| faces with flux and zero plume water | {zw['total']} |",
              f"| of them other than the updraft's at export index 1 of a mid-level column | {len(zw['unexpected'])} |"]
    for name, by_plume in zw["by_type_plume_and_index"].items():
        for plume, by_index in by_plume.items():
            for k, n in by_index.items():
                lines.append(f"| zero plume water, {name}, {plume}, export index {k} | {n} |")
    for name, by_plume in low["by_type"].items():
        for plume, n in by_plume.items():
            lines.append(f"| faces with flux below {low['threshold']:g}, {name}, {plume} | {n} |")

    cv = c["plume_water_convention"]
    lines += ["", f"## Plume-water convention at export index {cv['export_index']} (face {cv['export_index'] + 1})",
              "", f"| Plume | Type | faces | equal to {cv['specific']} within {cv['rtol']:g} | "
                  f"equal to {cv['mixing_ratio']} within {cv['rtol']:g} |", "| --- " * 5 + "|"]
    for plume in PLUMES:
        for name, row in cv[plume].items():
            lines.append(f"| {plume} | {name} | {row['faces']} | {row['specific']} | {row['mixing_ratio']} |")
    lines.append("")
    lines.append("Updraft faces are every column's face at the export index; downdraft faces those with downdraft "
                 "flux.")
    lines += [""] + [f"FINDING: {f}" for f in c["findings"]]
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("capture_dir")
    parser.add_argument("--json", required=True, type=Path)
    parser.add_argument("--dt", type=float, default=720.0, help="model time step [s] (default 720)")
    args = parser.parse_args(argv)
    summaries = [dict(nr.summary(column), **plume_water(column))
                 for column in nr.iter_capture(args.capture_dir, args.dt)]
    c = census(summaries, args.capture_dir, args.dt)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(c, indent=1) + "\n")
    print(tables(c))
    print(f"\ncensus of {c['columns']} columns written to {args.json}")
    return 1 if c["findings"] else 0


if __name__ == "__main__":
    sys.exit(main())
