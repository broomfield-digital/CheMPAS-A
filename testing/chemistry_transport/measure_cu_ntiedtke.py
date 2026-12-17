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
    humidity qv(3)/(1+qv(3)) within 4e-16 relative, and on which it equals the mixing ratio qv(3) but not the
    specific humidity (where qv(3) is nearly 0 the two agree within the tolerance, and the face counts as
    specific). A match to the mixing ratio is a finding; so is a plume with faces at export index 2 none of which
    matches the specific humidity, and, reported apart, a plume with no face there to check;
  - faces with flux below the scheme's least flux, 1e-10 kg m-2 s-1, by type and plume (a count: there the
    scheme divides the water flux by 1e-10, not by the flux, so the plume water means nothing);
  - exported detrainment in a layer that touches no face with that plume's flux, which the adapter drops
    (ntiedtke_reference.detrainment_outside): columns by type and plume, layers by plume and side, and each such
    layer with its column, its side of the plume (above the plume's highest face with flux, below its lowest,
    within its faces with flux, or "no flux" when the plume has none), how many layers it lies from that face
    (the layer that touches the face counts 1, so a layer outside the plume counts at least 2) and its
    detrainment over the column's largest flux. For the updraft a count; for the downdraft a finding, since the
    scheme clears the downdraft's detrainment itself where no flux enters a layer from above.
Exits 1 when there is a finding: a rejected column, a closure other than the expected one, zero plume water on a
face with flux other than the expected one, plume water that does not follow the specific convention, or
downdraft detrainment outside the plume.

Usage: measure_cu_ntiedtke.py CAPTURE_DIR --measure --json OUT [--dt 720]

With --measure the script writes, instead of the census, measurements of the convective gas operator against
Laura Fowler's cuctracer and of the moist-to-dry conversion to OUT, and their tables (markdown) to standard
output. Each is a one-step tendency of the five species of the plume fixtures (ntiedtke_reference.one_step),
compared with the production operator's by the m_d-weighted L1 difference over the production tendency's L1
norm, per column and species (bottom, aloft, gradient; the uniform and zero species have no transport to
compare, and a column whose production tendency of a species is zero is counted, not compared). Distributions
(median, 99th percentile by numpy's linear interpolation, largest value and its column) are by type: deep,
shallow, midlevel, and midlevel_not_weak (mid-level columns whose largest updraft flux is at least 1e-9, the
census's weak limit; every weak column is mid-level). The step is the cross-check step dt_x of each column
(ntiedtke_reference.cross_check_step); only the lowest-layer correction depends on it.
  - each cuctracer switch on its own: entering detrainment, compensation with the layer above, moist
    coordinates, masks, lowest-layer correction, least flux; the downdraft switches (compensation, lowest
    layer) on columns with a downdraft; and the columns cuctracer's gate skips, by type;
  - a downdraft started 50/50 and 10/90, on columns with a downdraft, with the updraft-to-downdraft transfer
    a*Nd(s) it would add on the start face s, over the updraft flux Mu(s) there and over the column's largest
    dry flux;
  - cuctracer as a whole (ntiedtke_reference.CUCTRACER), on the deep and shallow columns it transports, and the
    flux scaling it would apply at the model step dt (zmfs = min(1, 0.8/moist Courant number));
  - moist to dry: |fu*(1+qv) - 1| on every face with plume flux (fu the production dry fraction Mu/Mm or Nd/Nm,
    qv that of the layer the air leaves), by type and plume, for faces with a moist flux of at least 1e-10 and
    below it, unweighted and weighted by the face's flux over the column's largest moist flux; the
    reconciliation terms (the adapter's X, ntiedtke_reference) as the dry detrainment max(0, X) and entrainment
    max(0, -X) they add, the column's largest over its largest moist flux, by type and plume; and the tendency
    difference against no conversion, the environment-only form and the mixing-ratio misreading.
The humidity terms are judged against 1 percent by their largest value. Exits 1 when there is a finding: a
humidity term above 1 percent, or a column outside what the variants assume (an updraft or downdraft whose flux
faces are not contiguous, no updraft flux on a downdraft's start face, kctop < 4 or kdtop < 3).
"""
import argparse
import dataclasses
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
SIDES = ("above", "below", "within", "no flux")      # where a layer outside the plume lies


def type_name(ktype):
    return TYPES.get(ktype, f"ktype{ktype}")


def equal_within(q, ref):
    """q equals ref within 4e-16 relative (of ref, or of 1e-30 where ref is smaller)."""
    return bool(abs(float(q) - ref) <= CONVENTION_RTOL * max(ref, 1e-30))


def plume_water(column):
    """What the plume-water rows need of one captured column: the faces with flux and zero plume water, as
    (plume, export index); at export index 2, (equals qv(3)/(1+qv(3)), equals qv(3) and not qv(3)/(1+qv(3)))
    for qtu, and for qtd where there is downdraft flux (else None); and the faces with flux below 1e-10, by
    plume."""
    c = column
    flux = {"updraft": c.mfu > 0, "downdraft": c.mfd < 0}
    water = {"updraft": c.qtu, "downdraft": c.qtd}
    zero = [(plume, int(k) + 1) for plume in PLUMES for k in np.nonzero(flux[plume] & (water[plume] == 0))[0]]
    convention = None
    if c.nz > CONVENTION_INDEX:
        k = CONVENTION_INDEX - 1                         # export index 2 in a 0-based array; layer 3 is k + 1
        mixing = float(c.qv[k + 1])
        specific = mixing / (1.0 + mixing)
        convention = {}
        for plume in PLUMES:
            is_specific = equal_within(water[plume][k], specific)
            convention[plume] = (is_specific, equal_within(water[plume][k], mixing) and not is_specific)
        if not flux["downdraft"][k]:
            convention["downdraft"] = None
    weak = {"updraft": c.mfu, "downdraft": -c.mfd}
    return dict(zero_water=zero, convention=convention,
                below_least_flux={plume: int(np.sum(flux[plume] & (weak[plume] < LEAST_FLUX))) for plume in PLUMES})


def outside_layers(column):
    """The layers of one captured column with exported detrainment outside the plume, as (plume, layer k from the
    ground, side, layers from the face, detrainment); side and layers from the face as in the module docstring. The
    raw arrays are scanned by ntiedtke_reference.detrainment_outside."""
    c = column
    found = []
    for plume, flux, amounts in zip(PLUMES, (c.mfu > 0, c.mfd < 0),
                                    nr.detrainment_outside(c.mfu, c.mfd, c.detru, c.detrd)):
        faces = np.nonzero(flux)[0] + 2                  # export index k (1-based) is on face k + 1
        for k in (int(i) + 1 for i in np.nonzero(amounts > 0)[0]):     # layer k, between faces k and k + 1
            if not faces.size:
                side, count = "no flux", None
            elif k > faces.max():
                side, count = "above", k - int(faces.max()) + 1
            elif k + 1 < faces.min():
                side, count = "below", int(faces.min()) - k
            else:
                side, count = "within", None
            found.append((plume, k, side, count, float(amounts[k - 1])))
    return dict(outside=found)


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

    outside = [(e, s) for s in summaries for e in s["outside"]]
    out["detrainment_outside"] = {
        "columns_by_type_and_plume": {name: {plume: sum(1 for s in summaries if s["ktype"] == t
                                                        and any(e[0] == plume for e in s["outside"]))
                                             for plume in PLUMES}
                                      for t, name in zip(types, names)},
        "layers_by_plume_and_side": {plume: {side: sum(1 for e, _ in outside if e[0] == plume and e[2] == side)
                                             for side in SIDES}
                                     for plume in PLUMES},
        "layers": [dict(where(s), plume=p, layer=k, side=side, layers_from_face=n, detrainment=amount,
                        relative_to_largest_flux=amount / s["largest_flux"] if s["largest_flux"] > 0 else None)
                   for (p, k, side, n, amount), s in outside],
    }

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
        if not counts["faces"]:
            findings.append(f"no {plume} face at export index {CONVENTION_INDEX} to check the plume-water "
                            f"convention on")
        elif not counts["specific"]:
            findings.append(f"{plume} plume water equals the specific humidity {convention['specific']} on none of "
                            f"its {counts['faces']} faces at export index {CONVENTION_INDEX}")
    down = sum(row["downdraft"] for row in out["detrainment_outside"]["columns_by_type_and_plume"].values())
    if down:
        findings.append(f"{down} columns with downdraft detrainment in a layer that touches no face with downdraft "
                        f"flux (the scheme clears those values itself)")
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
                  f"equal to {cv['mixing_ratio']} and not to {cv['specific']} |", "| --- " * 5 + "|"]
    for plume in PLUMES:
        for name, row in cv[plume].items():
            lines.append(f"| {plume} | {name} | {row['faces']} | {row['specific']} | {row['mixing_ratio']} |")
    lines.append("")
    lines.append("Updraft faces are every column's face at the export index; downdraft faces those with downdraft "
                 "flux.")

    out = c["detrainment_outside"]
    lines += ["", "## Detrainment outside the plume", "",
              "Exported detrainment in a layer that touches no face with that plume's flux, which the adapter drops. "
              "Side: above the plume's highest face with flux, below its lowest, within its faces with flux, or no "
              "flux (the plume has none). Layers from the face: the layer that touches that face counts 1, so a "
              "layer outside the plume counts at least 2. Downdraft detrainment outside the plume is a finding (the "
              "scheme clears it itself); updraft detrainment is a count.", "",
              "Columns, by type and plume:", "",
              "| Type | updraft | downdraft |", "| --- | --- | --- |"]
    for name, row in out["columns_by_type_and_plume"].items():
        lines.append(f"| {name} | {row['updraft']} | {row['downdraft']} |")
    lines += ["", "Layers, by plume and side:", "",
              "| Plume | " + " | ".join(SIDES) + " |", "| --- " * (1 + len(SIDES)) + "|"]
    for plume, row in out["layers_by_plume_and_side"].items():
        lines.append(f"| {plume} | " + " | ".join(str(row[side]) for side in SIDES) + " |")
    lines += ["", "| Rank | Refresh | t [s] | Cell | Type | Plume | Layer | Side | layers from the face | "
              "detrainment [kg m-2 s-1] | over the column's largest flux |", "| --- " * 11 + "|"]
    for e in out["layers"]:
        n = "-" if e["layers_from_face"] is None else e["layers_from_face"]
        r = "-" if e["relative_to_largest_flux"] is None else f"{e['relative_to_largest_flux']:.4g}"
        lines.append(f"| {e['rank']} | {e['refresh']} | {e['time']:g} | {e['iCell']} | {type_name(e['ktype'])} | "
                     f"{e['plume']} | {e['layer']} | {e['side']} | {n} | {e['detrainment']:.4e} | {r} |")
    if not out["layers"]:
        lines.append("| none | | | | | | | | | | |")
    lines += [""] + [f"FINDING: {f}" for f in c["findings"]]
    return "\n".join(lines)


# ---------------------------------------------------------------- measurements (--measure)

SPECIES = ("bottom", "aloft", "gradient")             # the species with a gradient, rows 0-2 of nr.species
GROUPS = ("deep", "shallow", "midlevel", "midlevel_not_weak")
LINE = 0.01                                           # the humidity terms are expected below 1 percent
CHUNK = 4096
FLUX_SETS = ("plume", "none", "environment", "mixing_ratio", "moist")
# each cuctracer switch on its own: (variant, flux set, columns: all or those with a downdraft)
SWITCHES = {
    "entering": (nr.Variant(detrain="entering"), "plume", "all"),
    "above": (nr.Variant(compensate="above"), "plume", "downdraft"),
    "moist": (nr.Variant(), "moist", "all"),
    "masks": (nr.Variant(masks=True), "plume", "all"),
    "lowest": (nr.Variant(lowest=True), "plume", "downdraft"),
    "least_flux": (nr.Variant(least_flux=True), "plume", "all"),
}
STARTS = {"0.5": 0.5, "0.1": 0.1}
CONVERSIONS = ("none", "environment", "mixing_ratio")


def groups_of(c, weak):
    names = [TYPES.get(c.ktype)]
    if c.ktype == 3 and not weak:
        names.append("midlevel_not_weak")
    return names


def column_record(c):
    """What the measurements need of one captured column, or None when the adapter or continuity rejects it."""
    a = nr.analyze(c)
    if not a.accepted:
        return None
    fluxes = {"plume": nr.dry_fluxes(a), "moist": nr.column_fluxes(c, coordinates="moist")}
    for name in CONVERSIONS:
        fluxes[name] = nr.column_fluxes(c, fractions=name)
    ix = nr.scheme_indices(c.mfu, c.mfd, c.p, c.ktype)
    down = 0.0 - c.mfd
    fmax = float(max(c.mfu.max(), down.max()))
    up_faces, down_faces = np.nonzero(c.mfu > 0)[0], np.nonzero(c.mfd < 0)[0]
    M, N = fluxes["plume"].M[0], fluxes["plume"].N[0]
    rec = dict(where=dict(rank=c.rank, refresh=c.ordinal, iCell=c.iCell, ktype=c.ktype, largest_flux=fmax),
               nsub=a.nsub, nclosed=a.plumes.nclosed,
               groups=groups_of(c, c.mfu.max() < WEAK_FLUX), fluxes=fluxes, ix=ix,
               dt_x=nr.cross_check_step(a.courant, c.dt)[0], lddraf=bool(down_faces.size),
               zmfs=min(1.0, nr.CUCTRACER_LIMIT / max(nr.moist_courant(c.mfu, c.p, c.dt, ix.kctop[0]), 1e-300)),
               updraft_gap=bool(up_faces.size and up_faces.size != up_faces.max() + 1),
               downdraft_gap=bool(down_faces.size and down_faces.size != down_faces.max() - down_faces.min() + 1),
               base_above_ground=bool(down_faces.size and down_faces.min() > 0),
               supported=bool(ix.kctop[0] >= 4 and (not down_faces.size or ix.kdtop[0] >= 3)))
    if down_faces.size:
        s = down_faces.max() + 1                       # start face (0-based): the top layer s leaves through it
        rec.update(start_updraft=float(M[s]), start_downdraft=float(N[s]), largest_dry=float(max(M.max(), N.max())))
    # moist to dry on faces: export index k is face k + 1; the updraft leaves layer k, the downdraft layer k + 1
    faces = []
    for plume, idx, flux, dry in (("updraft", up_faces, c.mfu, M), ("downdraft", down_faces, down, N)):
        for k in idx:
            leave = c.qv[k] if plume == "updraft" else c.qv[k + 1]
            s_ = abs(dry[k + 1] / flux[k] * (1.0 + leave) - 1.0)
            faces.append((plume, flux[k] < LEAST_FLUX, s_, s_ * flux[k] / fmax))
    rec["faces"] = faces
    rec["reconcile"] = {}
    for plume, X in (("updraft", a.plumes.reconcile_up), ("downdraft", a.plumes.reconcile_down)):
        x = np.array([float(v) for v in X])
        rec["reconcile"][plume] = {"detrainment": float(np.max(np.maximum(x, 0.0))) / fmax,
                                   "entrainment": float(np.max(np.maximum(-x, 0.0))) / fmax}
    return rec


def l1_terms(R, base, m):
    """(numerator, denominator) of the m_d-weighted relative L1 difference, (nc, species)."""
    return (np.sum(m[:, None, :] * np.abs(R - base), axis=2)[:, :len(SPECIES)],
            np.sum(m[:, None, :] * np.abs(base), axis=2)[:, :len(SPECIES)])


def evaluate(chunk, q0, out):
    """The variants on a chunk of column records; appends per-column L1 terms to out."""
    fl = {name: nr.Fluxes.stack([r["fluxes"][name] for r in chunk]) for name in FLUX_SETS}
    ix = nr.Indices.stack([r["ix"] for r in chunk])
    dt_x = np.array([r["dt_x"] for r in chunk])
    m = fl["plume"].m
    base = nr.one_step(fl["plume"], q0, nr.PRODUCTION)
    runs = {name: nr.one_step(fl[flux], q0, v, dt=dt_x, ix=ix) for name, (v, flux, _) in SWITCHES.items()}
    runs.update({f"start_{a}": nr.one_step(fl["plume"], q0, nr.Variant(start=x)) for a, x in STARTS.items()})
    runs["cuctracer"] = nr.one_step(fl["moist"], q0, nr.CUCTRACER, dt=dt_x, ix=ix)
    no_lowest = nr.one_step(fl["moist"], q0, dataclasses.replace(nr.CUCTRACER, lowest=False), dt=dt_x, ix=ix)
    num, den = l1_terms(runs["cuctracer"], no_lowest, m)
    out.setdefault("lowest_within_cuctracer", []).extend(zip(num, den))
    runs.update({f"conversion_{name}": nr.one_step(fl[name], q0, nr.PRODUCTION) for name in CONVERSIONS})
    uniform = q0[3, 0]
    for name, R in runs.items():
        num, den = l1_terms(R, base, m)
        out.setdefault(name, []).extend(zip(num, den))
        check = out.setdefault("uniform_and_zero", {}).setdefault(name, [0.0, 0.0])
        check[0] = max(check[0], float(np.max(np.abs(R[:, 3, :]) * dt_x[:, None])) / uniform)
        check[1] = max(check[1], float(np.max(np.abs(R[:, 4, :]))))
    transported = (ix.ktype != 0) & (ix.ktype != 3) & (ix.kcbot - ix.kctop >= 1)
    out.setdefault("transported", []).extend(transported.tolist())


def dist(values, where):
    """Median, 99th percentile and largest value of values, with the column of the largest."""
    v = np.asarray(values, dtype=np.float64)
    if not v.size:
        return {"n": 0}
    i = int(np.argmax(v))
    return {"n": int(v.size), "median": float(np.median(v)), "p99": float(np.percentile(v, 99)),
            "max": float(v[i]), "where_max": where[i]}


def smallest(values, where):
    """Smallest value, 1st percentile and median of values, with the column of the smallest."""
    v = np.asarray(values, dtype=np.float64)
    if not v.size:
        return {"n": 0}
    i = int(np.argmin(v))
    return {"n": int(v.size), "min": float(v[i]), "p01": float(np.percentile(v, 1)), "median": float(np.median(v)),
            "where_min": where[i]}


def l1_distributions(records, terms, columns):
    """{group: {species: dist}} of the relative L1 differences over the chosen columns, and the cases left out
    (zero production tendency) with how many of them the variant changes."""
    out, skipped = {}, {}
    for group in GROUPS:
        rows = [(r, t) for r, t in zip(records, terms) if group in r["groups"] and columns(r)]
        out[group], skipped[group] = {}, {}
        for j, name in enumerate(SPECIES):
            kept = [(r["where"], num[j] / den[j]) for r, (num, den) in rows if den[j] > 0]
            out[group][name] = dist([v for _, v in kept], [w for w, _ in kept])
            zero = [num[j] for _, (num, den) in rows if not den[j] > 0]
            skipped[group][name] = {"zero_production": len(zero), "changed": int(sum(v > 0 for v in zero))}
    return out, skipped


def measure(capture_dir, dt):
    records, terms = [], {}
    chunk, q0 = [], None
    for column in nr.iter_capture(capture_dir, dt):
        rec = column_record(column)
        if rec is None:
            raise SystemExit(f"{column.label}: rejected by the adapter or continuity (see the census)")
        q0 = nr.species(column.nz) if q0 is None else q0
        records.append(rec)
        chunk.append(rec)
        if len(chunk) == CHUNK:
            evaluate(chunk, q0, terms)
            for r in chunk:
                del r["fluxes"]
            chunk = []
    if chunk:
        evaluate(chunk, q0, terms)
        for r in chunk:
            del r["fluxes"]
    for r, t in zip(records, terms["transported"]):
        r["transported"] = t

    out = {"capture_dir": str(Path(capture_dir).resolve()), "dt": dt, "columns": len(records),
           "groups": {g: sum(g in r["groups"] for r in records) for g in GROUPS},
           "definitions": {
               "l1": "sum m_d |R_variant - R_production| / sum m_d |R_production| of the one-step tendencies, per "
                     "column and species",
               "midlevel_not_weak": f"mid-level columns whose largest updraft flux is at least {WEAK_FLUX:g}",
               "dt_x": "the cross-check step: dt/n, n the least whole number with a Courant number of 0.5 or less",
               "face": "|fu*(1+qv) - 1| on faces with plume flux; weighted: times the face's moist flux over the "
                       "column's largest moist flux",
               "reconcile": "the column's largest dry detrainment max(0, X) or entrainment max(0, -X) that the "
                            "reconciliation adds, over its largest moist flux"}}
    out["structure"] = {
        "kctop_min": int(min(r["ix"].kctop[0] for r in records)),
        "kdtop_min": int(min((r["ix"].kdtop[0] for r in records if r["lddraf"]), default=0)),
        "unsupported": sum(not r["supported"] for r in records),
        "updraft_gap": sum(r["updraft_gap"] for r in records),
        "downdraft_gap": sum(r["downdraft_gap"] for r in records),
        "no_updraft_at_start": sum(r["lddraf"] and not r["start_updraft"] > 0 for r in records),
        "downdraft": {g: sum(g in r["groups"] and r["lddraf"] for r in records) for g in GROUPS},
        "downdraft_base_above_ground": {g: sum(g in r["groups"] and r["base_above_ground"] for r in records)
                                        for g in GROUPS}}
    out["cross_check_n"] = {g: {str(n): c for n, c in sorted(Counter(round(dt / r["dt_x"]) for r in records
                                                                     if g in r["groups"]).items())} for g in GROUPS}
    everyone, with_downdraft = (lambda r: True), (lambda r: r["lddraf"])

    out["switches"] = {}
    for name, (v, flux, cols) in SWITCHES.items():
        l1, skipped = l1_distributions(records, terms[name], with_downdraft if cols == "downdraft" else everyone)
        out["switches"][name] = {"variant": {k: getattr(v, k) for k in v.__dataclass_fields__}, "flux_set": flux,
                                 "columns": cols, "l1": l1, "zero_production": skipped}
    out["gate_skipped"] = {g: sum(g in r["groups"] and not r["transported"] for r in records) for g in GROUPS}

    out["start"] = {}
    for a, x in STARTS.items():
        l1, skipped = l1_distributions(records, terms[f"start_{a}"], with_downdraft)
        rows = [r for r in records if r["lddraf"]]
        out["start"][a] = {"l1": l1, "zero_production": skipped, "transfer_over_updraft": {}, "transfer_over_largest": {}}
        for g in GROUPS:
            sel = [r for r in rows if g in r["groups"]]
            out["start"][a]["transfer_over_updraft"][g] = dist([x * r["start_downdraft"] / r["start_updraft"]
                                                                for r in sel], [r["where"] for r in sel])
            out["start"][a]["transfer_over_largest"][g] = dist([x * r["start_downdraft"] / r["largest_dry"]
                                                                for r in sel], [r["where"] for r in sel])

    l1, skipped = l1_distributions(records, terms["cuctracer"], lambda r: r["transported"])
    out["cuctracer"] = {"l1": {g: l1[g] for g in ("deep", "shallow")},
                        "zero_production": {g: skipped[g] for g in ("deep", "shallow")}}
    largest = max(l1[g][s]["max"] for g in ("deep", "shallow") for s in SPECIES if l1[g][s]["n"])
    out["cuctracer"]["largest"] = largest
    l1, skipped = l1_distributions(records, terms["lowest_within_cuctracer"], lambda r: r["transported"])
    out["cuctracer"]["lowest_within"] = {
        "definition": "sum m_d |R_cuctracer - R_without_the_correction| / sum m_d |R_without_the_correction|, at dt_x",
        "l1": {g: l1[g] for g in ("deep", "shallow")},
        "zero_without": {g: skipped[g] for g in ("deep", "shallow")},
        "columns_changed": {g: {s: int(sum(num[j] > 0 for r, (num, _) in zip(records, terms["lowest_within_cuctracer"])
                                           if g in r["groups"] and r["transported"])) for j, s in enumerate(SPECIES)}
                            for g in ("deep", "shallow")}}
    out["cuctracer"]["bound"] = 1.5 * largest
    out["cuctracer_scaling_at_dt"] = {}
    for g in ("deep", "shallow"):
        sel = [r for r in records if g in r["groups"] and r["transported"]]
        out["cuctracer_scaling_at_dt"][g] = {"columns": len(sel), "scaled": sum(r["zmfs"] < 1 for r in sel),
                                             "zmfs": smallest([r["zmfs"] for r in sel], [r["where"] for r in sel])}
    out["uniform_and_zero"] = {name: {"uniform_largest_change_over_q": v[0], "zero_largest_tendency": v[1]}
                               for name, v in terms["uniform_and_zero"].items()}

    hum = {"line": LINE, "face": {}, "reconcile": {}, "conversion": {}}
    for g in GROUPS:
        hum["face"][g] = {}
        for plume in PLUMES:
            hum["face"][g][plume] = {}
            for low, label in ((False, "at_least_1e-10"), (True, "below_1e-10")):
                rows = [(r["where"], s, w) for r in records if g in r["groups"]
                        for p_, lo, s, w in r["faces"] if p_ == plume and lo == low]
                hum["face"][g][plume][label] = {"unweighted": dist([s for _, s, _ in rows], [w for w, _, _ in rows]),
                                                "weighted": dist([w_ for _, _, w_ in rows], [w for w, _, _ in rows])}
    for g in GROUPS:
        hum["reconcile"][g] = {plume: {kind: dist([r["reconcile"][plume][kind] for r in records if g in r["groups"]],
                                                  [r["where"] for r in records if g in r["groups"]])
                                       for kind in ("detrainment", "entrainment")} for plume in PLUMES}
    for name in CONVERSIONS:
        l1, skipped = l1_distributions(records, terms[f"conversion_{name}"], everyone)
        hum["conversion"][name] = {"l1": l1, "zero_production": skipped}
    terms_list = []
    for g, by_plume in hum["face"].items():
        for plume, by_low in by_plume.items():
            for kind in ("unweighted", "weighted"):
                for key, threshold in (("at_least_1e-10", ">= 1e-10"), ("below_1e-10", "< 1e-10")):
                    d = by_low[key][kind]
                    if d["n"]:
                        terms_list.append((f"face {kind}, flux {threshold}", g, plume, d["max"]))
    for g, by_plume in hum["reconcile"].items():
        for plume, by_kind in by_plume.items():
            for kind, d in by_kind.items():
                terms_list.append((f"reconciled {kind}", g, plume, d["max"]))
    for name, block in hum["conversion"].items():
        for g, by_species in block["l1"].items():
            for s, d in by_species.items():
                if d["n"]:
                    terms_list.append((f"tendency against {name}", g, s, d["max"]))
    hum["terms"] = [{"term": t, "group": g, "of": o, "largest": v, "above_line": v > LINE} for t, g, o, v in terms_list]
    out["humidity"] = hum

    findings = [f"humidity term above 1 percent: {t['term']}, {t['group']}, {t['of']}: {t['largest']:.4g}"
                for t in hum["terms"] if t["above_line"]]
    st = out["structure"]
    for key, text in (("unsupported", "columns with kctop < 4 or kdtop < 3"),
                      ("updraft_gap", "updrafts whose flux faces are not contiguous"),
                      ("downdraft_gap", "downdrafts whose flux faces are not contiguous"),
                      ("no_updraft_at_start", "downdrafts with no updraft flux on their start face")):
        if st[key]:
            findings.append(f"{st[key]} {text}")
    out["findings"] = findings
    return out


def triple(d):
    return f"{g(d['median'])} / {g(d['p99'])} / {g(d['max'])}" if d["n"] else "-"


def measurement_tables(c):
    lines = ["## Columns", "", "| Group | columns | with a downdraft | downdraft ending above the ground | "
             "skipped by cuctracer's gate | cross-check step dt/n: columns |", "| --- " * 6 + "|"]
    st = c["structure"]
    for grp in GROUPS:
        lines.append(f"| {grp} | {c['groups'][grp]} | {st['downdraft'][grp]} | {st['downdraft_base_above_ground'][grp]} "
                     f"| {c['gate_skipped'][grp]} | " + ", ".join(f"{n}: {k}" for n, k in c["cross_check_n"][grp].items())
                     + " |")
    lines += ["", f"Smallest kctop {st['kctop_min']}, smallest kdtop {st['kdtop_min']}; columns outside what the "
              f"variants assume: {st['unsupported']}; updrafts or downdrafts with flux faces that are not contiguous: "
              f"{st['updraft_gap']}, {st['downdraft_gap']}; downdrafts without updraft flux on their start face: "
              f"{st['no_updraft_at_start']}."]

    def l1_table(title, l1, note=""):
        out = ["", f"## {title}", ""] + ([note, ""] if note else [])
        out += ["| Group | n | " + " | ".join(f"{s}: median / p99 / max" for s in SPECIES) + " |", "| --- " * 5 + "|"]
        for grp, by_species in l1.items():
            n = max(d["n"] for d in by_species.values())
            out.append(f"| {grp} | {n} | " + " | ".join(triple(by_species[s]) for s in SPECIES) + " |")
        return out

    names = {"entering": "detrain the entering concentration", "above": "compensate a downdraft with the layer "
             "above (columns with a downdraft)", "moist": "the scheme's moist coordinates", "masks": "cuctracer's "
             "masks (kctop-1, kdtop-1, the top layer)", "lowest": "the lowest-layer correction at dt_x (columns with "
             "a downdraft)", "least_flux": "divide by at least the least flux 1e-10"}
    for name, block in c["switches"].items():
        lines += l1_table(f"cuctracer switch on its own: {names[name]} (relative L1 against production)", block["l1"])
    for a, block in c["start"].items():
        lines += l1_table(f"Downdraft started {a} updraft + {1 - float(a):g} environment (columns with a downdraft; "
                          f"relative L1 against production)", block["l1"])
        lines += ["", "| Group | transfer over the updraft flux on the start face: median / p99 / max | "
                  "over the column's largest dry flux |", "| --- | --- | --- |"]
        for grp in GROUPS:
            lines.append(f"| {grp} | {triple(block['transfer_over_updraft'][grp])} | "
                         f"{triple(block['transfer_over_largest'][grp])} |")
    cu = c["cuctracer"]
    lines += l1_table("cuctracer as a whole against production (the columns it transports)", cu["l1"],
                      f"Largest {cu['largest']:.6g}; the Fortran cross-check's frozen bound is 1.5 times it, "
                      f"{cu['bound']:.6g}.")
    low = cu["lowest_within"]
    lines += l1_table("cuctracer's lowest-layer correction within cuctracer at dt_x (relative L1 against cuctracer "
                      "without it)", low["l1"], "Columns it changes: " + "; ".join(
                          f"{grp} " + ", ".join(f"{s} {n}" for s, n in row.items())
                          for grp, row in low["columns_changed"].items()) + ".")
    lines += ["", f"## cuctracer's flux scaling at the model step dt = {c['dt']:g} s", "",
              "| Group | columns | scaled (zmfs < 1) | zmfs: smallest / 1st percentile / median |", "| --- " * 4 + "|"]
    for grp, row in c["cuctracer_scaling_at_dt"].items():
        z = row["zmfs"]
        lines.append(f"| {grp} | {row['columns']} | {row['scaled']} | "
                     + (f"{g(z['min'])} / {g(z['p01'])} / {g(z['median'])} |" if z["n"] else "- |"))

    hum = c["humidity"]
    lines += ["", "## Moist to dry: |fu*(1+qv) - 1| on faces with plume flux", "",
              "| Type | Plume | moist flux | faces | unweighted: median / p99 / max | weighted: median / p99 / max |",
              "| --- " * 6 + "|"]
    for grp, by_plume in hum["face"].items():
        for plume, by_low in by_plume.items():
            for label, row in by_low.items():
                lines.append(f"| {grp} | {plume} | {label.replace('_', ' ')} | {row['unweighted']['n']} | "
                             f"{triple(row['unweighted'])} | {triple(row['weighted'])} |")
    lines += ["", "## Moist to dry: reconciled detrainment and entrainment over the column's largest moist flux", "",
              "| Group | Plume | detrainment: median / p99 / max | entrainment: median / p99 / max |",
              "| --- " * 4 + "|"]
    for grp, by_plume in hum["reconcile"].items():
        for plume, row in by_plume.items():
            lines.append(f"| {grp} | {plume} | {triple(row['detrainment'])} | {triple(row['entrainment'])} |")
    for name, block in hum["conversion"].items():
        lines += l1_table(f"Moist to dry: tendency against {name.replace('_', ' ')} (relative L1 against production)",
                          block["l1"])
    lines += ["", "## Humidity terms against the 1 percent line (largest value)", "",
              "| Term | Group | Of | largest | above 1 % |", "| --- " * 5 + "|"]
    for t in hum["terms"]:
        lines.append(f"| {t['term']} | {t['group']} | {t['of']} | {t['largest']:.4g} | "
                     f"{'yes' if t['above_line'] else 'no'} |")
    lines += ["", "## Uniform and zero species", "", "| Variant | uniform: largest abs(R)*dt_x/q | zero: largest "
              "abs(R) |", "| --- | --- | --- |"]
    for name, row in c["uniform_and_zero"].items():
        lines.append(f"| {name} | {row['uniform_largest_change_over_q']:.3g} | {row['zero_largest_tendency']:.3g} |")
    lines += [""] + [f"FINDING: {f}" for f in c["findings"]]
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("capture_dir")
    parser.add_argument("--json", required=True, type=Path)
    parser.add_argument("--dt", type=float, default=720.0, help="model time step [s] (default 720)")
    parser.add_argument("--measure", action="store_true",
                        help="write the measurements against cuctracer and of moist to dry instead of the census")
    args = parser.parse_args(argv)
    if args.measure:
        c = measure(args.capture_dir, args.dt)
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(c, indent=1, default=int) + "\n")
        print(measurement_tables(c))
        print(f"\nmeasurements of {c['columns']} columns written to {args.json}")
        return 1 if c["findings"] else 0
    summaries = [dict(nr.summary(column), **plume_water(column), **outside_layers(column))
                 for column in nr.iter_capture(args.capture_dir, args.dt)]
    c = census(summaries, args.capture_dir, args.dt)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(c, indent=1) + "\n")
    print(tables(c))
    print(f"\ncensus of {c['columns']} columns written to {args.json}")
    return 1 if c["findings"] else 0


if __name__ == "__main__":
    sys.exit(main())
