#!/usr/bin/env python3
"""Reference fixtures for new Tiedtke's plumes as a dry gas operator, from columns a model run captured.

Every captured column (ntiedtke_reference.py reads the capture) goes through the independent Python adapter
and the entrainment by continuity. From the accepted columns whose Courant number is not within 1e-6 of an
integer, the fixtures are chosen by rule (ties broken by rank, refresh and cell; a median is the column at
index (n-1)//2 when sorted by Courant number):

    deep_max_courant      the deep column with the largest Courant number
    deep_median           the deep column at the median Courant number
    deep_max_downdraft    the deep column with the largest downdraft flux at the lowest half level, -mfd(1)
    shallow_median        the shallow column at the median Courant number
    midlevel_max_base     the mid-level column with the largest cloud-base flux (ntiedtke_reference.cloud_base)
    largest_closure       the column with the largest closure of the scheme's rule, if any
    shallow_max_courant   the shallow column with the largest Courant number (it must take at least five
                          substeps: the largest Courant numbers of the 120-km case are in shallow columns)
    detrainment_outside   only with --all-calls CAPTURE_ALL, a capture of all convection calls: the column of
                          that capture with the largest detrainment outside the plume over its largest flux. That
                          is exported detrainment in a layer that touches no face with that plume's flux, which
                          the adapter drops. A vectorized scan of the raw arrays finds the candidates
                          (ntiedtke_reference.detrainment_outside, columns with flux), so only those go through
                          the decimal adapter

For each, the reference is the five species of the plume fixtures after one step dt under the column's dry
plumes, in the 50-digit decimal layer-budget form (ntiedtke_reference.kernel), rounded once to double.

Each fixture also carries the cross-check against Laura Fowler's cuctracer (unit/test_cu_ctracer_reference.F90):
a step dt_x = dt/n, n the least whole number that brings our Courant number to 0.5 or less, so that our kernel
takes one substep; the script checks that cuctracer's moist Courant number (ntiedtke_reference.moist_courant) is
at most 0.8 there, so that it does not scale the fluxes. At dt_x: new Tiedtke's indices derived from the fluxes
(ntiedtke_reference.scheme_indices), the production tendency in the 50-digit decimal layer-budget form
(ntiedtke_reference.tendency), and the tendency of the one-step variant that reproduces cuctracer
(ntiedtke_reference.CUCTRACER, with the gases as they are).

Usage: make_ntiedtke_fixtures.py CAPTURE_DIR [OUTDIR] [--all-calls CAPTURE_ALL] [--dt 720]
(OUTDIR default: this directory)
Each fixture is written to ntiedtke_<name>.txt:
    # comment (the rule, the captured column, ktype, courant, nsub and "nclosed N", the closures the adapter
      made, which unit/test_cu_ntiedtke_column.F90 reads)
    nz nt nsub ktype
    dt
    m_d(1:nz)       the dry layer mass of the physics state at the convection call, rho_p/(1+qv_p)*dz_p
    p(1:nz+1)       the interface pressure the scheme received, from the ground
    mfu, mfd, detru, detrd, qtu, qtd, qv   (one line of nz values each, as captured)
    q0 rows (nt lines of nz values)
    reference rows (nt lines)
    # comment (the cuctracer cross-check: dt_x and both Courant numbers there)
    dt_x
    kcbot kctop kdtop lddraf   (counted from the top; lddraf 1 or 0)
    production tendency rows at dt_x [s-1] (nt lines)
    cuctracer variant tendency rows at dt_x [s-1] (nt lines)
Running it twice on the same capture gives byte-identical files, and fixture() gives each file again from the
inputs it holds (parse_fixture), with no capture.
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ntiedtke_reference as nr  # noqa: E402

TYPES = {1: "deep", 2: "shallow", 3: "mid-level"}


def key(s):
    return (s["rank"], s["ordinal"], s["iCell"])


def largest(rows, value):
    return max(rows, key=lambda s: (value(s),) + key(s)) if rows else None


def median(rows):
    if not rows:
        return None
    rows = sorted(rows, key=lambda s: (s["courant"],) + key(s))
    return rows[(len(rows) - 1) // 2]


def largest_closure(s):
    return max([r for _, r in s["closed_up"] + s["closed_down"]], default=0.0)


def choose(summaries):
    """[(name, rule, summary)] of the fixture rules that find a column."""
    eligible = [s for s in summaries if s["continuity_ok"] and not s["near_integer"]]
    deep = [s for s in eligible if s["ktype"] == 1]
    shallow = [s for s in eligible if s["ktype"] == 2]
    midlevel = [s for s in eligible if s["ktype"] == 3]
    closed = [s for s in eligible if s["closed_up"] or s["closed_down"]]
    rules = [
        ("deep_max_courant", "the deep column with the largest Courant number",
         largest(deep, lambda s: s["courant"])),
        ("deep_median", "the deep column at the median Courant number", median(deep)),
        ("deep_max_downdraft", "the deep column with the largest downdraft flux at the lowest half level",
         largest(deep, lambda s: s["mfd_lowest"])),
        ("shallow_median", "the shallow column at the median Courant number", median(shallow)),
        ("midlevel_max_base", "the mid-level column with the largest cloud-base flux",
         largest(midlevel, lambda s: s["cloud_base_flux"])),
        ("largest_closure", "the column with the largest closure", largest(closed, largest_closure)),
        ("shallow_max_courant", "the shallow column with the largest Courant number",
         largest(shallow, lambda s: s["courant"])),
    ]
    return [(name, rule, s) for name, rule, s in rules if s is not None]


def outside_candidates(capture_dir):
    """{(rank, refresh, cell): detrainment outside the plume over the column's largest flux, the largest over its
    layers and both plumes} of the columns with flux in capture_dir that have detrainment outside the plume, by a
    vectorized scan of the raw arrays."""
    found = {}
    index = {name: i for i, name in enumerate(nr.FIELDS)}
    for rank, path in nr.capture_files(capture_dir).items():
        for ordinal, _, _, records in nr.blocks(path):
            if not len(records):
                continue
            mfu, mfd, detru, detrd = (records["v"][:, index[name], :].astype(np.float64)
                                      for name in ("mfu", "mfd", "detru", "detrd"))
            up, down = nr.detrainment_outside(mfu, mfd, detru, detrd)
            flux = np.maximum(np.maximum(mfu.max(axis=1), (-mfd).max(axis=1)), 0.0)
            outside = np.maximum(up.max(axis=1), down.max(axis=1))
            for i in np.nonzero((outside > 0) & (flux > 0))[0]:
                found[(rank, ordinal, int(records["iCell"][i]))] = float(outside[i] / flux[i])
    return found


def choose_outside(capture_dir, dt):
    """(rule, summary, column) of the detrainment_outside fixture in capture_dir, or None: of the candidates of
    outside_candidates, the accepted column whose Courant number is not within 1e-6 of an integer with the largest
    detrainment outside the plume over its largest flux."""
    ratios = outside_candidates(capture_dir)
    columns = {(c.rank, c.ordinal, c.iCell): c for c in nr.iter_capture(capture_dir, dt)
               if (c.rank, c.ordinal, c.iCell) in ratios}
    eligible = [s for s in (nr.summary(c) for c in columns.values()) if s["continuity_ok"] and not s["near_integer"]]
    s = largest(eligible, lambda s: ratios[key(s)])
    if s is None:
        return None
    rule = (f"the column with the largest detrainment outside the plume over its largest flux, "
            f"{ratios[key(s)]:.4g}, in a capture of all calls")
    return rule, s, columns[key(s)]


def rows(a):
    return [" ".join(f"{v:.17e}" for v in r) for r in np.atleast_2d(a)]


def fixture(name, rule, column, expect=None):
    """(text, nsub, courant) of the fixture of a captured column. expect, the column's summary when given, must
    give the same nsub and Courant number."""
    analysis = nr.analyze(column)
    q0 = nr.species(column.nz)
    nsub, ref, courant = nr.reference(analysis, q0)
    if expect is not None and (nsub != expect["nsub"] or float(courant) != expect["courant"]):
        raise ValueError(f"{name}: nsub {nsub} and courant {float(courant)!r} differ from the census's "
                         f"{expect['nsub']} and {expect['courant']!r}")
    closures = "; ".join(f"{plume} layer {k} raised {float(r):.3e}" for plume, found in
                         (("updraft", analysis.plumes.closed_up), ("downdraft", analysis.plumes.closed_down))
                         for k, r in found) or "none"
    comment = (f"# new Tiedtke fixture '{name}': {rule} (capture rank {column.rank} refresh {column.ordinal} "
               f"t = {column.time:g} s local cell {column.iCell}); ktype {column.ktype} "
               f"({TYPES.get(column.ktype, '?')}), courant {float(courant):.6f}, nsub {nsub}, "
               f"nclosed {analysis.plumes.nclosed} (closures: {closures}); m_d = rho_p/(1+qv_p)*dz_p, the dry "
               f"layer mass of the physics state at the convection call; reference: Python adapter and 50-digit "
               f"decimal layer-budget kernel")
    lines = [comment, f"{column.nz} {q0.shape[0]} {nsub} {column.ktype}", f"{column.dt:.17e}"]
    lines += rows(column.m_d) + rows(column.p)
    lines += [r for a in (column.mfu, column.mfd, column.detru, column.detrd, column.qtu, column.qtd, column.qv)
              for r in rows(a)]
    lines += rows(q0) + rows(ref)
    lines += cross_check(name, column, analysis, q0, courant)
    return "\n".join(lines) + "\n", nsub, courant


def cross_check(name, column, analysis, q0, courant):
    """The fixture lines of the cuctracer cross-check (module docstring)."""
    c, p, op = column, analysis.plumes, analysis.operator
    dt_x, n = nr.cross_check_step(courant, c.dt)
    courant_x = float(nr.courant_number(dt_x, c.m_d, [(p.Mu, op.Eu)], [(p.Nd, op.Ed)]))
    ix = nr.scheme_indices(c.mfu, c.mfd, c.p, c.ktype)
    moist = nr.moist_courant(c.mfu, c.p, dt_x, ix.kctop[0])
    if not (courant_x <= nr.CROSS_CHECK_COURANT and moist <= nr.CUCTRACER_LIMIT):
        raise ValueError(f"{name}: at dt_x = {dt_x:g} s the Courant number is {courant_x:.6f} (at most 0.5) and "
                         f"cuctracer's {moist:.6f} (at most 0.8)")
    production = nr.tendency(c.m_d, [(p.Mu, op.Eu)], [(p.Nd, op.Ed)], q0)
    variant = nr.one_step(nr.column_fluxes(c, coordinates="moist"), q0, nr.CUCTRACER, dt=np.array([dt_x]), ix=ix)[0]
    comment = (f"# cuctracer cross-check at dt_x = dt/{n} = {dt_x:g} s: courant {courant_x:.6f} (at most 0.5, one "
               f"substep), cuctracer's moist courant {moist:.6f} (at most 0.8, no flux scaling); then kcbot kctop "
               f"kdtop lddraf derived from the fluxes, the production tendency at dt_x (50-digit decimal "
               f"layer-budget form) and the tendency of the variant reproducing cuctracer [s-1]")
    return ([comment, f"{dt_x:.17e}", f"{ix.kcbot[0]} {ix.kctop[0]} {ix.kdtop[0]} {int(ix.lddraf[0])}"]
            + rows(production) + rows(variant))


COMMENT = re.compile(r"# new Tiedtke fixture '(?P<name>[^']+)': (?P<rule>.+) \(capture rank (?P<rank>\d+) refresh "
                     r"(?P<ordinal>\d+) t = (?P<time>\S+) s local cell (?P<iCell>\d+)\); ktype (?P<ktype>\d+) ")


def parse_fixture(text):
    """(name, rule, column) of a fixture's text: the inputs it was made from, which fixture() turns into the same
    text."""
    lines = text.splitlines()
    found = COMMENT.match(lines[0]) if lines else None
    if found is None:
        raise ValueError("the first line is not a new Tiedtke fixture's comment")
    nz, nt, _, ktype = (int(v) for v in lines[1].split())
    if len(lines) < 3 + 9 + 2 * nt:
        raise ValueError(f"{found['name']}: {len(lines)} lines, too few for its inputs")
    arrays = [np.array([float(v) for v in line.split()]) for line in lines[3:12]]
    if [a.size for a in arrays] != [nz, nz + 1] + [nz] * 7:
        raise ValueError(f"{found['name']}: an input line does not have nz = {nz} values (nz+1 for p)")
    m_d, p, mfu, mfd, detru, detrd, qtu, qtd, qv = arrays
    if int(found["ktype"]) != ktype:
        raise ValueError(f"{found['name']}: ktype {found['ktype']} in the comment and {ktype} on line 2")
    column = nr.Column(rank=int(found["rank"]), ordinal=int(found["ordinal"]), time=float(found["time"]),
                       iCell=int(found["iCell"]), ktype=ktype, dt=float(lines[2]), mfu=mfu, mfd=mfd, detru=detru,
                       detrd=detrd, qtu=qtu, qtd=qtd, qv=qv, m_d=m_d, p=p)
    return found["name"], found["rule"], column


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("capture_dir")
    parser.add_argument("outdir", nargs="?", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--all-calls", type=Path, metavar="CAPTURE_ALL",
                        help="a capture of all convection calls, for the detrainment_outside fixture")
    parser.add_argument("--dt", type=float, default=720.0, help="model time step [s] (default 720)")
    args = parser.parse_args(argv)

    summaries = [nr.summary(c) for c in nr.iter_capture(args.capture_dir, args.dt)]
    chosen = choose(summaries)
    wanted = {key(s) for _, _, s in chosen}
    columns = {(c.rank, c.ordinal, c.iCell): c for c in nr.iter_capture(args.capture_dir, args.dt)
               if (c.rank, c.ordinal, c.iCell) in wanted}
    if not any(name == "largest_closure" for name, _, _ in chosen):
        print("no accepted column has a closure: no largest_closure fixture")
    args.outdir.mkdir(parents=True, exist_ok=True)
    for name, rule, s in chosen:
        text, nsub, courant = fixture(name, rule, columns[key(s)], expect=s)
        if name == "shallow_max_courant" and nsub < 5:
            raise ValueError(f"the shallow column with the largest Courant number takes {nsub} < 5 substeps")
        (args.outdir / f"ntiedtke_{name}.txt").write_text(text)
        print(f"wrote ntiedtke_{name}.txt: rank {s['rank']} refresh {s['ordinal']} cell {s['iCell']}, "
              f"ktype {s['ktype']}, courant {float(courant):.6f}, nsub {nsub}")
    if args.all_calls is not None:
        outside = choose_outside(args.all_calls, args.dt)
        if outside is None:
            print("no accepted column has detrainment outside the plume: no detrainment_outside fixture")
            return
        rule, s, column = outside
        text, nsub, courant = fixture("detrainment_outside", rule, column, expect=s)
        (args.outdir / "ntiedtke_detrainment_outside.txt").write_text(text)
        print(f"wrote ntiedtke_detrainment_outside.txt: rank {s['rank']} refresh {s['ordinal']} cell {s['iCell']}, "
              f"ktype {s['ktype']}, courant {float(courant):.6f}, nsub {nsub}")


if __name__ == "__main__":
    main()
