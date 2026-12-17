#!/usr/bin/env python3
"""Compare realized MICM tracer increments with the ones the transport requested.

P2 of docs/plans/pbl-transport.md (shared items 4 and 7; code document §7.3).
The run uses the PBL and convective gas test doubles
(model_doubles/mpas_atmphys_pbl_gas.F, model_doubles/mpas_atmphys_cu_gas.F) on a
horizontally uniform resting state with an inert mechanism, so after each
model step the tracer change in every cell must equal what the doubles asked
for, the convective leg acting on the PBL leg's result, q(t+dt) = CU(PBL(q(t))):

  PBL --mode
  source     PBL(q) = q + dt*S(n,k), S(n,k) = S0*n*(1 + 0.5*sin(k))
  diffusion  PBL(q) = backward-Euler closed-column diffusion of q with
             G = G0 at interior interfaces and m_d = zz*rho_zz(t)*dz, solved
             here as a dense numpy system, independently of the model kernel
  off        PBL(q) = q
  CU --cu-mode
  source     CU(q) = q + dt*S1*n*(1 + 0.5*cos(k))
  plume      CU(q) = one updraft of dry mass flux M0 on faces 2-10, rooted in
             layer 1 and detraining all of it in layer 10, with compensating
             subsidence: explicit substeps of the layer-budget form
             (columns/make_plume_fixtures.py), here in numpy, independently
             of the model's flux form
  off        CU(q) = q

When both legs act, the error of the reversed order, PBL(CU(q)), is reported
too and must exceed the tolerance, so the check discriminates the order.

Per-layer comparisons use the frozen parallel tolerances
(|realized - requested| <= 1e-18 + 1e-10*|requested|) and need a state at
rest. In every run the column tracer mass that MPAS conserves,
M = sum(rho_zz*q/rdzw), must change by exactly the requested amount:
dt*sum(S*rho_zz(t)/rdzw) for source, 0 for diffusion and off, within 1e-12 of
M. With --column-only (a moving state, where density changes during the step)
only this budget is checked. It fixes the dry-mass weight of the tendency to
rho_zz at the start of the step, whatever the advection mode.

With --fresh-against OFF_RUN the first step at rest must give
q(t1) = D(q_off(t1)), where D is PBL diffusion or CU plume transport
and q_off is the matching photolysis run with transport off. Applying
D to the pre-chemistry state would give q_off(t1) + D(q(t0)) - q(t0).
That error must exceed tolerance for the check to discriminate.

With --chemistry-every N the CU cases must log the expected accumulated
solve time on every Nth step, with a history record for every model step.

The JSON report goes to --json OUT, by default RUN_DIR/realized_increment.json.
An existing report is never overwritten: the checker then exits with status 2
before reading the run.

Usage: check_realized_increment.py RUN_DIR --mode {source,diffusion,off} [--cu-mode {source,plume,off}]
                                   --init INIT_FILE [--column-only | --fresh-against OFF_RUN] [--json OUT]
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_budget import PARALLEL_ATOL, PARALLEL_RTOL  # noqa: E402

S0 = 1.0e-13      # must match model_doubles/mpas_atmphys_pbl_gas.F
G0 = 0.5
S1 = 2.0e-13      # must match model_doubles/mpas_atmphys_cu_gas.F
M0 = 0.05
MASS_TOL = 1e-12


def transport_order(log_path):
    """MICM species names in transport order, from the chemistry log."""
    names = re.findall(r"\[MUSICA\] transport: (\S+) -> scalars\(", Path(log_path).read_text())
    if not names:
        raise SystemExit(f"no transport map in {log_path}")
    return ["q" + name for name in names]


def seconds(xtime):
    text = b"".join(xtime).decode().strip()
    hms = text.split("_")[1].split(":")
    return int(text.split("_")[0].split("-")[2]) * 86400 + int(hms[0]) * 3600 + int(hms[1]) * 60 + float(hms[2])


def diffuse(q, m_d, dt):
    """Dense backward-Euler flux-form solve; q, m_d: (nCells, nz)."""
    ncells, nz = q.shape
    out = np.empty_like(q)
    k = np.arange(nz)
    for start in range(0, ncells, 2000):
        m = m_d[start:start + 2000]
        n = m.shape[0]
        A = np.zeros((n, nz, nz))
        g_below = np.where(k > 0, G0, 0.0)
        g_above = np.where(k < nz - 1, G0, 0.0)
        A[:, k, k] = m / dt + g_below + g_above
        A[:, k[1:], k[1:] - 1] = -G0
        A[:, k[:-1], k[:-1] + 1] = -G0
        out[start:start + n] = np.linalg.solve(A, (m / dt * q[start:start + n])[..., None])[..., 0]
    return out


def model_plume(nz):
    """The CU double's updraft: Mu (1, nz+1) on faces and Du (1, nz) in layers."""
    Mu = np.zeros((1, nz + 1))
    Mu[0, 1:10] = M0                  # faces 2-10
    Du = np.zeros((1, nz))
    Du[0, 9] = M0                     # all of it detrains in layer 10
    return Mu, Du


def plume_step(q, m_d, dt, Mu, Du, Nd=None, Dd=None):
    """Plume transport of q (nCells, nz) for dt with dry layer mass m_d (nCells, nz), in the layer-budget form

        m_d(k) dq(k)/dt = sum over plumes [D(k) c(k) - E(k) q(k)]
                          - (Mtot(k) + Ntot(k+1)) q(k) + Mtot(k+1) q(k+1) + Ntot(k) q(k-1),

    with E from continuity and the plume concentrations rebuilt at each of nsub explicit substeps,
    nsub = max(1, ceil(dt*max((sum Eu + Mtot(1:nz) + sum Ed + Ntot(2:nz+1))/m_d))) per cell.
    Mu, Nd: (nplumes, nz+1) on faces; Du, Dd: (nplumes, nz). Returns q after dt and nsub per cell."""
    q, m_d = np.asarray(np.ma.getdata(q), dtype=float), np.asarray(np.ma.getdata(m_d), dtype=float)
    nz = q.shape[1]
    if Nd is None:
        Nd, Dd = np.zeros((0, nz + 1)), np.zeros((0, nz))
    Eu = Mu[:, 1:] - Mu[:, :-1] + Du
    Ed = Nd[:, :-1] - Nd[:, 1:] + Dd
    mtot, ntot = Mu.sum(axis=0), Nd.sum(axis=0)
    outgoing = Eu.sum(axis=0) + mtot[:-1] + Ed.sum(axis=0) + ntot[1:]
    nsub = np.maximum(1, np.ceil(dt * np.max(outgoing / m_d, axis=1))).astype(int)
    out = np.empty_like(q)
    for n in np.unique(nsub):
        sel = nsub == n
        x, m = np.array(q[sel], dtype=float), m_d[sel]
        for _ in range(n):
            rhs = np.zeros_like(x)
            for M, D, E in zip(Mu, Du, Eu):
                c = np.zeros_like(x)
                below = np.zeros(x.shape[0])
                for k in range(nz):
                    if M[k] + E[k] > 0:
                        c[:, k] = (M[k] * below + E[k] * x[:, k]) / (M[k] + E[k])
                    below = c[:, k]
                rhs += D * c - E * x
            for N, D, E in zip(Nd, Dd, Ed):
                c = np.zeros_like(x)
                above = np.zeros(x.shape[0])
                for k in range(nz - 1, -1, -1):
                    if N[k + 1] + E[k] > 0:
                        c[:, k] = (N[k + 1] * above + E[k] * x[:, k]) / (N[k + 1] + E[k])
                    above = c[:, k]
                rhs += D * c - E * x
            rhs -= (mtot[:-1] + ntot[1:]) * x
            rhs[:, :-1] += mtot[1:-1] * x[:, 1:]
            rhs[:, 1:] += ntot[1:-1] * x[:, :-1]
            x = x + (dt / n) * rhs / m
        out[sel] = x
    return out, nsub


def pbl_apply(q, mode, n, k, m_d, dt):
    """The PBL double's operator on q (nCells, nz) for species n at levels k (1-based)."""
    if mode == "source":
        return q + dt * S0 * n * (1.0 + 0.5 * np.sin(k))
    if mode == "diffusion":
        return diffuse(q, m_d, dt)
    return q


def cu_apply(q, mode, n, k, m_d, dt):
    """The CU double's operator on q (nCells, nz) for species n at levels k (1-based)."""
    if mode == "source":
        return q + dt * S1 * n * (1.0 + 0.5 * np.cos(k))
    if mode == "plume":
        return plume_step(q, m_d, dt, *model_plume(q.shape[1]))[0]
    return q


def requested(q, pbl_mode, cu_mode, n, k, m_d, dt):
    """The increment the doubles request in one step: CU(PBL(q)) - q."""
    return cu_apply(pbl_apply(q, pbl_mode, n, k, m_d, dt), cu_mode, n, k, m_d, dt) - q


def check_chemistry(log, stride, times):
    """The resting CU cases solve on the final step of each accumulation interval."""
    steps = 3 if stride == 1 else 8
    if len(times) != steps + 1 or not np.all(np.diff(times) == 3):
        raise SystemExit(f"expected {steps} complete 3-s steps in history")
    blocks = re.split(r"^\s*Begin timestep \S+", log, flags=re.M)[1:]
    solves = [[float(x) for x in re.findall(r"MICM final time \(s\):\s*(\S+)", b)] for b in blocks]
    expected = [[stride * 3] if i % stride == 0 else [] for i in range(1, steps + 1)]
    if solves != expected:
        raise SystemExit(f"wrong chemistry steps or timesteps: {solves}, expected {expected}")


def check_fresh(args):
    if (args.mode, args.cu_mode) not in (("diffusion", "off"), ("off", "plume")):
        raise SystemExit("--fresh-against needs PBL diffusion or a CU plume")
    order = transport_order(args.run_dir / "log.atmosphere.0000.out")
    with Dataset(args.run_dir / "output.nc") as ds, Dataset(args.fresh_against / "output.nc") as off:
        times = np.array([seconds(x) for x in ds["xtime"][:]])
        if args.chemistry_every:
            check_chemistry((args.run_dir / "log.atmosphere.0000.out").read_text(), args.chemistry_every, times)
        if not np.array_equal(times, [seconds(x) for x in off["xtime"][:]]):
            raise SystemExit("photolysis control and transport times differ")
        dt = times[1] - times[0]
        m_d = ds["zz"][:] * ds["rho_zz"][0] * np.diff(ds["zgrid"][:], axis=1)
        report = {"mode": "fresh", "cu_mode": args.cu_mode, "against": str(args.fresh_against),
                  "dt": dt, "species": {}}
        failures = []
        for n, name in enumerate(order, start=1):
            q0, q1 = ds[name][0], ds[name][1]
            if not np.array_equal(q0, off[name][0]):
                raise SystemExit(f"{name}: photolysis control has different initial conditions")
            post = off[name][1]                        # chemistry applied, no transport
            chem = float(np.max(np.abs(post - off[name][0])))
            k = np.arange(1, q0.shape[1] + 1)
            fresh = requested(post, args.mode, args.cu_mode, n, k, m_d, dt)
            stale = requested(q0, args.mode, args.cu_mode, n, k, m_d, dt)
            tol = PARALLEL_ATOL + PARALLEL_RTOL * np.abs(fresh)
            error = float(np.max(np.abs((q1 - post) - fresh) - tol))
            stale_error = float(np.max(np.abs((q1 - post) - stale) - tol))
            report["species"][name] = {"chemistry_change": chem, "excess_fresh": error, "excess_if_stale": stale_error}
            if not np.all(np.isfinite([error, stale_error, chem])):
                failures.append(f"{name}: nonfinite photolysis or transport result")
            elif error > 0.0:
                failures.append(f"{name}: post-chemistry transport misses by {error:.3e} over tolerance")
            if chem > 0.0 and stale_error <= 0.0:
                failures.append(f"{name}: a stale (pre-chemistry) tendency would also pass; check not discriminating")
        if max(e["chemistry_change"] for e in report["species"].values()) <= 1e-14:
            failures.append("chemistry changed nothing; the freshness check needs active photolysis")
    report["result"] = "PASS" if not failures else "FAIL"
    report["failures"] = failures
    write_report(args.json, report)
    worst = max(e["excess_fresh"] for e in report["species"].values())
    stale = min((e["excess_if_stale"] for e in report["species"].values() if e["chemistry_change"] > 0),
                default=0.)
    print(f"{report['result']} {args.run_dir.name}: first step uses the post-chemistry state "
          f"(excess over tolerance {worst:.2e}; a stale tendency would exceed it by {stale:.2e})")
    for line in failures:
        print("  " + line)
    return 0 if not failures else 1


def write_report(path, report):
    """Write the JSON report to a new file; never replace an earlier one."""
    with open(path, "x") as f:
        f.write(json.dumps(report, indent=1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--mode", choices=("source", "diffusion", "off"), required=True)
    ap.add_argument("--cu-mode", choices=("source", "plume", "off"), default="off")
    ap.add_argument("--init", type=Path, required=True)
    ap.add_argument("--chemistry-every", type=int, choices=(1, 3, 7),
                    help="require the expected MICM solve times and complete CU history")
    ap.add_argument("--column-only", action="store_true",
                    help="check only the column tracer-mass budget (state not at rest)")
    ap.add_argument("--fresh-against", type=Path,
                    help="matching run with transport off: check the first step uses the post-chemistry state")
    ap.add_argument("--json", type=Path,
                    help="JSON report, which must not exist yet (default: RUN_DIR/realized_increment.json)")
    args = ap.parse_args(argv)
    if args.json is None:
        args.json = args.run_dir / "realized_increment.json"
    if args.json.exists():
        print(f"{args.json} exists; an earlier report is never overwritten (give a new --json)", file=sys.stderr)
        return 2
    if args.fresh_against:
        return check_fresh(args)

    order = transport_order(args.run_dir / "log.atmosphere.0000.out")
    with Dataset(args.init) as init:
        rdzw = init["rdzw"][:]
    with Dataset(args.run_dir / "output.nc") as ds:
        times = np.array([seconds(x) for x in ds["xtime"][:]])
        zz = ds["zz"][:]
        dz = np.diff(ds["zgrid"][:], axis=1)
        rho_zz = ds["rho_zz"][:]
        q = {name: ds[name][:] for name in order}
        w_max = float(np.max(np.abs(ds["w"][:])))
        u_max = float(np.max(np.abs(ds["u"][:])))

    if args.chemistry_every:
        check_chemistry((args.run_dir / "log.atmosphere.0000.out").read_text(), args.chemistry_every, times)
    if not all(np.all(np.isfinite(a)) for a in (zz, dz, rho_zz, rdzw, w_max, u_max, *q.values())):
        raise SystemExit("nonfinite data in the realized-increment check")
    nz = zz.shape[1]
    k = np.arange(1, nz + 1)
    failures = []
    both = args.mode != "off" and args.cu_mode != "off"
    reversed_excess = -np.inf
    report = {"mode": args.mode, "cu_mode": args.cu_mode, "column_only": args.column_only, "species": order,
              "times_s": times.tolist(), "max_abs_w": w_max, "max_abs_u": u_max, "steps": []}
    for t in range(len(times) - 1):
        dt = times[t + 1] - times[t]
        m_d = zz * rho_zz[t] * dz
        step = {"t": times[t], "dt": dt, "species": {}}
        for n, name in enumerate(order, start=1):
            before, after = q[name][t], q[name][t + 1]
            source = np.zeros(before.shape)
            if args.mode == "source":
                source = source + S0 * n * (1.0 + 0.5 * np.sin(k))
            if args.cu_mode == "source":
                source = source + S1 * n * (1.0 + 0.5 * np.cos(k))
            mass_before = np.sum(rho_zz[t] * before / rdzw, axis=1)
            mass_after = np.sum(rho_zz[t + 1] * after / rdzw, axis=1)
            mass_requested = np.sum(dt * source * rho_zz[t] / rdzw, axis=1)
            mass_error = float(np.max(np.abs(mass_after - mass_before - mass_requested) / mass_before))
            entry = {"column_mass_requested_relative": float(np.max(np.abs(mass_requested) / mass_before)),
                     "column_mass_error_relative": mass_error}
            if mass_error > MASS_TOL:
                failures.append(f"t={times[t]:g}s {name}: column mass budget misses by {mass_error:.3e}")
            if not args.column_only:
                wanted = requested(before, args.mode, args.cu_mode, n, k, m_d, dt)
                realized = after - before
                tol = PARALLEL_ATOL + PARALLEL_RTOL * np.abs(wanted)
                worst = float(np.max(np.abs(realized - wanted) - tol))
                entry.update({"max_abs_requested": float(np.max(np.abs(wanted))),
                              "max_abs_error": float(np.max(np.abs(realized - wanted))),
                              "max_excess_over_tolerance": worst})
                if both:
                    swapped = pbl_apply(cu_apply(before, args.cu_mode, n, k, m_d, dt), args.mode, n, k, m_d, dt) \
                        - before
                    entry["max_excess_if_reversed"] = float(np.max(np.abs(realized - swapped) - tol))
                    reversed_excess = max(reversed_excess, entry["max_excess_if_reversed"])
                if worst > 0.0:
                    failures.append(f"t={times[t]:g}s {name}: realized - requested exceeds tolerance by {worst:.3e}")
            step["species"][name] = entry
        report["steps"].append(step)

    if both and not args.column_only and reversed_excess <= 0.0:
        failures.append("the reversed order PBL(CU(q)) would also pass; check not discriminating")
    report["result"] = "PASS" if not failures else "FAIL"
    report["failures"] = failures
    write_report(args.json, report)
    entries = [e for s in report["steps"] for e in s["species"].values()]
    worst_mass = max(e["column_mass_error_relative"] for e in entries)
    layer = ("column budget only" if args.column_only else
             f"max|realized-requested| {max(e['max_abs_error'] for e in entries):.3e}")
    if both and not args.column_only:
        layer += f", reversed order would exceed tolerance by {reversed_excess:.3e}"
    print(f"{report['result']} {args.run_dir.name}: {len(report['steps'])} steps, {layer}, "
          f"column-mass budget error {worst_mass:.3e}, max|w| {w_max:.2e}, max|u| {u_max:.2e}")
    for line in failures[:6]:
        print("  " + line)
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
