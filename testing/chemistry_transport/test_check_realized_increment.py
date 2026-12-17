#!/usr/bin/env python3
"""Self-test for check_realized_increment.py's convective prediction and its report (plain asserts)."""
import contextlib
import io
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_realized_increment as cri  # noqa: E402

COLUMNS = Path(__file__).resolve().parent / "columns"


def write_run(run_dir, nz=4):
    """A one-cell run at rest with one transported gas that does not change in its one 3-s step, as the model
    writes it with both test doubles off; returns the init file."""
    run_dir.mkdir()
    (run_dir / "log.atmosphere.0000.out").write_text("[MUSICA] transport: NO -> scalars(7)\n")
    with Dataset(run_dir / "output.nc", "w") as ds:
        for name, size in (("Time", 2), ("nCells", 1), ("nEdges", 1), ("nVertLevels", nz), ("nVertLevelsP1", nz + 1),
                           ("StrLen", 64)):
            ds.createDimension(name, size)
        xtime = np.full((2, 64), b" ", dtype="S1")       # blank-padded, as MPAS writes it
        for i, text in enumerate(("0001-01-01_00:00:00", "0001-01-01_00:00:03")):
            xtime[i, :len(text)] = list(text)
        ds.createVariable("xtime", "S1", ("Time", "StrLen"))[:] = xtime
        ds.createVariable("zz", "f8", ("nCells", "nVertLevels"))[:] = 1.0
        ds.createVariable("zgrid", "f8", ("nCells", "nVertLevelsP1"))[:] = 100.0 * np.arange(nz + 1)
        ds.createVariable("rho_zz", "f8", ("Time", "nCells", "nVertLevels"))[:] = 1.0
        ds.createVariable("qNO", "f8", ("Time", "nCells", "nVertLevels"))[:] = 1.0e-9
        ds.createVariable("w", "f8", ("Time", "nCells", "nVertLevelsP1"))[:] = 0.0
        ds.createVariable("u", "f8", ("Time", "nEdges", "nVertLevels"))[:] = 0.0
    init = run_dir.parent / "init.nc"
    with Dataset(init, "w") as ds:
        ds.createDimension("nVertLevels", nz)
        ds.createVariable("rdzw", "f8", ("nVertLevels",))[:] = 0.01
    return init


def read_fixture(path):
    lines = path.read_text().splitlines()[1:]
    nz, nt, nup, ndown, nsub = map(int, lines[0].split())
    rows = [np.array(line.split(), dtype=float) for line in lines[1:]]
    dt, m_d = rows[0][0], rows[1]
    rows = rows[2:]
    Mu, rows = np.array(rows[:nup]).reshape(nup, nz + 1), rows[nup:]
    Du, rows = np.array(rows[:nup]).reshape(nup, nz), rows[nup:]
    Nd, rows = np.array(rows[:ndown]).reshape(ndown, nz + 1), rows[ndown:]
    Dd, rows = np.array(rows[:ndown]).reshape(ndown, nz), rows[ndown:]
    return dt, m_d, Mu, Du, Nd, Dd, np.array(rows[:nt]), np.array(rows[nt:]), nsub


def test_plume_step_matches_the_exact_fixtures():
    paths = sorted(COLUMNS.glob("plume_*.txt"))
    assert len(paths) == 5
    for path in paths:
        dt, m_d, Mu, Du, Nd, Dd, q0, ref, nsub = read_fixture(path)
        q, steps = cri.plume_step(q0, np.broadcast_to(m_d, q0.shape), dt, Mu, Du, Nd, Dd)
        assert np.all(steps == nsub), path.name
        tol = 1e-13 * np.max(np.abs(q0), axis=1, keepdims=True)
        assert np.all(np.abs(q - ref) <= tol), path.name


def test_model_plume_is_rooted_in_layer_1_and_ends_in_layer_10():
    Mu, Du = cri.model_plume(40)
    E = Mu[0, 1:] - Mu[0, :-1] + Du[0]
    assert E[0] == cri.M0 and np.all(E[1:] == 0.0)
    assert np.all(Mu[0, 1:10] == cri.M0) and Mu[0, 0] == 0.0 and np.all(Mu[0, 10:] == 0.0)
    assert Du[0, 9] == cri.M0 and np.count_nonzero(Du) == 1


def test_cu_is_applied_after_pbl():
    nz = 40
    k = np.arange(1, nz + 1)
    q = np.vstack([1e-9 * (1.0 + 0.5 * np.sin(0.3 * k)), 2e-9 * (k < 8)])
    m_d = np.full(q.shape, 500.0)
    dt = 3.0
    pbl = cri.pbl_apply(q, "diffusion", 1, k, m_d, dt)
    expected = cri.cu_apply(pbl, "plume", 1, k, m_d, dt) - q
    assert np.array_equal(cri.requested(q, "diffusion", "plume", 1, k, m_d, dt), expected)
    reversed_order = cri.pbl_apply(cri.cu_apply(q, "plume", 1, k, m_d, dt), "diffusion", 1, k, m_d, dt) - q
    tol = cri.PARALLEL_ATOL + cri.PARALLEL_RTOL * np.abs(expected)
    assert np.max(np.abs(reversed_order - expected) - tol) > 0.0


def test_cu_source_uses_its_own_rate():
    nz = 4
    k = np.arange(1, nz + 1)
    q = np.zeros((1, nz))
    m_d = np.full(q.shape, 500.0)
    r = cri.requested(q, "off", "source", 3, k, m_d, 2.0)
    assert np.allclose(r, 2.0 * cri.S1 * 3 * (1.0 + 0.5 * np.cos(k)), rtol=1e-15, atol=0.0)


def test_chemistry_cadence():
    for stride, steps in ((1, 3), (3, 8), (7, 8)):
        log = "".join(f" Begin timestep {i}\n" + (f" MICM final time (s): {stride * 3}\n" if i % stride == 0 else "")
                      for i in range(1, steps + 1))
        times = np.arange(steps + 1) * 3
        cri.check_chemistry(log, stride, times)
        with np.testing.assert_raises(SystemExit):
            cri.check_chemistry(log, stride, times[:-1])
        with np.testing.assert_raises(SystemExit):
            cri.check_chemistry(log.replace("MICM final time", "missing", 1), stride, times)


def test_fresh_cu_rejects_a_prechemistry_plume():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        run, off = root / "cu", root / "off"
        init = write_run(run, nz=11)
        write_run(off, nz=11)
        q = 1.e-9 * np.arange(1, 12)[None, :]
        post = q * .7
        with Dataset(off / "output.nc", "r+") as ds:
            ds["qNO"][0], ds["qNO"][1] = q, post
        args = [str(run), "--init", str(init), "--mode", "off", "--cu-mode", "plume", "--fresh-against", str(off)]
        for state, expected in ((post, 0), (q, 1)):
            increment = cri.requested(state, "off", "plume", 1, np.arange(1, 12), np.full_like(q, 100.), 3.)
            with Dataset(run / "output.nc", "r+") as ds:
                ds["qNO"][0], ds["qNO"][1] = q, post + increment
            report = root / f"check-{expected}.json"
            with contextlib.redirect_stdout(io.StringIO()):
                status = cri.main([*args, "--json", str(report)])
            assert status == expected
            if expected:
                assert any("stale" in failure for failure in json.loads(report.read_text())["failures"])


def test_nonfinite_gas_cannot_pass_a_comparison():
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp) / "bad"
        init = write_run(run)
        with Dataset(run / "output.nc", "r+") as ds:
            ds["qNO"][1, 0, 0] = np.nan
        with np.testing.assert_raises(SystemExit):
            cri.main([str(run), "--init", str(init), "--mode", "off"])


def test_report_written_in_the_run_directory_by_default():
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp) / "run"
        init = write_run(run)
        assert cri.main([str(run), "--mode", "off", "--init", str(init)]) == 0
        report = json.loads((run / "realized_increment.json").read_text())
        assert report["result"] == "PASS" and len(report["steps"]) == 1, report


def test_report_written_to_json_out():
    with tempfile.TemporaryDirectory() as tmp:
        run, out = Path(tmp) / "run", Path(tmp) / "elsewhere.json"
        init = write_run(run)
        assert cri.main([str(run), "--mode", "off", "--init", str(init), "--json", str(out)]) == 0
        assert json.loads(out.read_text())["result"] == "PASS"
        assert not (run / "realized_increment.json").exists()


def test_existing_report_is_not_overwritten():
    with tempfile.TemporaryDirectory() as tmp:
        run, out = Path(tmp) / "run", Path(tmp) / "elsewhere.json"
        init = write_run(run)
        earlier = run / "realized_increment.json"
        earlier.write_text("earlier report\n")
        out.write_text("earlier report\n")
        for args in ([], ["--fresh-against", str(run)]):
            assert cri.main([str(run), "--mode", "diffusion", "--init", str(init), *args]) == 2, args
        assert cri.main([str(run), "--mode", "off", "--init", str(init), "--json", str(out)]) == 2
        assert earlier.read_text() == "earlier report\n" and out.read_text() == "earlier report\n"
        # a report elsewhere leaves the earlier one alone
        assert cri.main([str(run), "--mode", "off", "--init", str(init), "--json", str(Path(tmp) / "new.json")]) == 0
        assert earlier.read_text() == "earlier report\n"


if __name__ == "__main__":
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"test_check_realized_increment: {len(tests)} of {len(tests)} tests passed")
