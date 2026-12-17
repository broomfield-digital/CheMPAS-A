"""Synthetic positive and failure cases for the C6 gas budgets and input staging."""
import contextlib
import io
from pathlib import Path
import tempfile

import numpy as np
from netCDF4 import Dataset

import check_cu_ntiedtke as cu
import check_cu_reactive as reactive
import prepare_cu_reactive as prep
from test_check_transport_budget import line


def test_mechanism():
    for filename in prep.MECHANISMS.values():
        source = (prep.CONFIGS / filename).read_text()
        case = prep.mechanism(source)
        changed = [(a, b) for a, b in zip(source.splitlines(), case.splitlines()) if a != b]
        assert len(changed) == 1 and changed[0][1].endswith("1e-18")
        assert "  - name: NO\n    __absolute tolerance: 1e-18\n" in case
    for wrong in ("", source + source):
        try:
            prep.mechanism(wrong)
        except ValueError:
            continue
        raise AssertionError("absent or ambiguous NO tolerance accepted")


def test_upper_column():
    with tempfile.TemporaryDirectory() as tmp:
        profile, output = Path(tmp) / "profile", Path(tmp) / "edges.csv"
        source = [f"{z} 12 220 {z * 10} {z * 2} 6\n" for z in range(100, 24, -1)]
        profile.write_text("".join(source))
        prep.upper_column(profile, output)
        edges = np.loadtxt(output, delimiter=",", skiprows=1)
        assert np.array_equal(edges[:, 0], np.arange(30, 101, 5))
        assert np.array_equal(edges[0], [30, 220, 300, 60])
        for bad in (source[1:], source + source[:1], [source[0].replace("220", "nan"), *source[1:]]):
            profile.write_text("".join(bad))
            try:
                prep.upper_column(profile, output)
            except ValueError:
                continue
            raise AssertionError("invalid upper column accepted")


def test_atoms():
    # Photolysis of NO2 produces NO + O in Chapman. NO2 + O3 alone is not conserved.
    a = {g: 3 * m for g, m in reactive.MOLAR_MASS.items()}
    b = a.copy()
    for g, n in (("qNO2", -1), ("qNO", 1), ("qO", 1)):
        b[g] += n * reactive.MOLAR_MASS[g]
    for terms in (reactive.N, reactive.O):
        assert abs(reactive.moles(a, terms) - reactive.moles(b, terms)) < 1e-14
    assert abs(reactive.moles(a, reactive.OX) - reactive.moles(b, reactive.OX)) > .99


def test_operator_boundaries():
    # A mole of NO and O3 lost to NO2 on every step, with CU active on 1/4 of the mass.
    history = {g: (10 + s * np.arange(6)) * reactive.MOLAR_MASS[g]
               for g, s in (("qNO", -1), ("qNO2", 1), ("qO3", -1))}
    rows = {(p, g): [dict(before=m * f, after=m * f, increment=0.) for m in mass[1:]]
            for g, mass in history.items() for p, f in (("PBL", 1.), ("CU", .25))}

    def check():
        r = cu.Report("test", "operators")
        r.metrics["gases"] = {g: {} for g in history}
        with contextlib.redirect_stdout(io.StringIO()):
            reactive.check_operators(r, "lnox", history, rows)
        return r.data["failures"]

    assert not check()
    for process, field, boundary in (("PBL", "before", "chemistry N"), ("PBL", "after", "PBL N"),
                                     ("CU", "after", "CU_active N"), ("CU", "increment", "CU_domain N")):
        row = rows[process, "qNO"][2]
        original = row[field]
        row[field] = original + 1e-7
        assert any(boundary in f for f in check())
        row[field] = original
    history["qNO"][-1] += 1e-7
    assert any("resolved N" in f for f in check())


def test_mapped_budgets():
    # Exercise a reordered, noncontiguous six-gas map and both processes.
    mapping = list(zip(reversed(reactive.GASES["chapman"]), [9, 12, 14, 16, 18, 19]))
    text = "\n".join(line(i * cu.DT, j, dt=cu.DT, columns=n, process=p)
                     .replace(f"scalar={10+j}", f"scalar={scalar}") + " max_dq=1e-9 max_nsub=2"
                     for i in range(reactive.STEPS) for p, n in (("PBL", 40962), ("CU", 1000))
                     for j, (_, scalar) in enumerate(mapping, 1))

    def check(log):
        r = cu.Report("test", "mapping")
        with contextlib.redirect_stdout(io.StringIO()):
            reactive.checked_rows(r, log, "chapman", mapping)
        return r.data["failures"]

    assert not check(text)
    for a, b in (("scalar=9", "scalar=12"), ("columns=40962", "columns=40000"),
                 ("max_nsub=2", "max_nsub=3"), ("max_nsub=2", ""), ("max_dq=1e-9", "max_dq=NaN"),
                 ("rel=", "rel=-"), ("gas=1", "gas=2")):
        assert a in text
        assert check(text.replace(a, b, 1)), a
    assert check(text.replace("max_dq=1e-9", "max_dq=0"))
    assert check(text.split("\n", 1)[1])


def test_missing_or_nonfinite_data():
    with Dataset("test", "w", diskless=True) as ds:
        ds.createDimension("nCells", 2)
        for name in ("qNO", "theta", "rho_zz"):
            ds.createVariable(name, "f8", ("nCells",))[:] = 1.
        assert not reactive.invalid_fields(ds)
        ds["theta"][0] = np.ma.masked
        ds["rho_zz"][1] = np.nan
        assert set(reactive.invalid_fields(ds)) == {"theta", "rho_zz"}


def test_runtime_errors():
    assert not reactive.ERROR.search(" Critical error messages =            0")
    for bad in ("CRITICAL ERROR: stopped", "ERROR: bad input", "keeping previous chemistry state",
                "IEEE_INVALID_FLAG", "[MUSICA] Clipped negative inputs over run", "MPI_Abort"):
        assert reactive.ERROR.search(bad), bad


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for test in tests:
        test()
    print(f"test_check_cu_reactive: {len(tests)} passed")
