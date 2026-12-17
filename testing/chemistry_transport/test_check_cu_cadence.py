"""Small clock, held-mask and cell alignment tests for the global C5 checker."""
import contextlib
import io
from pathlib import Path
import tempfile
from unittest.mock import patch

import numpy as np
from netCDF4 import Dataset

import check_cu_cadence as cc
import check_cu_ntiedtke as cu


def test_schedule():
    assert cc.schedule(5, 720) == [0, 720, 1440, 2160, 2880]
    assert cc.schedule(5, 2160) == [0, 0, 0, 2160, 2160]
    assert cc.schedule(10, 1800) == [0, 0, 0, 2160, 2160, 3600, 3600, 3600, 5760, 5760]


def test_clock():
    case = cc.Case("frac", 2, 1800, chemistry=7)
    text = ""
    for i in range(10):
        text += f" Begin timestep {cu.model_time(720 * i)}\n L_CONV = {'T' if i in (0, 3, 5, 8) else 'F'}\n"
        if i == 6:
            text += " MICM final time (s): 5040\n"
    text += " 4 cu_ntiedtke 0.012 4 0.0\n"

    def failures(log):
        r = cu.Report("clock", "test")
        cc.check_clock(r, log, case, "cu_ntiedtke")
        return r.data["failures"]

    assert not failures(text)
    assert failures(text.replace("5040", "720"))
    assert failures(text.replace("L_CONV = T", "L_CONV = F", 1))
    assert failures(text.replace("0.012 4", "0.012 5"))


def test_held():
    stamps = [0, 0, 0, 2160]
    lines = []
    for i, stamp in enumerate(stamps):
        t = i * cc.DT
        lines.append(cu._census_line(t, lambda row: row.update(refresh=stamp, columns=cc.NCELLS,
                                                               deep=114 + int(i == 3)))
                     + " inactive_ranks=1")
        for gas in (1, 2, 3):
            lines.append(cu._budget_line("CU", t, gas, lambda row: row.update(refresh=stamp, columns=123 + int(i == 3))))
    text = "\n".join(lines)

    def failures(log):
        r = cu.Report("held", "test")
        cc.check_held(r, log, stamps, 8, True)
        return r.data["failures"]

    assert not failures(text)
    assert failures(text.replace("inactive_ranks=1", "inactive_ranks=0", 1))
    assert failures(text.replace("columns=123", "columns=122", 1))
    assert failures(text.replace("columns=40962", "columns=40961", 1))
    assert failures(text.replace("columns=123", "columns=122", 3))


def test_native():
    r = cu.Report("native", "test")
    field = np.array([[0.], [1.], [1.], [1.], [2.]])
    ds = {"rthcuten": field, "rqvcuten": field.copy()}
    cc.check_native(r, ds, [0, 0, 0, 2160])
    assert not r.data["failures"]
    ds["rqvcuten"][2] = 0.
    cc.check_native(r, ds, [0, 0, 0, 2160])
    assert r.data["failures"]


def test_alignment():
    def write(ds, ids, delta):
        ds.createDimension("Time", 1)
        ds.createDimension("nCells", 3)
        ds.createDimension("StrLen", 19)
        ds.createVariable("xtime", "S1", ("Time", "StrLen"))[0] = list(cu.model_time(3600))
        ds.createVariable("indexToCellID", "i4", ("nCells",))[:] = ids
        ds.createVariable("qNO", "f8", ("Time", "nCells"))[0] = np.array(ids) * 1.e-9 + delta

    def check(ref, ds, tag):
        r = cu.Report("alignment", "test")
        cc.compare(r, ds, ref, cc.Case(tag, 1))
        return r.data

    with tempfile.TemporaryDirectory() as tmp, patch.object(cc, "NCELLS", 3), \
            Dataset(Path(tmp) / "ref.nc", "w") as ref, Dataset(Path(tmp) / "run.nc", "w") as ds:
        write(ref, [1, 2, 3], 0.)
        write(ds, [3, 1, 2], 0.)
        assert not check(ref, ds, "aligned")["failures"]
        ds["qNO"][0, 1] += 1.e-19
        assert check(ref, ds, "aligned")["failures"]
        assert not check(ref, ds, "mpi2")["failures"]
        ds["qNO"][0, 1] += 1.e-11
        assert check(ref, ds, "mpi2")["failures"]
        shifted = check(ref, ds, "shifted")
        assert not shifted["failures"] and shifted["metrics"]["gas_differences"]["qNO"]["outside_tolerance"] == 1
        ds["indexToCellID"][1] = 3
        with np.testing.assert_raises(ValueError):
            cc.cell_order(ds)


if __name__ == "__main__":
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        with contextlib.redirect_stdout(io.StringIO()):
            test()
        print(f"PASS {test.__name__}")
    print(f"test_check_cu_cadence: {len(tests)} tests passed")
