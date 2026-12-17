#!/usr/bin/env python3
"""Recompute each tracked GF fixture from its raw moist-air export, without a model or a capture."""
import sys
from pathlib import Path

import numpy as np

COLUMNS = Path(__file__).resolve().parent / "columns"
sys.path.insert(0, str(COLUMNS))
import make_gf_fixtures as gf  # noqa: E402


def test_gf_reference():
    rows = iter((COLUMNS / "gf_columns.txt").read_text().splitlines())
    assert list(map(int, next(rows).split())) == [len(gf.CASES), gf.NZ, 5]
    for case in gf.CASES:
        name, *fields = next(rows).split()
        mask, dt, nsub, rank, call, cell = map(int, fields)
        assert name == case and dt == gf.DT and 0 <= rank < 8 and call in gf.CALLS and cell > 0
        data = np.array([next(rows).split() for _ in range(gf.NZ)], dtype=float).T
        raw, initial, expected = data[:11], data[11:16], data[16:]
        assert np.all(np.isfinite(data)) and np.all(data >= 0) and np.all(raw[10] > 0)
        assert mask == int(raw[0].any()) + 2*int(raw[1].any())
        if name == "downdraft":
            assert raw[2].any() and nsub > 1
        else:
            assert mask == {"deep": 1, "shallow": 2, "combined": 3, "inactive": 0}[name]
        np.testing.assert_array_equal(initial, gf.species(gf.NZ), err_msg=name)
        count, actual, _ = gf.reference(raw)
        assert nsub == count
        np.testing.assert_array_equal(expected, actual, err_msg=name)
    assert next(rows, None) is None


if __name__ == "__main__":
    test_gf_reference()
    print("test_gf_reference: all five dry operators reproduce the tracked substeps and profiles")
