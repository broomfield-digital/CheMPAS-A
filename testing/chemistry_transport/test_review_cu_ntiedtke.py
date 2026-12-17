"""C7 compensation, dry conversion and capture diagnostics."""
import dataclasses
import json
from pathlib import Path
import tempfile

import numpy as np

import measure_cu_ntiedtke as measure
import review_cu_ntiedtke as review
from test_ntiedtke_reference import COLUMNS, hand_fluxes, mk, nr, write_capture


def fixtures():
    return [mk.parse_fixture(p.read_text())[2] for p in sorted(COLUMNS.glob("ntiedtke_*.txt"))]


def test_capture_layout():
    c = fixtures()[0]
    arrays = [getattr(c, field) for field in nr.FIELDS]

    def records(pressure):
        return [(i + 1, i * 720., 55, [(1, c.ktype, arrays, pressure)]) for i in range(30)]

    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        for r in range(8):
            write_capture(d / f"cu_capture.{r:04d}.bin", records(c.p))
        result = review.check_layout(d)
        assert result["census"][-1][measure.TYPES[c.ktype]] == 8
        assert result["max_pressure_mass_error"] < 1.e-12
        for blocks, reason in ((records(c.p)[:-1], "incomplete"), (records(c.p * 1.01), "dry mass")):
            write_capture(d / "cu_capture.0000.bin", blocks)
            try:
                review.check_layout(d)
            except ValueError as exc:
                assert reason in str(exc)
            else:
                raise AssertionError(f"missed {reason}")


def test_net_downdraft():
    # A middle-layer pulse between counterflowing plumes. Neither plume carries
    # any tracer. Only the choice of environment on faces 2 and 3 moves it.
    fl = hand_fluxes([0, .25, .25, 0], [0, 0, .25], [0, 1, 1, 0], [1, 0, 0])
    for rule, expected in (("above", [-.375, 1.375, 0]), ("upwind", [.125, .375, .5]),
                           ("net_upwind", [0, .625, .375])):
        matrix = review.pulse_response(fl, 1, rule, .5)[0]
        np.testing.assert_array_equal(matrix[1], expected)
        np.testing.assert_array_equal(matrix.sum(axis=0), 1.)
        np.testing.assert_array_equal(matrix.sum(axis=1), 1.)


def test_compensation_difference_is_exchange():
    # Each face contributes min(M,N) times the concentration jump to the
    # difference between per-plume and net upwind transport.
    fl = hand_fluxes([0, 2, .5, 0], [0, 1.5, .5], [0, 1, 1, 0], [1, 0, 0], m=[1, 2, 3])
    q = np.array([[0., 3., 1.]])
    rate = {rule: nr.one_step(fl, q, nr.Variant(compensate=rule))[0] for rule in review.RULES}
    for rule, expected in (("above", [3., -5., 2.]), ("net_upwind", [3., -4., 1.])):
        difference = (rate["upwind"] - rate[rule]) * fl.m
        np.testing.assert_allclose(difference[0], expected, rtol=1e-15)
        assert (difference * q).sum() < 0


def test_pulses_reproduce_decimal_step():
    for c in fixtures():
        a = nr.analyze(c)
        nsub, expected, _ = nr.reference(a, nr.species(c.nz))
        matrix = review.pulse_response(nr.dry_fluxes(a), nsub, "upwind")[0]
        np.testing.assert_allclose(nr.species(c.nz) @ matrix, expected, atol=1.e-20, rtol=1.e-12)


def test_capture_decisions():
    cols = fixtures()
    result = review.review(cols, batch=2)
    assert result["counts"]["zero_water"] == 1
    outside, = result["outside"]
    assert (outside["k"], outside["distance"], outside["refresh"]) == (20, 2, 13)
    assert 6.14 < outside["ratio"] < 6.15
    assert result["pulses"]["upwind"]["negative_columns"] == 0
    assert result["tendencies"]["above/deep/bottom"]["aggregate_relative"] > 0
    assert result["tendencies"]["none/shallow/gradient"]["compared"] > 0
    json.dumps(result, allow_nan=False)
    # A new location for missing plume water or a detached downdraft must be reported.
    deep = next(c for c in cols if c.ktype == 1)
    water = deep.qtu.copy()
    water[0] = 0
    down = deep.detrd.copy()
    down[-2] = 1
    for bad, reason in ((dataclasses.replace(deep, qtu=water), "zero water"),
                        (dataclasses.replace(deep, detrd=down), "outside")):
        try:
            review.review([bad])
        except ValueError as exc:
            assert reason in str(exc), str(exc)
        else:
            raise AssertionError(f"accepted unexpected {reason}")


def test_c3_measurement_mode():
    columns = fixtures()
    # A weak face with a 2% departure must appear in the one-percent findings.
    c = next(c for c in columns if c.ktype == 3)
    qtu, qv = c.qtu.copy(), c.qv.copy()
    qtu[1], qv[1] = .02, 0.
    scale = 1.e-11 / c.mfu.max()
    columns.append(dataclasses.replace(c, mfu=c.mfu * scale, detru=c.detru * scale, qtu=qtu, qv=qv))
    with tempfile.TemporaryDirectory() as folder:
        records = [(i, c.ktype, [getattr(c, field) for field in nr.FIELDS], c.p)
                   for i, c in enumerate(columns, 1)]
        write_capture(Path(folder) / "cu_capture.0000.bin", [(1, 0., 55, records)])
        result = measure.measure(folder, 720.)
        assert result["columns"] == len(columns)
        assert any("flux < 1e-10" in s for s in result["findings"])
        assert "above 1 %" in measure.measurement_tables(result)
        assert review.review(columns)["faces"]["below_1e-10_raw_above_one_percent"] > 0


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for test in tests:
        test()
    print(f"test_review_cu_ntiedtke: {len(tests)} passed")
