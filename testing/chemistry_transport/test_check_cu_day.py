"""Tests of the C8 six-hour history and per-step accounting."""
import contextlib
import csv
import io
from pathlib import Path
import tempfile

import numpy as np

import check_cu_day as day
from check_cu_day import cu, reactive
import diagnose_cu_clip as clip


def test_above_ground():
    # Two terrain elevations, uneven layers, second column ends at 1.5 km AGL.
    bins = day.HeightBins(np.array([[-100., 400., 2400.], [2000., 3000., 3500.]]))
    amount = np.array([[1., 4.], [3., 1.]])
    values = bins.inventory(amount)
    np.testing.assert_array_equal(values[:3], [5., 3., 1.])
    np.testing.assert_array_equal(values[3:-1], 0.)
    assert values[-1] == 250. + 4. * 1500. + 3. * 500. + 1250.
    # A layer extending beyond 15 km contributes to the open-ended top band.
    high = day.HeightBins(np.array([[10., 14010., 16010.]]))
    assert high.inventory(np.array([[0., 4.]]))[-2] == 2.


def test_bad_grid():
    for h in (0., -10., np.nan, np.inf):
        try:
            day.HeightBins(np.array([[0., h]]))
        except ValueError:
            continue
        raise AssertionError("invalid grid accepted")


def test_balanced_transfer():
    z = day.HeightBins(np.array([[0., 1000., 2000.]]))
    a, b = (z.inventory(np.array([p])) for p in ([1., 3.], [2., 2.]))
    row = day.redistribution("nt-lnox", 24, "N", a, b, a - b)
    assert row["unit"] == "mol" and row["total_off"] == row["total_on"] == 4.
    assert row["centroid_on_m"] - row["centroid_off_m"] == 250.
    assert row["d_0_1km"] == -1. and row["d_1_2km"] == 1.
    assert sum(row[k] for k in day.BANDS) == 0.
    try:
        day.redistribution("nt-lnox", 24, "N", a, b, b - a)
    except ValueError:
        return
    raise AssertionError("accepted reversed band differences with the correct sum")


def test_small_signal():
    bins = day.HeightBins(np.array([[0., 1000., 2000.]]))
    x, y = np.array([[1e18, 2.]]), np.array([[1e18, 1.]])
    a, b, delta = map(bins.inventory, (x, y, x - y))
    np.testing.assert_array_equal(a[:-1], b[:-1])
    row = day.redistribution("gf-chapman", 24, "qO2", a, b, delta)
    assert row["d_1_2km"] == 1.


def test_sparse_checkpoints():
    # Six mock solves, a saved field every three. Chemistry consumes a mole of
    # NO and O3 at each step, making one mole of NO2. CU covers half the mass.
    state = {g: (10 + s * np.arange(7)) * reactive.MOLAR_MASS[g]
             for g, s in (("qNO", -1), ("qNO2", 1), ("qO3", -1))}
    saved = {g: values[::3].copy() for g, values in state.items()}
    rows = {(p, g): [dict(before=x * f, after=x * f, increment=0.) for x in v[1:]]
            for g, v in state.items() for p, f in (("PBL", 1.), ("CU", .5))}

    def check():
        r = cu.Report("synthetic", "day")
        r.metrics["gases"] = {g: {} for g in saved}
        with contextlib.redirect_stdout(io.StringIO()):
            reactive.check_operators(r, "lnox", saved, rows, stride=3)
        return r.data["failures"]

    assert not check()
    # Perturb the second post-chemistry mass between saved outputs.
    rows["PBL", "qNO"][1]["before"] += 1.e-5
    assert any("all_post_chemistry N" in s for s in check())
    assert any("resolved_and_chemistry N" in s for s in check())
    rows["PBL", "qNO"][1]["before"] = state["qNO"][2]
    saved["qNO"][-1] += 1.e-5
    assert any("qNO post-CU" in s for s in check())


def test_day_settings():
    text = """
    config_run_duration = '1_00:00:00'
    config_dt = 720.0
    config_conv_interval = 'none'
    config_chemistry_use_grid_coords = true
    config_lnox_source_rate = 0.0
    config_chemistry_interval = 0.0
    config_chem_substeps = 1
    config_micm_file = 'lnox_o3.yaml'
    config_micm_transport_budget = .true.
    config_j_no2_max = 0.01
    config_tuvx_config_file = ''
    """
    assert day.HOURS == (6, 12, 18, 24)
    assert not day.day_settings(text, "lnox", day.DAY_DT["nt"])
    assert day.day_settings(text, "lnox", day.DAY_DT["gf"]) == ["config_dt"]
    assert not day.day_settings(text.replace("720.0", "360.0"), "lnox", day.DAY_DT["gf"])
    assert day.day_settings(text + "CONFIG_DT = 1200", "lnox", 720) == ["config_dt"]
    assert "config_tuvx_update_interval" in day.day_settings(text, "chapman", 360)


def test_sparse_budget_csv():
    # The four first-step chemistry samples cannot be summed as daily chemistry.
    gas = dict(minimum=0., maximum=2., history_kg=[1., 2.], chemistry_kg=[.1] * 4,
               resolved_max_rel=1.e-15, max_difference=.5)
    m = dict(time_steps=120, gases={"qNO": gas})
    budget = dict(active_columns=[1, 2], gases={"qNO": dict(max_abs_rel=0., max_residual=0.,
                  accumulated=0., max_nsub=1, max_dq=.1)})
    cases = {"off": dict(metrics=m), "on": dict(metrics=dict(m, budgets=dict(PBL=budget, CU=budget)))}
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "budgets.csv"
        reactive.write_csv(path, cases, sparse=True)
        with path.open() as f:
            off, on = csv.DictReader(f)
        assert "net_chemistry_kg" not in on and on["steps"] == "120"
        assert None not in off and off["CU_max_dq"] == ""
        assert float(on["sampled_resolved_max_rel"]) == gas["resolved_max_rel"]
        assert int(on["CU_max_nsub"]) == 1 and float(on["CU_max_dq"]) == .1


def test_clip_balance():
    # Each chemistry solve consumes one mole each of NO and O3. Resolved
    # advection adds 0.3 mol NO on step one and 0.1 mol NO2 on step two.
    state = {"qNO": [2., 1.3, 1.3], "qNO2": [1., 2., 2.1], "qO3": [5., 4., 4.]}
    final, rows = {}, {}
    for g, values in state.items():
        x, y, final[g] = [v * reactive.MOLAR_MASS[g] for v in values]
        rows["PBL", g] = [dict(before=a, after=a) for a in [x, y]]
        rows["CU", g] = [dict(increment=0.) for _ in range(2)]
    text = "C8 clip  2 10 1 45 2 -1.e-16 .0046 1.2 .2\nC8 clip  1 11 1 44 3 -2.e-16 .009 1.1 .1"
    parsed = clip.read_clips(text, {10: "qNO2", 11: "qNO"}, 2)
    assert [p["gas"] for p in parsed] == ["qNO", "qNO2"]
    assert max(clip.account(rows, parsed, final, 2).values()) < 1.e-15
    assert min(clip.account(rows, parsed[:1], final, 2).values()) > .01
    for bad in (text.replace("-1.e-16", "1.e-16"), text.replace(".009", "NaN")):
        try:
            clip.read_clips(bad, {10: "qNO2", 11: "qNO"}, 2)
        except ValueError:
            continue
        raise AssertionError("invalid pre-clamp data accepted")


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for test in tests:
        test()
    print(f"test_check_cu_day: {len(tests)} passed")
