#!/usr/bin/env python3
"""Self-test for check_transport_budget.py (plain asserts; run: python test_check_transport_budget.py)."""
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_transport_budget as ctb  # noqa: E402


def fmt(x):
    """A value as the model writes it: es25.16e3, or a string such as gfortran's 'NaN' or 'Infinity'."""
    return x if isinstance(x, str) else f"{x:.16E}"


def line(t, gas, rel=1.0e-16, residual=1.0e-16, refresh=None, dt=3.0, columns=28080, qmin=0.0,
         before=1.0e6, after=1.0e6, increment=1.0e-10, qmax=1.0e-8, process="PBL"):
    refresh = t if refresh is None else refresh
    return (f" [transport] budget {process} t={fmt(t)} gas={gas} scalar={10 + gas} before={fmt(before)} "
            f"after={fmt(after)} increment={fmt(increment)} rel={fmt(rel)} residual={fmt(residual)} "
            f"qmin={fmt(qmin)} qmax={fmt(qmax)} columns={columns} refresh={fmt(refresh)} dt={fmt(dt)}")


def census(t, refresh=None, columns=40962, deep=0, shallow=0, midlevel=0, closed=0):
    """A census line as the model writes it (es25.16e3 for t and refresh)."""
    refresh = t if refresh is None else refresh
    return (f" [transport] census CU t={t:.16E}".replace("E+", "E+0").replace("E-", "E-0") +
            f" refresh={refresh:.16E}".replace("E+", "E+0").replace("E-", "E-0") +
            f" columns={columns} deep={deep} shallow={shallow} midlevel={midlevel} closed={closed}")


def cu_log(types=((3, 1, 2),) * 3, closed=(0, 0, 0), gases=3, dt=720.0):
    """CU budget lines and one census line per step; types[s] = (deep, shallow, midlevel) at step s."""
    rows = []
    for s, ((deep, shallow, midlevel), c) in enumerate(zip(types, closed)):
        t = s * dt
        rows += [line(t, g, dt=dt, process="CU") for g in range(1, gases + 1)]
        rows.append(census(t, deep=deep, shallow=shallow, midlevel=midlevel, closed=c))
    return "\n".join(["some other log line"] + rows) + "\n"


def log(steps=3, gases=3, interval=3.0, dt=3.0, **override):
    rows = []
    for s in range(steps):
        t = s * dt
        refresh = interval * (t // interval)
        for g in range(1, gases + 1):
            rows.append(line(t, g, refresh=refresh, dt=dt))
    return "\n".join(["some other log line"] + rows) + "\n"


def run(text, *args):
    return ctb.check(ctb.parse(text), ctb.build_parser().parse_args(["LOG", *args]), ctb.parse_census(text))


def test_layer_change_and_substeps():
    old = line(0, 1)
    new = old + " max_dq=1.234E-9 max_nsub=6"
    assert "max_nsub" not in ctb.parse(old)[0]
    row, = ctb.parse(new)
    assert row["max_dq"] == 1.234e-9 and row["max_nsub"] == 6
    assert not run(new)[0]
    assert run(new.replace("1.234E-9", "NaN"))[0]
    assert run(new.replace("1.234E-9", "-1"))[0]
    assert run(new.replace("max_nsub=6", "max_nsub=0"))[0]
    assert run(new.replace("columns=28080", "columns=0"))[0]


def test_incomplete_diagnostics_do_not_pass_as_legacy_budgets():
    old = line(0, 1)
    for suffix in ("max_dq=NaN", "max_nsub=2", "max_dq=NaN max_nsub=-1",
                   "max_dq=1e-9 max_nsub=3.5", "max_dq=bad max_nsub=3",
                   "max_dq=1e-9 max_nsub=3 max_nsub=4"):
        assert run(f"{old} {suffix}")[0], suffix
    new = line(3, 1) + " max_dq=1e-9 max_nsub=2"
    assert run(old + "\n" + new)[0]
    assert run(new + "\n" + old)[0]
    assert run(old + "\n" + new.replace("PBL", "CU"))[0]
    assert not run(old + "\n" + line(3, 1))[0]


def test_diagnostic_limits():
    active = line(0, 1) + " max_dq=0 max_nsub="
    assert not run(active + "10000")[0]
    assert run(active + "10001")[0]
    inactive = line(0, 1, columns=0, before=0., after=0., increment=0., rel=0.)
    assert not run(inactive + " max_dq=0 max_nsub=0")[0]
    assert run(inactive + " max_dq=1e-9 max_nsub=0")[0]


def test_valid_log_passes():
    failures, summary = run(log(), "--expect-gases", "3", "--expect-steps", "3", "--dt", "3")
    assert failures == [], failures
    assert summary["steps"] == 3 and summary["lines"] == 9


def test_missing_gas_line_fails():
    text = "\n".join(l for l in log().splitlines() if "gas=2" not in l or "t=3.0" not in l)
    failures, _ = run(text, "--expect-gases", "3", "--expect-steps", "3")
    assert any("gas" in f for f in failures), failures


def test_relative_increment_over_threshold_fails():
    text = log() + line(9.0, 1, rel=2.0e-12) + "\n"
    failures, _ = run(text)
    assert any("rel" in f for f in failures), failures


def test_refresh_every_step_at_a_longer_interval_fails():
    failures, _ = run(log(steps=7, interval=3.0), "--interval", "9", "--dt", "3")
    assert any("refreshes" in f for f in failures), failures


def test_refresh_between_steps_fails():
    text = line(3.0, 1, refresh=1.5) + "\n"
    failures, _ = run(text, "--interval", "9", "--dt", "3")
    assert any("step time" in f for f in failures), failures


def test_interval_not_a_multiple_of_dt_passes():
    # 10-s interval, 3-s steps: the pbl alarm rings at the first step at or after 0, 10, 20, 30 s
    rows = []
    for s in range(14):
        t = 3.0 * s
        refresh = max(r for r in (0.0, 12.0, 21.0, 30.0) if r <= t)
        rows.append(line(t, 1, refresh=refresh))
    failures, _ = run("\n".join(rows) + "\n", "--interval", "10", "--dt", "3", "--expect-steps", "14")
    assert failures == [], failures


def test_operator_held_for_a_whole_interval_fails():
    text = line(9.0, 1, refresh=0.0) + "\n"
    failures, _ = run(text, "--interval", "9")
    assert any("older" in f for f in failures), failures


def test_held_operator_within_its_interval_passes():
    failures, _ = run(log(steps=7, interval=9.0), "--interval", "9", "--expect-steps", "7", "--expect-gases", "3")
    assert failures == [], failures


def test_wrong_dt_fails():
    failures, _ = run(log(dt=3.0), "--dt", "6")
    assert any("dt" in f for f in failures), failures


def test_nan_budget_fails():
    # gfortran's MAX/MIN drop NaN, so the reduced residual and qmin can look clean while the masses are NaN
    text = log() + line(6.0, 1, after="NaN", increment="NaN", rel="NaN", residual="NaN", qmin="NaN", refresh=6.0) + "\n"
    failures, _ = run(text, "--dt", "3", "--interval", "3", "--min-q", "0")
    assert any("not finite" in f for f in failures), failures


def test_nan_mass_with_clean_rel_fails():
    text = log() + line(6.0, 1, before="NaN", refresh=6.0) + "\n"
    failures, _ = run(text)
    assert any("before" in f and "not finite" in f for f in failures), failures


def test_infinite_qmax_fails():
    text = log() + line(6.0, 1, qmax="Infinity", refresh=6.0) + "\n"
    failures, _ = run(text)
    assert any("qmax" in f and "not finite" in f for f in failures), failures


def test_increment_inconsistent_with_masses_fails():
    # the increment is summed column by column, independently of the two totals
    text = log() + line(6.0, 1, before=1.0e6, after=1.0e6 + 1.0e-3, increment=0.0, rel=0.0, refresh=6.0) + "\n"
    failures, _ = run(text)
    assert any("after - before" in f for f in failures), failures


def test_absent_gas_passes():
    # before lightning starts, NO is zero everywhere: before = after = increment = 0
    text = log() + line(6.0, 1, before=0.0, after=0.0, increment=0.0, rel=0.0, qmax=0.0, refresh=6.0) + "\n"
    failures, _ = run(text)
    assert failures == [], failures


def test_no_lines_fails():
    failures, _ = run("nothing here\n")
    assert failures, "an empty log must fail"


def test_census_lines_are_parsed():
    rows = ctb.parse_census(census(720.0, refresh=0.0, columns=40962, deep=310, shallow=1205, midlevel=17,
                                   closed=4) + "\n" + line(720.0, 1, process="CU") + "\n")
    assert rows == [{"t": 720.0, "refresh": 0.0, "columns": 40962, "deep": 310, "shallow": 1205, "midlevel": 17,
                     "closed": 4}], rows
    assert ctb.parse_census(census(0.0) + " inactive_ranks=2\n")[0]["inactive_ranks"] == 2


def test_census_is_not_a_budget_line():
    assert ctb.parse(census(0.0, deep=1) + "\n") == []


def test_cu_log_with_census_passes():
    failures, summary = run(cu_log(), "--process", "CU", "--expect-gases", "3", "--expect-steps", "3", "--dt", "720",
                            "--expect-types", "--max-closed", "0")
    assert failures == [], failures
    assert summary["census"]["lines"] == 3 and summary["census"]["max_closed"] == 0, summary
    assert summary["census"]["max"] == {"deep": 3, "shallow": 1, "midlevel": 2}, summary
    assert summary["census"]["columns"] == [40962], summary


def test_cu_step_without_census_fails():
    text = "\n".join(l for l in cu_log().splitlines() if "census" not in l or "t=7.2" not in l) + "\n"
    failures, _ = run(text, "--process", "CU")
    assert any("census" in f and "t=720" in f for f in failures), failures


def test_two_census_lines_in_one_step_fail():
    failures, _ = run(cu_log() + census(0.0, deep=1) + "\n", "--process", "CU")
    assert any("census" in f and "t=0" in f for f in failures), failures


def test_census_at_a_time_without_cu_budget_lines_fails():
    # a census line at t = 2160, after the last step with CU budget lines (t = 1440)
    failures, _ = run(cu_log() + census(2160.0, deep=1) + "\n", "--process", "CU")
    assert failures == ["t=2160: a census line at a time with no CU budget lines"], failures


def test_census_ignored_for_pbl():
    text = log() + census(0.0, deep=1) + "\n"
    failures, _ = run(text, "--expect-gases", "3", "--expect-steps", "3")
    assert failures == [], failures


def test_type_never_seen_fails():
    # mid-level convection is never active in the run
    failures, _ = run(cu_log(types=((3, 1, 0),) * 3), "--process", "CU", "--expect-types")
    assert any("mid-level" in f for f in failures), failures
    assert not any("deep" in f or "shallow" in f for f in failures), failures


def test_type_seen_in_one_step_passes():
    failures, _ = run(cu_log(types=((3, 1, 0), (2, 0, 1), (4, 2, 0))), "--process", "CU", "--expect-types")
    assert failures == [], failures


def test_types_not_expected_by_default():
    failures, _ = run(cu_log(types=((0, 0, 0),) * 3), "--process", "CU")
    assert failures == [], failures


def test_closed_over_the_limit_fails():
    failures, _ = run(cu_log(closed=(0, 3, 1)), "--process", "CU", "--max-closed", "2")
    assert any("closed" in f and "t=720" in f for f in failures), failures
    assert len([f for f in failures if "closed" in f]) == 1, failures


def test_closed_at_the_limit_passes():
    failures, _ = run(cu_log(closed=(0, 2, 1)), "--process", "CU", "--max-closed", "2")
    assert failures == [], failures


def test_census_options_without_census_lines_fail():
    text = "\n".join(l for l in cu_log().splitlines() if "census" not in l) + "\n"
    for option in (["--expect-types"], ["--max-closed", "0"]):
        failures, _ = run(text, "--process", "CU", *option)
        assert any(option[0] in f and "no CU census lines" in f for f in failures), (option, failures)


def test_census_options_need_process_cu():
    failures, _ = run(log() + census(0.0, deep=1) + "\n", "--expect-types")
    assert any("--process CU" in f for f in failures), failures


def test_main_writes_the_census_to_json():
    with tempfile.TemporaryDirectory() as tmp:
        path, out = Path(tmp) / "log.atmosphere.0000.out", Path(tmp) / "budget.json"
        path.write_text(cu_log(closed=(0, 1, 0)))
        assert ctb.main([str(path), "--process", "CU", "--expect-types", "--max-closed", "1", "--json", str(out)]) == 0
        summary = json.loads(out.read_text())
        assert summary["census"]["max_closed"] == 1 and summary["failures"] == [], summary
        assert ctb.main([str(path), "--process", "CU", "--max-closed", "0"]) == 1


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
    print(f"test_check_transport_budget: {len(tests)} passed")
