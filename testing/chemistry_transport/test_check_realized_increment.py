#!/usr/bin/env python3
"""Self-test for check_realized_increment.py's convective prediction (plain asserts)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_realized_increment as cri  # noqa: E402

COLUMNS = Path(__file__).resolve().parent / "columns"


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


if __name__ == "__main__":
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"test_check_realized_increment: {len(tests)} of {len(tests)} tests passed")
