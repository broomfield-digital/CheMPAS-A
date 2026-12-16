#!/usr/bin/env python3
"""Self-test for columns/ntiedtke_reference.py (plain asserts; run: python test_ntiedtke_reference.py).

The adapter is checked on the hand exports of the Fortran adapter's unit test (unit/test_cu_gas.F90), with
the expected values worked by hand there; the 50-digit decimal kernel on two plume fixtures of
make_plume_fixtures.py (exact rational references); the reader on a capture written here as the model double
writes it; and the cloud-base search on ramps built as new Tiedtke builds them.
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here / "columns"))
import ntiedtke_reference as nr  # noqa: E402

NAN = float("nan")


def hand_export():
    """New Tiedtke's exports as the wrapper gives them (k = 1 at the ground; fluxes and plume water on the top
    face of layer k, the updraft's detrainment in layer k, the downdraft's in layer k+1). Dry: an updraft from
    the ground to the top face of layer 4 and a downdraft from the top face of layer 3."""
    return dict(mfu=[2.0, 3.0, 2.5, 1.5, 0.0, 0.0], mfd=[-0.5, -1.0, -0.75, 0.0, 0.0, 0.0],
                du=[0.0, 0.0, 1.0, 1.0, 1.5, 0.0], dd=[0.75, 0.25, 0.0, 0.0, 0.0, 0.0],
                qtu=[0.0] * 6, qtd=[0.0] * 6, qv=[0.0] * 6)


MU_DRY = [0.0, 2.0, 3.0, 2.5, 1.5, 0.0, 0.0]
DU_DRY = [0.0, 0.0, 1.0, 1.0, 1.5, 0.0]
ND_DRY = [0.0, 0.5, 1.0, 0.75, 0.0, 0.0, 0.0]
DD_DRY = [0.5, 0.75, 0.25, 0.0, 0.0, 0.0]
EU_DRY = [2.0, 1.0, 0.5, 0.0, 0.0, 0.0]
ED_DRY = [0.0, 0.25, 0.5, 0.75, 0.0, 0.0]


def zero_water_export():
    """The dry hand export's fluxes and detrainment with zero plume water on the updraft's faces 2 and 3 (k = 1, 2)
    and on the downdraft's face 3 (k = 2), water 1/64 on the plumes' other faces with flux, and qv 1/8, 1/4, 1/16,
    1/32 in layers 1 to 4."""
    e = hand_export()
    e["qtu"] = [0.0, 0.0, 1 / 64, 1 / 64, 0.0, 0.0]
    e["qtd"] = [1 / 64, 0.0, 1 / 64, 0.0, 0.0, 0.0]
    e["qv"] = [1 / 8, 1 / 4, 1 / 16, 1 / 32, 0.0, 0.0]
    return e


# the expected values of the zero-water export, worked by hand in unit/test_cu_gas.F90
MU_ZERO = [0.0, 16 / 9, 12 / 5, 315 / 128, 189 / 128, 0.0, 0.0]
DU_ZERO = [0.0, 8 / 45, 63 / 64, 63 / 64, 189 / 128, 0.0]
EU_ZERO = [16 / 9, 4 / 5, 669 / 640, 0.0, 0.0, 0.0]
ND_ZERO = [0.0, 63 / 128, 16 / 17, 189 / 256, 0.0, 0.0, 0.0]
DD_ZERO = [63 / 128, 189 / 256, 189 / 256 - 8 / 17, 0.0, 0.0, 0.0]
ED_ZERO = [0.0, 63 / 128 - 16 / 17 + 189 / 256, 8 / 17, 189 / 256, 0.0, 0.0]


def floats(values):
    return [float(v) for v in values]


def adapt(export):
    return nr.adapt(export["mfu"], export["mfd"], export["du"], export["dd"], export["qtu"], export["qtd"],
                    export["qv"])


def rejected(p):
    return (not p.ok and p.nclosed == 0 and all(v == 0 for v in p.Mu + p.Du + p.Nd + p.Dd)
            and len(p.Mu) == len(p.Nd) and len(p.Du) == len(p.Dd))


def test_dry_hand_export_is_exact():
    p = adapt(hand_export())
    assert p.ok and p.nclosed == 0
    assert floats(p.Mu) == MU_DRY and floats(p.Du) == DU_DRY
    assert floats(p.Nd) == ND_DRY and floats(p.Dd) == DD_DRY and p.Dd[0] == p.Nd[1]
    op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
    assert op.ok and floats(op.Eu) == EU_DRY and floats(op.Ed) == ED_DRY


def test_one_humidity_in_both_conventions():
    e = hand_export()
    e["qv"] = [0.02] * 6
    e["qtu"] = [0.02 / 1.02] * 6
    e["qtd"] = [0.02 / 1.02] * 6
    p = adapt(e)
    tol = 1e-15 * 3.0 / 1.02
    assert p.ok and p.nclosed == 0
    for got, dry in ((p.Mu, MU_DRY), (p.Du, DU_DRY), (p.Nd, ND_DRY), (p.Dd, DD_DRY)):
        assert all(abs(float(g) - d / 1.02) <= tol for g, d in zip(got, dry))


def test_plume_water_changing_between_faces():
    e = dict(mfu=[2.0, 2.0, 1.0, 0.0, 0.0, 0.0], du=[0.0, 0.0, 1.0, 1.0, 0.0, 0.0],
             qtu=[0.0, 1 / 32, 1 / 64, 0.5, 0.5, 0.5], mfd=[-0.5, -1.0, -1.0, 0.0, 0.0, 0.0],
             dd=[0.5, 0.0, 0.0, 0.0, 0.0, 0.0], qtd=[1 / 64, 1 / 32, 0.0, 0.5, 0.5, 0.5], qv=[0.0] * 6)
    p = adapt(e)
    assert p.ok and p.nclosed == 0
    assert floats(p.Mu) == [0.0, 2.0, 31 / 16, 63 / 64, 0.0, 0.0, 0.0]
    assert floats(p.Nd) == [0.0, 63 / 128, 31 / 32, 1.0, 0.0, 0.0, 0.0]
    assert floats(p.Du) == [0.0, 1 / 16, 63 / 64, 63 / 64, 0.0, 0.0]
    assert floats(p.Dd) == [63 / 128, 63 / 128, 1 / 32, 0.0, 0.0, 0.0]
    op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
    assert op.ok and floats(op.Eu) == [2.0, 0.0, 1 / 32, 0.0, 0.0, 0.0]
    assert floats(op.Ed) == [0.0, 1 / 64, 0.0, 1.0, 0.0, 0.0]


def test_updraft_moister_than_the_air_it_entrains():
    e = hand_export()
    e["qv"][0] = 0.25
    e["qtu"][0] = 0.25
    p = adapt(e)
    assert p.ok and p.nclosed == 0 and float(p.Mu[1]) == 1.5 and abs(float(p.Du[0]) - 0.1) <= 1e-15
    op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
    assert op.ok and abs(float(op.Eu[0]) - 1.6) <= 1e-15


def within(got, expected):
    """Each value within 1e-15 of the hand export's largest moist flux, 3."""
    return len(got) == len(expected) and all(abs(float(g) - e) <= 1e-15 * 3.0 for g, e in zip(got, expected))


def exact(got, expected, indices):
    """The values at these 1-based indices equal the expected ones exactly."""
    return all(float(got[i - 1]) == expected[i - 1] for i in indices)


def test_zero_plume_water_on_a_face_with_flux_takes_the_layer_the_air_leaves():
    # the updraft's faces 2 and 3 take fe of layers 1 and 2, the downdraft's face 3 fe of layer 3; values that
    # do not depend on fe are exact
    p = adapt(zero_water_export())
    assert p.ok and p.nclosed == 0
    assert within(p.Mu, MU_ZERO) and exact(p.Mu, MU_ZERO, [1, 4, 5, 6, 7])
    assert within(p.Du, DU_ZERO) and exact(p.Du, DU_ZERO, [1, 3, 4, 5, 6])
    assert within(p.Nd, ND_ZERO) and exact(p.Nd, ND_ZERO, [1, 2, 4, 5, 6, 7])
    assert within(p.Dd, DD_ZERO) and exact(p.Dd, DD_ZERO, [1, 2, 4, 5, 6])
    op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
    assert op.ok and within(op.Eu, EU_ZERO) and exact(op.Eu, EU_ZERO, [4, 5, 6])
    assert within(op.Ed, ED_ZERO) and exact(op.Ed, ED_ZERO, [1, 4, 5, 6])


def test_plume_water_of_1e_300_is_plume_water():
    # on the updraft's face 3 and the downdraft's face 3 the dry fraction is 1 - 1e-300, which rounds to 1; face 2
    # still has zero updraft water
    e = zero_water_export()
    e["qtu"][1] = 1e-300
    e["qtd"][1] = 1e-300
    p = adapt(e)
    assert p.ok and p.nclosed == 0 and float(p.Mu[2]) == 3.0 and float(p.Nd[2]) == 1.0
    assert within(p.Mu[1:2], MU_ZERO[1:2])


def test_downdraft_ending_at_the_lowest_half_level_closes():
    e = hand_export()
    e["dd"][0] = 0.25
    p = adapt(e)
    assert p.ok and p.nclosed == 1 and p.closed_up == [] and [k for k, _ in p.closed_down] == [2]
    assert float(p.closed_down[0][1]) == 0.25
    assert floats(p.Mu) == MU_DRY and floats(p.Du) == DU_DRY and floats(p.Nd) == ND_DRY
    assert floats(p.Dd) == [0.5, 0.5, 0.25, 0.0, 0.0, 0.0]
    op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
    assert op.ok and floats(op.Ed) == [0.0, 0.0, 0.5, 0.75, 0.0, 0.0]
    # a raise of 2**-52, below 1e-12 times the largest flux 3, is made but not counted
    e["dd"][0] = 0.5 - 2.0 ** -52
    p = adapt(e)
    assert p.ok and p.nclosed == 0 and float(p.Dd[1]) == 0.5
    # and in the updraft: layer 3 loses 1/2 of flux, so a detrainment 2**-52 short is raised, not counted
    e = hand_export()
    e["du"][2] = 0.5 - 2.0 ** -52
    p = adapt(e)
    assert p.ok and p.nclosed == 0 and float(p.Du[2]) == 0.5
    e["du"][2] = 0.25
    p = adapt(e)
    assert p.ok and p.nclosed == 1 and p.closed_up == [(3, 0.25)] and float(p.Du[2]) == 0.5


def test_updraft_detrainment_one_layer_up_closes_two_layers_and_fails_continuity():
    e = hand_export()
    e["du"] = [0.0] + e["du"][:-1]
    p = adapt(e)
    assert p.ok and p.nclosed == 2 and [k for k, _ in p.closed_up] == [3, 5] and p.closed_down == []
    assert p.Du[5] > 0 and p.Mu[5] == 0 and p.Mu[6] == 0
    op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
    assert not op.ok and "outside" in op.reason and all(v == 0 for v in op.Eu + op.Ed)


def test_nan_plume_water_only_where_there_is_no_flux():
    e = hand_export()
    e["qtu"][4:6] = [NAN, NAN]
    e["qtd"][3:6] = [NAN, NAN, NAN]
    p = adapt(e)
    assert p.ok and p.nclosed == 0 and floats(p.Mu) == MU_DRY and floats(p.Du) == DU_DRY
    assert floats(p.Nd) == ND_DRY and floats(p.Dd) == DD_DRY
    for key in ("qtu", "qtd"):
        e = hand_export()
        e[key][1] = NAN
        assert rejected(adapt(e)), key
    e = dict(mfu=[0.0] * 6, mfd=[0.0] * 6, du=[0.0] * 6, dd=[0.0] * 6, qtu=[NAN] * 6, qtd=[NAN] * 6,
             qv=[0.01] * 6)
    p = adapt(e)
    assert p.ok and p.nclosed == 0 and all(v == 0 for v in p.Mu + p.Du + p.Nd + p.Dd)


def test_every_rejection_gives_zero_outputs():
    e = hand_export()
    e["qv"] = e["qv"][:-1]
    assert rejected(adapt(e))
    cases = [("mfu", 1, NAN), ("mfd", 1, -math.inf), ("du", 2, NAN), ("dd", 0, math.inf), ("qv", 3, NAN),
             ("mfu", 1, -1.0), ("mfd", 1, 1.0), ("du", 2, -1.0), ("dd", 1, -0.25), ("qv", 0, -1e-3),
             ("mfu", 5, 1.0), ("mfd", 5, -1.0), ("dd", 5, 1.0), ("qtu", 2, -1e-3), ("qtu", 0, 1.0),
             ("qtd", 2, -1e-3), ("qtd", 0, 1.0)]
    for key, k, value in cases:
        e = hand_export()
        e[key][k] = value
        p = adapt(e)
        assert rejected(p) and p.reason, (key, k, value)


def read_plume_fixture(path):
    lines = path.read_text().splitlines()
    nz, nt, nup, ndown, nsub = (int(v) for v in lines[1].split())
    rows = [np.array([float(v) for v in line.split()]) for line in lines[2:]]
    dt, m_d = rows[0][0], rows[1]
    rows = rows[2:]
    Mu, Du = rows[:nup], rows[nup:2 * nup]
    rows = rows[2 * nup:]
    Nd, Dd = rows[:ndown], rows[ndown:2 * ndown]
    rows = rows[2 * ndown:]
    assert len(rows) == 2 * nt and all(r.size == nz for r in rows)
    return dt, m_d, list(zip(Mu, Du)), list(zip(Nd, Dd)), np.array(rows[:nt]), np.array(rows[nt:]), nsub


def plumes_with_entrainment(m_d, ups, downs):
    """(M, E) of each plume of a plume fixture, the entrainment by continuity."""
    nz = m_d.size
    zero_n, zero_d = [0.0] * (nz + 1), [0.0] * nz
    up = []
    for M, D in ups:
        op = nr.entrainment(list(M), list(D), zero_n, zero_d)
        assert op.ok
        up.append((list(M), op.Eu))
    down = []
    for N, D in downs:
        op = nr.entrainment(zero_n, zero_d, list(N), list(D))
        assert op.ok
        down.append((list(N), op.Ed))
    return up, down


def test_decimal_kernel_reproduces_exact_plume_fixtures():
    for name in ("updown", "courant"):
        dt, m_d, ups, downs, q0, ref, nsub_ref = read_plume_fixture(here / "columns" / f"plume_{name}.txt")
        up, down = plumes_with_entrainment(m_d, ups, downs)
        nsub, out, courant = nr.kernel(dt, m_d, up, down, q0)
        assert nsub == nsub_ref and nsub == max(1, math.ceil(courant)), name
        assert np.array_equal(out, ref), (name, np.max(np.abs(out - ref)))
    assert nsub >= 5


def test_kernel_rejects_a_courant_number_near_an_integer():
    # an updraft rooted in layer 1 detraining all of its flux 1 in layer 2: the Courant number is exactly 1
    m_d = np.full(3, 100.0)
    up = [([0.0, 1.0, 0.0, 0.0], [1.0, 0.0, 0.0])]
    nsub, _, courant = nr.kernel(100.0, m_d, up, [], np.ones((1, 3)), check_integer=False)
    assert courant == 1 and nsub == 1 and nr.near_integer(courant)
    assert not nr.near_integer(courant + nr.Decimal("2e-6")) and nr.near_integer(courant - nr.Decimal("5e-7"))
    try:
        nr.kernel(100.0, m_d, up, [], np.ones((1, 3)))
    except ValueError:
        pass
    else:
        raise AssertionError("a Courant number of exactly 1 is not rejected")


def write_capture(path, blocks):
    """A capture file as the model double writes it: big-endian stream, per refresh a header
    (int32 ordinal, nz, ncolumns; real64 time), then per column int32 iCell, ktype and real64 arrays."""
    with open(path, "wb") as f:
        for ordinal, time, nz, columns in blocks:
            f.write(np.array([ordinal, nz, len(columns)], dtype=">i4").tobytes())
            f.write(np.array([time], dtype=">f8").tobytes())
            for icell, ktype, arrays, p in columns:
                f.write(np.array([icell, ktype], dtype=">i4").tobytes())
                f.write(np.asarray(arrays, dtype=">f8").tobytes())
                f.write(np.asarray(p, dtype=">f8").tobytes())


def test_reader_follows_the_capture_layout():
    nz = 3
    rng = np.random.default_rng(7)
    a = [rng.random((8, nz)) for _ in range(3)]
    p = [np.array([1e5, 9e4, 8e4, 7e4]) - i for i in range(3)]
    with tempfile.TemporaryDirectory() as tmp:
        write_capture(Path(tmp) / "cu_capture.0003.bin",
                      [(6, 3600.0, nz, [(11, 1, a[0], p[0]), (12, 3, a[1], p[1])]), (18, 12240.0, nz, [])])
        write_capture(Path(tmp) / "cu_capture.0000.bin", [(6, 3600.0, nz, [(5, 2, a[2], p[2])])])
        columns = nr.read_capture(tmp, dt=720.0)
        assert [(c.rank, c.ordinal, c.iCell, c.ktype) for c in columns] == [(0, 6, 5, 2), (3, 6, 11, 1),
                                                                             (3, 6, 12, 3)]
        c = columns[1]
        assert c.time == 3600.0 and c.dt == 720.0 and c.nz == nz
        for i, name in enumerate(("mfu", "mfd", "detru", "detrd", "qtu", "qtd", "qv", "m_d")):
            assert np.array_equal(getattr(c, name), a[0][i]), name
        assert np.array_equal(c.p, p[0]) and np.array_equal(columns[0].m_d, a[2][7])
        assert nr.refreshes(tmp) == {0: [(6, 3600.0, 1)], 3: [(6, 3600.0, 2), (18, 12240.0, 0)]}
        with open(Path(tmp) / "cu_capture.0000.bin", "ab") as f:
            f.write(b"\0")
        try:
            nr.read_capture(tmp, dt=720.0)
        except ValueError:
            pass
        else:
            raise AssertionError("trailing bytes are not rejected")


def ramp_column(ktype, base_face, base_flux, aloft):
    """mfu on faces 2..nz+1 (mfu(k) on face k+1) with new Tiedtke's ramp below the cloud-base face: the flux
    at face g is base_flux*((p(1) - p(g))/(p(1) - p(base)))**e, e = 2 for mid-level convection."""
    p = np.linspace(100000.0, 10000.0, 12)
    e = 2 if ktype == 3 else 1
    mfu = np.zeros(11)
    for g in range(2, base_face + 1):
        mfu[g - 2] = base_flux * ((p[0] - p[g - 1]) / (p[0] - p[base_face - 1])) ** e
    mfu[base_face - 1:base_face - 1 + len(aloft)] = aloft
    return mfu, p


def test_cloud_base_is_the_top_of_the_ramp():
    for ktype in (1, 2, 3):
        mfu, p = ramp_column(ktype, 5, 0.03, [0.035, 0.02, 0.01])
        assert nr.cloud_base(mfu, p, ktype) == (5, 0.03), ktype
    # mid-level convection rises quadratically: a linear ramp is not its ramp
    mfu, p = ramp_column(1, 5, 0.03, [0.035, 0.02])
    assert nr.cloud_base(mfu, p, 3)[0] == 2
    # cloud base on the top face of the lowest layer: no ramp below it
    mfu, p = ramp_column(3, 2, 0.01, [0.02])
    assert nr.cloud_base(mfu, p, 3) == (2, 0.01)
    assert nr.cloud_base(np.zeros(11), p, 3) == (0, 0.0)


def test_species_are_those_of_the_plume_fixtures():
    q = nr.species(12)
    lines = (here / "columns" / "plume_deep.txt").read_text().splitlines()
    nt = int(lines[1].split()[1])
    q0 = np.array([[float(v) for v in line.split()] for line in lines[-2 * nt:-nt]])
    assert np.array_equal(q, q0)
    assert nr.species(55).shape == (5, 55)


if __name__ == "__main__":
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"test_ntiedtke_reference: {len(tests)} of {len(tests)} tests passed")
