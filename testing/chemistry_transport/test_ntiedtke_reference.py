#!/usr/bin/env python3
"""Self-test for columns/ntiedtke_reference.py (plain asserts; run: python test_ntiedtke_reference.py).

The adapter is checked on the hand exports of the Fortran adapter's unit test (unit/test_cu_gas.F90), with
the expected values worked by hand there; the 50-digit decimal kernel on two plume fixtures of
make_plume_fixtures.py (exact rational references); the reader on a capture written here as the model double
writes it; and the cloud-base search on ramps built as new Tiedtke builds them. The one-step variants are
checked on hand columns whose tendencies are worked out below, switch by switch; the production variant also
against the decimal layer-budget tendency on the plume fixtures; and the scheme's indices, the cross-check step
and the adapter's other dry fractions on hand exports. A variant's switches are validated on construction.

The fixtures the Fortran unit tests read are made again here, with no capture: each columns/ntiedtke_*.txt from
the inputs it holds, by make_ntiedtke_fixtures.fixture, and columns/cuctracer_hand.txt by make_cuctracer_hand.py,
each line byte for byte. Every ntiedtke_*.txt on disk is in the case lists of both Fortran tests that read them.
"""
import math
import re
import sys
import tempfile
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here / "columns"))
import ntiedtke_reference as nr  # noqa: E402
import make_ntiedtke_fixtures as mk  # noqa: E402
import make_cuctracer_hand as mh  # noqa: E402

NAN = float("nan")
COLUMNS = here / "columns"
UNIT = here / "unit"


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


def same_plumes(p, q):
    """Two adapter results are equal in every output (exact Decimals) and in their closures."""
    return (p.ok == q.ok and p.Mu == q.Mu and p.Du == q.Du and p.Nd == q.Nd and p.Dd == q.Dd
            and p.closed_up == q.closed_up and p.closed_down == q.closed_down)


def test_detrainment_outside_the_plume_is_dropped():
    # the updraft's top face is face 5: layer 6 is two layers above it, and detru(6) = 5 there is dropped; the
    # downdraft has flux on faces 2 to 4, and detrd(4) lies in layer 5 (faces 5 and 6, neither with downdraft
    # flux; face 5 carries the updraft's), so it is dropped too
    without = adapt(hand_export())
    for key, k, value in (("du", 5, 5.0), ("dd", 3, 0.5)):
        e = hand_export()
        e[key][k] = value
        p = adapt(e)
        assert p.ok and p.nclosed == 0 and same_plumes(p, without), key
        op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
        assert op.ok and floats(op.Eu) == EU_DRY and floats(op.Ed) == ED_DRY, key


def test_updraft_detrainment_one_layer_up_shows_only_as_two_closures():
    # the 3/2 exported in layer 6 touches no face with updraft flux and is dropped; layers 3 and 5 close
    e = hand_export()
    e["du"] = [0.0] + e["du"][:-1]
    p = adapt(e)
    assert p.ok and p.nclosed == 2 and [k for k, _ in p.closed_up] == [3, 5] and p.closed_down == []
    assert p.Du[5] == 0 and p.Mu[5] == 0 and p.Mu[6] == 0
    op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
    assert op.ok


def test_scan_finds_detrainment_outside_the_plume():
    e = hand_export()
    up, down = nr.detrainment_outside(e["mfu"], e["mfd"], e["du"], e["dd"])
    assert not up.any() and not down.any()          # layer 5 touches the updraft's top face, face 5
    e["du"][5] = 5.0
    e["dd"][3] = 0.5
    up, down = nr.detrainment_outside(e["mfu"], e["mfd"], e["du"], e["dd"])
    assert up.tolist() == [0.0] * 5 + [5.0] and down.tolist() == [0.0] * 4 + [0.5, 0.0]
    # below a plume: a downdraft with flux on face 4 only, whose detrd(1) lies in layer 2 (faces 2 and 3)
    below = dict(hand_export(), mfd=[0.0, 0.0, -1.0, 0.0, 0.0, 0.0], dd=[0.25, 0.0, 0.0, 0.0, 0.0, 0.0])
    # leading axes over columns
    columns = [hand_export(), e, below]
    up, down = nr.detrainment_outside(*(np.array([c[key] for c in columns]) for key in ("mfu", "mfd", "du", "dd")))
    assert up.shape == down.shape == (3, 6)
    assert up.tolist() == [[0.0] * 6, [0.0] * 5 + [5.0], [0.0] * 6]
    assert down.tolist() == [[0.0] * 6, [0.0] * 4 + [0.5, 0.0], [0.0, 0.25] + [0.0] * 4]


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


# ---------------------------------------------------------------- other dry fractions, reconciliation

def adapt_with(export, fractions):
    return nr.adapt(export["mfu"], export["mfd"], export["du"], export["dd"], export["qtu"], export["qtd"],
                    export["qv"], fractions=fractions)


def test_no_conversion_gives_the_moist_numbers():
    p = adapt_with(zero_water_export(), "none")
    assert p.ok and p.nclosed == 0
    assert floats(p.Mu) == MU_DRY and floats(p.Du) == DU_DRY and floats(p.Nd) == ND_DRY and floats(p.Dd) == DD_DRY


def test_environment_only_and_mixing_ratio_fractions():
    # environment only: every plume face takes fe of the layer the air leaves, fe = 8/9, 4/5, 16/17, 32/33 in
    # layers 1 to 4; the misreading: 1/(1+qt) = 64/65 where the plume water is 1/64, fe where it is zero
    p = adapt_with(zero_water_export(), "environment")
    assert p.ok and within(p.Mu, [0.0, 16 / 9, 12 / 5, 40 / 17, 16 / 11, 0.0, 0.0])
    assert within(p.Nd, [0.0, 2 / 5, 16 / 17, 8 / 11, 0.0, 0.0, 0.0])
    p = adapt_with(zero_water_export(), "mixing_ratio")
    assert p.ok and within(p.Mu, [0.0, 16 / 9, 12 / 5, 32 / 13, 96 / 65, 0.0, 0.0])
    assert within(p.Nd, [0.0, 32 / 65, 16 / 17, 48 / 65, 0.0, 0.0, 0.0])
    for name in ("plume", "none", "environment", "mixing_ratio"):
        assert nr.entrainment(*(adapt_with(zero_water_export(), name).__dict__[k]
                                for k in ("Mu", "Du", "Nd", "Dd"))).ok, name
    try:
        adapt_with(zero_water_export(), "moist")
    except ValueError:
        pass
    else:
        raise AssertionError("an unknown dry fraction is not rejected")


def test_reconciliation_terms_are_recorded():
    # X(k) = fe*Em - fo*Dm - (dry flux change): a positive X raises the dry detrainment, a negative one the dry
    # entrainment, so the dry entrainment by continuity is fe*Em + max(0, -X). Updraft layer 2:
    # 4/5 - (12/5 - 16/9) = 8/45 (Du = 8/45, Eu = 4/5); layer 3: Eu = 669/640 = 8/17 - X
    p = adapt(zero_water_export())
    assert within(p.reconcile_up, [0.0, 8 / 45, 8 / 17 - 669 / 640, 0.0, 0.0, 0.0])
    fe = [1.0 / (1.0 + v) for v in zero_water_export()["qv"]]
    op = nr.entrainment(p.Mu, p.Du, p.Nd, p.Dd)
    for E, Em, X in ((op.Eu, EU_DRY, p.reconcile_up), (op.Ed, ED_DRY, p.reconcile_down)):
        assert len(X) == 6 and within(E, [f * e + max(0.0, -float(x)) for f, e, x in zip(fe, Em, X)])
    dry = adapt(hand_export())
    assert all(v == 0 for v in dry.reconcile_up + dry.reconcile_down)


# ---------------------------------------------------------------- one-step variants on hand columns

def hand_fluxes(M, Du, N=None, Dd=None, m=None):
    """One column's plumes for the one-step variants: M and N on the faces, Du and Dd in the layers, the
    entrainment by continuity, and layer masses m (1 by default)."""
    M, Du = np.array([M], dtype=float), np.array([Du], dtype=float)
    nz = Du.shape[1]
    N = np.zeros((1, nz + 1)) if N is None else np.array([N], dtype=float)
    Dd = np.zeros((1, nz)) if Dd is None else np.array([Dd], dtype=float)
    m = np.ones((1, nz)) if m is None else np.array([m], dtype=float)
    return nr.Fluxes(M=M, Eu=M[:, 1:] - M[:, :-1] + Du, Du=Du, N=N, Ed=N[:, :-1] - N[:, 1:] + Dd, Dd=Dd, m=m)


def close(R, expected, tol=1e-15):
    expected = np.asarray(expected, dtype=float)
    return R.shape == expected.shape and np.all(np.abs(R - expected) <= tol * max(1.0, np.abs(expected).max()))


Q3 = np.array([[3.0, 0.0, 0.0]])
# an updraft rooted in layer 1 with flux 2 on faces 2 and 3, entraining 1 and detraining 1 in layer 2 and
# detraining 2 in layer 3; a downdraft with flux 1 on faces 2 and 3, rooted in layer 3, detraining in layer 1
UP = dict(M=[0, 2, 2, 0], Du=[0, 1, 2])
UPDOWN = dict(UP, N=[0, 1, 1, 0], Dd=[1, 0, 0])


def test_one_step_detrains_the_mixed_or_the_entering_concentration():
    # face 2 carries 3; the updraft leaves layer 2 mixed at (2*3 + 1*0)/3 = 2, or, detraining the entering 3,
    # at (2*3 + 1*0 - 1*3)/2 = 3/2: F2 = 6, F3 = 4 or 3 (subsidence carries layers 2 and 3, which hold 0)
    fl = hand_fluxes(**UP)
    assert close(nr.one_step(fl, Q3, nr.PRODUCTION), [[[-6, 2, 4]]])
    assert close(nr.one_step(fl, Q3, nr.Variant(detrain="entering")), [[[-6, 3, 3]]])


def test_one_step_starts_the_downdraft_from_a_mix():
    # the downdraft leaves layer 3 as a*2 + (1-a)*0 (the updraft on face 3 carries 2) and keeps it to face 2;
    # F2 = 6 - 2a + 3 (its compensating ascent carries layer 1 up), F3 = 4 - 2a
    fl = hand_fluxes(**UPDOWN)
    for a, expected in ((0.0, [-9, 5, 4]), (0.5, [-8, 5, 3]), (0.1, [-8.8, 5, 3.8])):
        assert close(nr.one_step(fl, Q3, nr.Variant(start=a)), [[expected]]), a


def test_one_step_compensates_a_downdraft_with_the_layer_above():
    # the net compensation on face 2, -(2 - 1), carries layer 2's 0 instead of layer 1's 3 up: F2 = 6
    fl = hand_fluxes(**UPDOWN)
    assert close(nr.one_step(fl, Q3, nr.Variant(compensate="above")), [[[-6, 2, 4]]])
    assert close(nr.one_step(fl, Q3, nr.Variant(compensate="above", start=0.5)), [[[-5, 2, 3]]])


def test_one_step_corrects_the_lowest_layer_when_it_would_go_negative():
    # R1 = -6 (layer above) or -9 (upwind) empties layer 1 within dt = 1/2 or 1/3: with dt = 1 the downdraft's
    # gas on face 2 is reset so that F2 = q1*m1/dt = 3 and layer 1 ends at exactly zero; with dt = 1/4 nothing
    fl = hand_fluxes(**UPDOWN)
    one = np.ones(1)
    for compensate in ("above", "upwind"):
        v = nr.Variant(compensate=compensate, lowest=True)
        R = nr.one_step(fl, Q3, v, dt=one)
        assert close(R, [[[-3, -1, 4]]]) and Q3[0, 0] + 1.0 * R[0, 0, 0] == 0.0, compensate
        R = nr.one_step(fl, Q3, v, dt=0.25 * one)
        assert close(R, nr.one_step(fl, Q3, nr.Variant(compensate=compensate)), 0.0), compensate
    # exactly emptied is not negative: no correction at dt = 1/2 above
    v = nr.Variant(compensate="above", lowest=True)
    assert close(nr.one_step(fl, Q3, v, dt=0.5 * one), [[[-6, 2, 4]]], 0.0)
    # without a downdraft there is nothing to correct
    assert close(nr.one_step(hand_fluxes(**UP), Q3, v, dt=one), [[[-6, 2, 4]]], 0.0)


def test_one_step_divides_by_at_least_the_least_flux():
    # an updraft of 1e-11 leaves layer 2 at 3*1e-11/1e-10 = 0.3 instead of 3 when divisions take at least 1e-10
    fl = hand_fluxes(M=[0, 1e-11, 1e-11, 0], Du=[0, 0, 1e-11])
    full, least = [[[-3e-11, 0, 3e-11]]], [[[-3e-11, 2.7e-11, 3e-12]]]
    assert close(nr.one_step(fl, Q3, nr.PRODUCTION), full, 1e-26)
    assert close(nr.one_step(fl, Q3, nr.Variant(least_flux=True)), least, 1e-26)
    assert close(nr.one_step(fl, Q3, nr.Variant(detrain="entering")), full, 1e-26)
    assert close(nr.one_step(fl, Q3, nr.Variant(detrain="entering", least_flux=True)), least, 1e-26)


def indices(ktype, kcbot, kctop, kdtop, lddraf=False):
    return nr.Indices(ktype=np.array([ktype]), kcbot=np.array([kcbot]), kctop=np.array([kctop]),
                      kdtop=np.array([kdtop]), lddraf=np.array([lddraf]))


# eight layers of mass 1 (hand) or dp/g with dp = 100 Pa (the same plumes as exports, for the Fortran test);
# half level jk, counted from the top, is face 10 - jk. An updraft rooted in layer 1 with flux 1 on faces 2 to 5,
# detraining in layer 5: its highest half level with flux is 5. A downdraft with flux 1/2 on faces 2 to 4,
# entering in layer 4 and leaving in layer 1: its highest half level with flux is 6.
MASKED_Q = np.array([[4.0, 3.0, 2.0, 1.0, 0.5, 0.25, 0.0, 0.0]])
MASKED = dict(M=[0, 1, 1, 1, 1, 0, 0, 0, 0], Du=[0, 0, 0, 0, 1, 0, 0, 0], N=[0, 0.5, 0.5, 0.5, 0, 0, 0, 0, 0],
              Dd=[0.5, 0, 0, 0, 0, 0, 0, 0])
MASKED_EXPORT = dict(mfu=[1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0], mfd=[-0.5, -0.5, -0.5, 0.0, 0.0, 0.0, 0.0, 0.0],
                     du=[0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0], dd=[0.0] * 8, qtu=[0.0] * 8, qtd=[0.0] * 8,
                     qv=[0.0] * 8)
MASKED_P = 1800.0 - 100.0 * np.arange(9)
# cuctracer's tendencies times the layer mass, worked from its Fortran below, with its indices from the fluxes
# (kcbot 8, kctop 5, kdtop 6) and with the cloud and downdraft tops one half level lower (kctop 6, kdtop 7)
MASKED_DERIVED = [-1.85, -0.5, -0.5, -0.65, 3.5, 0.0, 0.0, 0.0]
MASKED_LOWER = [-1.4, -0.5, -1.1, 3.0, 0.0, 0.0, 0.0, 0.0]


def test_one_step_masks_and_gate_as_cuctracer():
    # cuctracer (entering, start 0.1, layer above, layer mass 1, dt = 0.01: the lowest layer stays positive).
    # With the indices from the fluxes, the updraft carries 4 up from layer 1 to face 5, and the downdraft starts
    # on face 4 (half level kdtop = 6) as 0.1*4 + 0.9*1 = 1.3, kept to face 2: F2 = 4 - 0.65 - 1/2*3 = 1.85,
    # F3 = 4 - 0.65 - 1/2*2 = 2.35, F4 = 4 - 0.65 - 1/2*1 = 2.85, F5 = 4 - 0.5 = 3.5; the masks change nothing.
    fl = hand_fluxes(**MASKED)
    dt = np.array([0.01])
    unmasked = nr.Variant(detrain="entering", start=0.1, compensate="above", lowest=True, least_flux=True)
    assert close(nr.one_step(fl, MASKED_Q, unmasked, dt=dt), [[MASKED_DERIVED]])
    R = nr.one_step(fl, MASKED_Q, nr.CUCTRACER, dt=dt, ix=indices(1, 8, 5, 6, True))
    assert close(R, [[MASKED_DERIVED]])
    # One half level lower, flux lies on half levels kctop - 1 (face 5) and kdtop - 1 (face 4). cuctracer keeps
    # its fluxes there but never rebuilds the plume gas on them: zcu(kctop-1) and zcd(kdtop-1) keep their initial
    # values, the gas of the layer above (0.5 and 1), so neither plume carries gas across them net of its
    # compensation. The downdraft starts on half level kdtop (face 3) whatever flows into it, as
    # 0.1*4 + 0.9*2 = 2.2, kept to face 2: F2 = 4 - 1.1 - 1/2*3 = 1.4, F3 = 4 - 1.1 - 1/2*2 = 1.9,
    # F4 = 4 - 1/2*1 - 1/2*1 = 3, F5 = 0.5 - 0.5 = 0; layer 5, outside the masks, gets no tendency, and the
    # column conserves mass
    R = nr.one_step(fl, MASKED_Q, nr.CUCTRACER, dt=dt, ix=indices(1, 8, 6, 7, True))
    assert close(R, [[MASKED_LOWER]]) and abs(np.sum(R)) <= 1e-15
    # the same plumes as new Tiedtke's exports in its moist coordinates give these over the layer mass dp/g, the
    # tendencies the Fortran cross-check expects of cuctracer
    c = hand_column(MASKED_EXPORT, MASKED_P, (MASKED_P[:-1] - MASKED_P[1:]) / nr.GRAVITY)
    moist = nr.column_fluxes(c, coordinates="moist")
    for name in ("M", "Eu", "Du", "N", "Ed", "Dd"):
        assert np.array_equal(getattr(moist, name), getattr(fl, name)), name
    for ix, expected in (((8, 5, 6), MASKED_DERIVED), ((8, 6, 7), MASKED_LOWER)):
        R = nr.one_step(moist, MASKED_Q, nr.CUCTRACER, dt=np.ones(1), ix=indices(1, *ix, True))
        assert close(R, [[np.array(expected) * nr.GRAVITY / 100.0]]), ix
    assert nr.scheme_indices(c.mfu, c.mfd, c.p, 1).kctop[0] == 5
    # cuctracer reads values it never set where the cloud top is at half level 3 or above: not reproduced
    try:
        nr.one_step(fl, MASKED_Q, nr.CUCTRACER, dt=dt, ix=indices(1, 8, 3, 6, True))
    except ValueError:
        pass
    else:
        raise AssertionError("kctop = 3 is not rejected")
    # the gate: only ktype 1 and 2 with kcbot - kctop >= 1
    gate = nr.Variant(gate=True)
    base = nr.one_step(fl, MASKED_Q, nr.PRODUCTION)
    assert close(nr.one_step(fl, MASKED_Q, gate, ix=indices(1, 7, 5, 6, True)), base, 0.0)
    for ktype, kcbot in ((3, 7), (1, 5), (2, 4)):
        assert np.all(nr.one_step(fl, MASKED_Q, gate, ix=indices(ktype, kcbot, 5, 6, True)) == 0.0), (ktype, kcbot)


def test_one_step_variants_conserve_and_keep_a_uniform_gas():
    # eight layers with both plumes (cloud top on half level 5, downdraft top on half level 6) and uneven layer
    # masses, every combination of switches
    fl = hand_fluxes(M=[0, 0.4, 0.7, 0.9, 0.5, 0, 0, 0, 0], Du=[0.0, 0.1, 0.2, 0.6, 0.5, 0, 0, 0],
                     N=[0, 0.2, 0.3, 0.35, 0, 0, 0, 0, 0], Dd=[0.2, 0.15, 0.1, 0, 0, 0, 0, 0],
                     m=[3.0, 2.0, 2.5, 1.5, 4.0, 5.0, 6.0, 7.0])
    assert np.all(fl.Eu >= 0) and np.all(fl.Ed >= 0) and fl.Ed[0, 1] > 0
    ix = indices(1, 7, 5, 6, lddraf=True)
    q = np.vstack([np.array([5.0, 2.5, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]), np.full(8, 3.0), np.zeros(8)])
    for detrain in ("mixed", "entering"):
        for start in (0.0, 0.1, 0.5):
            for compensate in ("upwind", "above"):
                for flags in ({}, dict(lowest=True), dict(least_flux=True), dict(masks=True, gate=True)):
                    v = nr.Variant(detrain=detrain, start=start, compensate=compensate, **flags)
                    R = nr.one_step(fl, q, v, dt=np.array([0.5]), ix=ix)
                    assert abs(np.sum(fl.m[0] * R[0, 0])) <= 1e-15 * np.sum(fl.m[0] * np.abs(R[0, 0])), v
                    assert np.all(np.abs(R[0, 1]) <= 1e-15 * 3.0) and np.all(R[0, 2] == 0.0), v


def test_production_variant_is_the_layer_budget_tendency():
    # the plume fixtures with one updraft and at most one downdraft
    for name in ("updown", "courant", "deep", "midlevel"):
        dt, m_d, ups, downs, q0, _, _ = read_plume_fixture(here / "columns" / f"plume_{name}.txt")
        up, down = plumes_with_entrainment(m_d, ups, downs)
        ref = nr.tendency(m_d, up, down, q0)
        M, Eu = (np.array([[float(v) for v in a]]) for a in up[0])
        N, Ed = ((np.array([[float(v) for v in a]]) for a in down[0]) if down else
                 (np.zeros_like(M), np.zeros_like(Eu)))
        fl = nr.Fluxes(M=M, Eu=Eu, Du=M[:, :-1] + Eu - M[:, 1:], N=N, Ed=Ed, Dd=N[:, 1:] + Ed - N[:, :-1],
                       m=np.array([m_d]))
        R = nr.one_step(fl, q0, nr.PRODUCTION)[0]
        assert np.max(np.abs(R - ref)) <= 1e-15 * np.max(np.abs(ref)), name


# ---------------------------------------------------------------- one captured column for the variants

def hand_column(export, p, m_d, ktype=1):
    nz = len(export["mfu"])
    return nr.Column(rank=0, ordinal=1, time=0.0, iCell=1, ktype=ktype, dt=720.0,
                     mfu=np.array(export["mfu"], dtype=float), mfd=np.array(export["mfd"], dtype=float),
                     detru=np.array(export["du"], dtype=float), detrd=np.array(export["dd"], dtype=float),
                     qtu=np.array(export["qtu"], dtype=float), qtd=np.array(export["qtd"], dtype=float),
                     qv=np.array(export["qv"], dtype=float), m_d=np.array(m_d, dtype=float),
                     p=np.array(p, dtype=float))


def test_variant_rejects_an_unknown_switch_value():
    for bad in (dict(detrain="entered"), dict(compensate="below"), dict(start=1.5), dict(start=-0.1),
                dict(start="0.1"), dict(start=True), dict(gate=1), dict(masks="yes"), dict(lowest=None),
                dict(least_flux=0.0)):
        try:
            nr.Variant(**bad)
        except ValueError:
            continue
        raise AssertionError(f"Variant({bad}) did not raise")
    for name in ("coordinates", "fractions"):
        try:
            nr.Variant(**{name: "moist"})
        except TypeError:
            continue
        raise AssertionError(f"Variant has a switch {name} that one_step does not read")
    assert nr.Variant(start=1) == nr.Variant(start=1.0) and nr.CUCTRACER.start == 0.1


def test_column_fluxes_in_dry_and_moist_coordinates():
    e = zero_water_export()
    p = np.array([1e5, 9e4, 8e4, 7e4, 6e4, 5e4, 4e4])
    m_d = (p[:-1] - p[1:]) / nr.GRAVITY / (1.0 + np.array(e["qv"]))
    c = hand_column(e, p, m_d)
    dry = nr.column_fluxes(c)
    pl = adapt(e)
    op = nr.entrainment(pl.Mu, pl.Du, pl.Nd, pl.Dd)
    for got, want in ((dry.M, pl.Mu), (dry.Du, pl.Du), (dry.N, pl.Nd), (dry.Dd, pl.Dd), (dry.Eu, op.Eu),
                      (dry.Ed, op.Ed)):
        assert got.shape == (1, len(want)) and floats(want) == got[0].tolist()
    assert np.array_equal(dry.m[0], m_d)
    moist = nr.column_fluxes(c, coordinates="moist")
    assert moist.M[0].tolist() == [0.0, 2.0, 3.0, 2.5, 1.5, 0.0, 0.0]
    assert moist.N[0].tolist() == [0.0, 0.5, 1.0, 0.75, 0.0, 0.0, 0.0]
    assert moist.Du[0].tolist() == e["du"] and moist.Dd[0].tolist() == [0.5, 0.75, 0.25, 0.0, 0.0, 0.0]
    assert moist.Eu[0].tolist() == EU_DRY and moist.Ed[0].tolist() == ED_DRY
    assert np.array_equal(moist.m[0], (p[:-1] - p[1:]) / nr.GRAVITY)
    # no closure in the scheme's own coordinates: a detrainment short of what the flux loses stays short
    e["du"][2] = 0.25
    moist = nr.column_fluxes(hand_column(e, p, m_d), coordinates="moist")
    assert moist.Du[0, 2] == 0.25 and moist.Eu[0, 2] == -0.25


def test_scheme_indices_from_the_fluxes():
    # 11 layers, half level jk (from the top) = face 13 - jk: cloud base on face 5 (kcbot = 8), the highest
    # updraft flux on face 8 (export index 7, kctop = 5); a downdraft with flux on faces 2 to 4 (kdtop = 9);
    # none in the second column (kdtop = klev + 1 = 12, the scheme's value without a downdraft)
    mfu, p = ramp_column(1, 5, 0.03, [0.035, 0.02, 0.01])
    mfd = np.zeros(11)
    mfd[:3] = [-0.01, -0.02, -0.015]
    ix = nr.scheme_indices(mfu, mfd, p, 1)
    assert (ix.ktype[0], ix.kcbot[0], ix.kctop[0], ix.kdtop[0], bool(ix.lddraf[0])) == (1, 8, 5, 9, True)
    ix = nr.scheme_indices(mfu, np.zeros(11), p, 2)
    assert (ix.kcbot[0], ix.kctop[0], ix.kdtop[0], bool(ix.lddraf[0])) == (8, 5, 12, False)
    both = nr.Indices.stack([nr.scheme_indices(mfu, mfd, p, 1), ix])
    assert both.kctop.tolist() == [5, 5] and both.lddraf.tolist() == [True, False]


def test_cross_check_step():
    # the model step divided by the least whole number that brings the Courant number to 0.5 or less
    assert nr.cross_check_step(0.3, 720.0) == (720.0, 1)
    assert nr.cross_check_step(0.5, 720.0) == (720.0, 1)
    assert nr.cross_check_step(1.3, 720.0) == (240.0, 3)
    assert nr.cross_check_step(2.5, 720.0) == (144.0, 5)
    # cuctracer's own limit: the updraft flux on half level jk over the mass of the layer above it, from kctop
    mfu = np.array([1.0, 2.0, 0.5, 0.0])
    p = np.array([1e5, 9e4, 8e4, 7e4, 6e4])
    assert nr.moist_courant(mfu, p, 10.0, 2) == max(1.0, 2.0, 0.5) * nr.GRAVITY * 10.0 / 1e4
    assert nr.moist_courant(mfu, p, 10.0, 3) == max(1.0, 2.0) * nr.GRAVITY * 10.0 / 1e4


def regenerated_rows(path):
    """[(line number, stored, regenerated)] of the lines of a new Tiedtke fixture that make_ntiedtke_fixtures.fixture
    does not give again, byte for byte, from the inputs the fixture holds (adapter, analysis with nsub and the
    nclosed token, reference rows, and the cross-check: dt_x, indices, production and variant tendencies)."""
    text = path.read_text()
    name, rule, column = mk.parse_fixture(text)
    assert path.name == f"ntiedtke_{name}.txt", (path.name, name)
    stored, again = text.split("\n"), mk.fixture(name, rule, column)[0].split("\n")
    rows = [(i + 1, a, b) for i, (a, b) in enumerate(zip(stored, again)) if a != b]
    n = min(len(stored), len(again))
    rows += [(i + 1, a, "") for i, a in enumerate(stored[n:], n)] + [(i + 1, "", b) for i, b in enumerate(again[n:], n)]
    return rows


def test_fixtures_regenerate_from_their_inputs():
    paths = sorted(COLUMNS.glob("ntiedtke_*.txt"))
    assert paths, COLUMNS
    for path in paths:
        rows = regenerated_rows(path)
        assert not rows, (path.name, [(line, a[:60], b[:60]) for line, a, b in rows[:3]])


def test_cuctracer_hand_columns_regenerate():
    # the hand columns of unit/test_cu_ctracer_reference.F90, written again (the script checks each branch runs)
    stored, again = (COLUMNS / "cuctracer_hand.txt").read_text().split("\n"), mh.text().split("\n")
    rows = [(i + 1, a[:60], b[:60]) for i, (a, b) in enumerate(zip(stored, again)) if a != b]
    assert len(stored) == len(again) and not rows, (len(stored), len(again), rows[:3])


def fortran_cases(source):
    """The names in the case list `cases(N) = [character(len=...) :: '...', ...]` of a Fortran unit test, and N."""
    found = re.search(r"cases\((\d+)\)\s*=\s*\[character\(len=\d+\)\s*::(.*?)\]", source.read_text(), re.S)
    assert found, source.name
    return int(found[1]), re.findall(r"'([^']+)'", found[2])


def test_every_fixture_on_disk_is_listed_in_the_fortran_tests():
    on_disk = sorted(path.stem[len("ntiedtke_"):] for path in COLUMNS.glob("ntiedtke_*.txt"))
    assert on_disk
    for source in (UNIT / "test_cu_ntiedtke_column.F90", UNIT / "test_cu_ctracer_reference.F90"):
        n, listed = fortran_cases(source)
        assert n == len(listed) and sorted(listed) == on_disk, (source.name, on_disk, listed)


if __name__ == "__main__":
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"test_ntiedtke_reference: {len(tests)} of {len(tests)} tests passed")
