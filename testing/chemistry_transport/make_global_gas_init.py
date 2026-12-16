#!/usr/bin/env python3
"""Give a global MPAS init file MICM gas profiles for convective transport.

Copies SOURCE_INIT to OUTPUT_INIT and creates or overwrites qNO, qNO2 and qO3
(Time, nCells, nVertLevels) in the copy, horizontally uniform in z, the layer
mid-height above the local surface from zgrid:

  qNO   2e-9 * exp(-z / 1500 m) + 1e-12 kg/kg   (rich near the ground)
  qNO2  1e-9 kg/kg                              (uniform)
  qO3   3e-8 * exp(z / 7000 m) kg/kg            (rich aloft)

--zero GAS writes zeros for that gas (the MICM species NO, NO2 or O3, or the
variable qNO, qNO2 or qO3). OUTPUT_INIT must not exist; SOURCE_INIT must be
double precision. Used by prepare_global_120km.sh for the 120-km case of the
convective gas transport stage (#41).

Usage: make_global_gas_init.py SOURCE_INIT OUTPUT_INIT [--zero GAS]
       make_global_gas_init.py --self-test
"""
import argparse
import os
import shutil
import sys

import numpy as np
from netCDF4 import Dataset

GASES = ("qNO", "qNO2", "qO3")
LONG_NAMES = {"qNO": "nitric_oxide", "qNO2": "nitrogen_dioxide", "qO3": "ozone"}


def gas_profiles(z):
    """Gas mixing ratios [kg/kg] at layer mid-heights z [m] above the local surface."""
    return {
        "qNO": 2.0e-9 * np.exp(-z / 1500.0) + 1.0e-12,
        "qNO2": np.full_like(z, 1.0e-9),
        "qO3": 3.0e-8 * np.exp(z / 7000.0),
    }


def gas_variable(gas):
    """The init file's variable for a MICM species name (NO2) or a variable name (qNO2)."""
    name = gas if gas in GASES else "q" + gas
    if name not in GASES:
        raise argparse.ArgumentTypeError(f"{gas!r} is not one of NO, NO2, O3, qNO, qNO2, qO3")
    return name


def write_gas_init(source, output, zero=None):
    """Copy source to output with the gas profiles; zero names a gas written as zeros. Returns 0, or 2
    without writing when output exists. A failed check removes the output and raises."""
    if os.path.lexists(output):
        print(f"{output} exists; existing files are preserved", file=sys.stderr)
        return 2
    shutil.copyfile(source, output)
    try:
        _write_gases(output, source, zero)
    except BaseException:
        os.remove(output)
        raise
    zeros = "" if zero is None else f"; {zero} = 0"
    print(f"{output}: qNO, qNO2 and qO3 from z above the local surface{zeros}")
    return 0


def _write_gases(output, source, zero):
    with Dataset(output, "r+") as ds:
        if ds["qv"].dtype != np.float64:
            raise ValueError(f"{source} is not double precision (qv is {ds['qv'].dtype})")
        zgrid = np.asarray(ds["zgrid"][:], dtype=np.float64)
        if ds["zgrid"].dimensions != ("nCells", "nVertLevelsP1"):
            raise ValueError(f"{source}: zgrid has dimensions {ds['zgrid'].dimensions}, not (nCells, nVertLevelsP1)")
        z = 0.5 * (zgrid[:, :-1] + zgrid[:, 1:]) - zgrid[:, :1]
        shape = (len(ds.dimensions["Time"]), len(ds.dimensions["nCells"]), len(ds.dimensions["nVertLevels"]))
        if not (shape[0] >= 1 and z.shape == shape[1:]):
            raise ValueError(f"{source}: zgrid gives layers {z.shape}, the file (Time, nCells, nVertLevels) {shape}")
        profiles = gas_profiles(z)
        if zero is not None:
            profiles[zero] = np.zeros_like(z)
        for name in GASES:
            if name in ds.variables:
                var = ds[name]
                if var.dimensions != ("Time", "nCells", "nVertLevels") or var.dtype != np.float64:
                    raise ValueError(f"{source}: {name} exists with dimensions {var.dimensions} and type {var.dtype}, "
                                     f"not (Time, nCells, nVertLevels) and float64")
            else:
                var = ds.createVariable(name, "f8", ("Time", "nCells", "nVertLevels"))
            var.units = "kg kg^{-1}"
            var.long_name = LONG_NAMES[name]
            var[:] = np.broadcast_to(profiles[name], shape)


def self_test():
    import contextlib
    import io
    import tempfile
    from pathlib import Path

    def run(argv):
        """main(argv) with its messages captured: (exit status, stdout, stderr)."""
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                code = main(argv)
            except SystemExit as exc:
                code = exc.code
        return code, out.getvalue(), err.getvalue()

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        source = tmp / "source.nc"
        # three cells with surfaces at 0, 500 and 1500 m; four layers with interfaces 0, 100, 400,
        # 1500 and 7000 m above the local surface, so the mid-heights are 50, 250, 950 and 4250 m
        surface = np.array([0.0, 500.0, 1500.0])
        zgrid = surface[:, None] + np.array([0.0, 100.0, 400.0, 1500.0, 7000.0])[None, :]
        with Dataset(source, "w", format="NETCDF3_64BIT_OFFSET") as ds:
            ds.createDimension("Time", None)
            ds.createDimension("nCells", 3)
            ds.createDimension("nVertLevels", 4)
            ds.createDimension("nVertLevelsP1", 5)
            ds.createVariable("zgrid", "f8", ("nCells", "nVertLevelsP1"))[:] = zgrid
            ds.createVariable("qv", "f8", ("Time", "nCells", "nVertLevels"))[:] = np.full((1, 3, 4), 0.01)
            ds.createVariable("qO3", "f8", ("Time", "nCells", "nVertLevels"))[:] = np.full((1, 3, 4), -1.0)

        z = np.array([50.0, 250.0, 950.0, 4250.0])
        expected = {
            "qNO": 2.0e-9 * np.exp(-z / 1500.0) + 1.0e-12,
            "qNO2": np.full(4, 1.0e-9),
            "qO3": 3.0e-8 * np.exp(z / 7000.0),
        }
        output = tmp / "gas.nc"
        assert run([str(source), str(output)])[0] == 0
        with Dataset(output) as ds:
            for name in GASES:
                var = ds[name]
                assert var.dimensions == ("Time", "nCells", "nVertLevels"), (name, var.dimensions)
                assert var.dtype == np.float64, (name, var.dtype)
                assert var.units == "kg kg^{-1}", name
                q = np.asarray(var[:])
                assert q.shape == (1, 3, 4), (name, q.shape)
                np.testing.assert_allclose(q, np.broadcast_to(expected[name], q.shape), rtol=1e-15, atol=0.0,
                                           err_msg=f"{name} is not the profile in z above the local surface")
            assert np.all(np.asarray(ds["qNO2"][:]) == 1.0e-9), "qNO2 is exactly uniform"
            assert np.all(np.diff(np.asarray(ds["qNO"][:]), axis=2) < 0.0), "qNO decreases upward"
            assert np.all(np.diff(np.asarray(ds["qO3"][:]), axis=2) > 0.0), "qO3 increases upward"
            assert np.array_equal(np.asarray(ds["zgrid"][:]), zgrid), "zgrid unchanged"
            assert np.all(np.asarray(ds["qv"][:]) == 0.01), "qv unchanged"
        with Dataset(source) as ds:
            assert "qNO" not in ds.variables and np.all(np.asarray(ds["qO3"][:]) == -1.0), "source unchanged"

        # --zero takes the MICM species name or the init file's variable name
        for gas, name in (("NO2", "qNO2"), ("qO3", "qO3")):
            zeroed = tmp / f"zero-{gas}.nc"
            code, out, _ = run([str(source), str(zeroed), "--zero", gas])
            assert code == 0 and f"{name} = 0" in out, out
            with Dataset(zeroed) as ds:
                q = np.asarray(ds[name][:])
                assert q.shape == (1, 3, 4) and np.all(q == 0.0) and not np.any(np.signbit(q)), "exact +0"
                for other in GASES:
                    if other != name:
                        np.testing.assert_allclose(np.asarray(ds[other][:]),
                                                   np.broadcast_to(expected[other], (1, 3, 4)), rtol=1e-15, atol=0.0)

        before = output.read_bytes()
        code, _, err = run([str(source), str(output)])
        assert code == 2 and "preserved" in err and output.read_bytes() == before, "an existing output is preserved"
        single = tmp / "single.nc"
        with Dataset(single, "w", format="NETCDF3_64BIT_OFFSET") as ds:
            ds.createDimension("Time", None)
            ds.createDimension("nCells", 3)
            ds.createDimension("nVertLevels", 4)
            ds.createDimension("nVertLevelsP1", 5)
            ds.createVariable("zgrid", "f4", ("nCells", "nVertLevelsP1"))[:] = zgrid
            ds.createVariable("qv", "f4", ("Time", "nCells", "nVertLevels"))[:] = np.full((1, 3, 4), 0.01)
        try:
            run([str(single), str(tmp / "from-single.nc")])
        except ValueError as exc:
            assert "not double precision" in str(exc), exc
        else:
            raise AssertionError("a single-precision init is refused")
        assert not (tmp / "from-single.nc").exists(), "a refused output is removed"

        for gas in ("CO", "qCO", "no2"):
            code, _, err = run([str(source), str(tmp / "bad.nc"), "--zero", gas])
            assert code == 2 and "not one of" in err and not (tmp / "bad.nc").exists(), f"--zero {gas} is refused"
    print("make_global_gas_init self-test: PASS")


def main(argv=None):
    if argv is None:
        argv = sys.argv[1:]
    if argv == ["--self-test"]:
        self_test()
        return 0
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source")
    parser.add_argument("output")
    parser.add_argument("--zero", type=gas_variable, default=None, metavar="GAS",
                        help="write zeros for this gas: NO, NO2, O3 or the variable name qNO, qNO2, qO3")
    args = parser.parse_args(argv)
    return write_gas_init(args.source, args.output, args.zero)


if __name__ == "__main__":
    sys.exit(main())
