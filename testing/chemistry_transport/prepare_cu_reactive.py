"""Prepare the two source-free C6 mechanisms for the 30 km global mesh."""
import argparse
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

from netCDF4 import Dataset
import numpy as np

from qualification_record import sha256

REPO = Path(__file__).resolve().parents[2]
CONFIGS = REPO / "micm_configs"
PARTITION = "x1.40962.graph.info.part.8"
MECHANISMS = {"lnox": "lnox_o3.yaml", "chapman": "chapman_nox.yaml"}
PROFILE = "profiles/atmosphere/atmmod.afglmw.100"
NO_ATOL = 1e-18


def mechanism(original):
    """Only NO needs a tighter absolute tolerance through nighttime depletion."""
    text, count = re.subn(r"(?m)^(  - name: NO\n    __absolute tolerance: )\S+$",
                          lambda m: m[1] + str(NO_ATOL), original)
    if count != 1:
        raise ValueError(f"expected one NO absolute tolerance, found {count}")
    return text


def upper_column(profile, destination):
    """Sample TUV-x's AFGL midlatitude winter edges, in the legacy_static units."""
    z, temp, air, ozone = np.loadtxt(profile, comments="!", usecols=(0, 2, 3, 4), unpack=True)
    levels = np.arange(30, 101, 5)
    rows = np.column_stack((z, temp, air, ozone))[np.isin(z, levels)]
    rows = rows[rows[:, 0].argsort()]
    if (not np.array_equal(rows[:, 0], levels) or not np.isfinite(rows).all() or np.any(rows <= 0)):
        raise ValueError("expected one positive, finite profile edge every 5 km from 30 to 100 km")
    np.savetxt(destination, rows, delimiter=",", fmt=("%.2f", "%.3f", "%.6E", "%.6E"),
               header="z_km,T_K,n_air_molec_cm3,n_O3_molec_cm3", comments="")


def input_hashes(inputs, model):
    paths = [inputs / name for name in ("gas_init.nc", "chapman.nc", PARTITION, *MECHANISMS.values(),
                                       "tuvx_chapman_nox.json", "tuvx_upper_atm.csv")]
    paths += sorted(p for p in (inputs / "data").rglob("*") if p.is_file())
    hashes = {str(p.relative_to(inputs)): sha256(p) for p in paths}
    hashes["atmosphere_model"] = sha256(model)
    return hashes


def prepare(case, inputs, data, model):
    inputs.mkdir()
    for name in ("gas_init.nc", PARTITION):
        (inputs / name).symlink_to((case / name).resolve(strict=True))
    for name in MECHANISMS.values():
        (inputs / name).write_text(mechanism((CONFIGS / name).read_text()))
    shutil.copyfile(CONFIGS / "tuvx_chapman_nox.json", inputs / "tuvx_chapman_nox.json")
    (inputs / "data").symlink_to(data.resolve(strict=True))
    upper_column(data / PROFILE, inputs / "tuvx_upper_atm.csv")
    chapman = inputs / "chapman.nc"
    subprocess.run([sys.executable, REPO / "scripts/init_chapman_nox.py", "-i", case / "x1.40962.init.nc",
                    "-o", chapman], check=True)
    with Dataset(chapman, "a") as ds:
        if not np.allclose(ds["zgrid"][:, -1], 30000., rtol=0., atol=1e-6):
            raise ValueError("upper column requires a 30 km model top")
        # The standard initializer seeds five gases. Make the initially absent excited oxygen explicit.
        o1d = ds.createVariable("qO1D", "f8", ds["qO"].dimensions)
        o1d.units = "kg kg^{-1}"
        o1d[:] = 0.
    hashes = input_hashes(inputs, model)
    (inputs / "sha256.json").write_text(json.dumps(hashes, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("case", "inputs", "data", "model"):
        parser.add_argument(arg, type=Path)
    prepare(**vars(parser.parse_args()))
