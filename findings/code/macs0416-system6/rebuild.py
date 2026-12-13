"""Optional, networked replay. Work in a fresh COPY of this directory."""

import hashlib
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd
import requests

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", MPLBACKEND="Agg")


def run(folder, *commands):
    for command in commands:
        print(folder, command, flush=True)
        subprocess.run([sys.executable, "-B", *command.split()], cwd=folder, check=True)


def download(path, url, sha):
    p = Path(path)
    if not p.exists():
        response = requests.get(url, timeout=75)
        response.raise_for_status()
        assert hashlib.sha256(response.content).hexdigest() == sha, url
        p.write_bytes(response.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == sha, path


def inputs():
    for row in pd.read_csv("webb/lens-input.csv").iloc[:2].itertuples():
        download("webb/" + row.file, row.url, row.sha256)


def pixels():
    inputs()
    expected = {
        f: pd.read_csv(f)
        for f in [
            "webb/sources.csv",
            "type6/hubble_inputs.csv",
            "type6/flt_inputs.csv",
            "type6/phot.csv",
            "type6/sep140.csv",
            "webb/hostmap.csv",
            "webb/matched.csv",
        ]
    }
    long = " ".join(sorted({tag for tag in expected["webb/sources.csv"].tag if int(tag[2:]) > 250}))
    run(
        "webb",
        "reload.py",
        "align.py " + long,
        "combine.py " + long,
        "detect.py s02",
        "highres.py s",
        "native.py",
        "evidence.py",
        "testpair.py",
        "hostmap.py",
        "mosaic.py",
    )
    run("type6", "measure.py", "check140.py", "cutouts.py")
    for name, table in expected.items():
        pd.testing.assert_frame_equal(pd.read_csv(name), table, rtol=1e-4, atol=1e-5)
    print("Rebuilt scan, galaxy registration, input hashes and photometry agree.")


def lens():
    inputs()
    original = pd.read_csv("lens6/inputs.csv")
    predictions = pd.read_csv("lens6/predictions.csv")
    run("lens6", "fetch.py")
    pd.testing.assert_frame_equal(original, pd.read_csv("lens6/inputs.csv"))
    run("lens6", "predict.py")
    pd.testing.assert_frame_equal(predictions, pd.read_csv("lens6/predictions.csv"), rtol=1e-5, atol=1e-6)


def models():
    for line in Path("models.sha256").read_text().splitlines():
        digest, path = line.split()
        name = Path(path).name
        if name.startswith("acs"):
            url = "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=HST/ACS_WFC.F" + name[3:6] + "W"
        elif name.startswith("fb"):
            url = (
                "https://raw.githubusercontent.com/guillochon/MOSFiT/042f14636853682e9202da73c9326d9e45f62423/mosfit/models/tde/data/"
                + name[2]
                + "-"
                + name[3]
                + "/"
                + name[5:]
            )
        elif name == "hinkle7.txt":
            url = "https://content.cld.iop.org/journals/0004-637X/910/2/83/revision2/apjabe4d8t7_mrt.txt"
        else:
            url = "https://www.astro.princeton.edu/~draine/dust/diel/" + name
        download(path, url, digest)
    run("type6", "joint.py", "forecast.py", "dust_limit.py")
    run("dust6", "screens.py", "echo.py", "mixture.py", "survival.py")
    run("expansion6", "light.py", "radius.py", "analog.py", "ejecta.py", "wind.py", "stress.py", "check.py")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("pixels", "lens", "models"):
        sys.exit("Usage in a fresh working copy: python3 rebuild.py pixels|lens|models")
    {"pixels": pixels, "lens": lens, "models": models}[sys.argv[1]]()
