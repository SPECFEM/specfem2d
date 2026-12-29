#!/usr/bin/env python3
"""Run a small serial model-selection regression with built SPECFEM2D binaries.

Usage: python3 tests/check_model_selection.py [path/to/bin]
"""
from pathlib import Path
import re
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
BIN = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "bin"


def run_case(work, model):
    # Keep the same elastic tomography material for both runs. Save the
    # actual model as ASCII so we can check every GLL point.
    data = work / "DATA"
    settings = dict(NPROC=1, NSTEP=10, PARTITIONING_TYPE=1, MODEL=model,
                    SAVE_MODEL="ascii", TOMOGRAPHY_FILE="./DATA/tomo.xyz",
                    interfacesfile="interfaces.dat", nx=40, nbmodels=1,
                    nbregions=1, use_existing_STATIONS=".true.",
                    output_color_image=".false.", output_postscript_snapshot=".false.")
    lines = []
    for line in (ROOT / "DATA/Par_file").read_text().splitlines():
        key = line.partition("=")[0].strip()
        if key in settings:
            line = f"{key} = {settings[key]}"
        elif re.match(r"^\s*\d+\s+", line):
            continue  # replace the sample material and region tables below
        lines.append(line)
        if key == "nbmodels":
            lines.append("1 -1 0 0 1 0 0 0 0 0 0 0 0 0 0")
        elif key == "nbregions":
            lines.append("1 40 1 30 1")
    (data / "Par_file").write_text("\n".join(lines) + "\n")
    for executable in ("xmeshfem2D", "xspecfem2D"):
        with (work / f"{executable}.log").open("w") as log:
            subprocess.run([BIN / executable], cwd=work, stdout=log,
                           stderr=subprocess.STDOUT, check=True, timeout=60)
    # A Fortran STOP may return a zero exit status even on error. The
    # ASCII input and output also share a filename, so check completion.
    assert "Time loop finished" in (work / "xspecfem2D.log").read_text()


def main():
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        data = work / "DATA"
        data.mkdir()
        (work / "OUTPUT_FILES").mkdir()
        (data / "SOURCE").write_bytes((ROOT / "DATA/SOURCE").read_bytes())
        (data / "STATIONS").write_text("S01 XX 2000 1500 0 0\n")
        (data / "interfaces.dat").write_text("2\n2\n0 0\n4000 0\n2\n0 3000\n4000 3000\n30\n")
        (data / "tomo.xyz").write_text(
            "0 0 4000 3000\n2000 1500\n3 3\n2900 3100 1600 1800 2600 2800\n"
            + "".join(f"{x} {z} 3000 1700 2700\n"
                      for z in (0, 1500, 3000) for x in (0, 2000, 4000))
        )
        output = data / "proc000000_rho_vp_vs.dat"
        run_case(work, "default")
        rows = [line.split() for line in output.read_text().splitlines()]
        assert rows and all(float(row[3]) == 3000 for row in rows)

        # Supply a different Vp, leaving the tomography file unchanged.
        output.write_text("".join(f"{x} {z} {rho} 3500 {vs}\n"
                                  for x, z, rho, _, vs in rows))
        supplied = output.read_bytes()
        run_case(work, "ascii")
        assert output.read_bytes() != supplied, "Model was not re-exported"
        actual = [line.split() for line in output.read_text().splitlines()]
        assert len(actual) == len(rows)
        assert all(float(row[3]) == 3500 for row in actual), "ASCII model was overridden"
        print(f"Model selection passed at {len(rows)} GLL points")


if __name__ == "__main__":
    main()
