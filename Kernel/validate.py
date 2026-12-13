"""Run an AutoSym one-shell fixture with Python 3 and NRG Ljubljana."""

import argparse
from collections import Counter, defaultdict
from configparser import ConfigParser
from itertools import product
import json
import math
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def as_complex(value):
    return complex(*value) if isinstance(value, list) else complex(value)


def model_settings(path):
    """Keep the one-shell reference tied to the production physics."""
    config = ConfigParser(interpolation=None)
    config.optionxform = str
    config.read_string(path.read_text())
    keys = {"model", "symtype", "options", "band", "Lambda", "bandrescale", "discretization",
            "z", "Ninit", "tri", "polarized", "substeps", "T", "ops", "specs", "specd", "spect"}
    return (dict(config["extra"]) if "extra" in config else {},
            {k: v for k, v in config["param"].items() if k in keys or k.startswith("bcsgap")})


def table(path):
    """Read td or custom by column name, independently of operator order."""
    header = []
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            header = line[1:].split()
        elif line.strip():
            fields = line.split()
            require(len(fields) == len(header) == len(set(header)), f"malformed {path.name} header/row")
            rows.append(dict(zip(header, map(float, fields))))
    require(len(rows) == 2, f"{path.name}: expected seed and first shell")
    return rows


def projections(labels, sector):
    require(len(labels) == len(sector), f"invalid sector {sector}")
    axes = []
    for label, value in zip(labels, sector):
        if label in ("II", "SS"):
            require(value >= 1, f"invalid {label}={value}")
            axes.append(range(1 - value, value, 2))
        else:
            axes.append([value])
    return product(*axes)


def validate(run, expected):
    maximum = 0.0

    def compare(key, actual, reference):
        nonlocal maximum
        error = abs(actual - reference)
        require(math.isfinite(error) and error <= 1e-11 * max(1, abs(reference)),
                f"{key}: got {actual}, expected {reference}, error {error:.4g}")
        maximum = max(maximum, error)

    require((run / "DONE").is_file(), "missing solver DONE marker")
    info = json.loads((run / "flow.json").read_text())
    labels = [q["name"] for q in info["quantum_numbers"]]
    require(labels == expected["labels"] and info["symtype"] == expected["symtype"], "wrong symmetry")
    require(info["channels"] == expected["channels"] and not info["substeps"] and
            info["Ninit"] == 0 and info["Nmax"] == 1, "wrong channel count or shell range")
    require(info["chain"].keys() == expected["chain"].keys(), "unexpected Wilson tables")
    for name, rows in expected["chain"].items():
        actual = info["chain"][name]
        require(len(actual) == len(rows), f"{name}: wrong number of channels")
        for channel, (values, row) in enumerate(zip(actual, rows)):
            require(len(values) == len(row), f"{name}: wrong table length")
            for n, (value, ref) in enumerate(zip(values, row)):
                compare(f"{name}[{channel},{n}]", as_complex(value), as_complex(ref))

    flow = [json.loads(line) for line in (run / "flow.jsonl").read_text().splitlines()]
    blocks = (run / "annotated.dat").read_text().strip().split("\n\n")
    require(len(flow) == len(blocks) == len(expected["shells"]) == 2, "expected two complete spectra")
    td = table(run / "td")
    custom = table(run / "custom") if expected["shells"][0]["custom"] else None
    for step, (record, block, ref) in enumerate(zip(flow, blocks, expected["shells"])):
        key = ("seed", "first shell")[step]
        compare(key + "/scale", record["omega"], ref["omega"])
        compare(key + "/ground", record["E0"], ref["ground"])
        require(record["N"] == step and record["nkept_states"] == ref["states"] and
                record["nkept"] == record["nlevels"] == len(record["levels"]),
                f"{key}: wrong iteration, truncation or incomplete diagonalization")
        counts = Counter()
        for _, sector, dimension, kept in record["levels"]:
            require(kept and dimension == len(list(projections(labels, sector))),
                    f"{key}: discarded or incorrectly counted multiplet {sector}")
            counts[tuple(sector)] += 1
        # flow.jsonl rounds individual levels but preserves E0. Read physical
        # excitation gaps at full precision without subtracting large offsets.
        actual = defaultdict(list)
        for line in block.splitlines():
            gap, *numbers = line.split()
            sector = tuple(map(int, numbers))
            counts[sector] -= 1
            for projection in projections(labels, sector):
                actual[projection].append(float(gap))
        require(not any(counts.values()), f"{key}: different sector counts in flow and annotated")
        require(len(actual) == len(ref["sectors"]) and sum(map(len, actual.values())) == ref["states"],
                f"{key}: incomplete projection spectrum")
        for sector in ref["sectors"]:
            projection = tuple(sector["projection"])
            gaps = sorted(actual[projection])
            require(len(gaps) == len(sector["gaps"]) == len(sector["energies"]),
                    f"{key}/{projection}: wrong multiplicity")
            for index, gap in enumerate(gaps):
                compare(f"{key}/{projection}/{index}/gap", gap, sector["gaps"][index])
                compare(f"{key}/{projection}/{index}", gap + record["E0"], sector["energies"][index])
        for column, value in ref["thermal"].items():
            compare(f"{key}/td/{column}", td[step][column], value)
        if custom:
            compare(key + "/custom/T", custom[step]["T"], ref["omega"])
            for name, value in ref["custom"].items():
                compare(f"{key}/custom/{name}", custom[step][name], value)

    for response in expected["spectra"]:
        prefix, pair = response["prefix"], response["pair"]
        bins = (run / f"{prefix}_FDM_dens_{pair}.bin").read_bytes()
        weights = [0j, 0j, 0j]
        for energy, real, imag in struct.iter_unpack("=ddd", bins):
            require(math.isfinite(energy), f"{pair}: nonfinite bin frequency")
            weights[0 if energy < -1e-10 else 2 if energy > 1e-10 else 1] += complex(real, imag)
        for sign, value, reference in zip(("-", "0", "+"), weights, response["weights"]):
            compare(f"{pair}/weight/{sign}", value, as_complex(reference))
        path = run / f"{prefix}_FDMmats_dens_{pair}.dat"
        rows = path.read_text().splitlines()
        require(len(rows) == len(response["matsubara"]) == 4, f"{pair}: missing Matsubara rows")
        for n, (row, ref) in enumerate(zip(rows, response["matsubara"])):
            omega, real, imag = map(float, row.split())
            compare(f"{pair}/omega/{n}", omega, ref[0])
            compare(f"{pair}/G/{n}", complex(real, imag), as_complex(ref[1:]))
    states = [s["states"] for s in expected["shells"]]
    print(f'{expected["symtype"]}: {states[0]} + {states[1]} states (seed, first shell), '
          f'{len(expected["spectra"])} responses; max absolute error {maximum:.3g}')


def calculate(run, expected, initializer, solver):
    require(model_settings(HERE.parent / "param") == model_settings(HERE / "param"),
            "model settings differ between param and validation/param; regenerate the fixture")
    shutil.copyfile(HERE / "param", run / "param")
    for name in ("model.m", "customoperators.m", "modeloperators.m"):
        source = HERE.parent / name
        if source.exists():
            shutil.copyfile(source, run / name)
    for command, output in ((initializer, "data"), (solver, "DONE")):
        executable = str(Path(command).resolve()) if "/" in command else command
        result = subprocess.run([executable], cwd=run, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True)
        require(result.returncode == 0 and (run / output).is_file(),
                f"{command} failed ({result.returncode}):\n{result.stdout[-3000:]}")
    validate(run, expected)


def main():
    expected = json.loads((HERE / "expected.json").read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--initializer", default=expected["initializer"])
    parser.add_argument("--solver", default="nrg")
    parser.add_argument("--check", type=Path, help="check an existing validation run instead of running NRG")
    args = parser.parse_args()
    if args.check:
        validate(args.check, expected)
    else:
        with tempfile.TemporaryDirectory(prefix="autosym-") as directory:
            calculate(Path(directory), expected, args.initializer, args.solver)


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, struct.error) as error:
        raise SystemExit(f"Validation failed: {error}")
