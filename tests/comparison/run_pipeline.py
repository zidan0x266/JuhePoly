#!/usr/bin/env python3
# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
# Copyright (C) 2023-2026 Zidan Zhang <zhangzidan@gmail.com>
"""Test of the model comparison (examples/example_6) on tiny systems: cases.py writes the job lists,
run_job.sh runs them and analyze.py compares the results.

    run_pipeline.py lattice --example DIR --build DIR --workdir DIR
    run_pipeline.py md --example DIR --build DIR --workdir DIR --lmp LMP --plugin polyreactplugin.so

Checks that every run succeeds and that the comparison tables hold a value from every run. It does
not check the values against a reference.

The test needs Python 3.10 or newer with numpy and scipy. Without them it is skipped (exit code 77),
or fails if POLY_REQUIRE_COMPARISON is set in the environment.
"""
import argparse
import os
import pathlib
import re
import shlex
import shutil
import subprocess
import sys

SKIP = 77
MARKER = ".comparison_test"  # only a directory with this file is deleted
CROSS_LINKER = (4, 20)       # percent
SAMPLES = 2
PAPER_X = 20                 # the one LAMMPS run with the rate constants of the paper
PAPER_COLUMN = "LAMMPS, rates of the paper"

GEL = "gel point, vinyl conversion at the maximum of RDP"
MOLECULES = "molecules of 2 or more units at conversion 0.05"
INTRA_EARLY = "intramolecular bonds / all new bonds at conversion 0.2"
INTRA_LATE = "intramolecular bonds / all new bonds at conversion 0.8"
POLYMER = "polymer-polymer bonds / all new bonds at conversion 0.8"
QUANTITIES = (GEL, MOLECULES, INTRA_EARLY, INTRA_LATE, POLYMER)

NUMBER = r"\d+(?:\.\d+)?"


def run_jobs(a, env, name, options, expected_runs):
    """Write one job list with cases.py, run every line of it and return the run directories."""
    command = [sys.executable, str(a.example / "cases.py"), *options]
    jobs = a.workdir / f"{name}.txt"
    jobs.write_text(subprocess.run(command, check=True, capture_output=True, text=True).stdout)
    lines = jobs.read_text().splitlines()
    if len(lines) != expected_runs:
        sys.exit(f"{name}: {len(lines)} runs in the job list, expected {expected_runs}")
    directories = []
    for n, line in enumerate(lines, 1):
        directory = a.workdir / re.match(r"mkdir -p (\S+)", line).group(1)
        print(f"{name} {n}/{len(lines)}: {directory.relative_to(a.workdir)}", flush=True)
        r = subprocess.run(["bash", str(a.example / "run_job.sh"), str(jobs), str(n)], cwd=a.workdir, env=env,
                           capture_output=True, text=True)
        if r.returncode:
            print(f"command: {line}\n{r.stdout}{r.stderr}")
            for log in sorted(directory.glob("*.log")) + sorted(directory.glob("log*.lammps")):
                print(f"--- end of {log.name}\n" + "\n".join(log.read_text().splitlines()[-20:]))
            sys.exit(f"{name}: run {n} failed with exit code {r.returncode}")
        directories.append(directory)
    return directories


def parse_tables(text):
    """{title: [header, row, ...]} of the Markdown that analyze.py compare writes."""
    tables, title = {}, None
    for line in text.splitlines():
        if line.startswith(("ATRP: ", "FRP: ")):
            title = line
            tables[title] = []
        elif title and line.startswith("|") and not line.startswith("|:--"):
            tables[title].append([c.strip() for c in line.strip("|").split("|")])
    return tables


def cell_error(cell, quantity, runs):
    """Why a table cell does not fit the number of runs behind it (None: it fits)."""
    if runs == 0:
        return None if cell == "—" else "expected no value"
    if quantity == GEL:
        # a run may end before RDP goes down again, which the cell then says
        if cell == "—":
            return "no gel point and no run reported as ended before"
        values = re.findall(rf"^({NUMBER})", cell)
    else:
        pattern = rf"({NUMBER}) ± {NUMBER} \({runs}\)" if runs > 1 else rf"({NUMBER})"
        match = re.fullmatch(pattern, cell)
        if not match:
            return f"expected a value from {runs} run(s)"
        values = [match.group(1)]
    for v in map(float, values):
        if quantity == MOLECULES and not v > 0:
            return "expected molecules"
        if quantity != MOLECULES and not 0 <= v <= 1:
            return "expected a value between 0 and 1"
    return None


def check_tables(text, columns):
    """columns(mechanism) -> {column name: runs(x, quantity)}; returns the list of failures."""
    tables = parse_tables(text)
    titles = [f"{m}: {q}" for m in ("ATRP", "FRP") for q in QUANTITIES]
    if sorted(tables) != sorted(titles):
        return [f"tables found: {sorted(tables)}, expected: {sorted(titles)}"]
    failures = []
    for mechanism in ("ATRP", "FRP"):
        expected = columns(mechanism)
        for quantity in QUANTITIES:
            title = f"{mechanism}: {quantity}"
            header, *rows = tables[title]
            if header != ["[X]", *expected]:
                failures.append(f"{title}: columns {header[1:]}, expected {list(expected)}")
                continue
            labels = [r[0] for r in rows]
            if labels != [f"{x} %" for x in CROSS_LINKER]:
                failures.append(f"{title}: rows {labels}")
                continue
            for x, row in zip(CROSS_LINKER, rows):
                for (column, runs), cell in zip(expected.items(), row[1:], strict=True):
                    error = cell_error(cell, quantity, runs(x, quantity))
                    if error:
                        failures.append(f"{title}, {x} %, {column}: '{cell}', {error}")
    return failures


def paper_runs(x, quantity):
    """Its run ends at conversion 0.2: too short for a gel point or for anything at 0.8."""
    return 1 if x == PAPER_X and quantity in (MOLECULES, INTRA_EARLY) else 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("kind", choices=("lattice", "md"))
    p.add_argument("--example", type=pathlib.Path, required=True, help="examples/example_6")
    p.add_argument("--build", type=pathlib.Path, required=True, help="build directory of the toolkit")
    p.add_argument("--workdir", type=pathlib.Path, required=True)
    p.add_argument("--lmp", type=pathlib.Path, help="md only")
    p.add_argument("--plugin", type=pathlib.Path, help="md only")
    a = p.parse_args()
    if a.kind == "md" and not (a.lmp and a.plugin):
        p.error("md needs --lmp and --plugin")
    if sys.version_info < (3, 10):
        print(f"the test needs Python 3.10 or newer, {sys.executable} is {sys.version.split()[0]}")
        sys.exit(1 if os.environ.get("POLY_REQUIRE_COMPARISON") else SKIP)
    try:
        import numpy  # noqa: F401
        import scipy.sparse  # noqa: F401
    except ImportError as e:
        print(f"the analysis needs numpy and scipy in {sys.executable}: {e}")
        sys.exit(1 if os.environ.get("POLY_REQUIRE_COMPARISON") else SKIP)

    a.example, a.build, a.workdir = a.example.resolve(), a.build.resolve(), a.workdir.resolve()
    if a.workdir.exists():
        if not (a.workdir / MARKER).exists() and any(a.workdir.iterdir()):
            sys.exit(f"{a.workdir} is not empty and not from an earlier test: not deleting it")
        shutil.rmtree(a.workdir)
    (a.workdir / "bin").mkdir(parents=True)
    (a.workdir / MARKER).touch()
    # the job lists call python3: make that the interpreter of this test
    python3 = a.workdir / "bin" / "python3"
    python3.write_text(f'#!/bin/sh\nexec {shlex.quote(sys.executable)} "$@"\n')
    python3.chmod(0o755)

    env = dict(os.environ, POLY_BUILD=str(a.build), PATH=f"{a.workdir / 'bin'}{os.pathsep}{os.environ['PATH']}")
    env.pop("RUN_ROOT", None)  # run_job.sh would run there instead of in the work directory
    sizes = ["--size", "smoke", "--x", *map(str, CROSS_LINKER), "--samples", str(SAMPLES)]
    runs_per_model = 2 * len(CROSS_LINKER) * SAMPLES  # two mechanisms

    def every_run(x, quantity):
        return SAMPLES

    if a.kind == "lattice":
        for directory in run_jobs(a, env, "jobs_lattice", ["lattice", *sizes], 2 * runs_per_model):
            clusters = list(directory.glob("clusters_*.csv"))
            snapshots = list(directory.glob("config_*.psf"))
            if len(clusters) != 1 or snapshots:
                sys.exit(f"{directory}: {len(clusters)} cluster tables and {len(snapshots)} snapshots left")

        def columns(mechanism):
            return {"3dbfm": every_run, "statistical": every_run}
    else:
        env.update(LMP=str(a.lmp.resolve()), PLUGIN=str(a.plugin.resolve()), MPIRUN="")
        run_jobs(a, env, "jobs_md", ["md", *sizes], runs_per_model)
        run_jobs(a, env, "jobs_md_paper",
                 ["md", "--size", "smoke", "--rates", "paper", "--mechanisms", "atrp", "--x", str(PAPER_X),
                  "--samples", "1", "--stop", "0.2"], 1)

        def columns(mechanism):
            return {"LAMMPS": every_run, **({PAPER_COLUMN: paper_runs} if mechanism == "ATRP" else {})}

    compare = subprocess.run([sys.executable, str(a.example / "analyze.py"), "compare", str(a.workdir)],
                             capture_output=True, text=True)
    (a.workdir / "comparison.md").write_text(compare.stdout)
    print(compare.stdout + compare.stderr)
    if compare.returncode:
        sys.exit(f"analyze.py compare failed with exit code {compare.returncode}")
    failures = check_tables(compare.stdout, columns)
    if failures:
        sys.exit("\n".join(failures))
    print("all tests passed")


if __name__ == "__main__":
    main()
