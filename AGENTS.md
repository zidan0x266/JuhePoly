# AGENTS.md

JuhePoly is a simulation toolkit for polymerization, from kinetic and lattice Monte Carlo to reactive coarse-grained molecular dynamics (FRP and ATRP chemistry, end-linked networks). It is scientific code: never fabricate results, and record the command, config, seed and commit behind any claim backed by a run.

## Build and test

CMake >= 3.20 and a C++23 compiler (GCC 14+ or Clang 19+). Everything builds and tests from the repo root.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build                          # all tests: unit, smoke and comparison
ctest --test-dir build -R '^dll\.'              # one module
ctest --test-dir build -R '^statistical\.smoke_frp$' --output-on-failure   # one test
build/src/3dbfm/bfm_react --print-config        # list every config key with defaults
```

Useful options: `-DPOLY_WARNINGS_AS_ERRORS=ON`, `-DPOLY_CXX_STANDARD=26`, `-DPOLY_NATIVE_ARCH=ON`, `-DPOLY_LTO=OFF`, `-DPOLY_BUILD_TESTS=OFF`, `-DPOLY_PGO=GENERATE|USE` (`USE` also needs `-DPOLY_PGO_PROFILE=<profile>`). Warnings are strict (`-Wall -Wextra -Wpedantic -Wshadow -Wconversion`, with `-Wno-sign-conversion`); there is no linter or formatter config. Executables land in `build/src/<module>/`, the unit tests in `build/tests/`.

## Architecture

One directory per model under `src/`, each with `include/<ns>/`, `lib/`, `apps/` (the executable) and a README documenting its config keys. Tests live in `tests/<module>/test_main.cpp`, except those of `lammps`, which are in `src/lammps/tests/`.

- `src/common/`: code used by at least two modules and ignorant of any single one (`poly::` namespaces). Code moves here only when a second module needs it. Static libs: `poly::chemistry`, `poly::chains`, `poly::endlink`. The rest is header-only (`poly::common`): RNG (xoshiro256++), INI reader, FCC lattice geometry, union-find molecules, bond tables, PDB/PSF/LAMMPS-data writers.
- `3dbfm` (`bfm_react`) and `dll` (`dll_react`): reactive lattice Monte Carlo (bond fluctuation model, dynamic lattice liquid). `statistical` (`stat_react`): coordinate-free Gillespie kinetics. All three use the radical chemistry in `poly/chem/` (unit states, mechanisms, rate constants, bookkeeping). The two lattice modules also use its reaction schemes to decide what each pair of neighbors does; `statistical` draws its reactions from its own rate expressions. `dll` builds its random-walk starting chains with the packer of `randomwalk` (`rw::Packer`).
- `randomwalk` (`rw_pack`) and `gusev` (`gusev_build`): build end-linking starting configurations for LAMMPS. They share `poly/endlink/` and the chain-length distributions in `poly/chains/`.
- `src/lammps/`: `fix poly/react` for LAMMPS, **GPL-2.0-only** (the rest is PolyForm Noncommercial), and it must not use code from `src/common/`. `polyreact_core` (reaction-file parser and rule engine) is tested without LAMMPS, and `polyreact_preset` writes reaction files with the radical chemistry of 3dbfm. The plugin `polyreactplugin` is only built when `-DPOLYREACT_LAMMPS_SOURCE=<lammps/src>` is set. It must match that LAMMPS's compiler, sizes (`POLYREACT_LAMMPS_SIZES`), C++ standard (`POLYREACT_LAMMPS_CXX_STANDARD`) and MPI (`POLYREACT_LAMMPS_MPI`). The `lammps.plugin` ctest also needs `-DPOLYREACT_LAMMPS_EXECUTABLE=...`. Build and test against the LAMMPS release named in `src/lammps/README.md`.

Adding things: a new simulation method is a new module under `src/` (register it in the root `CMakeLists.txt` and `tests/CMakeLists.txt`). A new chemistry is a new reaction scheme in `poly/chem/` plus its rate expressions in the statistical model. A new polymer system is a new example, not new code.

## Configuration and examples

Every simulation executable (`bfm_react`, `dll_react`, `stat_react`, `rw_pack`, `gusev_build`) is driven by an INI file with `key=value` command-line overrides (`bfm_react examples/example_1/smoke_small.ini seed=12345`). Each run writes `run_config.ini` with the full resolved config including the seed, so runs are exactly repeatable. Inputs live in `examples/example_<n>/` (1 = 3dbfm, 2 = randomwalk, 3 = gusev, 4 = dll, 5 = statistical, 6 = model comparison with LAMMPS), each with a README. Examples 1–5 have a `smoke_small.ini` (example 4 also `smoke_react.ini`) used by the smoke tests; example 6 is covered by the comparison tests.

## Tests

Unit tests are plain executables that return non-zero on failure, with no test framework: `common_tests`, `bfm_tests`, `rw_tests`, `gusev_tests`, `dll_tests`, `stat_tests` and `polyreact_tests`, registered as `<module>.unit`. Smoke tests in `tests/CMakeLists.txt` run the real binaries on the small `examples/*/smoke_*.ini` systems and write into `build/smoke/`. A new module needs both a unit test executable and smoke tests registered there.

`comparison.lattice` and `comparison.md` (the latter only when `lammps.plugin` is configured) run the pipeline of example 6 on tiny systems through `tests/comparison/run_pipeline.py`. It needs Python 3.10+ with numpy and scipy; otherwise the tests are skipped, or fail if `POLY_REQUIRE_COMPARISON` is set (as in CI). To set it up: `uv venv --python '>=3.10' .venv && uv pip install --python .venv numpy scipy`, then configure with `-DPython3_EXECUTABLE=$PWD/.venv/bin/python`.

## Conventions

- US English in code, comments, docs, identifiers and commit messages.
- Every C++ and Python file starts with the license and copyright lines of its neighbors: `SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0`, or `GPL-2.0-only` in `src/lammps/`.
- Never commit build trees, `scratch/` or `sources/` (all git-ignored).
- Test on small systems: the smoke inputs (seconds), or the `smoke` and `mini` sizes of example 6 (`mini` takes minutes). Paper-size runs belong on a cluster; example 6 has Slurm scripts for them.
- A refactor must leave the outputs byte-identical: run the small inputs with fixed seeds before and after the change and compare the files. Only the timings in the logs and the `directory` line of `run_config.ini` may differ.
