# Building

The engine builds on **Linux x86-64** with CMake. There are three routes:

| route | status |
|---|---|
| A. System packages (Ubuntu 24.04 / Debian) | tested; the reference build |
| B. Docker (`docker/Dockerfile`, Ubuntu 24.04 inside) | tested |
| C. conda-forge (`environment.yml`) | **untested**: the environment was only solved in a dry run, never built |

Every route builds in two stages. First the **pinned dependencies** (HiGHS, RapidJSON, Elemental, SDPB) go into one
prefix, `build/deps/prefix`. Then the **project** is built against that prefix and against the system libraries.

## What you need

| | version tested | notes |
|---|---|---|
| C/C++ compiler | GCC 13.3 | C++20; GCC 14 also worked in earlier builds |
| Fortran compiler | gfortran 13 | only Elemental's configure step needs it |
| CMake, Ninja or make | CMake 3.28 | CMake ≥ 3.21 (presets); CMake 4 is not supported by `environment.yml` |
| Python 3 | 3.12 | the scripts; for the tests also `pytest` and `pyyaml` (`requirements.txt`) |
| GMP (with gmpxx), MPFR | Ubuntu 24.04 | |
| FLINT | 3.0.1 (3.1 also tested) | FLINT 3.0–3.1; the build requires ≥ 3.0 |
| Open MPI | 4.1.6 | `mpicc`/`mpicxx` for Elemental and SDPB, `orted` at run time |
| OpenBLAS, METIS | Ubuntu 24.04 | BLAS/LAPACK of Elemental |
| Boost (program_options, serialization) | 1.83 | SDPB |
| zlib, bzip2, zstd | Ubuntu 24.04 | |
| git, network access | | the dependency build downloads HiGHS and RapidJSON from GitHub and Elemental from GitLab |

**Resources.** These are measured on a 6-core machine with 15 GB of memory. The dependencies take about 28 minutes,
with about 1.5 GB at peak per compile process at 4 jobs. The project takes about 8 minutes at `-j4`. Plan for about
6 GB of free disk.

## A. System packages (Ubuntu 24.04)

```bash
sudo apt install build-essential gfortran cmake ninja-build git ca-certificates pkg-config python3 python3-venv \
    libopenmpi-dev openmpi-bin libopenblas-dev libmetis-dev \
    libboost-dev libboost-program-options-dev libboost-serialization-dev \
    libgmp-dev libmpfr-dev libflint-dev libbz2-dev libzstd-dev zlib1g-dev

git clone --recursive https://github.com/YPWang0818/rcft-landscape-classify.git
cd rcft-landscape-classify          # (forgot --recursive?  git submodule update --init)
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt

# 1. the pinned dependencies -> build/deps/prefix (about 30 minutes; only once)
cmake --preset deps
cmake --build --preset deps

# 2. the project -> build/release/bin
cmake --preset release -DRLC_TEST_PYTHON=$PWD/.venv/bin/python
cmake --build --preset release -j4

# 3. tests
ctest --preset release              # unit + golden + script tests: 40 tests, about 7 minutes
ctest --preset smoke                # the whole pipeline on 8 small targets, about 10 minutes
ctest --preset e2e                  # the smoke test and every end-to-end test, about 15 minutes in all
```

The package list is the one `docker/Dockerfile` installs, plus `python3-venv` for the test environment.

The dependency build runs `RLC_DEPS_JOBS` compile jobs for each dependency. The default is the number of cores,
but at most one job per 2 GiB of memory. Set it yourself with `cmake --preset deps -DRLC_DEPS_JOBS=2`. Once the
dependencies are installed, `build/deps/deps/*-prefix` and `build/deps/sdpb-src` can be deleted (about 1 GB).

### Installing

```bash
cmake --install build/release --prefix /opt/rlc --strip
```

This installs the programs into `bin/` and the shared libraries of Elemental and SDPB that `voa-sdpb` needs into
`lib/` (found through `$ORIGIN`, so the build tree may be deleted). The module defaults go into
`share/rcft-landscape-classify/defaults/<module>.yaml`. The Python scripts are not installed. Run them from the
source tree and point them at the installed programs: `scripts/run-pipeline.py --bin /opt/rlc/bin ...`.

## Presets

| configure / build preset | what | needs |
|---|---|---|
| `deps` | HiGHS, RapidJSON, Elemental, SDPB into `build/deps/prefix` | MPI, gfortran, OpenBLAS, Boost, FLINT, GMP, MPFR |
| `deps-highs` | HiGHS only, into `build/deps-highs/prefix` | a C++ compiler |
| `release` | `-O2 -g`, with `voa-sdpb` (`build/release`) | `deps` |
| `no-sdpb` | `-O2 -g`, without `voa-sdpb` (`build/no-sdpb`) | `deps` or `deps-highs` |
| `debug` | `-O0`, AddressSanitizer + UndefinedBehaviorSanitizer, without `voa-sdpb` (`build/debug`) | `deps` or `deps-highs` |

| test preset | runs |
|---|---|
| `release`, `no-sdpb`, `debug` | the unit tests (label `unit`), the golden tests (`golden`; only with `voa-sdpb`) and the script tests (`scripts`) of that build |
| `smoke` | `tests/e2e/smoke.sh` on the release build (label `smoke`) |
| `e2e` | the smoke test, then the end-to-end tests that reuse its work directory (labels `smoke`, `e2e`) |

**Without SDPB.** `cmake --preset deps-highs && cmake --build --preset deps-highs`, then `cmake --preset no-sdpb && cmake
--build --preset no-sdpb`. This build needs no MPI, Elemental or SDPB, and it takes a few minutes. The search stages
(`rh-polar-char-sdp`, `polar-char-sdp`) cannot run without `voa-sdpb`. Everything else can: the import, the
catalogue, the MLDE, exclusion and identification stages on existing results, the merge, `voa-admin`, and the unit
tests.

**Options.** `-DRLC_WITH_SDPB=ON|OFF|AUTO`, `-DRLC_SANITIZE=ON`, `-DRLC_BUILD_TESTS=OFF`,
`-DRLC_TEST_PYTHON=/path/to/python` (a Python with `pytest` and `pyyaml`). If that Python lacks either package,
CMake prints a message, and the script and end-to-end tests are not registered.

## Tests

- **unit** (`tests/unit`, doctest): one CTest test per source file, run in parallel with `ctest -j`. They cover exact
  arithmetic, modular data, the fundamental matrix, the RH windows and selection, MLDE, the exclusion tests,
  gluing, identification, the character library and its names, the block format, and the queue and scan engine.
- **golden** (`tests/golden`): recorded SDPB problems solved again by the real `voa-sdpb` and compared with the
  recorded results.
- **scripts** (`tests/scripts`, pytest): the schemas, target selection, catalogue build, counts, retired labels, the
  rules of `rcft.db` schema 8 and its checks, the migration from schema 7, and the exotic entry `a1a4`.
- **smoke** (`tests/e2e/smoke.sh`): the whole pipeline (`scripts/run-pipeline.py --catalogue families --counts`) on
  the eight targets of `tests/expected/smoke.json`, in `build/release/e2e-smoke`. Every target's vectors,
  exclusions, identifications, names and admissible counts must equal the expected ones, `rcft.db` must pass the
  checks of schema 8 (`voa-admin rcft same-characters`, the three counts), and merging the same snapshot a second
  time must leave `rcft.db` and `candidates.db` byte-identical. It can also be run by hand:
  `BIN=build/release/bin WORKERS=3 tests/e2e/smoke.sh /tmp/smoke`.
- **e2e** (`tests/e2e`): fault injection in the job engine (killed, paused and stopped workers), RH and polar
  searches killed and resumed from their checkpoints, the merge (skipped targets, idempotence, dry runs, conflicts,
  refused deletions, several constructions of one VOA, several VOAs on one vector, pending constructions and recorded
  decisions), seeding the known VOAs, an exclusion-test regression, the one-call character space of
  `voa-admin vvmf space --with-fundamental`, and the VOA-name checks. The name checks compile every TeX name with
  `pdflatex` when it is installed and skip that step otherwise.

To run one label or one test: `ctest --test-dir build/release -L golden`, `ctest --test-dir build/release -R
unit.test_rh_window`.

## B. Docker

```bash
git submodule update --init                     # the build context needs third_party/sdpb
docker build -f docker/Dockerfile --build-arg JOBS=4 -t rcft-landscape-classify .
docker run --rm -it rcft-landscape-classify voa-admin --version
```

The image builds the dependencies and the project on Ubuntu 24.04, runs `ctest --preset release`, and copies the
installed programs into a slim runtime image (`/opt/rlc/bin` on `PATH`, user `rlc`). `JOBS` bounds the compile jobs:
Elemental and SDPB take up to about 2 GiB per job. The runtime image holds the programs only. To run the pipeline
there, mount a checkout of this repository (for the scripts, `config/` and `data/`) and a work directory, and pass
`--bin /opt/rlc/bin`.

## C. conda-forge (untested)

`environment.yml` describes a conda-forge environment with versions close to the tested ones (GCC 13, Open MPI 4.1,
Boost 1.86, FLINT 3.1, Python 3.12). It has been solved in a dry run but **never built**: expect to adjust it.

```bash
conda env create -f environment.yml && conda activate rlc
cmake --preset deps -DCMAKE_PREFIX_PATH=$CONDA_PREFIX -DRLC_DEPS_SYSTEM_PREFIX=$CONDA_PREFIX
cmake --build --preset deps
cmake --preset release -DCMAKE_PREFIX_PATH="$PWD/build/deps/prefix;$CONDA_PREFIX"
cmake --build --preset release && ctest --preset release
```

`RLC_DEPS_SYSTEM_PREFIX` tells SDPB's `waf configure` where Boost, GMP, MPFR, FLINT and OpenBLAS are.
`SDPB_WAF_EXTRA_FLAGS` passes further options to it.

## Run-time environment

Each program and each `voa-sdpb` child uses one core. Keep BLAS and OpenMP from starting threads of their own, and
keep hwloc from probing the graphics stack:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HWLOC_COMPONENTS=-gl
```

The tests set these themselves. The Docker image also sets `OMPI_MCA_btl=self,vader OMPI_MCA_pml=ob1`, which keeps
Open MPI on shared memory.

## Troubleshooting

- **"Elemental's configure needs a Fortran compiler (gfortran)"**: install `gfortran`. Only Elemental's configure
  step needs it; nothing is compiled with it.
- **"HiGHS not found"** when configuring the project: build a dependency preset first (`deps`, or `deps-highs` for
  `no-sdpb`/`debug`). The project presets look in `build/deps/prefix` and `build/deps-highs/prefix`.
- **SDPB not at the pinned commit**, or an empty `third_party/sdpb`: run `git submodule update --init`. The pin is
  `RLC_SDPB_COMMIT` in `deps/versions.cmake`.
- **`voa-sdpb` dies with SIGILL ("Illegal instruction") in OpenBLAS**: this happens on some virtual machines (seen on
  QEMU guests with AMD virtual CPUs), where OpenBLAS picks a CPU kernel that the virtual CPU does not support. Set
  `OPENBLAS_CORETYPE=Haswell` (or another core type the CPU has) in the environment of the programs. To check, run
  `echo '{"op":"hello"}' | build/release/bin/voa-sdpb --precision 128`. It should print one line with `"ok":true`.
- **`voa-sdpb` fails at MPI start-up.** The programs start `voa-sdpb` directly, without `mpirun`, as an MPI
  "singleton". Open MPI then needs its helper programs from the `openmpi-bin` package. By default it refuses to run as
  root: run as an ordinary user, or set `OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1`. In containers or
  on machines with unusual network set-ups, `OMPI_MCA_btl=self,vader OMPI_MCA_pml=ob1` avoids network probing. The
  `hello` check above tests the whole start-up.
- **Compilers killed while building the dependencies** (out of memory): lower `RLC_DEPS_JOBS`, or `JOBS` for Docker.
  Each Elemental or SDPB compile job can take up to about 2 GiB.
- **Script tests "not registered"**: the configured `RLC_TEST_PYTHON` lacks `pytest` or `pyyaml`. Reconfigure with
  `-DRLC_TEST_PYTHON=$PWD/.venv/bin/python`.
- **`voa-admin --version` prints `unknown`**: the version string comes from `git describe`. A source tree without
  git history (an exported archive) has no version. This is harmless, but the code version recorded by a merge will say
  `unknown`.
- **Other FLINT versions**: FLINT 3.0 and 3.1 are tested. Later FLINT 3.x releases have changed internals before. If
  a unit test fails with a newer FLINT, try 3.0 or 3.1 first.
