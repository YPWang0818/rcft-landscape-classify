# rcft-landscape-classify

An exact engine that starts from modular data and finds the candidate characters of rational vertex operator algebras
(VOAs), that is, of unitary rational conformal field theories (RCFTs). It then tests the candidates and names the ones
that are known theories.

For every modular datum of the [Anyon Atlas](https://arxiv.org/abs/2610.25439) up to rank 12 (shipped in
`data/atlas/`) and every central charge c on its ladder c₀ + 8ℤ, the engine:

1. **completes the characters** by the Riemann–Hilbert method: it computes the exact fundamental matrix Ξ of the
   datum, so that every vector-valued modular function is Z = Ξ P(a) for an integer vector a of "principal"
   coordinates;
2. **bounds a** by a certified polar search: semidefinite programs, solved with
   [SDPB](https://github.com/davidsd/sdpb) at high precision and then certified independently of the solver, give a
   box that holds every admissible a. It then lists every integer point of the box whose characters have non-negative integral
   Virasoro multiplicities;
3. **extends** each candidate to depth 30 and checks it against the modular linear differential equation (MLDE);
4. **excludes** candidates by exact tests, each with a certificate: modularity, Lemma G, gluing with known theories,
   the current-algebra test, the Lagrangian-algebra test and the second-moment test;
5. **identifies** the survivors with known VOAs. It uses an exact character library (`lib/charlib`: affine VOAs,
   minimal models, lattices, simple-current extensions, orbifolds, commutants, …) and a catalogue of known theories
   built from it;
6. **merges** everything into exact SQLite databases: `rcft.db` (modular data, character spaces, identified vectors,
   VOAs), `candidates.db` (the open candidates in compressed blocks) and `archive.db` (excluded vectors with their
   certificates, the certified boxes, and a record of where every result came from).

All mathematics is done in C/C++ (FLINT and its Arb ball arithmetic, HiGHS, SDPB); a few small Python scripts drive
the steps. Every verdict is exact or certified: floating-point LPs only propose proofs and prune searches with a
safety margin, and SDPB's solutions are checked independently before a bound is used.

## What it is, and what it is not

This repository is the companion **code** of *The Landscape of Rational Conformal Field Theories I: Bootstrapping
Characters* by Yu-Ping Wang, Yu-tin Huang and Sungjay Lee (in preparation). It implements the methods of Sec. 2.5 (RH
completion and the polar search), Sec. 2.6 (the exact fundamental matrix) and Sec. 2.7 (the tests).

It is released as a **general tool** that you can run on one machine, on any modular data of the Atlas up to rank
12 and any window of central charges. It was the engine of the authors' earlier pipeline. **It does not by itself
reproduce the tables of the paper.** The paper's counts combine this engine with further tests that live in a
separate pipeline. Use this code to compute candidate characters, test them and identify them. To check a number
quoted in the paper, read the paper's own account of how that number was obtained.

Part II, *The Landscape of Rational Conformal Field Theories II: Constructing VOAs* (same authors), has its own
companion repository, [rcft-landscape-provenance](https://github.com/YPWang0818/rcft-landscape-provenance). The
exotic VOAs that this engine knows by theorem (`data/charlib/exotic.json`) are those of Part II, and their
entries cite it.

## Assumptions and known issues

**What the results assume.** Besides the theorems cited in Part I, two assumptions enter the exclusions by gluing:

- the modular datum of a gluing partner (a known theory on the conjugate datum) is assigned by a numerical fit of its modular
  data against the Anyon Atlas records, not proved;
- a modular datum determines its modular tensor category.

A candidate excluded only by gluing is excluded under these two assumptions.

**Known issue in v1.0: one character vector, one VOA.** The database schema of this version (rcft.db, schema 7) stores at most
one vertex operator algebra per character vector, and one row of the table `voa` per construction. In consequence:

- when a second construction arrives for a character vector that already has one, the merge (`scripts/update-rcft-db.py`) can
  drop it or record it as the same algebra, even when the two are different algebras with the same characters;
- counts of "VOAs" in `rcft.db` are counts of constructions: an algebra with two known constructions is counted twice.

Exclusions, candidate sets and the identification of a vector are not affected. Version 1.1 will change the schema so that
`voa` holds one row per algebra, with its constructions and realizations in separate tables, and will migrate existing
databases.

## Quick start

Linux on x86-64. On Ubuntu 24.04 (for other systems, Docker and conda see [doc/BUILDING.md](doc/BUILDING.md)):

```bash
sudo apt install build-essential gfortran cmake ninja-build pkg-config git python3 python3-venv \
    libgmp-dev libmpfr-dev libflint-dev zlib1g-dev libbz2-dev libzstd-dev \
    libopenmpi-dev openmpi-bin libopenblas-dev libmetis-dev \
    libboost-dev libboost-program-options-dev libboost-serialization-dev

git clone --recursive https://github.com/YPWang0818/rcft-landscape-classify.git
cd rcft-landscape-classify
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt    # pytest, pyyaml (tests and scripts)

cmake --preset deps && cmake --build --preset deps        # HiGHS, RapidJSON, Elemental, SDPB (~30 min, once)
cmake --preset release -DRLC_TEST_PYTHON=$PWD/.venv/bin/python
cmake --build --preset release -j4                          # ~8 min
ctest --preset release                                      # unit, golden and script tests (35 tests, ~6 min)
ctest --preset smoke                                        # the whole pipeline on 8 small targets (~10 min)
```

The smoke test runs the whole pipeline: Atlas import, catalogue, RH bootstrap, MLDE, exclusion, identification,
merge and counts. It compares the results with `tests/expected/smoke.json`. For example, B03-00019 (rank 3) at
c = 33/2: the RH search finds 11 vectors (one per orbit of the datum's automorphisms); 3 are excluded and 8 are
consistent, 7 of those are identified with known VOAs, and the certified box holds 67 admissible characters.

A first run of your own: two small targets, with the quick catalogue (about 4 minutes in all; it finds five VOAs).
A target is written `<Atlas id>@<c>`:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HWLOC_COMPONENTS=-gl
.venv/bin/python scripts/run-pipeline.py --work ~/rlc-first --catalogue families \
    --targets B02-00007@17,B03-00000@18 --workers 2 --sdp-jobs 2
sqlite3 ~/rlc-first/db/rcft.db "SELECT label, name, family FROM voa ORDER BY label"   # apt install sqlite3
```

Running the same command again resumes the run. How to choose targets, run larger windows, merge several runs and
read the databases is described in [doc/RUNNING.md](doc/RUNNING.md).

## Documentation

| file | content |
|---|---|
| [doc/BUILDING.md](doc/BUILDING.md) | build routes (apt, Docker, conda), dependency versions, presets, tests, troubleshooting |
| [doc/RUNNING.md](doc/RUNNING.md) | the pipeline step by step, targets and windows, parallelism, resuming, merging, counting, cost, reading the results |
| [doc/architecture.md](doc/architecture.md) | how the programs fit together: modules, the job queue, scan stages, the SDPB child process |
| [doc/db-schema.md](doc/db-schema.md) | the five databases and their conventions |
| [doc/candidate-blocks.md](doc/candidate-blocks.md) | the compressed block format of candidate and excluded sets |
| [doc/charlib.md](doc/charlib.md) | the exact character library: specs, kinds, command line, build cache |
| [doc/voa-names.md](doc/voa-names.md) | how a VOA is named (the grammar of `voa.name`) |
| [doc/atlas-fields.md](doc/atlas-fields.md) | the Anyon Atlas records: which fields are used and where they are stored |
| [data/README.md](data/README.md) | the data files compiled into the programs, and the Atlas input |
| `src/<module>/README.md` | one paragraph per program |

## Repository layout

```
CMakeLists.txt, CMakePresets.json   the build (presets: deps, deps-highs, release, debug, no-sdpb; tests: smoke, e2e)
deps/              the superbuild of the pinned dependencies (versions.cmake)
lib/               the engine, as static libraries
  core/            cyclotomic fields, exact modular data, canonical order, automorphisms, content keys
  vvmf/            the fundamental matrix Ξ, character spaces, q-series, the weight-two space, Aut orbits
  sdp/  lp/        SDP programs and certified windows, the voa-sdpb client; HiGHS with exact LP verdicts
  rh/  polar/      the RH bootstrap (certified box + exact selection); the polar-SDP search
  mlde/            MLDE extension and the S check
  exclude/         the exclusion tests
  charlib/         the exact character library
  catalogue/       gluing partners and the gluing test
  ident/           identification with known constructions
  blocks/          the compressed block format
  engine/          job queue, scan stages, checkpoints, configuration, SQLite
src/               the programs: rh-polar-char-sdp, polar-char-sdp, mlde-extensions, character-exclude,
                   simple-voa-identification, voa-admin (administration and one-off computations),
                   voa-sdpb (the SDPB child process), voa-sleep (a test module of the engine)
scripts/           Python drivers: run-pipeline.py, import, queue, snapshot, merge, seeding, counting
schema/            the SQL schemas of the databases (embedded into the programs)
config/scope.yaml  which (datum, c) targets exist
data/              Atlas records, catalogue specs, character-library data (see data/README.md)
tests/             unit (doctest), golden (recorded SDPB solves), script (pytest) and end-to-end tests
docker/            Dockerfile (build, test, slim runtime image)
third_party/       vendored headers, SQLite, and the SDPB submodule (see third_party/README.md)
environment.yml    a conda-forge environment (untested, see doc/BUILDING.md)
```

## Citation

If you use this software, please cite the paper (see also `CITATION.cff`):

```bibtex
@unpublished{LandscapeI,
  author = {Wang, Yu-Ping and Huang, Yu-tin and Lee, Sungjay},
  title  = {The Landscape of Rational Conformal Field Theories {I}: Bootstrapping Characters},
  year   = {2026},
  note   = {in preparation}
}
```

When you use the modular data, please also cite the Anyon Atlas (arXiv:2610.25439, arXiv:2611.24752) and its record
ids (such as `B11-00119`).

## License

The code, the documentation and the data computed by this repository are under the [MIT license](LICENSE),
Copyright (c) 2026 Yu-Ping Wang. Third-party code keeps its own licence (`third_party/README.md`).

The license does **not** cover the Anyon Atlas records in `data/atlas/`. They are the work of the authors of the
Atlas (arXiv:2610.25439, arXiv:2611.24752), and we know of no license for them. The modular data stored in the
databases this engine writes are derived from these records. Please cite the Atlas when you use them.
