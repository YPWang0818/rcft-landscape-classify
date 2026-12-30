# third_party

Third-party code used by the build. Nothing here is modified.

## Vendored files

| library | version | file | licence | sha256 of the file |
|---|---|---|---|---|
| doctest | 2.4.11 | `doctest/doctest.h` | MIT (`doctest/LICENSE.txt`) | `44faa038e9c3f9728efbda143748d01124ea0a27f4bf78f35a15d8fab2e039fb` |
| nlohmann/json | 3.11.3 | `nlohmann/json.hpp` | MIT (`nlohmann/LICENSE.MIT`) | `9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6` |
| rapidyaml | 0.10.0 | `ryml/ryml_all.hpp` (the release's single header) | MIT; bundled parts under BSD-2-Clause, MIT and BSL-1.0 (`ryml/LICENSE.txt`) | `df008b0aa5a1cc675aaea784116f6cf30526d2716d09fcc059f955dca11209eb` |
| SQLite amalgamation | 3.52.0 | `sqlite3/sqlite3.c`, `sqlite3/sqlite3.h` | public domain (`sqlite3/LICENSE.md`) | `sqlite3.c`: `a503acc9fe98f628eed36eb2aa2116a26f2541270d757f9b7cdbc2f19eb72b8f` (release zip: `45d0fea15971dd1300e5b509f48ca134621e10d9297713b64618fbca21b325fa`) |

`src/voa-sdpb/shim/` (`sdpb_wrapper.{cxx,hxx}`) is copied unchanged from sdpb-python v0.4.0
(github.com/YPWang0818/sdpb-python, commit 65d9416, `src/sdpb_python/cpp/`), MIT (`src/voa-sdpb/shim/LICENSE`).

## Submodule

`sdpb/` is a git submodule: the SDPB fork github.com/YPWang0818/sdpb at commit
`fc8310acd924c303893489f094d92628d9110875` (MIT, `sdpb/LICENSE`). The dependency build refuses any other commit
unless `-DRLC_SDPB_ALLOW_UNPINNED=ON` is given. Clone with `--recursive`, or run `git submodule update --init` after
cloning.

## Fetched by the dependency build

`cmake --preset deps` downloads these and builds them into `build/deps/prefix`. The pins (commit and sha256) are in
`deps/versions.cmake`.

| library | pin | licence | role |
|---|---|---|---|
| HiGHS | v1.16.0 (`f3f113d`) | MIT | LP solver, linked statically into every program |
| RapidJSON | `24b5e7a` | MIT (see its `license.txt`) | headers needed by SDPB |
| Elemental (fork of the bootstrap collaboration) | `4e03e7a` | mostly BSD-2-Clause (see its `LICENSE`) | dense linear algebra of SDPB |
| SDPB | the submodule above | MIT | the semidefinite-program solver inside `voa-sdpb` |

System libraries (GMP, MPFR, FLINT, Boost, OpenBLAS, METIS, Open MPI, zlib, bzip2, zstd) are not shipped; see
`doc/BUILDING.md`.
