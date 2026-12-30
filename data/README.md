# data/

Small, versioned data that the C++ libraries compile in (embedded at build time as string literals by
`scripts/embed-data.py`), so the binaries need no data files at run time. Databases are not kept here.

All four files are read by the character library `lib/charlib` ([doc/charlib.md](../doc/charlib.md)). The top-level fields `kind` and `created` are
informational; the code reads the fields named below.

| file | content | read by |
|---|---|---|
| `charlib/catalogue-models.json` | the model table of charlib kind `catalogue` (`models`): per model the central charge `c`, the weights `h` in its primary order, the leaf block key, and for the composite models their exact rows to depth 40 | `lib/charlib/kind_catalogue.cpp`, `lib/charlib/naming.cpp` |
| `charlib/manual-recipes.json` | the recipes of charlib kind `manual` (`recipes`), keyed by spec id: the theory, the recipe kind and its form as a `c8` spec | `lib/charlib/kind_manual.cpp`, `lib/charlib/naming.cpp` |
| `charlib/ledger-refs.json` | the identified tables behind `ref` blocks of charlib kind `explicit` (`refs`), keyed by table hash: the datum key, the construction spec, the weights and the stored rows that put the built modules in the datum's primary order | `lib/charlib/kind_basic.cpp`, `lib/charlib/naming.cpp` |
| `charlib/exotic.json` | the exotic VOAs known by theorem, charlib kind `exotic` (`entries`): per entry the Anyon Atlas datum, `c`, the character vector, the name, the theorem of Part II it rests on (with its hypotheses) and the characters to depth 30 | `lib/charlib/kind_exotic.cpp`, `lib/charlib/naming.cpp` |

Keys such as `nrw:12.43.1@59/13` (datum keys) and the `ex<N>` ids of `exotic.json` are opaque identifiers: they enter
the spec hashes stored in existing databases and must not be renamed. The candidate number in Part II ("The Landscape
of Rational Conformal Field Theories II: Constructing VOAs") is the field `paper` of an exotic entry, not the number in
its id.

## `atlas/`: the input modular data

The bosonic records of rank 1 to 12 of the Anyon Atlas download (one file per rank, `bosonic-rank-RR-exact.json.gz`: the
member of the download byte for byte, gzip-compressed) and `SOURCE.json` (the download's name, size, sha256 and generation
date; for every member its size, sha256 and number of records). `scripts/import-atlas.py` turns them into `db/mtc.json` ([doc/atlas-fields.md](../doc/atlas-fields.md)).
These records are the work of the authors of the Anyon Atlas (arXiv:2610.25439, arXiv:2611.24752); we know of no license
for them, and the license of this repository does not cover them. Please cite the Atlas, and its record ids, when you use
them.

## `catalogue/specs.json`: constructions of the catalogue

The construction specs (`spec`, with its id `spec_id` = sha256 of the canonical JSON) that `voa-admin catalogue build
--specs data/catalogue/specs.json` adds to the series families and catalogue models; only `spec` is read, in key order.
