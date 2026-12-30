# data/

Small, versioned data that the C++ libraries compile in (embedded at build time as string literals by
`scripts/embed-data.py`), so the binaries need no data files at run time. Databases are not kept here.

The four files of `charlib/` are read by the character library `lib/charlib`
([doc/charlib.md](../doc/charlib.md)). The two of `voa/` say what is known about VOAs beyond their constructions
([doc/voa-names.md](../doc/voa-names.md), [doc/schema8.md](../doc/schema8.md)); they change no character, so they are
not part of the hash of the character-library build cache. The top-level fields `kind`, `about` and `created` are
informational; the code reads the fields named below.

| file | content | read by |
|---|---|---|
| `charlib/catalogue-models.json` | the model table of charlib kind `catalogue` (`models`): per model the central charge `c`, the weights `h` in its primary order, the leaf block key, and for the composite models their exact rows to depth 40 | `lib/charlib/kind_catalogue.cpp`, `lib/charlib/naming.cpp` |
| `charlib/manual-recipes.json` | the recipes of charlib kind `manual` (`recipes`), keyed by spec id: the theory, the recipe kind and its form as a `c8` spec | `lib/charlib/kind_manual.cpp`, `lib/charlib/naming.cpp` |
| `charlib/ledger-refs.json` | the identified tables behind `ref` blocks of charlib kind `explicit` (`refs`), keyed by table hash: the datum key, the construction spec, the weights and the stored rows that put the built modules in the datum's primary order | `lib/charlib/kind_basic.cpp`, `lib/charlib/naming.cpp` |
| `charlib/exotic.json` | the VOAs known by theorem, charlib kind `exotic` (`entries`): the exotic VOAs of Part II, and two standard VOAs whose construction charlib does not evaluate (`no374`, Part II; `a1a4`, from the literature), which carry a `family`. Per entry the Anyon Atlas datum, `c`, the character vector, the name, the theorem it rests on (with its hypotheses) and the characters to depth 30 | `lib/charlib/kind_exotic.cpp`, `lib/charlib/naming.cpp` |
| `voa/identities.json` | the proven identities: constructions that are one VOA by a theorem (`identities`, each with any number of sides, a reference and a basis: `theorem`, or `standard` with the authors' review in `reviewed`), the rule `e8-split` (`rules`), the symmetries of recipes and ambient VOAs (`symmetries`), and the identities of Part II whose second side has no spec here yet (`paper_pairs_not_matched`). Applied by the naming code to decide what is one VOA; `rcft.db` (schema 8) holds them as the tables `identity` and `identity_side` (`voa-admin rcft identities --rcft R --record`) | `lib/charlib/naming.cpp`, `src/voa-admin/voas.cpp`; checked by `voa-admin charlib identities` |
| `voa/same-characters.json` | the recorded decisions on character vectors with several VOAs (`vectors`): per vector, keyed by its content key, the VOAs (groups of constructions by content key, with V_1) and the relations between them (`different` with evidence and reference, or `unknown`), and the file's `decided_by` and `decided_at`. It holds the 17 holomorphic vectors with 2 to 7 VOAs each (c = 16: `V_E8^2` and `V_D16+`; c = 24: Schellekens' list). `scripts/update-rcft-db.py --record-decisions` writes it into the tables of schema 8; `--decisions FILE` replaces it | `src/voa-admin/same_characters.cpp` (`voa-admin rcft same-characters`, `decide`, `migrate-voas`) |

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
