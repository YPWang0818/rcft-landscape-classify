# charlib: the exact character library (`lib/charlib`)

`charlib::build(spec, n)` takes the spec of a VOA construction and returns a `CharTable`: the central charge and
**every irreducible module** of the construction. Each module comes with its true conformal weight h, a JSON label
and **exactly n** integer coefficients (the state counts at q^{h − c/24 + t}, t = 0, …, n − 1). The vacuum module
is always first. Every number is exact (FLINT); no coefficient is ever rounded.

charlib is used for:

- building the **catalogue** of known theories (`voa-admin catalogue build`, [db-schema.md](db-schema.md));
- **identification**: a candidate is identified when a construction's modules have exactly its characters;
- the **merge**, which rebuilds every construction it stores from its spec and checks it against the vector;
- **naming** constructions ([voa-names.md](voa-names.md)).

## Specs

A spec is canonical JSON: `{"charlib": 1, "kind": …, …}`, rationals as strings `"p/q"`, no floats
(`charlib::canonical_spec` adds the version tag and rejects floats). The spec id is the sha256 of the sorted, compact
dump. It is the content key of a theory in `catalogue.db` and of a construction in `rcft.db` (`construction.spec`
and `construction.content_key`; a VOA can have several constructions, [schema8.md](schema8.md)). The spec format is
compatible with the earlier Python implementation of the library, so ids computed by either agree.

`voa-admin charlib kinds` lists the kinds:

| kind | spec (main fields) | what |
|---|---|---|
| `affine` | `{"g": "E7", "k": 2}` | the affine VOA L_k(g) for every simple g: the Kac–Peterson lattice sum, and theta functions for A_r at level 1 |
| `holomorphic` | `{"c": 24, "V1": "A1,4^12"}` | the holomorphic VOAs with N_P = 1: V_E8 (`"c": 8, "V1": "E8,1"`), V_E8² and V_D16+ at c = 16, and the 71 of Schellekens' list at c = 24 |
| `c8` | `{"recipe": {"kind": "sce", "blocks": [key, …], "generators": [[label, …], …]}}` | a simple-current extension of a product of blocks (fixed points resolved). Other recipes: `product`, `explicit`, `coset`, `product_manual`, `vl_plus`, `lattice`, `lattice_orbifold`, `lattice_s3`, `e8_commutant`, `e8_s3`, `haagerup` |
| `catalogue` | `{"models": [name, …]}` | products of the 189 catalogue models of `data/charlib/catalogue-models.json` |
| `manual` | `{"theory": …}` | the hand-built constructions of `data/charlib/manual-recipes.json` |
| `explicit` | `{"blocks": [key or ref, …], "modules": [[[[label per block], mult], …], …]}` | modules given as sums of products of block modules; a `ref` block is a stored table (`data/charlib/ledger-refs.json`), built from its own spec |
| `product` | `{"factors": [spec, …]}` | the tensor product; labels are concatenated |
| `inner_orbifold` | `{"blocks", "generators", "h": {key: [s, n]}}` | the orbifold by an inner automorphism exp(2πi h(0)) |
| `so3_orbifold` | `{"blocks", "generators", "S", "group"}` | orbifolds of su(2) blocks by finite subgroups of SO(3) (the Klein group, D_n, A4, S4, A5) |
| `orbifold_commutant`, `fixed_point_subalgebra`, `u1_coset_extension` | see `lib/charlib/{orbcomm,inner_orbifold}.cpp` | commutants inside inner orbifolds, fixed points of an involution times an inner automorphism, extensions of U(1) cosets |
| `e8_commutant`, `e16_commutant`, `d16_commutant`, `ambient_commutant` | `{"blocks", "generators", "factors" \| "rep" \| "ambient", …}` | commutants in V_E8, V_E8², V_D16+ and other named ambient VOAs, by branching under embedded affine algebras |
| `mirror_extension`, `sl3_parafermion_extension` | see `lib/charlib/{mirror,sl3pf}.cpp` | mirror extensions along a conformal embedding; extensions of the sl3 parafermions K(sl3, k) |
| `exotic` | `{"id": "ex300"}` | a VOA known by theorem, with its characters stored to depth 30 in `data/charlib/exotic.json`: the exotic VOAs of Part II, and two standard VOAs whose construction charlib does not evaluate, `no374` = `(A1,1 x G2,3)^S3` (Part II) and `a1a4` = `A1,1^A4` (from the literature), whose entries carry a `family`; see each entry's `reference` |
| `series` | `{"c": "p/q", "modules": [{"h", "coeffs", "label"}, …]}` | a literal table |

**Blocks** (`charlib::block(key)`, `lib/charlib/blocks.hpp`) are the building blocks of extensions and orbifolds.
Their keys are:

| key | VOA |
|---|---|
| `A1,5`, `E7,1`, `G2,2`, … | affine VOAs; module labels are Dynkin labels |
| `M(p,p')`, `Ising` | minimal models |
| `U1(2N)`, `U1+(2N)` | rank-one lattice VOAs and their Z2 orbifolds |
| `SO(n)_1` | free fermions |
| `PF<k>` | parafermions |
| `Potts3`, `TriPotts3` | the D-type minimal models M(6,5)_D and M(7,6)_D |

The order of the modules and their labels follow the earlier implementation exactly, so that stored row maps stay
valid.

The 82 composite models of kind `catalogue` carry a native spec, and their stored rows remain as the check
(`voa-admin charlib model-check`). The spec of a model is the first candidate, in a stated order, that reproduces its
rows; it is not the only one. Other specs can have the same characters (the generator on the other spinor of a D
block, the conjugate current of an A or E6 block, the other Z2 current of M(5,4)). Whether two such specs are one VOA
is not decided by the characters; the catalogue keeps one spec per model.

## Command line

```bash
voa-admin charlib kinds                                                       # the kinds
voa-admin charlib build --depth 10 '{"kind":"affine","g":"E8","k":2}'          # one table, as JSON
voa-admin charlib build --depth 10 @spec.json                                  # spec from a file
voa-admin charlib name '{"kind":"holomorphic","c":24,"V1":"A1,4^12"}'          # its name: V(A1,4^12)
echo '[{"key":"x","spec":{...}}, ...]' | voa-admin charlib names [--rcft db/rcft.db]   # names of a set (below)
voa-admin charlib identities [--depth N]         # the proven identities of data/voa/identities.json, each checked
voa-admin charlib split [--depth N] SPEC         # the rule e8-split on one construction: the product it equals
voa-admin charlib model-check [--depth N] FILE   # candidate specs of catalogue models against their stored rows
voa-admin charlib coverage --depth 30 FILE...    # build every spec of spec files, report built/failed per kind
voa-admin charlib compare FIXTURE...             # compare with reference tables (as in tests/golden/charlib)
```

`charlib names` reads a JSON array of `{"key", "spec"}` and prints, for each, `name`, `name_tex` (null for a
described construction), `family`, `canonical` and `construction_form` (the canonical form with and without the
proven identities; equal for two specs only if they are one VOA by construction or by those identities), `identities`
(the ids the canonical form used), and `current_group`: the whole group of a simple-current extension in standard
form, null otherwise. When the group cannot be decided, `current_group_undecided` gives the reason. Discriminators
are chosen over the whole set. With `--rcft DB` the identities are those of that database (schema 8); otherwise the
table built into the program. `VOA_IDENTITIES=FILE` replaces the identity table for one call.

An example of a simple-current extension:

```bash
voa-admin charlib build --depth 5 \
  '{"kind":"c8","recipe":{"kind":"sce","blocks":["A1,1","A1,1","A1,1","A1,1"],"generators":[[[1],[1],[1],[1]]]}}'
# c = 4; named Ex(A1,1^4; Z2)
```

The catalogue:

```bash
voa-admin catalogue families                                  # the series-family entries (JSON)
voa-admin catalogue build --out db/catalogue/catalogue-1.db --version 1 --mtc db/mtc.json \
    [--specs data/catalogue/specs.json] [--depth 40] [--no-families]
voa-admin catalogue add-rcft --in CAT --rcft rcft.db --mtc db/mtc.json --out NEW --version N
                                                              # CAT plus every VOA of rcft.db (schema 8), one
                                                              # theory per VOA under its primary construction
voa-admin catalogue rename --in OLD --out NEW --version N     # names recomputed, nothing else changed
voa-admin catalogue partners --c C [--catalogue DB] < record  # the gluing partners of a datum at c
```

`catalogue build` writes the series families (`lib/charlib/families.cpp`: affine VOAs, minimal models and their
extensions, lattice VOAs, parafermions, holomorphic VOAs, …), the catalogue models, and then every spec of the
`--specs` files. Each chiral algebra gets one entry. A series-family entry whose characters equal those of an
earlier entry is dropped and listed in the report under `same_voa`; these are diagram-automorphism images and
conformal embeddings such as D8,1/Z2 = E8,1 or V_√6Z⁺ = PF4. Entries from the spec files are kept, with
`same_characters_as` pointing to the earlier entry. A spec that charlib cannot build is reported and left out
(unless `--series FILE` supplies its table).

## Verification

- The unit tests (`tests/unit/test_charlib*.cpp`) compare charlib to depth 30 with the reference tables of
  `tests/golden/charlib/*.json`. These were exported from the earlier implementation and cover affine VOAs, blocks
  and their extensions, simple-current extensions and products, explicit tables, the catalogue models and the series
  families.
- The merge checks every identification by building the construction from its spec and comparing it with Ξ P(a) of
  the vector, exactly, to depth 30, through the stored row map.
- The catalogue's characters are computed by the same code. The only stored characters are those of the entries of
  kind `exotic` (from Part II and, for `a1a4`, the literature) and of literal `series` specs.
- `voa-admin charlib identities` builds both sides of every proven identity and compares their characters (to depth
  30 by default) and canonical forms. Equal characters are necessary, not sufficient: an identity holds by its
  reference ([voa-names.md](voa-names.md), "Proven identities").

## Build cache

`voa::charlib::set_cache_dir(dir)` turns on a disk cache of builds. It is off by default. `voa-admin rcft check
--charlib-cache DIR` uses it, and `scripts/update-rcft-db.py` passes `db/charlib-cache`.

- A build that takes at least a second is written to `<dir>/<source hash>/<id[0:2]>/<spec id>.json`. The file holds
  c and, per module, the exact h, label, conjugate and coefficients.
- A later build of the same spec at the same or a smaller depth reads the file back, truncated. A deeper build is
  computed and replaces it.
- Nested builds go through the cache too (the factors of a product, the blocks of a commutant), so a new product of
  cached heavy factors is cheap.
- The **source hash** (`VOA_CHARLIB_HASH`, generated at build time by `cmake/BuildStamps.cmake`) is a sha256 over
  `lib/charlib`, `lib/core` and `data/charlib`. Any change to the character code or its data starts an empty cache,
  so a stale entry is never read. Old hash directories can be deleted.
- Files are written to a temporary name and then renamed, so several processes may share the directory. A damaged
  entry is rebuilt.

The merge rebuilds every construction it stores. Some take minutes: commutants of lattices refined by coroots,
E8 × E8 commutants, some lattice recipes. Without the cache they would be built again at every merge.

## Names

`charlib::voa_name(spec)` gives the plain name of a construction, its TeX form and its family. `voa_names(specs)`
does the same for a set of constructions, adding a discriminator only where two different specs would share a name.
`charlib::current_group_of(spec)` gives the whole current group of a construction (`construction.current_group` in
`rcft.db`), and the canonical form applies the proven identities of `data/voa/identities.json`. The rules are in
[voa-names.md](voa-names.md). Every name in the engine comes from this one function: the catalogue build, the
identification stage, seeding and the merge. Tests: `tests/unit/test_charlib_naming.cpp`,
`tests/unit/test_charlib_groups.cpp`, `tests/e2e/voa-names.sh`.
