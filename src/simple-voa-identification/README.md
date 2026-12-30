# simple-voa-identification (scan mode)

The last scan stage. It looks for known constructions with the characters and modular data of every consistent
vector: theories of `catalogue.db` and products of up to three of them (times copies of V_E8 and the c = 16 lattice
VOAs, which leave the datum unchanged), and simple-current extensions of products of blocks (`lib/ident`). A match
is exact: the multiset of (weight, character) of the construction's modules equals that of the vector's primaries
through depth 30. A character vector does not determine a VOA, so the result is every group of matching
constructions (one group per canonical form, `doc/voa-names.md`), not one winner. The merge stores the representative
of the first group as a character-library spec (`doc/charlib.md`), rebuilds and checks it, and reports the other
groups (`doc/schema8.md`).

    simple-voa-identification --db db/bootstrap_data.db --defaults src/simple-voa-identification/defaults.yaml \
        [--owner NAME] [--once]
