# Candidate blocks

A set of candidate vectors of one character space is stored as a sequence of compressed blocks, not as one database
row per vector. The same format serves three kinds of set:

- the candidate set and the `viable` set of a space, in `candidates.db` (`cand_set`, `cand_block`);
- each excluded set, in `archive.db` (`excluded_set`, `excluded_block`).

A large space can hold hundreds of millions of points. The format keeps such a space to tens of megabytes, while
membership tests and lookups by position stay fast. The code is in `lib/blocks`; the command line is
`voa-admin blocks` (`src/voa-admin/blocks.cpp`).

## Points and rows

- A **point** is a coordinate vector a of the space: d integers, in the coordinates of `character_space.a_to_p`.
  It is always the lexicographically smallest member of its orbit under the automorphisms of the datum
  (`lib/vvmf/orbits.hpp`), so a set holds each orbit once.
- A space whose a has no coordinates (d = 0, a single character vector) has no blocks; its set has `orbits` 0 or 1.
- The points of a set are in strictly increasing lexicographic order. A **row** `[a_1, ..., a_d, n]` stands for the n
  points a, a + e_d, …, a + (n − 1) e_d, where e_d is the last unit vector. Consecutive points that differ by 1 in
  the last coordinate share a row.
- A **block** holds at most 131,072 rows, in order. It records the number of points of the set before it
  (`first`), its own number of points (`points`) and rows (`rows`), and its first row (`first_row`, JSON, used for
  binary search).

## Encoding of a block

1. Write the d + 1 columns (a_1, …, a_d, n) of the block's rows, one column after another. In each column write the
   first value and then the differences of consecutive values.
2. Write all values as signed little-endian integers of one width w ∈ {2, 4, 8} bytes: the smallest width that
   holds every value (`width`).
3. Compress the byte string with the set's `codec`:
   - `bz2` (level 9) is the default.
   - `zstd` and `zstd:N` (level N) can also be read and written (`--codec`). They are faster to decode, which helps
     for sets that are decoded very often.

   On a set of about 196 million orbits (636 blocks), bz2 gave 39.7 MB in 229 s and zstd at level 12 gave 51.8 MB
   in 146 s. Even zstd at level 19 stayed about 20% larger than bz2. bz2 decodes at about 145 MB/s, which is fast
   enough to stream a set through the gluing test.

To decode: decompress, read rows × (d + 1) integers of width w, and take the running sum of each column.

The set records `blocks_sha256`: the sha256 of the concatenated sha256 hex digests of its blocks' data, in order.

## Membership and position

To look up a point a:

1. binary-search the blocks by `first_row`;
2. decode that one block;
3. binary-search its rows for the last row r ≤ a.

Then a is in the set exactly when a = r + j e_d with 0 ≤ j < n (the first d − 1 coordinates equal). Its **index**
in the set is `first` + the points of the earlier rows of the block + j.

An open candidate has no label. Its address is (space, population, index).

```bash
voa-admin blocks list --db candidates.db --space-key KEY                       # the sets of a space
voa-admin blocks dump --db candidates.db --space-key KEY [--population candidates] [--from 0] [--n 10]
echo '[[0,1],[2,3]]' | voa-admin blocks contains --db candidates.db --space-key KEY   # index of each point, or -1
```

## Populations

A space has up to two sets in `candidates.db`:

- **`candidates`**: every candidate of the space, one per Aut orbit. The merge writes it from the consistent vectors
  of the result, and it grows by union when another result of the same space is merged.
- **`viable`**: the candidates that glue with every gluing partner of the catalogue. In this pipeline the candidates
  already glue with every partner (the RH selection and character-exclude test gluing), so the viable set is an
  **alias** of the candidate set: `same_as = 'candidates'`, with no blocks of its own.

### Gluing

`voa-admin blocks glue` computes a viable set that differs from the candidate set, for example for a candidate set
imported from an enumeration that did not glue (`blocks put-set`):

```bash
voa-admin blocks glue --db candidates.db --rcft rcft.db --mtc db/mtc.json --catalogue db/catalogue/current.db \
    [--space LABEL,...] [--cmin C --cmax C] [--depth 30] [--jobs 3] [--verify N]
```

The partners are those of `catalogue::find_partners`: catalogue theories, and products of up to three of them, that
realise the conjugate datum at c̃ = 8k − c. At c = 12 a candidate must also glue with itself. The test
`catalogue::glue` is rewritten as exact linear conditions on a (`lib/catalogue/glue_forms.hpp`):

- the target's state counts are affine in a, so each coefficient of the glued series is affine in a too;
- the equations of one row map are reduced once per space to at most d integer rows;
- each point is then tested by a few integer dot products, with 128-bit sums and FLINT for large coefficients.

`--verify N` also runs `catalogue::glue` directly, on the exact characters of about N points per space. If the two
disagree anywhere, the space is not written. Candidates removed by gluing are not stored point by point; they are the
difference of the two sets. `voa-admin blocks why` recomputes, for any point, which partners it fails to glue with.

## Excluded sets

An excluded set (`archive.db`, `excluded_set` and `excluded_block`) uses the same format, with one test per set and
one more column per block, `certificates`: the JSON certificate of each point, one line per point in point order,
compressed with the set's codec. A line leaves out the members that equal the set's own (host, job, time, …), and a
point without a certificate has an empty line.

```bash
voa-admin blocks excluded --archive archive.db [--test T] [--space-key K] [--certificates 1]
```
