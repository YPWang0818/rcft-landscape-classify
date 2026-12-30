# The Anyon Atlas records: fields and where they go

The input modular data are the bosonic records of rank 1–12 of the Anyon Atlas (arXiv:2610.25439,
arXiv:2611.24752). They are shipped in `data/atlas/`, one file per rank, `bosonic-rank-RR-exact.json.gz`: the member
`bosonic/anyonatlas-bosonic-rank-RR-exact.json` of the Atlas's full exact JSON download, byte for byte,
gzip-compressed. `data/atlas/SOURCE.json` records the download's name, size, sha256 and generation time, and for
each member its size, sha256 and number of records. The records are the work of the Atlas's authors and are not
covered by this repository's licence; please cite the Atlas and its record ids.

## Files

Each file is `{schemaVersion, generatedAt, valueMode, selectedContent, conventions, records[]}`, with `valueMode =
"exact"`. The conventions:

- simple objects are indexed from zero;
- T is given by its diagonal;
- fusion rules are sparse `[i, j, k, N_ij^k]` with i ≤ j, and omitted coefficients are zero.

Records have ids `B<rank>-<n>` (`B03-00019`). There are 614 pseudo-unitary records up to rank 12, and the pipeline
uses only these (`scripts/import-atlas.py` selects the records tagged `Pseudo-unitary`).

## Exact values

- **`modularData.S[i][j]`** is a sum of terms `[±][n*]E(p/q)` or `[±]n`, with n an integer and `E(p/q)` =
  e^{2πi p/q}. So the entries lie in ℤ[ζ_N]. S is **unnormalised, with S₀₀ = 1** (S₀ₐ = dₐ): this is Ŝ = S/S₀₀.
  The parser (`lib/core/cyclotomic.hpp`) reads integers, `E(p/q)` and `+ - *`. Each `E(p/q)` becomes ζ_N^{pN/q},
  with N the lcm of all denominators of the record; the result is then reduced mod the cyclotomic polynomial Φ_N.
- **`modularData.T[i]`** is `1` or `E(p/q)`: the twists θᵢ = e^{2πi hᵢ} (`tEncoding = "diagonal"`).
- **`identifiers.centralCharge`** is a rational in [0, 8): c mod 8. It is checked against the Gauss sum
  Σ θₐ dₐ² = D e^{2πi c/8}.
- **`identifiers.globalDimensionSquared`** is LaTeX, for display only. It is not used: D² is recomputed exactly as
  Σ dₐ².
- Several numeric fields are **floats** (algebra dimensions in `condensations`, global dimensions in
  `primeFactors`, `primeDecompositions` and `knownProductRealization`). They are never stored; anything they would
  give is recomputed exactly.

## The import

`scripts/import-atlas.py` runs two steps of `voa-admin mtc` on each selected record:

- `normalise` puts the record into the canonical exact form: Ŝ in Q(ζ_{ord T}) as `{"N", "c"}` coefficient vectors,
  h mod 1 as rationals, objects in the canonical order [vacuum | self-dual by h | pair representatives by h | their
  conjugates], the automorphism group, and the content key.
- `check` validates the record exactly:
  - Ŝ is symmetric with real dₐ, Ŝ Ŝ† = D² I, and Ŝ² = D² C with C a permutation (the conjugation);
  - θ₀ = 1 and (Ŝ T)³ = p₊ Ŝ²;
  - c mod 8 from the Gauss sum agrees with the Atlas value;
  - the Verlinde formula gives non-negative integers equal to the Atlas fusion rules;
  - the record is pseudo-unitary;
  - the second Frobenius–Schur indicators agree with the Atlas values, and the ν_n bound holds.

The result is `db/mtc.json`. Each record there keeps the Atlas record (`atlas`, without the modular data) next to
the normalised fields: `atlas_id`, `rank`, `ord_T`, `N`, `c_mod8`, `h`, `S`, `dual`, `n_selfdual`, `n_pairs`,
`fusion`, `automorphisms`, `aut_order`, `atlas_to_canonical`, `content_key` and the validation.

## Where each field goes

`voa-admin rcft import-mtc`, called by the merge, writes `db/mtc.json` into `rcft.db`. Every Atlas object index is
relabelled to its canonical position. Every field that can be computed is cross-checked exactly first; a field that
fails is reported and not stored.

| Atlas path | stored in | check at import |
|---|---|---|
| `id` | `modular_data_ref(source 'anyon-atlas', ref)`, with `object_map` | |
| `identifiers.rank`, `kind` | `modular_data.rank` | |
| `identifiers.centralCharge` | `modular_data.c_mod8` | Gauss sum |
| `identifiers.globalDimensionSquared` | not stored (LaTeX) | |
| `identifiers.secondFrobeniusSchurIndicators` | `md_property.second_fs_indicators` | |
| `modularData.S`, `T` | `modular_data.s_hat`, `modular_data.h` | full validation (above) |
| `fusionRules.lifts[0].coefficients` | `md_fusion` (sparse) | equal to Verlinde from S |
| `propertiesAndRealizations`: property tags and flags (`prime`, `pointed`, `selfDual`, `spin`, `multiplicityFree`, `integerDimensions`, `weaklyIntegral`, `positiveDimensions`, `fusionSimple`, `largestFusionCoefficient`, `frobeniusSchurExponent`, …), `chernSimonsEligibility` | `md_property` | the computable flags (pointed, self-dual, integrality, positivity, largest N, FS exponent) |
| `propertiesAndRealizations.primeFactors[]`, `primeDecompositions[][]` | `md_decomposition` (factor ids and object indices; floats dropped) | the factors restrict to the record, by content key |
| `propertiesAndRealizations.realizations[]`, `knownProductRealization`, `whitelistedRealizations[]` | `md_realization` (`kind` lie, abelian, product, known-product, whitelist, …; the Atlas entry as JSON) | |
| `invertibleObjectsAndSymmetryGroups.invertibleObjectGroups[]` | `md_invertible` | the objects with d = 1, the group from fusion |
| `invertibleObjectsAndSymmetryGroups.modularDataSymmetryGroup`, `fusionRingSymmetryGroups[]` | `md_symmetry` | the generators lie in our automorphism group, an independent check of the canonical form |
| `condensations.condensation.algebras[]`, `rejectedCandidates[]`, `unresolvedCandidates[]` | `md_condensable_algebra` (multiplicities, `state`, `guaranteed`, `lagrangian` = a rank-1 condensate, modular invariants) | θ = 1 on the support, Σ nₐ dₐ = dim, z commutes with S and T, |A|² = D² for Lagrangian algebras |
| `condensations.condensation.completelyAnisotropic` | `md_property.flags` | |
| `condensations.fermionicNeutralSectors[]` | `md_fermionic_sector` (links to supermodular `F…` ids) | |
| `fusionSubcategories.fusionSubcategories[]`, `tannakianSubcategories[]`, `superTannakianSubcategories[]` | `md_fusion_subcategory` (`kind` fusion, tannakian, super-tannakian) | closed under fusion; θ = 1 (±1 for super-Tannakian) |

Only pseudo-unitary records carry `condensations.condensation`, `tannakianSubcategories` and
`chernSimonsEligibility`; every record carries the rest.

## Use in the pipeline

- Ŝ arrives exactly in ℤ[ζ_N], so the import needs no numerics.
- The Lagrangian algebras that are certain (rank-1 condensates flagged `guaranteed`) are copied into
  `bootstrap_data.db` (`mtc.lagrangian`). The Lagrangian test of `character-exclude` uses them, after validating each
  one again exactly.
- The Atlas symmetry group is an independent check of our automorphism group, which reduces candidates to orbits.
