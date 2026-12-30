# VOA names

This guide describes how a vertex operator algebra is named in `rcft.db` (`voa.name`, `voa.name_tex`) and in
`catalogue.db`. The guide is enforced by code: every name is computed from the construction by
`lib/charlib/naming`, as described in the last section.

## Principles

1. **A name is a formula for the construction, written by code.** It is a function of the construction spec
   (`voa.construction`): the same spec always gives the same name, and no name is typed by hand. The only fixed
   strings are the proper names of the table "Proper names" below.
2. **One notation for one algebra.** Every building block has exactly one spelling (table "Atoms").
3. **Two forms, one grammar.** The plain name is ASCII, short, and can be typed into a search box. One function
   makes the TeX name from the plain name. A plain name that the grammar below does not accept is a bug.
4. **Every name typesets, or it is plain text.** A VOA either has a name of the grammar, whose TeX form compiles, or
   it has a description in pure text and no TeX form. There is nothing in between: no half-formula, and no free text
   passed to a TeX renderer (section "Typesetting").
5. **Nothing but the construction.** A name contains no remark, no sentence, no `=`, no `?`, no weight-one algebra,
   no reference, no key or number of another database, and no name of an internal code path (`vl_plus`). What a
   reader should also know (V_1, why the construction works, an alternative description, the reference) goes to
   `voa.reference`.
6. **The label identifies, the name describes.** `V8.26` is an identifier. A name need not determine the VOA up to
   isomorphism, but two VOAs with different constructions must not show the same name (see "Discriminators").
7. **A VOA with several descriptions** takes the name of the construction stored for it. The catalogue keeps one
   entry per VOA, the first in this order: proper name, minimal model, affine, lattice, parafermion, product,
   extension, orbifold, commutant.

## Atoms

| VOA | plain | TeX | not written |
|---|---|---|---|
| affine VOA L_k(g) | `A1,3`, `E7,2` | `A_{1,3}`, `E_{7,2}` | `SU(2)_3`, `(G2)_1`, `SO(9)_1`, `Sp(6)_1`, `L_3(\mathfrak{a}_1)` |
| Virasoro minimal model of c = 1 − 6/(m(m+1)) | `M(m+1,m)`: `M(4,3)`, `M(5,4)` | `\mathcal{M}(4,3)` | `Ising`, `L1/2`, `L7/10`, `L4/5`, … |
| its D- and E-type extensions | `M(6,5)_D`, `M(12,11)_E6` | `\mathcal{M}(6,5)_D`, `\mathcal{M}(12,11)_{E_6}` | `Potts3`, `TriPotts3` (= `M(7,6)_D`) |
| rank-one lattice VOA of √N·ℤ, N even (N modules, h = j²/2N) | `U1(N)` | `V_{\sqrt{N}\mathbb{Z}}` | `U(1)_N`, a bare `U1` |
| its Z2 orbifold | `U1(N)^+` | `V_{\sqrt{N}\mathbb{Z}}^+` | `U1+(N)` |
| parafermion VOA K(sl2, k) | `PF7` | `\mathrm{PF}_{7}` | `PF_7` |
| parafermion VOA K(g, k), g ≠ sl2 | `PF(A2,7)` | `\mathrm{PF}(A_{2,7})` | `K(sl3, 7)` |
| lattice VOA of a root lattice or a named lattice | `V_E8`, `V_D16+`, `V_Leech` | `V_{E_8}`, `V_{D_{16}^+}`, `V_{\Lambda}` | `E8,1` for V_E8 (see below) |
| lattice VOA of a root lattice with glue | `V_(A1 A13)[1 7]` | `V_{(A_1A_{13})[1\,7]}` | |
| any other lattice VOA, by its Gram matrix | `V_[[2,1],[1,4]]` | `V_{\left(\begin{smallmatrix}2&1\\1&4\end{smallmatrix}\right)}` | |

Rules for the atoms:

- **Lie types.** One letter where two coincide: `A1` (not B1, C1), `B2` (not C2), `A3` (not D3). so(4) is
  `A1,1 x A1,1`, never `D2`. The orthogonal and symplectic names translate as `SO(2n+1)_k = Bn,k`,
  `SO(2n)_k = Dn,k`, `Sp(2n)_k = Cn,k`, with `SO(3)_1 = A1,2`, `SO(2)_1 = U1(4)` and `SO(1)_1 = M(4,3)`.
- **Level-one simply-laced algebras are lattice VOAs**, but they keep the affine name (`A2,1`, `D8,1`, `E7,1`). The
  exception is E8: L_1(E8) is `V_E8`, because it is holomorphic and is named with the other holomorphic VOAs.
- **Minimal models** are always `M(m+1,m)`, larger index first. `L1/2 = M(4,3)`, `L7/10 = M(5,4)`, `L4/5 = M(6,5)`,
  and so on.
- **A W-algebra or coset factor that is not an atom** gets no symbol of its own. The VOA is named by the
  construction stored for it, which for these is a commutant.

## Proper names

| VOA | plain | TeX |
|---|---|---|
| the moonshine module | `V^natural` | `V^{\natural}` |
| the Leech lattice VOA | `V_Leech` | `V_{\Lambda}` |
| holomorphic VOAs of c = 8, 16 | `V_E8`, `V_E8^2`, `V_D16+` | `V_{E_8}`, `V_{E_8}^{\otimes 2}`, `V_{D_{16}^+}` |
| holomorphic VOAs of c = 24 with V_1 ≠ 0 (Schellekens' list) | `V(A8,2 F4,2)`: `V(` V_1 `)` | `V(A_{8,2}F_{4,2})` |
| an exotic VOA named after the fusion category whose Drinfeld centre is its module category | `V_Haagerup` | `V_{\mathrm{Hg}}` |
| an exotic VOA known by theorem (charlib kind `exotic`): its name is the construction of the theorem, written in the grammar and fixed in its entry of `data/charlib/exotic.json` | `A6,1<A1,56>`, `Com(Vir(48/5), V_E8^2)` | `A_{6,1}\langle A_{1,56}\rangle`, `\mathrm{Com}(\mathrm{Vir}_{48/5}, V_{E_8}^{\otimes 2})` |

The number in Schellekens' list is a reference, not part of the name: Schellekens' No. 36, with V_1 = A8,2 F4,2, is
`V(A8,2 F4,2)`. Inside `V( )` the factors of V_1 are separated by a space, and a power is written `^n`: `V(A1,4^12)`.

## Constructions

```
name       := atom | proper name | product | extension | orbifold | commutant | generated
product    := name " x " name " x " ...
extension  := "Ex(" name ")"  |  "Ex(" name "; " group ")"
orbifold   := name "^" group  |  "(" product ")^" group
commutant  := "Com(" name ", " name ")"
generated  := name "<" gens ">"                      (exotic VOAs only)
gens       := gen " x " gen " x " ...   with   gen := name | "U1" | n " " name
group      := Z2 | Z3 | ... | Z2xZ2 | Z2xZ4 | S3 | A4 | S4 | A5 | Dn | "+"
```

**Generated subalgebras** are used for the exotic VOAs known by theorem. `X<G>` is the subalgebra of `X`
generated by `G` and the explicit vectors of the theorem (TeX `X\langle G\rangle`). Inside `<>` only:

- a bare `U1` is one Heisenberg current (`\mathfrak{u}(1)`; `U1^2` for two);
- `n Y` is n copies of `Y` (`15 M(4,3)`, TeX `15\,\mathcal{M}(4,3)`).

The name does not show the explicit vectors; `voa.reference` says what they are. The atom **`Vir(c)`** is the
Virasoro VOA of central charge c (`\mathrm{Vir}_{48/5}`), used where it is not a minimal model.

| construction | plain | TeX | rules |
|---|---|---|---|
| tensor product | `A1,1 x G2,3`, `E6,1^2` | `A_{1,1} \otimes G_{2,3}`, `E_{6,1}^{\otimes 2}` | factors in the order of the atom table (affine by type, rank and level; minimal; `U1`; `PF`; composite factors; holomorphic factors last); equal factors as a power; a factor that is itself a product is flattened |
| simple-current extension by a group G of currents | `Ex(A1,2 x A15,1; Z4)` | `\mathrm{Ex}_{\mathbb{Z}_4}(A_{1,2} \otimes A_{15,1})` | G by its structure (`Z2xZ2`, not the order 4); also for one block: `Ex(A1,44; Z2)` |
| any other conformal extension (gluing, mirror extension, a list of modules) | `Ex(G2,2 x M(10,9))` | `\mathrm{Ex}(G_{2,2} \otimes \mathcal{M}(10,9))` | no group |
| fixed points of a finite group G of automorphisms | `G2,3^Z3`, `(B4,1 x Ex(A1,1 x A1,7; Z2))^Z2`, `V_E8^S3` | `G_{2,3}^{\mathbb{Z}_3}`, `V_{E_8}^{S_3}` | `^+` only for the −1 involution of a lattice VOA, as in `V_[[2,-1],[-1,6]]^+`; the Klein four-group is `Z2xZ2` |
| commutant of U in V | `Com(Ex(A1,24; Z2), V_E8)` | `\mathrm{Com}(\mathrm{Ex}_{\mathbb{Z}_2}(A_{1,24}), V_{E_8})` | the subalgebra first, the ambient VOA second; the coset notation `V/U` is not used |

More rules:

- **A block that an extension leaves untouched factors out.** `Ex(M(4,3) x E6,1 x M(7,6)_D; Z3)` with currents that
  are trivial on `M(4,3)` is the product `M(4,3) x Ex(E6,1 x M(7,6)_D; Z3)`. The family follows the name.
- **Composite factors** of a product come after the atoms, in the order extensions, orbifolds, commutants, and
  alphabetically within each.
- **`V_E8`** is written so everywhere, also as a factor of a product or a block of an extension.
- **An ambient VOA from Schellekens' list** is written `V(` V_1 `)`: `Com(B4,1 x F4,1, V(E7,2 B5,1 F4,1))`,
  `V(E8,1^3)`.
- **TeX** writes every index in braces (`A_{1}`, `\mathbb{Z}_{2}`).

A composite name inside another needs no extra parentheses (`Com(Ex(A1,2 x A1,7 x E7,1; Z2), V_E8^2)`,
`Ex(A1,3 x A1,9; Z2) x V_E8`), except for a product under an orbifold.

## Families

`voa.family` (and `theory.family` in the catalogue) is the outermost step of the construction. It is one of 13
values, in this order:

`holomorphic`, `exotic`, `minimal`, `minimal-D`, `minimal-E`, `affine`, `affine-ext`, `lattice`, `parafermion`,
`product`, `extension`, `orbifold`, `commutant`.

`affine-ext` is a simple-current extension of a single affine VOA (`Ex(A17,1; Z3)`).

## Discriminators

Sometimes two VOAs with different constructions would get the same name. Then each gets a discriminator in square
brackets at the end of the part it belongs to. The discriminator is taken from the spec and is as short as possible:

| construction | discriminator | example |
|---|---|---|
| simple-current extension | the generators, each as the Dynkin labels of its weight on every block, blocks separated by `\|`; the digits of a block are written together (`000000000001`), with commas when a label has two digits (`(44)`, `(1,12\|0)`) | `Ex(A1,1 x A1,3 x D6,1 x D10,1; Z2xZ2)[(0\|3\|000000\|0000000001),(1\|0\|100000\|0000000010)]` (V94o5.9, where three other VOAs have the same blocks and group) |
| orbifold by an inner automorphism | the type of the fixed-point Lie algebra | `G2,3^Z3[A2]`, `G2,4^Z2[A1 x A1]` |
| orbifold of a lattice VOA | for E8, the class of each generator (`3B`, `2A`); for another lattice, the frame shape of each automorphism, followed by its shift when that is not zero | `V_E8^S3[3B,2A]`, `D4,1^S3[1 3, 1^-2 2^3]`, `D4,1^S3[1 3 (0,1/3,0,0), 1^-2 2^3]` |
| commutant | the embedding: the chain of maximal subalgebras of the spec's steps, by Lie types only; where the spec has no steps (commutants in `V_E8^2`), the Dynkin index of each simple factor in the two copies of E8 | `Com(U, V_E8)[E8>E7 A1, E7>A1 F4]`, `Com(F4,1 x Ex(A1,1 x A1,11; Z2), V_E8^2)[A1 0+1, A1 4+7, F4 1+0]` |

A discriminator is added only where it is needed, and then to every VOA that shares the name. Glue classes of
`D_n` are written `s`, `v`, `c`, and several glue vectors are separated by `, `. In TeX a discriminator follows
the name after a thin space, in the same brackets: `G_{2,3}^{\mathbb{Z}_3}\,[A_2]`,
`\mathrm{Com}(U, V_{E_8})\,[E_8 \supset E_7 A_1,\ E_7 \supset A_1 F_4]`.

A discriminator separates constructions. It cannot separate one VOA that is stored under two specs; such a VOA has
one row (next section).

## One VOA, one row

A VOA is a construction up to what is equal by construction, not a spec.

- **The canonical form** of a construction (`VoaName::canonical`; `voa-admin charlib names` prints it as
  `canonical`) is built from three things:
  - the name with every candidate discriminator;
  - the factors of a product as a sorted multiset, with powers;
  - for a construction that its name and discriminator do not determine (an embedding in an ambient VOA, an
    automorphism, a list of modules), the sha256 of its own spec.

  The canonical form is never shown and never stored.
- **What it identifies** is only what is an isomorphism by construction:
  - the tensor product is commutative and associative;
  - a catalogue model, a recipe or a hand-built theory equals its lowered construction;
  - isomorphic Lie algebras have one name (`C2 = B2`);
  - a simple-current extension whose group splits over the blocks is the product of the extensions of the parts.

  Two specs with one canonical form are one VOA. Two specs of one VOA can still have different forms (for example,
  two descriptions of one embedding); showing that they are one VOA takes a proof.
- **In rcft.db** a VOA has one row. The merge stores a construction only when it is none of the stored VOAs: not by
  content key, not as the spec of a retired label, and not by canonical form. `voa-admin rcft names` reports rows
  with one name on the same vectors. `voa-admin rcft twice` checks such a set: one canonical form, and equal
  characters through the stored row maps.

## Typesetting

Every VOA is in exactly one of two states.

**Named.** `name` is a plain name of the grammar and `name_tex` is its TeX form. The TeX form:

- is math-mode TeX that compiles both with KaTeX and with LaTeX (`amsmath`, `amssymb`);
- uses only letters, digits, `( ) [ ] , | + - /`, subscripts and superscripts, `\mathrm`, `\mathcal`, `\mathbb`,
  `\mathfrak` (only in `\mathfrak{u}(1)`), `\otimes`, `\times`, `\supset`, `\sqrt`, `\natural`, `\Lambda`,
  `\langle`, `\rangle`, `\,`, `\ `, and `\left( \right)` around a `smallmatrix` (no `\text`, no package macros);
- is produced from the plain name by the one naming function, never stored by hand.

**Described.** The construction has no formula in the grammar, because it is a spec kind the naming function does
not cover yet. Then `name` is a description in pure text, and `name_tex` is NULL.

- Pure text means English words and the plain spellings of the atoms; no backslash, no `$`, no braces, no markup;
  one line of at most 80 characters. It says what the construction is, not where it comes from.
- It is shown as text, never handed to a TeX renderer.
- A described VOA is a gap to close: the naming function should get the missing case.

## Where the guide lives in the code

- `lib/charlib/naming` (`voa_name`, `voa_names`, `tex_of`) is the one naming function. The series families, the
  catalogue build (`voa-admin catalogue build`, `catalogue rename`), the identification stage, seeding and the merge
  all call it. Discriminators depend on the other VOAs, so the merge names every VOA again after each write.
- After a change to the naming code, run `scripts/update-rcft-db.py --rename-voas`.
- Checks:
  - `voa-admin rcft names --rcft db/rcft.db` checks that a TeX form exists exactly for a name of the grammar, that
    descriptions are pure text, that no two constructions of a character space share a name, that the family is the
    one of the construction, that every stored name is the naming function's, and that no VOA is stored twice;
  - `tests/e2e/voa-names.sh` compiles every TeX form with `pdflatex`;
  - `tests/unit/test_charlib_naming.cpp` checks the examples of this guide.
- `voa-admin charlib name SPEC` prints the name of one construction, and `voa-admin charlib names` the names of a
  set, with discriminators.
