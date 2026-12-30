# VOA names

This guide describes how a vertex operator algebra is named in `rcft.db` and in `catalogue.db`. In `rcft.db` (schema
8, [schema8.md](schema8.md)) a name belongs to a construction (`construction.name`, `construction.name_tex`), and a
VOA shows the name of its primary construction (the view `voa_shown`). The guide is enforced by code: every name is
computed from the construction by `lib/charlib/naming`, as described in the last section.

## Principles

1. **A name is a formula for the construction, written by code.** It is a function of the construction spec
   (`construction.spec`): the same spec always gives the same name, and no name is typed by hand. The only fixed
   strings are the proper names of the table "Proper names" below.
2. **One notation for one algebra.** Every building block has exactly one spelling (table "Atoms").
3. **Two forms, one grammar.** The plain name is ASCII, short, and can be typed into a search box. One function
   makes the TeX name from the plain name. A plain name that the grammar below does not accept is a bug.
4. **Every name typesets, or it is plain text.** A construction either has a name of the grammar, whose TeX form
   compiles, or it has a description in pure text and no TeX form. There is nothing in between: no half-formula, and
   no free text passed to a TeX renderer (section "Typesetting").
5. **Nothing but the construction.** A name contains no remark, no sentence, no `=`, no `?`, no weight-one algebra,
   no reference, no key or number of another database, and no name of an internal code path (`vl_plus`). What a
   reader should also know (V_1, why the construction works, an alternative description, the reference) goes to
   `voa.reference` or `construction.reference`.
6. **The label identifies, the name describes.** `V8.26` is an identifier, and it names a VOA, not a construction. A
   name need not determine the VOA up to isomorphism, but two VOAs with different constructions must not show the
   same name (see "Discriminators").
7. **A VOA with several descriptions** shows the name of its primary construction; each of its constructions keeps
   its own name. The catalogue keeps one entry per VOA, the first in this order: proper name, minimal model, affine,
   lattice, parafermion, product, extension, orbifold, commutant.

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
| a standard VOA known by theorem whose construction charlib does not evaluate (charlib kind `exotic` with a `family` in its entry): its name is the construction, fixed in the entry, and its family is the entry's | `(A1,1 x G2,3)^S3`, `A1,1^A4` | `(A_{1,1} \otimes G_{2,3})^{S_{3}}`, `A_{1,1}^{A_{4}}` |

The number in Schellekens' list is a reference, not part of the name: Schellekens' No. 36, with V_1 = A8,2 F4,2, is
`V(A8,2 F4,2)`. Inside `V( )` the factors of V_1 are separated by a space, and a power is written `^n`: `V(A1,4^12)`.

The two standard VOAs known by theorem are `(A1,1 x G2,3)^S3` (entry `no374`: Part II, Candidate No. 374, an inner
orbifold by a non-abelian group, family `orbifold`) and `A1,1^A4` (entry `a1a4`: the fixed points of `A1,1` under the
tetrahedral group in SO(3), c = 1, 21 modules, family `orbifold`; its reference cites the literature). The modular
datum of `A1,1^A4` has rank 21 and is not among the shipped Atlas data (ranks 1 to 12), so the shipped pipeline does
not reach it.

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
| any other conformal extension (gluing, mirror extension, a list of modules) | `Ex(G2,2 x M(10,9))` | `\mathrm{Ex}(G_{2,2} \otimes \mathcal{M}(10,9))` | no group: the extension holds a module of the base that is not a simple current ("The group of an extension") |
| fixed points of a finite group G of automorphisms | `G2,3^Z3`, `(B4,1 x Ex(A1,1 x A1,7; Z2))^Z2`, `V_E8^S3` | `G_{2,3}^{\mathbb{Z}_3}`, `V_{E_8}^{S_3}` | `^+` only for the −1 involution of a lattice VOA, as in `V_[[2,-1],[-1,6]]^+`; the Klein four-group is `Z2xZ2`; in TeX a group `S<n>`, `A<n>` or `D<n>` has its index as a subscript (`A_{1,1}^{A_{4}}`) |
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

## The group of an extension

Whether a name is `Ex(B; G)` or `Ex(B)` is decided by the rules below, for every kind of construction
(`lib/charlib/naming`, `explicit_group`). The **size** of an extension V of a base B is sqrt(D²(B) / D²(V)), with D²
the global dimension (the sum of the squares of the quantum dimensions of the modules). It is the sum of the quantum
dimensions of the B-modules that make up V.

1. **When a group is written.** `Ex(B; G)` means: V is the direct sum of simple currents of B, one for each element
   of G. If V holds a B-module that is not a simple current, or a B-module twice, the name is `Ex(B)`, without a
   group. This depends on the VOA only, never on how its spec is written (`sce`, `explicit`, `manual`, `catalogue`, a
   `c8` recipe).
2. **The test is exact.** V = M_1 + ... + M_n as a B-module, with multiplicity. A module is a simple current exactly
   when its quantum dimension is 1; the code compares quantum dimensions with 1 as cyclotomic numbers and never
   compares decimal sizes. Every quantum dimension of a unitary VOA is at least 1, so V is such a sum exactly when its
   size is n, and then |G| = n. That form of the test is the one of the check over a database (below).
3. **Which group.** G is the group the currents form under fusion: not the list of stored generators, and not only
   its order. Its structure comes from the orders of its elements.
4. **Standard form.** Invariant factors, each dividing the next, in increasing order: `Z6`, never `Z2xZ3` or `Z3xZ2`;
   `Z2xZ12`, never `Z4xZ6`. The trivial group is not written: V is then B itself, a product, not an extension.
5. **Splitting** (kind `sce`). If the blocks fall into parts such that G is the product of its projections to the
   parts, every part is a factor of its own with its own group: `Ex(A8,1; Z3) x Ex(C4,1^2; Z2)`. A block on which G
   acts trivially is a plain factor. The split is as fine as possible.
6. **The total group of a split name.** A text that describes the whole VOA as one extension uses the product of the
   groups of the parts, in standard form: Z3 and Z2 give `Z6`. The whole group of the stored generators is the column
   `construction.current_group` ("The whole group of a construction", below).
7. **Minimal models.** A part that is a single M(p,q) extended by its current is written `M(p,q)_D`, without a
   group. The group is Z2; texts say so.
   **Rank-one lattices.** A part that is a single `U1(N)` extended by m of its currents is the atom `U1(N/m²)`: the
   lattice VOA of √N·ℤ extended by the classes of the multiples of √N/m is the lattice VOA of (√N/m)·ℤ.
   `Ex(U1(16); Z2)` is `U1(4)` and `Ex(U1(8); Z2)` is `U1(2)`. m² must divide N with an even quotient, or the spec is
   refused.
8. **A base with a composite block.** The group is relative to the base that is written: in
   `Ex(A1,3 x Ex(A2,1 x U1(66) x PF11; Z33); Z2)` the outer group is Z2, whatever the inner one is.
9. **Orbifolds.** In `X^G`, G is the group of automorphisms: `Z` and the order for one automorphism, `Z2xZ2` for the
   Klein four-group, `S3`, and `+` only for the −1 involution of a lattice VOA.

**How the test is decided, by kind.**

- `sce` (also inside a commutant or an orbifold): the generators are simple currents by construction (`Block::act`
  refuses anything else), and G is the group they generate.
- A list of modules (`explicit`; a catalogue model, a manual theory and a `c8` recipe are lowered to it). The vacuum
  module of V over the product B of the blocks is the module of the spec that holds the vacuum of every block. In
  order:
  1. a term with a multiplicity above 1 (or listed twice): no group;
  2. a term with a component that is not a simple current of its block: no group. `Block::qdim` is the quantum
     dimension S_{λ0}/S_{00} as a cyclotomic number: the Kac–Peterson product over the positive roots for an affine
     VOA, the sine formula for a unitary minimal model and for a parafermion VOA, 1 on a rank-one lattice VOA; the
     spinor of `SO(2r+1)_1` is the one of `B_r,1`;
  3. every component of every term is a simple current whose fusion the block knows (`Block::act`): G is the set of
     the terms under fusion (closed, or the spec is refused);
  4. otherwise a term has a component in a block without fusion rules in charlib: a **ref block** (a stored table of
     `data/charlib/ledger-refs.json`, of which only the characters are built). Then the code decides by the
     **monodromy charges**. For a simple current J of a plain block, Q_J(M) = h(J) + h(M) − h(J M) mod 1 is the
     monodromy charge of a B-module M, and the charges against all such J grade the B-modules by a finite abelian
     group. When no two terms of V have the same charge, the code takes every term to be a simple current and G to be
     the group of their charges. **This is a rule of the code, a criterion under review, not a reviewed result**: it
     has no reference yet, and the names it decides are checked independently by the size test of `voa-admin rcft
     groups` (below) wherever the sizes can be computed. The unit test `naming: the group of an extension with a ref block` names
     `Ex(U1(4) x Com(A1,2 x Ex(A1,1 x A1,7; Z2), V_E8); Z2)` this way;
  5. else the test is **undecided**: the naming code throws, the construction is "described" (no name, no family),
     and `voa-admin rcft names` fails on it with the reason. It never guesses. Undecided today: a ref block whose terms
     the charges do not separate; `E8,2`, whose current of weight 3/2 has quantum dimension 1 but no fusion in its
     block; `U1(N)^+` as a block of a larger base.

  Rules 5 and 7 are not applied to a list of modules.
- `u1_coset_extension`: the modules of the commutant fuse by adding their charges mod N, so G is the subgroup of Z_N
  that the spec's charges form; a list that is not a subgroup is refused.
- `sl3_parafermion_extension`: generated by one current, cyclic of order k / gcd(k, β).
- `mirror_extension`: written without a group and not tested by the naming code (that would need branching
  functions). The check below finds, for each one stored, a module of the base in V that is not a simple current, and
  its exact size.
- Kind `exotic`: the name is fixed in the entry (`data/charlib/exotic.json`), and its group with it.
  `Ex(Ex(D7,1 x U1(36); Z4)<A1,4 x A1,3 x A1,1>^Z2; Z2)` writes the group `Z2`: the VOA is the orbifold of order two
  extended by one module of its twisted sector.

**The check over a database:** `voa-admin rcft groups --rcft db/rcft.db` (`src/voa-admin/groups.cpp`; read-only, exit
1 on a failure; `tests/e2e/voa-names.sh` runs it). For every extension in a stored name it computes the size exactly:
D²(V) from the modular datum of the VOA's vector (the sum of the squares of S_{0i}/S_{00}, Anyon Atlas data); D²(B)
as the product over the factors of B, by `Block::qdim` for an affine VOA, a minimal model, `U1(N)` and `PF_k`, 1 for a
holomorphic VOA, and by the datum of the VOA of that name for any other factor. Then: every `Ex(B; G)` has size |G|;
every `Ex(B)` has a size that is not the number of its modules (or is not an integer); every group is in standard
form; and the group the construction gives is the one stored. What it cannot compute (a factor that is no VOA of the
database, a block without a formula such as `PF(A2,7)`) is listed with the reason.

### The whole group of a construction

The group in a name is the group of the extension the name writes. A name can write a part of an extension as an atom
(`Ex(U1(16); Z2)` is `U1(4)`; a D-type minimal model is `M(p,q)_D`), and then shows a smaller group than the spec has:
a simple-current extension of `TriPotts3 x U1(16) x E6,1` by one generator of order 6 is named
`U1(4) x Ex(E6,1 x M(7,6)_D; Z3)`.

`construction.current_group` is the **whole** group of the stored generators, in standard form (invariant factors,
`Z2xZ4`), whatever the name shows: `Z6` for that example. One function computes it,
`voa::charlib::current_group_of(spec)` (`lib/charlib/naming`):

- a `c8` recipe of kind `sce`: the group generated by its generators over all its blocks (the generators are fused
  until the set closes; the orders of its elements give the invariant factors); no generator, no group;
- kind `explicit` (given by its modules): the group that "The group of an extension" gives, when the extension is by
  simple currents;
- a product, a catalogue model or a manual theory: lowered, and the product of the groups of its factors, in standard
  form (`Z3` and `Z2` give `Z6`; `Z2` and `Z2` give `Z2xZ2`); a `c8` recipe of kind `product_manual` (a manual theory
  times blocks) the same way;
- `u1_coset_extension`, `sl3_parafermion_extension`: the group of the outer extension;
- the kinds that are not simple-current extensions, each named in the code (a commutant, an orbifold, an exotic entry,
  a lattice, an atom): NULL. NULL also when an extension is not by simple currents.

A kind the function does not know is an error, so a new kind cannot get NULL by being forgotten. A spec whose group
cannot be decided (it has no name, or its extension is undecided) has no group and a reason:
`current_group_status(spec)` gives both, `voa-admin charlib names` passes the reason on as `current_group_undecided`,
and `voa-admin rcft groups` fails on such a construction when its name writes a group.

The column is written by every merge, by the migration to schema 8 and by `scripts/update-rcft-db.py --rename-voas`,
and checked three ways: `voa-admin rcft names` (the stored value is the computed one); `voa-admin rcft groups`, which
verifies |G|² D²(V) = D²(base) exactly where the base is a product of blocks with quantum dimensions and holomorphic
VOAs; and the same command against the stored name, without asking the function again: the order of the groups the
name writes (the groups of its extensions, through products and powers; of nested extensions the outer one) divides
the order of the stored group, and equals it when every part of the name is an extension by a group over blocks that
are always blocks (an affine VOA, `M(p,q)`, `PF_k`), since `U1(N)`, `M(p,q)_D`, a lattice VOA and a nested extension
can stand for a part of the extension; and a name that writes a group has a stored group.

The group is a property of the construction, not of the VOA: two constructions of one VOA can have different groups
(one of them none). That is why it is a column of `construction`.

## Families

`construction.family` (and `theory.family` in the catalogue) is the outermost step of the construction. It is one of
13 values, in this order:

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

A discriminator separates constructions. It cannot separate one VOA that is stored under two specs: such a VOA is
one row of `voa` with two constructions ("One VOA, one row"), and its constructions may share a name.

## One VOA, one row

A VOA is a construction up to what is known to be the same VOA, not a spec. One VOA can be written in several specs
(a catalogue model `SU(2)_1 x SU(2)_2`, a `c8` recipe, a product of affine VOAs), and two different constructions can
be one VOA by a theorem.

- **The construction form** of a spec (`VoaName::construction_form`; `voa-admin charlib names` prints it as
  `construction_form`) is built from three things:
  - the name with every candidate discriminator;
  - the factors of a product as a sorted multiset, with powers;
  - for a construction that its name and discriminator do not determine (an embedding in an ambient VOA, an
    automorphism, a list of modules), the sha256 of its own spec.

  It identifies only what is an isomorphism by construction: the tensor product is commutative and associative; a
  catalogue model, a recipe or a hand-built theory equals its lowered construction; isomorphic Lie algebras have one
  name (`C2 = B2`); a simple-current extension whose group splits over the blocks is the product of the extensions of
  the parts. Two specs with one construction form are one VOA.
- **The canonical form** (`VoaName::canonical`, printed as `canonical`) is the construction form after the proven
  identities ("Proven identities", below). Two specs with one canonical form are one VOA by those identities.
  Neither form is ever shown or stored.
- Two specs of one VOA can still have different forms (two descriptions of one embedding). That takes a proof: an
  identity, a cited theorem, or a person's recorded decision.
- **In rcft.db (schema 8)** a VOA has one row of `voa` and any number of rows of `construction`, one per spec, each
  with how it is known to be that VOA (`how`: `defining`, `construction`, `identity`, `theorem`, `decision`;
  [schema8.md](schema8.md)). A construction with the construction form of a stored construction of its vector is a
  further construction of that VOA (`how = 'construction'`), never a second VOA; one with its canonical form through
  identities has `how = 'identity'` and the identities it needs. Two VOAs of one vector with one canonical form fail
  `voa-admin rcft names` and `voa-admin rcft same-characters`; `voa-admin rcft twice` proves such a set (the forms,
  and equal characters through the stored row maps), and `scripts/update-rcft-db.py --merge-stored-twice` makes them
  one VOA: the one with the smallest id keeps its label, the constructions of the others become its constructions,
  and their labels are retired with `replaced_by`. Nothing leaves `rcft.db`.

## Proven identities

Two constructions that are not equal by construction can still be one VOA, by a theorem. Such identities are data,
`data/voa/identities.json` (compiled into the programs), not code:

- **An identity** has an id, a statement, any number of **sides** (charlib specs; three for `V_D16+`: the holomorphic
  entry and the extensions of `D16,1` by either spinor current), a **reference**, and a **basis**: `theorem` (stated
  in the reference: the identities of Part II, Appendix B, Candidates No. 6, 38, 277 and 458) or `standard` (a
  textbook fact whose argument is written in the entry, without a citation; each is marked `reviewed` by the authors:
  `Ex(U1(16); Z2) = U1(4)`, `U1(2) = A1,1`, `Ex(D16,1; Z2) = V_D16+`, `Com(E7,1, V_E8) = A1,1`). The file also lists
  the other identities of Part II, Appendix B, whose second side has no spec here yet (`paper_pairs_not_matched`), so
  that a later spec of that side is recognised.
- **A rule** is an identity that is not a list. `e8-split`: a commutant in `V_E8^k` of a subalgebra each factor of
  which lies in one copy is the product of the commutants in the copies (`Com(E7,1 x Ex(A1,12; Z2), V_E8^2)` =
  `Com(E7,1, V_E8) x Com(Ex(A1,12; Z2), V_E8)`). It applies to a recipe every step of which stays in one copy and
  whose extension is a product of extensions of the parts; a subalgebra that is diagonal in the copies (`A1,4` in
  `Com(A1,4 x E7,1, V_E8^2)`) does not split.
- **A symmetry** says that the outputs of a branching step of a recipe, or the copies of an ambient VOA, can be
  exchanged by an automorphism (the two so(8) of so(16); the copies of `V_E8^k`).
- **How they are applied** (`lib/charlib/naming`): to factors, so that a product inherits them. The sides of the
  identities that share a side form one class (of any size), written as its side with the most factors. A coset
  recipe has a normal form that does not depend on the names of its slots, on steps the subalgebra does not use, or on
  a declared symmetry. `VoaName::canonical` is the form after the identities, `construction_form` the form by
  construction alone, and `identities` lists the ids used. `identities_needed(specs)` gives a smallest set of ids with
  which the specs have one canonical form (the fewest ids, then the first in the order of the ids); it is what a
  report shows and what `construction_identity` stores. `identities_suffice(specs, ids)` says whether a given set is
  enough, and a stored set is checked with it, so a row that lists another sufficient set is as right. A name never
  changes: an identity changes what counts as one VOA, not how a construction is written.
- **Checks.** `voa-admin charlib identities [--depth N]` builds every side and compares the characters and canonical
  forms. Equal characters are necessary and prove nothing: an identity holds by its reference. `VOA_IDENTITIES=FILE`
  replaces the identity table for one call of `voa-admin` (a copy of the data file, with ids listed under `"off"` to
  switch them off), to see what depends on an identity before it is recorded; the migration to schema 8 refuses to
  run with it set.
- **Not in it:** anything known only from equal characters.
- **In rcft.db (schema 8)** the identities are also rows (`identity`, `identity_side`; a symmetry keeps its parameters
  in `identity.body`). A new `rcft.db` gets the built-in table at its first merge, and a tool that is given an
  `rcft.db` takes the identities of that database, so that what the database says about its constructions is checked
  against the identities it holds. `voa-admin rcft identities --rcft R` compares the tables with the built-in file;
  after a change of the file, rebuild, then `voa-admin rcft identities --rcft R --record` (with `--replace 1` to change
  an identity that constructions use). A `standard` identity is not stored without its `reviewed` text (a CHECK).

## Several VOAs on one character vector

**A character vector does not determine a VOA.** A vector can carry any number of VOAs (the holomorphic VOAs of
c = 24 with one dimension of V_1: up to seven), and a VOA any number of constructions. Nothing in the pipeline
decides from the characters whether two constructions on a vector are one VOA:

- **the same VOA** only by construction (`construction_form`), by a proven identity (above), or by a recorded theorem
  or decision;
- **different VOAs** only by a recorded decision with its evidence (for instance the Lie algebras V_1) and a
  reference;
- otherwise the pair is **undecided**, and is reported as such.

`rcft.db` stores all of this ([schema8.md](schema8.md)): the constructions of a VOA with `how`, the relations between
the VOAs of a vector (`vector_relation`, over a set of any size: `different` with evidence and reference, or
`unknown`), the invariants that tell them apart (`voa_invariant`, kind `v1`), and the constructions that nothing places
(`pending_construction`).

The record `data/voa/same-characters.json` (compiled in; `--decisions FILE` replaces it) is what a person writes before
the database holds it: per vector, the VOAs (each a group of constructions by content key; a group of several needs
`"same": {"how": "theorem" or "decision", "reference": ...}`) and relations between any number of them. It holds the
17 holomorphic vectors with several VOAs (c = 16: `V_E8^2` and `V_D16+`; c = 24: 16 vectors with 2 to 7 VOAs of
Schellekens' list); its file-level `decided_by` and `decided_at` go into every relation written from it.

- `voa-admin rcft same-characters --rcft db/rcft.db` is the check of schema 8: every VOA has exactly one vector and
  each of its constructions realizes it; `how` holds for the construction and the one it names in `same_as` (a
  `construction` has its construction form, an `identity` its canonical form with identities listed that suffice, no
  link is weaker than what the naming code finds, and the links lead to the defining construction:
  [db-schema.md](db-schema.md), "The chain of a VOA"); no two VOAs of a vector are one VOA by construction or
  identity; every pair of VOAs of a vector is covered by a relation (else the vector is `undecided`, exit 1); a
  relation by V_1 has pairwise different invariants, each stated by a construction of its VOA. It gives the three
  counts (`voa-admin rcft counts`: vectors with a VOA, VOAs, constructions) and the number of vectors with an
  `unknown` relation. `--template 1` prints an entry of the record to fill in for every undecided vector.
- **The merge** (`scripts/update-rcft-db.py`) asks `voa-admin rcft decide` about every construction that arrives on a
  vector that already carries a VOA and is not stored: `same` (construction form, identity, recorded theorem or
  decision) stores it as a further construction of that VOA with how it is known; `different` (recorded against every
  VOA of the vector) stores a new VOA with its relation and invariants; otherwise the construction is **pending**: a
  row of `pending_construction` and an entry of the report (`occupied_vectors.pending`: the vector, the stored
  constructions, the new one, V_1 of each), and no VOA. `--accept-on-occupied --reason TEXT` stores the pending ones
  as VOAs on a person's word; the check then fails on those vectors until a relation is recorded.
  `--record-decisions` writes a changed record into the tables and places the pending constructions it decides.
- **The identification** (`lib/ident`) returns the groups of matching constructions, one group per canonical form, not
  one winner. The construction that the merge stores is the representative of the first group in a stated order, and
  the merge report counts and lists the other groups (`other_groups`) without storing them.
- **The seed** (`voa-admin rcft seed`) passes every theory of a vector on, and the merge places each as above.
- **Which name a VOA shows:** the name of its primary construction (`voa.primary_construction`; by default the
  construction it was stored with). Every construction keeps its own name; changing the primary one is one UPDATE
  (`scripts/update-rcft-db.py --primary VOA=KEY`), and no construction is renamed by it.

## Typesetting

Every construction is in exactly one of two states.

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
- A described construction is a gap to close: the naming function should get the missing case.

## Where the guide lives in the code

- `lib/charlib/naming` (`voa_name`, `voa_names`, `tex_of`) is the one naming function. The series families, the
  catalogue build (`voa-admin catalogue build`, `catalogue rename`), the identification stage, seeding and the merge
  all call it. Discriminators depend on the other constructions, so the merge names every construction again after
  each write.
- After a change to the naming code, run `scripts/update-rcft-db.py --rename-voas` (`--dry-run` first): it computes
  the name, TeX form, family and whole current group of every construction again from its spec.
- Checks:
  - `voa-admin rcft names --rcft db/rcft.db` checks that a TeX form exists exactly for a name of the grammar, that
    descriptions are pure text, that no two VOAs of a character space share a name among the names of all their
    constructions, that the family is the one of the construction, that every stored name and current group is the
    naming function's, and that no VOA is stored twice;
  - `voa-admin rcft groups --rcft db/rcft.db` checks the group of every extension against its exact size, and
    `construction.current_group` ("The group of an extension", "The whole group of a construction");
  - `voa-admin rcft same-characters --rcft db/rcft.db` checks the rules of schema 8, and that every vector with
    several VOAs is decided;
  - `voa-admin charlib identities` checks every proven identity on characters;
  - `tests/e2e/voa-names.sh` compiles every TeX form with `pdflatex` and runs `rcft groups`;
  - `tests/unit/test_charlib_naming.cpp` and `tests/unit/test_charlib_groups.cpp` check the examples of this guide.
- `voa-admin charlib name SPEC` prints the name of one construction, and `voa-admin charlib names` the names of a
  set, with discriminators, the construction and canonical forms, the identities used and the whole current group
  (`current_group`, or `current_group_undecided` with the reason). `voa-admin charlib names --rcft db/rcft.db` uses
  the identities of that database.
