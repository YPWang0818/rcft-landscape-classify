"""The entry a1a4 of data/charlib/exotic.json: A1,1^A4, the fixed points of A1,1 = V_{sqrt(2)Z} under the tetrahedral
group A4 in SO(3), c = 1.

The 21 characters of the entry are the rows of the single point a = [1] of the character space of the Atlas datum
B21-01928 at c = 1. Here every one of them is computed again WITHOUT the datum, in exact
integer arithmetic, from the theory of the orbifold:
- V_{A1} + V_{A1 + alpha/2} = sum over spins j of V_j (x) L(1, j^2) as a module of SU(2) x Virasoro (j integer in the
  first summand, half-integer in the second), with chi(L(1, j^2)) = (q^{j^2} - q^{(j+1)^2}) / eta; the binary
  tetrahedral group 2T (the preimage of A4 in SU(2)) acts on V_j, and the module M_rho of A1,1^A4 that belongs to the
  representation rho of 2T has the character sum_j mult(rho, V_j) chi(L(1, j^2)): seven modules (rho = 1, 1', 1'', 3
  of A4 and 2, 2', 2'');
- the modules twisted by an element of order two are the modules 1 and 3 of U1(8) = A1,1^{Z2}; those twisted by an
  element of order three are the modules j of U1(18) = A1,1^{Z3}, j not divisible by 3 (twelve modules).
The lowest weights are those of Dong and Jiang, J. Algebra 377 (2013) 76-96, Theorem 5.9.
"""
import json
import pathlib
from fractions import Fraction as F

ROOT = pathlib.Path(__file__).resolve().parents[2]
DEPTH = 30
BIG = 40  # spins and lattice vectors used: every omitted term starts beyond the lowest weight + DEPTH


def entry():
    return next(e for e in json.loads((ROOT / "data" / "charlib" / "exotic.json").read_text())["entries"] if e["id"] == "a1a4")


def partitions():
    p = [1] + [0] * (DEPTH - 1)
    for n in range(1, DEPTH):
        for k in range(n, DEPTH):
            p[k] += p[k - n]
    return p


def over_eta(exps):
    """sum_e m_e q^e / prod (1 - q^n) for exponents e in h + Z: (h, the first DEPTH coefficients from q^h on)"""
    exps = {e: m for e, m in exps.items() if m}
    h = min(exps)
    num = [0] * DEPTH
    for e, m in exps.items():
        assert (e - h).denominator == 1
        if e - h < DEPTH:
            num[int(e - h)] += m
    out, p = [0] * DEPTH, partitions()
    for i, x in enumerate(num):
        if x:
            for k in range(DEPTH - i):
                out[i + k] += x * p[k]
    return h, out


def u1(n, j):
    """the module j of the lattice VOA U1(n) = V_{sqrt(n) Z}: sum_m q^{(n m + j)^2 / 2n} / eta"""
    ex = {}
    for m in range(-BIG, BIG + 1):
        e = F((n * m + j) ** 2, 2 * n)
        ex[e] = ex.get(e, 0) + 1
    return over_eta(ex)


# 2T by the real part x of the unit quaternion: (x, number of elements)
CLASSES = [(F(1), 1), (F(-1), 1), (F(0), 6), (F(1, 2), 8), (F(-1, 2), 8)]
ONEP = {F(1): 2, F(-1): 2, F(0): 2, F(1, 2): -1, F(-1, 2): -1}  # the character of 1' + 1'': 2 on Q8, -1 outside


def spin(twoj, x):
    """the character of the spin twoj/2 representation of SU(2) at real part x: the Chebyshev polynomial U_twoj(x)"""
    a, b = F(1), 2 * x
    if twoj == 0:
        return a
    for _ in range(twoj - 1):
        a, b = b, 2 * x * b - a
    return b


# real characters of 2T, with <chi, chi>: 1' + 1'' and 2' + 2'' are sums of two conjugate irreducible characters
CHARS = {"1": (lambda x: F(1), 1), "1'": (lambda x: F(ONEP[x]), 2), "3": (lambda x: spin(2, x), 1), "2": (lambda x: spin(1, x), 1),
         "2'": (lambda x: spin(1, x) * ONEP[x], 2)}


def mult(rho, twoj):
    chi, norm = CHARS[rho]
    m = sum(k * chi(x) * spin(twoj, x) for x, k in CLASSES) / 24 / norm
    assert m.denominator == 1 and m >= 0
    return int(m)


def untwisted(rho):
    ex = {}
    for twoj in range(2 * BIG):
        m = mult(rho, twoj)
        if m:
            j = F(twoj, 2)
            ex[j * j] = ex.get(j * j, 0) + m
            ex[(j + 1) ** 2] = ex.get((j + 1) ** 2, 0) - m
    return over_eta(ex)


def expected():
    """primary (canonical position of B21-01928) -> (lowest weight, 30 coefficients); a conjugate pair shares its row"""
    rows = {0: untwisted("1"), 1: untwisted("3"), 2: u1(8, 1), 3: untwisted("2"), 4: u1(8, 3), 5: untwisted("1'"), 6: u1(18, 1),
            7: u1(18, 2), 8: untwisted("2'"), 9: u1(18, 7), 10: u1(18, 4), 11: u1(18, 5), 12: u1(18, 8)}
    for r in range(5, 13):
        rows[r + 8] = rows[r]
    return rows


def test_characters_of_2t_are_orthogonal():
    for a, (fa, na) in CHARS.items():
        for b, (fb, _) in CHARS.items():
            assert sum(k * fa(x) * fb(x) for x, k in CLASSES) / 24 == (na if a == b else 0), (a, b)


def test_molien_series_of_a4():
    # sum_j dim (V_j)^{A4} t^j = (1 + t^6) / ((1 - t^3)(1 - t^4)), j integer
    want = [0] * (BIG + 1)
    for a in range(0, BIG + 1, 3):
        for b in range(0, BIG + 1 - a, 4):
            for e in (0, 6):
                if a + b + e <= BIG:
                    want[a + b + e] += 1
    assert [mult("1", 2 * j) for j in range(BIG + 1)] == want


def test_the_entry():
    e = entry()
    assert (e["name"], e["family"], e["paper"], e["atlas_id"], e["c"], e["a"], e["depth"]) == ("A1,1^A4", "orbifold", None, "B21-01928", "1", [1], 30)
    assert [m["primary"] for m in e["modules"]] == list(range(21))
    for t in ("Dong", "J. Algebra 377 (2013) 76-96", "arXiv:1209.1168", "B21-01928", "not known to be complete"):
        assert t in e["reference"], t


def test_every_character_equals_the_independent_one():
    e, want = entry(), expected()
    for m in e["modules"]:
        h, s = want[m["primary"]]
        assert F(m["h"]) == h, (m["primary"], m["h"], str(h))
        assert m["series"] == s, m["primary"]
        assert all(x >= 0 for x in s) and s[0] == 1
    vac = e["modules"][0]["series"]
    assert vac[:13] == [1, 0, 1, 1, 2, 2, 4, 4, 7, 9, 13, 16, 24]
    # the lowest weights of Dong and Jiang, Theorem 5.9
    assert sorted(F(m["h"]) for m in e["modules"]) == sorted(
        [F(0), F(4), F(4), F(1), F(1, 16), F(9, 16), F(1, 4), F(9, 4), F(9, 4)] + 2 * [F(1, 36), F(25, 36), F(49, 36), F(1, 9), F(4, 9), F(16, 9)])


def test_restrictions_from_the_lattice_voas():
    # every module of A1,1, U1(8) = A1,1^{Z2} and U1(18) = A1,1^{Z3} is a non-negative combination of the 21 modules, with
    # the multiplicities of the restriction of the representations of 2T to the cyclic subgroup
    mods = {m["primary"]: (F(m["h"]), m["series"]) for m in entry()["modules"]}

    def comb(*terms):
        h0 = min(mods[i][0] for _, i in terms)
        out = [0] * DEPTH
        for mlt, i in terms:
            k = mods[i][0] - h0
            assert k.denominator == 1
            for t, x in enumerate(mods[i][1][:DEPTH - int(k)]):
                out[int(k) + t] += mlt * x
        return h0, out

    cases = [(u1(2, 0), [(1, 0), (3, 1), (1, 5), (1, 13)]), (u1(2, 1), [(2, 3), (2, 8), (2, 16)]),
             (u1(8, 0), [(1, 0), (1, 1), (1, 5), (1, 13)]), (u1(8, 4), [(2, 1)]), (u1(8, 2), [(1, 3), (1, 8), (1, 16)]),
             (u1(8, 6), [(1, 3), (1, 8), (1, 16)]), (u1(8, 1), [(1, 2)]), (u1(8, 7), [(1, 2)]), (u1(8, 3), [(1, 4)]), (u1(8, 5), [(1, 4)]),
             (u1(18, 0), [(1, 0), (1, 1)]), (u1(18, 6), [(1, 1), (1, 5)]), (u1(18, 12), [(1, 1), (1, 13)]),
             (u1(18, 3), [(1, 3), (1, 8)]), (u1(18, 15), [(1, 3), (1, 16)]), (u1(18, 9), [(1, 8), (1, 16)])]
    for j, i in ((1, 6), (2, 7), (4, 10), (5, 11), (7, 9), (8, 12)):
        cases += [(u1(18, j), [(1, i)]), (u1(18, 18 - j), [(1, i + 8)])]
    assert len(cases) == 2 + 8 + 18
    for n, (x, terms) in enumerate(cases):
        assert comb(*terms) == x, n
    # the vacuum character by the traces of the group elements: chi_0(V^A4) = chi_0(V^Z3) + (chi_0(V^Z2) - chi_0(V)) / 2
    assert [2 * a + b - c for a, b, c in zip(u1(18, 0)[1], u1(8, 0)[1], u1(2, 0)[1])] == [2 * x for x in mods[0][1]]
