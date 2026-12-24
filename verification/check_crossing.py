#!/usr/bin/env python3
"""Checks for the crossing-word entrance of the [[17,3,6]] proof.

1. The multipliers that give A6+A7 <= 2 (exact enumerator consequences).
2. The two weight identities, in exact rational arithmetic.
3. Hull dimensions of the 56 dimension-six shortened-code classes, and the
   weights of the nonzero hull words in the hull-two classes.
4. The finite case analyses in the crossing-word and plane-cap lemmas.
5. The coset parity identity in the three-dimensional kernel bound.

Standard library only.  Usage: python3 verification/check_crossing.py
"""
import json
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path

N, K = 17, 3
B = 2 ** (N - K)
DATA = Path(__file__).resolve().parent / "data" / "ranktwo-shortened-codes.json"


def kraw(j, w, n=N):
    return sum((-1) ** u * 3 ** (j - u) * comb(w, u) * comb(n - w, j - u)
               for u in range(0, min(j, w) + 1))


# ---------------------------------------------------------------------------
# Linear forms in A_0..A_17 are lists of 18 Fractions plus a constant.
def form(coeffs, const=0):
    return [Fraction(c) for c in coeffs], Fraction(const)


def add(*terms):
    c = [Fraction(0)] * (N + 1)
    k = Fraction(0)
    for lam, (v, k0) in terms:
        c = [a + lam * b for a, b in zip(c, v)]
        k += lam * k0
    return c, k


unit = form([1] + [0] * N, -1)                       # A_0 - 1 = 0
total = form([1] * (N + 1), -B)                      # sum A_w - B = 0
low = [form([kraw(j, w) - (B if w == j else 0) for w in range(N + 1)])
       for j in range(1, 6)]                         # B_j - B A_j = 0
pure = [form([1 if w == j else 0 for w in range(N + 1)]) for j in range(1, 6)]
shadow = [form([(-1) ** w * kraw(j, w) for w in range(N + 1)])
          for j in range(N + 1)]                     # B * Sh_j


def check_light_budget():
    # Equalities may take any sign; the shadow rows are -B*Sh_j <= 0 and take
    # nonnegative multipliers.  The combination must read 32768(A6+A7) + (terms
    # with nonnegative coefficients) <= 65536.
    terms = [(-1835008, unit), (116, total)]
    terms += list(zip((60, 25, 11, 3, 1), low))
    terms += list(zip((-851968, -278528, -507904, -147456, -180224), pure))
    terms += [(-m, shadow[j]) for j, m in enumerate((88, 32, 18, 4, 2))]
    c, k = add(*terms)
    # Row sum reads  sum c_w A_w + k  (= 0 or <= 0).
    assert c[6] == c[7] == 32768, (c[6], c[7])
    assert all(c[w] >= 0 for w in range(8, N + 1)), c
    assert k == -65536, k
    return "A6+A7 <= 2 from the stated multipliers"


def in_span(target, rows):
    """Is the affine form `target` a rational combination of `rows`?"""
    cols = [r[0] + [r[1]] for r in rows]
    tgt = target[0] + [target[1]]
    m = len(cols)
    M = [[cols[i][t] for i in range(m)] + [tgt[t]] for t in range(N + 2)]
    r = 0
    for col in range(m):
        piv = next((i for i in range(r, len(M)) if M[i][col] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][col] != 0:
                f = M[i][col] / M[r][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return all(M[i][m] == 0 for i in range(r, len(M)))


def check_identities():
    rows = [unit, total] + low + pure
    a = lambda w: form([1 if v == w else 0 for v in range(N + 1)])
    one = form([0] * (N + 1), 1)
    sh = lambda j: ([x / B for x in shadow[j][0]], Fraction(0))
    id_light = add((1, a(6)), (1, a(7)), (-2, one),
                   *[(m, sh(j)) for j, m in enumerate((44, 16, 9, 2, 1))])
    id_eight = add((1, a(8)), (-5, a(7)), (-120, one),
                   *[(-m, sh(j)) for j, m in enumerate((420, 160, 75, 18, 7))])
    assert in_span(id_light, rows), "identity (A6+A7) fails"
    assert in_span(id_eight, rows), "identity (A8-5A7) fails"
    # A deliberately wrong constant must fail.
    wrong = add((1, id_eight), (1, one))
    assert not in_span(wrong, rows)
    return "both weight identities hold identically"


# ---------------------------------------------------------------------------
def words(gens):
    span = [(0, 0)]
    for g in gens:
        span += [(x ^ g[0], z ^ g[1]) for x, z in span]
    return span


def wt(v):
    return bin(v[0] | v[1]).count("1")


def symp(u, v):
    return (bin(u[0] & v[1]).count("1") + bin(u[1] & v[0]).count("1")) & 1


def check_classes():
    data = json.loads(DATA.read_text())
    assert len(data) == 56
    hulls = {}
    for c in data:
        gens = [(v & 511, v >> 9) for v in c["C"]]
        span = words(gens)
        assert len(set(span)) == 64
        assert min(wt(v) for v in span if v != (0, 0)) >= 6
        hull = [v for v in span if all(symp(v, g) == 0 for g in gens)]
        h = len(hull).bit_length() - 1
        assert len(hull) == 2 ** h and h == c["hull"]
        hulls[h] = hulls.get(h, 0) + 1
        if h == 2:
            assert all(wt(v) == 6 for v in hull if v != (0, 0)), c["cls"]
    assert hulls == {0: 15, 2: 33, 6: 8}, hulls
    return "hulls 0/2/6 in 15/33/8 classes; hull-two hull words all weight 6"


# ---------------------------------------------------------------------------
def check_crossing_counts():
    letters = [(1, 0), (0, 1), (1, 1)]           # X, Z, Y as (x,z)
    plus = lambda a, b: (a[0] ^ b[0], a[1] ^ b[1])
    # Light words avoided by p: dim(S cap V_{U^c}) = 14 - 2w + dim(D cap V_U).
    for w, dmax in ((6, 2), (7, 4)):
        assert 14 - 2 * w + dmax == 4
    # Light words inside p, with p = Z^8 and alpha X/Y letters on U:
    # wt(l + p) = alpha + 8 - w.
    for w in (6, 7):
        for alpha in range(0, w + 1, 2):
            weight = alpha + 8 - w
            if weight < 6:
                continue                        # l + p would break purity
            light = weight <= 7
            assert light or (w == 6 and alpha == 6)
    # At a coordinate of U, two letters both different from l_i sum to 0 or l_i.
    for l in letters:
        others = [a for a in letters if a != l]
        for a in others:
            for b in others:
                assert plus(a, b) in ((0, 0), l)
    # Outside weight o: weights sum to 6 + 2o, need >= 6 + 8.
    assert min(o for o in range(5) if 6 + 2 * o >= 14) == 4
    assert 11 // 2 == 5 and 2 * (15 + 2 * 5 + 1) == 52 and 120 - 52 == 68
    return "at most 52 non-crossing words of weight eight; at least 68 crossing"


def check_plane_cap_counts():
    # Three-dimensional space on nine coordinates: at most 6 of 7 nonzero
    # words are nonzero at each coordinate (exhaustive over all maps F2^3->F2^2).
    best = 0
    for m in product(range(4), repeat=3):       # images of three basis vectors
        cnt = 0
        for a in range(1, 8):
            v = 0
            for i in range(3):
                if a >> i & 1:
                    v ^= m[i]
            cnt += v != 0
        best = max(best, cnt)
    assert best == 6 and 9 * best == 54
    # Weight profiles of Q (weights 6..9 on nine coordinates, at most two
    # light words, total <= 54, odd count 0 or 4): no odd words, l >= 1.
    profiles = set()
    for a in product(range(8), repeat=4):       # counts at weights 6, 7, 8, 9
        if sum(a) != 7 or a[0] + a[1] > 2 or a[1] + a[3] not in (0, 4):
            continue
        if 6 * a[0] + 7 * a[1] + 8 * a[2] + 9 * a[3] <= 54:
            profiles.add(a)
    assert profiles == {(1, 0, 6, 0), (2, 0, 5, 0)}, profiles
    # With A6 + A7 >= 1, the light identity leaves Sh0..Sh3 = 0, Sh4 <= 1.
    shadows = [s for s in product(range(3), repeat=5)
               if 1 + sum(c * x for c, x in zip((44, 16, 9, 2, 1), s)) <= 2]
    assert shadows == [(0, 0, 0, 0, 0), (0, 0, 0, 0, 1)], shadows
    # H: 28 pair kernels, disjoint, from the 31 - 3 words that vanish somewhere.
    assert comb(8, 2) == 31 - 3 == 28
    # Quartets mod K: four zero counts of one parity summing to 8, at most
    # one count equal to 4 and none larger.
    table = {}
    for z in product(range(5), repeat=4):
        if sum(z) != 8 or len({v % 2 for v in z}) != 1 or z.count(4) > 1:
            continue
        table[tuple(sorted(z))] = sum(comb(v, 2) for v in z)
    assert table == {(2, 2, 2, 2): 4, (1, 1, 3, 3): 6, (0, 2, 2, 4): 8}, table
    assert 7 * 6 + 8 == 50 < 2 * comb(8, 2) == 56
    return "quartets give at most 50 incidences; 56 are needed"


def check_coset_parity():
    # One coordinate: wt parities on x, x+a, x+b, x+a+b sum to <a,b>.  Summing
    # over coordinates, every coset of an anticommuting pair has an odd word,
    # so a five-dimensional H would have at least 8 > 4 odd words.
    nz = lambda v: int(v != (0, 0))
    plus = lambda u, v: (u[0] ^ v[0], u[1] ^ v[1])
    pts = [(0, 0), (1, 0), (0, 1), (1, 1)]
    for x, a, b in product(pts, repeat=3):
        par = nz(x) ^ nz(plus(x, a)) ^ nz(plus(x, b)) ^ nz(plus(plus(x, a), b))
        assert par == (a[0] & b[1]) ^ (a[1] & b[0])
    assert 2 ** 5 // 4 == 8 > 4
    return "each coset of an anticommuting pair has an odd word; 8 > 4"


def main():
    for check in (check_light_budget, check_identities, check_classes,
                  check_crossing_counts, check_plane_cap_counts,
                  check_coset_parity):
        print(f"{check.__name__}: {check()}")
    print("PASS")


if __name__ == "__main__":
    main()
