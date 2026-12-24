"""Verify the [[17,5,5]] code and distance bound in the LISEF paper."""
import sys
from fractions import Fraction as F
from math import comb
from pathlib import Path

if sys.flags.optimize:
    raise RuntimeError("Run without -O: this check uses assertions")

HERE = Path(__file__).resolve().parent
N = 17
MASK = (1 << N) - 1


def enc(word):
    assert len(word) == N and set(word) <= set("IXYZ")
    v = 0
    for i, a in enumerate(word):
        k = "IXZY".index(a)
        v |= (k & 1) << i | (k >> 1) << (N + i)
    return v


def sp(a, b):
    return ((a & MASK & (b >> N)).bit_count() + ((a >> N) & b & MASK).bit_count()) % 2


def wt(a):
    return ((a & MASK) | (a >> N)).bit_count()


rows = (HERE / "generators.txt").read_text().split()
assert len(rows) == 12
rows = [row.removeprefix("+") for row in rows]
G = [enc(r) for r in rows]
assert all(sp(a, b) == 0 for a in G for b in G)
S = [0]
for a in G:
    S += [b ^ a for b in S]
assert len(set(S)) == 4096
print("PASS table: 12 independent commuting generators")

# Weight-five logical witness.
ell = "XYXYIIIIIIIYIIIII"
L = enc(ell)
assert wt(L) == 5 and all(sp(L, a) == 0 for a in G) and L not in set(S)
assert min(wt(s) for s in S if s) == 8
print("PASS witness: weight five, commutes with Q, not in Q; min stabilizer weight 8")

# Rational certificate for d_max(17,5) <= 5.
y = list(map(F, ["-1001/201", "25/25728", "101/437376", "197/1749504",
                 "19/583168", "5/583168", "1/583168"]))


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def K(j, i):
    return sum((-1)**a * 3**(j - a) * C(i, a) * C(N - i, j - a) for a in range(j + 1))


cs = [y[0] * (i == 0) + y[1] + sum(y[j + 1] * (K(j, i) - 4096 * (i == j)) for j in range(1, 6))
      for i in range(N + 1)]
nums = [0, 8000, 5552, 3856, 2337, 1272, 616, 252, 81, 16, 0, 0, 1, 0, 0, 4, 9, 0]
assert cs == [F(a, 3417) for a in nums] and y[0] + 4096 * y[1] == -1
print("PASS bound: the certificate rules out distance six")
assert sum(K(5, wt(s)) for s in S) == 420 * len(S)
print("PASS centralizer: 420 operators of weight five")
