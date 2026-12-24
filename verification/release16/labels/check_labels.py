#!/usr/bin/env python3
"""The label search kept as a second check of the [[16,5,5]] proof (Section 7 of
the five-logical-qubit
manuscript cited in the LISEF paper; notation from Sections 5 and 6).

Notation as in the paper.  For a lightest stabilizer word p = Z^m with support T
(m = 6, 7, 8) and a shortened code C on the other L = 16 - m qubits, the single-qubit
operators Z_i (i in T) receive labels xi_i in W/C = F_2^10.  Lemma 5.3 says a code
would give labels with

    xi_1 + ... + xi_m = 0,  and  delta(sum_{i in A} xi_i) >= 5 - min(|A|, m - |A|)
    for every nonempty proper subset A of T,

where delta(u) is the least weight of an operator outside T with syndrome u.

For every class in census/cells.json this program
  1. computes delta for all 1024 syndromes by breadth-first search;
  2. lists every set of m labels meeting the conditions of Lemma 5.3: it picks
     labels in increasing order, pruning only on necessary conditions, takes the last
     label to be the sum of the others, and then tests every subset;
  3. for each set found, computes U = {r in C^perp : <r, y_i> = 0 for all i} (y_i any
     operator with label xi_i), finds two operators in U that anticommute, and checks
     the three properties of Lemma 6.4 directly on Pauli strings.

Positive control: the same steps on the known [[16,4,5]] code in q1645.txt.  Its true
labels must pass the conditions and be found by the search, and its U must be
isotropic (all of U commutes), as Lemma 6.4 says it must be for a real code.

Standard library only.  Usage: python3 check_labels.py   (a few minutes)
"""
import json
import sys
import time
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
CELLS = HERE.parent / "census" / "cells.json"
CONTROL = HERE / "q1645.txt"


# Vectors on L qubits are ints: X bits 0..L-1, Z bits L..2L-1 (the cells.json layout).
def symp(u, v, L):
    mask = (1 << L) - 1
    return (bin(u & mask & (v >> L)).count("1") + bin((u >> L) & v & mask).count("1")) & 1


def weight(v, L):
    return bin((v | (v >> L)) & ((1 << L) - 1)).count("1")


def pauli(v, L):
    return "".join("IXZY"[(v >> i & 1) | 2 * (v >> (L + i) & 1)] for i in range(L))


def rowreduce(vecs):
    basis = []
    for v in vecs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return basis


def symplectic_complement(vecs, L):
    """Basis of {r in V_L : <r, v> = 0 for all v in vecs}."""
    mask = (1 << L) - 1
    rows = [((v >> L) | ((v & mask) << L)) for v in vecs]  # <r, v> = r . swap(v)
    red = []
    for row in rows:
        for p, b in red:
            if row >> p & 1:
                row ^= b
        if row:
            p = row.bit_length() - 1
            red = [(q, b ^ row if b >> p & 1 else b) for q, b in red]
            red.append((p, row))
    pivots = {p for p, _ in red}
    basis = []
    for f in range(2 * L):
        if f not in pivots:
            v = 1 << f
            for p, b in red:
                if b >> f & 1:
                    v |= 1 << p
            basis.append(v)
    return basis


def coset_table(perp, L):
    """delta and a lightest representative for every syndrome (BFS on single-qubit steps)."""
    def syn(w):
        s = 0
        for j, g in enumerate(perp):
            s |= symp(w, g, L) << j
        return s
    steps = [(syn(a), a) for i in range(L)
             for a in (1 << i, 1 << (L + i), (1 << i) | (1 << (L + i)))]
    delta, rep, frontier = {0: 0}, {0: 0}, [0]
    while frontier:
        nxt = []
        for s in frontier:
            for sa, a in steps:
                t = s ^ sa
                if t not in delta:
                    delta[t], rep[t] = delta[s] + 1, rep[s] ^ a
                    nxt.append(t)
        frontier = nxt
    assert len(delta) == 1 << len(perp)
    for s, w in rep.items():   # a path of length h gives an operator of weight <= h
        assert syn(w) == s and weight(w, L) == delta[s]
    return delta, rep, syn


def label_sets(delta, m):
    """Every sorted m-set of labels satisfying the conditions of Lemma 5.3."""
    deep = sorted(s for s in delta if delta[s] >= 4)          # |A| = 1
    index = {s: i for i, s in enumerate(deep)}
    adj = [0] * len(deep)                                     # |A| = 2
    for i, j in combinations(range(len(deep)), 2):
        if delta[deep[i] ^ deep[j]] >= 3:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    found = []

    def fits(chosen, x):
        if any(delta[a ^ b ^ x] < 2 for a, b in combinations(chosen, 2)):    # |A| = 3
            return False
        if m >= 8 and any(a ^ b ^ c ^ x == 0 for a, b, c in combinations(chosen, 3)):
            return False                                                       # |A| = 4
        return True

    def extend(chosen, allowed, total):
        if len(chosen) == m - 1:
            last = total                  # the labels sum to zero
            j = index.get(last)
            if j is not None and allowed >> j & 1 and fits(chosen, last):
                found.append(chosen + [last])
            return
        rest = allowed
        while rest:
            low = rest & -rest
            j = low.bit_length() - 1
            rest ^= low
            if fits(chosen, deep[j]):
                extend(chosen + [deep[j]], allowed & adj[j] & ~((low << 1) - 1), total ^ deep[j])

    extend([], (1 << len(deep)) - 1, 0)
    good = []
    for labels in found:                  # all conditions, every proper subset
        if all(delta[xor(A)] >= 5 - min(r, m - r)
               for r in range(1, m) for A in combinations(labels, r)):
            good.append(labels)
    return good


def xor(vals):
    s = 0
    for v in vals:
        s ^= v
    return s


def anticommuting_pair(Cbasis, ys, L):
    """Two operators in U = {r in C^perp : <r, y> = 0 for all y} that anticommute, or None."""
    U = symplectic_complement(Cbasis + ys, L)
    for a, b in combinations(U, 2):
        if symp(a, b, L):
            return a, b
    return None


def check_pair(r1, r2, Cbasis, ys, L):
    """The three properties of Lemma 6.4, checked on the operators themselves."""
    for r in (r1, r2):
        assert all(symp(r, c, L) == 0 for c in Cbasis)   # 1. commutes with C
        assert all(symp(r, y, L) == 0 for y in ys)       # 2. commutes with each label
    assert symp(r1, r2, L) == 1                          # 3. they anticommute


def main_check():
    cells = json.loads(CELLS.read_text())
    total = 0
    for m in (6, 7, 8):
        L = 16 - m
        key = f"{L},{22 - 2 * m}"
        t0, hits = time.time(), []
        for cls, gens in enumerate(cells[key]):
            C = rowreduce(gens)
            assert len(C) == 22 - 2 * m
            perp = symplectic_complement(C, L)
            assert len(perp) == 10
            delta, rep, _ = coset_table(perp, L)
            assert min(delta[s] for s in delta if s) >= 1 and all(
                weight(c, L) >= 5 for c in [x for x in span(C) if x])
            for labels in label_sets(delta, m):
                ys = [rep[s] for s in labels]
                pair = anticommuting_pair(C, ys, L)
                assert pair is not None, (m, cls, labels)
                check_pair(*pair, C, ys, L)
                hits.append((cls, pair))
        print(f"m={m}: {len(cells[key])} classes, {len(hits)} label sets, "
              f"each with an anticommuting pair ({time.time() - t0:.0f} s)", flush=True)
        for cls, (a, b) in hits:
            print(f"    class {cls}: r = {pauli(a, L)}, r' = {pauli(b, L)}")
        total += len(hits)
    assert total == 10
    return total


def span(gens):
    out = [0]
    for g in gens:
        out += [x ^ g for x in out]
    return out


def control():
    """Positive control on the [[16,4,5]] code."""
    n = 16
    gens = []
    for line in CONTROL.read_text().splitlines():
        if line.strip():
            xs, zs = line.split("|")
            x = sum(int(c) << i for i, c in enumerate(xs.split()))
            z = sum(int(c) << i for i, c in enumerate(zs.split()))
            gens.append(x | (z << n))
    S = rowreduce(gens)
    assert len(S) == 12 and all(symp(a, b, n) == 0 for a, b in combinations(S, 2))
    words = [w for w in span(S) if w]
    m = min(weight(w, n) for w in words)
    p = min(w for w in words if weight(w, n) == m)
    T = [i for i in range(n) if (p >> i | p >> (n + i)) & 1]
    out = [i for i in range(n) if i not in T]
    L = len(out)
    on_T = lambda w: all(not ((w >> i | w >> (n + i)) & 1) for i in out)
    assert [w for w in words if on_T(w)] == [p]          # S meets V_T only in p

    def right(w):                                         # restriction to the other qubits
        return sum(((w >> q & 1) << j) | ((w >> (n + q) & 1) << (L + j)) for j, q in enumerate(out))

    # A basis of S containing p; the other words restrict to a basis of C^perp.
    rest = [s for s in rowreduce([p] + S)[1:]]
    perp = [right(s) for s in rest]
    assert len(rowreduce(perp)) == len(perp) == 11
    C = symplectic_complement(perp, L)                   # C = S^perp restricted, dim 9
    delta, rep, syn = coset_table(perp, L)
    # The label of the single-qubit letter p_i: the syndrome of any y with p_i + y in S^perp,
    # i.e. <y, right(s)> = <p_i, s> for each basis word s.
    letters = [p & ((1 << i) | (1 << (n + i))) for i in T]
    true = sorted(sum(symp(pi, s, n) << j for j, s in enumerate(rest)) for pi in letters)
    assert xor(true) == 0 and len(set(true)) == m
    found = label_sets(delta, m)
    assert true in found, "the search misses the real labels"
    ys = [rep[s] for s in true]
    assert anticommuting_pair(C, ys, L) is None          # all of U commutes, as it must
    print(f"control [[16,4,5]]: m={m}, W/C has dimension 11; the true labels pass and are "
          f"among the {len(found)} sets found; their U commutes")


if __name__ == "__main__":
    control()
    n = main_check()
    print(f"PASS: {n} label sets in all, each ruled out by an anticommuting pair")
    sys.exit(0)
