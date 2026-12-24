#!/usr/bin/env python3
"""Positive control for the label elimination in check16.py.

The elimination deletes a candidate label, or a pair of labels, only when a
necessary condition fails, so it can never delete a label of a real code.  This
program checks that on a code that exists: the pure [[16,4,5]] code in
labels/q1645.txt.  Its minimum stabilizer weight is m = 6 and W/C has dimension 11
(not 10), but every step is the same as in check16.py.  The program

  1. computes the shortened code C, the coset weights delta on all 2048 syndromes
     (breadth-first search over single-qubit steps), and the true labels of the
     six qubits of T;
  2. runs the vertex, pair and conditional third-label rules of Section 6 to a
     fixed point, and checks that all six true labels and all fifteen pairs among
     them survive;
  3. checks that every pair of operators in U (Lemma 6.4) commutes, so this code
     gives no anticommuting pair, as Lemma 6.4 requires for a real code.

Standard library only.  Usage: python3 control16.py   (under a minute)
"""
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONTROL = HERE / "labels" / "q1645.txt"
N = 16


def symp(u, v, L):
    mask = (1 << L) - 1
    return (((u & (v >> L)) ^ ((u >> L) & v)) & mask).bit_count() & 1


def weight(v, L):
    return ((v | (v >> L)) & ((1 << L) - 1)).bit_count()


def rowreduce(vecs):
    basis = []
    for v in vecs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return basis


def span(gens):
    out = [0]
    for g in gens:
        out += [x ^ g for x in out]
    return out


def complement(vecs, L):
    """A basis of {r : <r, v> = 0 for every v in vecs}."""
    mask = (1 << L) - 1
    piv = []
    for row in [((v >> L) | ((v & mask) << L)) for v in vecs]:
        for p, b in piv:
            if row >> p & 1:
                row ^= b
        if row:
            p = row.bit_length() - 1
            piv = [(q, b ^ row if b >> p & 1 else b) for q, b in piv]
            piv.append((p, row))
    pivots = {p for p, _ in piv}
    out = []
    for f in range(2 * L):
        if f not in pivots:
            v = 1 << f
            for p, b in piv:
                if b >> f & 1:
                    v |= 1 << p
            out.append(v)
    assert all(symp(r, v, L) == 0 for r in out for v in vecs)
    return out


def in_span(vectors, target):
    piv = {}
    for u in vectors:
        while u:
            h = u.bit_length() - 1
            if h not in piv:
                piv[h] = u
                break
            u ^= piv[h]
    while target:
        h = target.bit_length() - 1
        if h not in piv:
            return False
        target ^= piv[h]
    return True


def completes(t, r, pool, top):
    """Lemma 6.1: r further labels taken from pool must have sum t."""
    n = len(pool)
    if n < r:
        return False
    rest = t
    for v in pool:
        rest ^= v
    if n == r:
        return rest == 0
    if n == r + 1:
        return rest in pool
    return in_span([top | v for v in pool], (top if r & 1 else 0) | t)


def eliminate(d, m, nbits):
    top = 1 << nbits
    rays = [u for u in range(top) if d[u] >= 4]
    adj = {x: {y for y in rays if d[x ^ y] >= 3} for x in rays}
    while True:
        changed = False
        for x in list(adj):
            if not completes(x, m - 1, adj[x], top):
                for y in adj[x]:
                    adj[y].discard(x)
                del adj[x]
                changed = True
        for x in list(adj):
            for y in sorted(adj.get(x, ())):
                if y <= x:
                    continue
                t = x ^ y
                pool = {z for z in adj[x] & adj[y] if d[t ^ z] >= 2}
                while True:
                    dead = set()
                    for z in pool:
                        W = {w for w in pool & adj[z]
                             if d[x ^ z ^ w] >= 2 and d[y ^ z ^ w] >= 2}
                        W.discard(t ^ z)
                        if not completes(t ^ z, m - 3, W, top):
                            dead.add(z)
                    if not dead:
                        break
                    pool -= dead
                if not completes(t, m - 2, pool, top):
                    adj[x].discard(y)
                    adj[y].discard(x)
                    changed = True
        if not changed:
            return adj


def main():
    gens = []
    for line in CONTROL.read_text().splitlines():
        if line.strip():
            xs, zs = line.split("|")
            x = sum(int(c) << i for i, c in enumerate(xs.split()))
            z = sum(int(c) << i for i, c in enumerate(zs.split()))
            gens.append(x | (z << N))
    S = rowreduce(gens)
    assert len(S) == 12 and all(symp(a, b, N) == 0 for a, b in combinations(S, 2))
    words = [w for w in span(S) if w]
    m = min(weight(w, N) for w in words)
    p = min(w for w in words if weight(w, N) == m)
    T = [i for i in range(N) if (p >> i | p >> (N + i)) & 1]
    out = [i for i in range(N) if i not in T]
    L = len(out)
    on_T = lambda w: not any((w >> i | w >> (N + i)) & 1 for i in out)
    assert m == 6 and [w for w in words if on_T(w)] == [p]

    def right(w):
        return sum(((w >> q & 1) << j) | ((w >> (N + q) & 1) << (L + j))
                   for j, q in enumerate(out))

    rest = rowreduce([p] + S)[1:]           # with p, a basis of S
    perp = [right(s) for s in rest]         # restrictions: a basis of C^perp
    assert len(rowreduce(perp)) == len(perp) == 11
    nbits = len(perp)
    C = complement(perp, L)
    assert len(C) == 2 * L - nbits and min(weight(w, L) for w in span(C)[1:]) >= 5

    def syn(w):
        return sum(symp(w, g, L) << j for j, g in enumerate(perp))
    steps = [(syn(a), a) for i in range(L)
             for a in (1 << i, 1 << (L + i), (1 << i) | (1 << (L + i)))]
    d = [255] * (1 << nbits)
    rep = [0] * (1 << nbits)
    d[0] = 0
    queue = [0]
    for s in queue:
        for sa, a in steps:
            if d[s ^ sa] == 255:
                d[s ^ sa] = d[s] + 1
                rep[s ^ sa] = rep[s] ^ a
                queue.append(s ^ sa)
    assert len(queue) == 1 << nbits
    assert all(syn(rep[s]) == s and weight(rep[s], L) == d[s] for s in queue)

    # Label of qubit i: the syndrome of any y with (letter of p at i) + y in S^perp.
    letters = [p & ((1 << i) | (1 << (N + i))) for i in T]
    true = sorted(sum(symp(a, s, N) << j for j, s in enumerate(rest)) for a in letters)
    x = 0
    for v in true:
        x ^= v
    assert x == 0 and len(set(true)) == m

    adj = eliminate(d, m, nbits)
    assert all(v in adj for v in true), "a true label was deleted"
    assert all(b in adj[a] for a, b in combinations(true, 2)), "a true pair was deleted"

    ys = [rep[s] for s in true]             # a representative y_i of each label
    U = complement(C + ys, L)
    assert all(symp(a, b, L) == 0 for a, b in combinations(U, 2))
    print(f"control [[16,4,5]]: m={m}, W/C has dimension {nbits}; "
          f"{len(adj)} labels and {sum(map(len, adj.values())) // 2} pairs survive the "
          f"elimination, including all {m} true labels and their pairs; U commutes")


if __name__ == "__main__":
    main()
