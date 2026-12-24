"""Check the code classifications that the [[17,3,6]] search starts from.

1. Seven qubits, distance at least 5: 32, 43 and 1 classes of binary dimension
   3, 4 and 5. Dimension 3 comes from all 116,280 multisets of coordinate types;
   dimensions 4 and 5 from exact parent/child incidence counts.
2. Eight qubits, dimension 5, distance at least 5: the 26,299 classes have the
   orbit mass forced by their seven-qubit parents.
3. Nine qubits, dimension 5, distance at least 6: every valid lift of every
   eight-qubit class lands in one of the 32,865 listed classes, each the right
   number of times.
4. Nine qubits, dimension 6, distance at least 6: the 56 listed classes carry
   the full incidence mass from dimension 5, hyperplane by hyperplane.
5. The local kernels H on the weight-eight support: the classes in
   data/local-kernels.json are exactly the ones the seven-qubit codes produce.

Run: python3 classify.py (about a minute).
"""
import itertools
import json
import subprocess
import sys
import time
from collections import Counter, defaultdict
from math import factorial
from pathlib import Path

import numpy as np
from pynauty import Graph, autgrp, certificate

from frames import xor_table
from model import dual, gram, reduced_basis, span, symp, weight

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'


def star_graph(g, n):
    words = span(g)
    W = len(words)
    adj = {i: set() for i in range(W + 4 * n)}

    def edge(a, b):
        adj[a].add(b)
        adj[b].add(a)

    for j in range(n):
        for letter in range(3):
            edge(W + 3 * j + letter, W + 3 * n + j)
    for i, w in enumerate(words):
        for j in range(n):
            letter = ((w >> j) & 1) | (((w >> (n + j)) & 1) << 1)
            if letter:
                edge(i, W + 3 * j + letter - 1)
    return Graph(W + 4 * n, adjacency_dict=adj,
                 vertex_coloring=[set(range(W)), set(range(W, W + 3 * n)),
                                  set(range(W + 3 * n, W + 4 * n))])


def canonical(g, n, need_order=False):
    graph = star_graph(g, n)
    key = certificate(graph)
    if not need_order:
        return key
    result = autgrp(graph)
    order = round(result[1] * 10 ** result[2])
    assert (factorial(n) * 6 ** n) % order == 0
    return key, order


def coset_minima(g, n):
    g = reduced_basis(g)
    P = dual(g, n)
    cols = [sum(symp(h, 1 << i, n) << j for j, h in enumerate(P)) for i in range(2 * n)]
    labels = np.asarray(xor_table(cols), dtype=np.int32)
    words = np.arange(1 << (2 * n), dtype=np.int32)
    mask = (1 << n) - 1
    pop = np.array([v.bit_count() for v in range(1 << n)], dtype=np.int8)
    weights = pop[(words & mask) | (words >> n)]
    distances = np.full(1 << len(P), n + 1, dtype=np.int8)
    np.minimum.at(distances, labels, weights)
    assert np.all(distances <= n) and distances[0] == 0
    return distances


def fwht(a):
    out = np.asarray(a, dtype=np.int64).copy()
    h = 1
    while h < len(out):
        blocks = out.reshape(-1, 2 * h)
        u, v = blocks[:, :h].copy(), blocks[:, h:].copy()
        blocks[:, :h], blocks[:, h:] = u + v, u - v
        h *= 2
    return out


def seven_qubits(seven):
    # Dimension 3 from coordinate types: a column of the 3-row generator matrix
    # is one of 15 types up to the letter relabelling on its qubit.
    types = ([(0, 0)] + [(a, 0) for a in range(1, 8)]
             + [(a, b) for a in range(1, 8) for b in range(a + 1, 8) if b < a ^ b])
    assert len(types) == 15
    hits = [[bool((a & c).bit_count() % 2 or (b & c).bit_count() % 2) for c in range(1, 8)]
            for a, b in types]
    found, total, feasible = set(), 0, 0
    for ms in itertools.combinations_with_replacement(range(15), 7):
        total += 1
        if any(sum(hits[t][c] for t in ms) < 5 for c in range(7)):
            continue
        feasible += 1
        g = []
        for bit in range(3):
            x = sum(((types[t][0] >> bit) & 1) << j for j, t in enumerate(ms))
            z = sum(((types[t][1] >> bit) & 1) << j for j, t in enumerate(ms))
            g.append(x | (z << 7))
        assert len(reduced_basis(g)) == 3 and min(weight(w, 7) for w in span(g) if w) >= 5
        found.add(canonical(g, 7))
    assert total == 116280 and feasible == 2171
    assert found == {canonical(r['C'], 7) for r in seven['3']}
    print(f'  dimension 3: {total} type multisets, {feasible} feasible, {len(found)} classes')
    group = factorial(7) * 6 ** 7
    info = {}
    for k in (3, 4, 5):
        info[k], seen = [], set()
        for r in seven[str(k)]:
            C = r['C']
            assert len(reduced_basis(C)) == k and min(weight(w, 7) for w in span(C) if w) >= 5
            key, order = canonical(C, 7, True)
            assert key not in seen and order == r['symmetries']
            seen.add(key)
            info[k].append(dict(key=key, mass=group // order,
                                extensions=int((coset_minima(C, 7) >= 5).sum())))
    for k in (3, 4):
        lookup = {r['key']: i for i, r in enumerate(info[k])}
        weighted = Counter()
        for r, child in zip(seven[str(k + 1)], info[k + 1]):
            D = r['C']
            for functional in range(1, 1 << (k + 1)):
                pivot = (functional & -functional).bit_length() - 1
                C = [D[j] ^ (D[pivot] if functional >> j & 1 else 0) for j in range(k + 1) if j != pivot]
                weighted[lookup[canonical(C, 7)]] += child['mass']
        assert all(weighted[i] == r['mass'] * r['extensions'] for i, r in enumerate(info[k]))
        print(f'  dimension {k} to {k + 1}: incidence matches for all {len(info[k])} parents')
    assert [len(seven[str(k)]) for k in (3, 4, 5)] == [32, 43, 1]


def eight_qubits(seven, eight):
    lhs = 0
    for r, k in ((0, 5), (1, 4), (2, 3)):
        for row in seven[str(k)]:
            delta = coset_minima(row['C'], 7)
            D = (delta >= 4).astype(np.int64)
            deep = np.flatnonzero(D)
            if r == 0:
                count = 1
            elif r == 1:
                count = 3 * len(deep)
            else:
                count = sum(int(v) ** 3 for v in fwht(D)) // len(D)
                assert count == sum(int(np.count_nonzero(D[int(a) ^ deep])) for a in deep)
            lhs += factorial(7) * 6 ** 7 // row['symmetries'] * count
    rhs, seen = 0, set()
    for row in eight:
        C = row['C']
        assert len(reduced_basis(C)) == 5 and min(weight(w, 8) for w in span(C) if w) >= 5
        key, order = canonical(C, 8, True)
        assert order == row['symmetries'] and key not in seen
        seen.add(key)
        rhs += factorial(8) * 6 ** 8 // order
    assert len(seen) == 26299 and lhs == rhs == 1593099450132480
    print(f'  {len(seen)} classes, orbit mass {rhs} from both sides')


def nine_qubits(eight, nine):
    expected = {}
    for i, row in enumerate(nine):
        C = row['C']
        assert len(reduced_basis(C)) == 5 and min(weight(w, 9) for w in span(C) if w) >= 6
        assert 5 - len(reduced_basis(gram(C, 9))) == row['hull']
        key = canonical(C, 9)
        assert key not in expected
        expected[key] = i
    assert len(expected) == 32865
    forms = [(0, 0)] + [(a, 0) for a in range(1, 32)] + [(a, b) for a in range(1, 32)
                                                          for b in range(a + 1, 32) if b < a ^ b]
    assert len(forms) == 187

    def zero_mask(a, b):
        return sum(int(not ((a & c).bit_count() % 2 or (b & c).bit_count() % 2)) << c for c in range(32))

    zeros = [zero_mask(a, b) for a, b in forms]
    every = [zero_mask(a, b) for a in range(32) for b in range(32)]
    counts, lifts, ordered = [0] * len(nine), 0, 0
    for row in eight:
        g = row['C']
        words = xor_table(g)
        bad = sum(1 << c for c, w in enumerate(words) if weight(w, 8) == 5)
        ordered += sum(not (bad & z) for z in every)
        for (a, b), zero in zip(forms, zeros):
            if bad & zero:
                continue
            lifted = [(v & 255) | ((v >> 8) << 9) | (((a >> i) & 1) << 8) | (((b >> i) & 1) << 17)
                      for i, v in enumerate(g)]
            assert min(weight(w, 9) for w in span(lifted) if w) >= 6
            i = expected[canonical(lifted, 9)]
            assert 5 - len(reduced_basis(gram(lifted, 9))) == nine[i]['hull']
            counts[i] += 1
            lifts += 1
    assert counts == [r['lifts'] for r in nine] and all(counts)
    assert lifts == 299175 and ordered == 1791031
    print(f'  {ordered} ordered lifts, {lifts} up to symmetry, all in the {len(nine)} classes')
    return expected


def nine_qubits_dim6(nine, expected):
    build = HERE / 'build'
    build.mkdir(exist_ok=True)
    subprocess.run(['c++', '-O2', '-std=c++17', str(HERE / 'count_extensions.cpp'),
                    '-o', str(build / 'count_extensions')], check=True)
    text = f'{len(nine)}\n' + ''.join(f'{i} ' + ' '.join(map(str, r['C'])) + '\n'
                                      for i, r in enumerate(nine))
    out = subprocess.run([str(build / 'count_extensions')], input=text, capture_output=True,
                         text=True, check=True).stdout
    extensions = {int(i): int(n) for i, n in (line.split() for line in out.splitlines())}
    for i in list(range(8)) + [i for i in extensions if extensions[i]][:16]:
        assert extensions[i] == int((coset_minima(nine[i]['C'], 9) >= 6).sum())
    group = factorial(9) * 6 ** 9
    mass5 = {}
    for i, r in enumerate(nine):
        _, order = canonical(r['C'], 9, True)
        mass5[i] = group // order
    codes = json.loads((HERE.parent / 'data/ranktwo-shortened-codes.json').read_text())
    weighted, seen, listed = Counter(), set(), 0
    for r in codes:
        C = r['C']
        assert len(reduced_basis(C)) == 6 and min(weight(w, 9) for w in span(C) if w) >= 6
        key, order = canonical(C, 9, True)
        assert key not in seen
        seen.add(key)
        listed += group // order
        for functional in range(1, 64):
            pivot = (functional & -functional).bit_length() - 1
            H = [C[j] ^ (C[pivot] if functional >> j & 1 else 0) for j in range(6) if j != pivot]
            weighted[expected[canonical(H, 9)]] += group // order
    incidence = sum(mass5[i] * n for i, n in extensions.items())
    assert len(codes) == 56 and incidence == 63 * listed
    assert all(weighted[i] == mass5[i] * n for i, n in extensions.items())
    print(f'  {len(codes)} classes, incidence {incidence} = 63 x listed mass, pointwise for every class')


def local_kernels(seven):
    def distinguished(H, p):
        words = span(H)
        W = len(words)
        graph = star_graph(H, 8)
        mark = words.index(p)
        graph.set_vertex_coloring([{mark}, set(range(W)) - {mark}, set(range(W, W + 24)),
                                   set(range(W + 24, W + 32))])
        return certificate(graph)

    actual = defaultdict(set)
    p = 255 << 8
    for h in range(1 << 16):
        if h < (h ^ p) and h not in (0, p) and not symp(h, p, 8) and min(weight(h, 8), weight(h ^ p, 8)) >= 6:
            actual[1, 0].add(distinguished([p, h], p))
    for dim in (3, 4):
        for row in seven[str(dim)]:
            C = row['C']
            for a in range(1 << dim):
                for b in range(1 << dim):
                    H = [(v & 127) | ((v >> 7) << 8) | (((a >> j) & 1) << 7) | (((b >> j) & 1) << 15)
                         for j, v in enumerate(C)]
                    words = span(H)
                    if min(weight(w, 8) for w in words if w) < 6:
                        continue
                    t = len(reduced_basis(gram(H, 8)))
                    for marked in words:
                        if weight(marked, 8) == 8 and all(symp(marked, w, 8) == 0 for w in H):
                            actual[dim - 1, t].add(distinguished(H, marked))
    listed = defaultdict(set)
    for r in json.loads((DATA / 'local-kernels.json').read_text()):
        key = distinguished(r['H'], r['p'])
        assert key not in listed[r['q'], r['t']]
        listed[r['q'], r['t']].add(key)
    assert {k: len(v) for k, v in actual.items()} == {(1, 0): 4, (2, 0): 6, (2, 2): 2, (3, 0): 7, (3, 2): 5}
    assert all(listed[k] == actual[k] for k in listed) and set(listed) == {(1, 0), (2, 0), (2, 2), (3, 2)}
    print('  kernel classes (q,t): ' + ', '.join(f'{k}: {len(v)}' for k, v in sorted(actual.items()))
          + '; the four searched kinds match data/local-kernels.json')


def main():
    start = time.monotonic()
    seven = json.loads((DATA / 'seven-qubit.json').read_text())
    eight = json.loads((DATA / 'eight-qubit-dim5.json').read_text())
    nine = json.loads((DATA / 'nine-qubit-dim5.json').read_text())
    for title, step in (('Seven qubits', lambda: seven_qubits(seven)),
                        ('Eight qubits, dimension 5', lambda: eight_qubits(seven, eight))):
        print(title)
        step()
    print('Nine qubits, dimension 5')
    expected = nine_qubits(eight, nine)
    print('Nine qubits, dimension 6')
    nine_qubits_dim6(nine, expected)
    print('Local kernels')
    local_kernels(seven)
    print(f'All classification checks passed in {time.monotonic() - start:.0f} s')


if __name__ == '__main__':
    sys.exit(main())
