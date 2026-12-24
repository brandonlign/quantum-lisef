"""The full-plane case R = <Z^8, X^8> for the 15 shortened codes with trivial hull.

For each class and each allowed count (A6, A7) of weight-six and weight-seven
stabilizers, the engine lists the images of the Z classes up to the symmetry
of C, one first image at a time. Every leaf is completed in all possible ways,
and a completion survives only if its stabilizer has the required (A6, A7).
"""
import json
import subprocess
import tempfile
from collections import Counter, deque
from functools import lru_cache
from pathlib import Path

from frames import adapted_frame, xor_table
from model import ExtensionModel, coordinates, lift_coordinate, reduced_basis, span, symp, weight
from solve_plane import solve

HERE = Path(__file__).resolve().parent
ENGINE = HERE / 'build' / 'full_plane'
CODES = HERE.parent / 'data' / 'ranktwo-shortened-codes.json'
PROFILES = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0)]


@lru_cache(None)
def frame():
    return adapted_frame(8, [0xff00, 0x00ff], '888')


@lru_cache(None)
def target(index):
    row = json.loads(CODES.read_text())[index]
    assert row['cls'] == index
    return ExtensionModel(17, 3, 6, 8, frame().R, row['C'])


def hull_zero():
    return [i for i in range(56) if target(i).hull == 0]


def suffix_weights(model):
    return [weight(h, model.f) for h in xor_table(model.P)]


def translate_costs(f):
    rs = xor_table(f.R)
    return [[weight(w ^ r, f.m) for r in rs] for w in xor_table(f.E)]


def mu(profile):
    b6, b7 = profile
    return 6 if b6 else (7 if b7 else 8)


def engine_input(model, f, profile):
    b6, b7 = profile
    pre = translate_costs(f)
    rows = [[f.p, model.b, model.d, mu(profile), 1, 1], f.costs, model.distances, model.Gamma,
            suffix_weights(model), [b6 + b7, b6, b7, 8, 6, 7, len(pre[0])],
            [v for row in pre for v in row]]
    return '\n'.join(' '.join(map(str, a)) for a in rows) + '\n'


def counts(model, f, columns):
    """Least weight and the numbers of weight-six and weight-seven stabilizers."""
    pre, ws, p, hist = translate_costs(f), suffix_weights(model), f.p, Counter()
    for a in range(1, 1 << model.b):
        e = sum(((a & c).bit_count() & 1) << ((i + p) % (2 * p)) for i, c in enumerate(columns))
        hist.update(t + ws[a] for t in pre[e])
    return min(hist, default=model.n + 1), hist[6], hist[7]


def syndrome_symmetries(model):
    """Symmetries of C, as matrices acting on syndromes (from the pynauty group)."""
    from pynauty import Graph, autgrp
    n, words = model.f, span(model.C)
    W = len(words)
    adj = {i: set() for i in range(W + 3 * n)}
    for row, w in enumerate(words):
        for j in range(n):
            s = (w >> j & 1) | (w >> (n + j) & 1) << 1
            if s:
                adj[row].add(W + 3 * j + s - 1)
                adj[W + 3 * j + s - 1].add(row)
    for j in range(n):
        for a in range(3):
            for b in range(a):
                adj[W + 3 * j + a].add(W + 3 * j + b)
                adj[W + 3 * j + b].add(W + 3 * j + a)
    graph = Graph(W + 3 * n, adjacency_dict=adj,
                  vertex_coloring=[set(range(W)), set(range(W, W + 3 * n))])
    out = []
    for perm in autgrp(graph)[0]:
        sites, letters = [], []
        for j in range(n):
            images = [perm[W + 3 * j + s] - W for s in range(3)]
            assert len({v // 3 for v in images}) == 1
            sites.append(images[0] // 3)
            letters.append([0] + [v % 3 + 1 for v in images])

        def apply(w, sites=sites, letters=letters):
            out = 0
            for j in range(n):
                s = letters[j][(w >> j & 1) | (w >> (n + j) & 1) << 1]
                out |= (s & 1) << sites[j] | (s >> 1) << (n + sites[j])
            return out

        assert {apply(w) for w in words} == set(words)
        assert all(symp(apply(a), apply(b), n) == symp(a, b, n) for a in model.P for b in model.P)
        T = [coordinates(apply(w), model.P) for w in model.P]
        inverse = [coordinates(1 << i, T) for i in range(model.b)]
        S = [sum(((inverse[i] >> j) & 1) << i for i in range(model.b)) for j in range(model.b)]
        for a in range(1 << model.b):
            assert model.distances[a] == model.distances[lift_coordinate(a, S)]
            assert model.syndrome(apply(model.representatives[a])) == lift_coordinate(a, S)
        out.append(S)
    return out


def first_images(model, f, profile):
    """One first image from each symmetry orbit of the allowed first images."""
    weights = {lift_coordinate(a, model.Gamma): w for a, w in enumerate(suffix_weights(model))}
    labels = [s for s in range(1, 1 << model.b) if model.distances[s] + f.costs[1] >= model.d
              and weights[s] + f.costs[1] >= mu(profile)]
    maps, remaining, reps = syndrome_symmetries(model), set(labels), []
    while remaining:
        root = min(remaining)
        seen, todo = {root}, deque([root])
        while todo:
            a = todo.popleft()
            for S in maps:
                b = lift_coordinate(a, S)
                assert b in remaining
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        remaining -= seen
        reps.append(root)
    return reps


def run(index, profile, firsts=None):
    """Search one class and profile. Returns counts; raises if a code survives."""
    model, f = target(index), frame()
    assert model.hull == 0
    reps = first_images(model, f, profile)
    total = dict(partitions=0, nodes=0, leaves=0)
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder) / 'input.txt'
        source.write_text(engine_input(model, f, profile))
        mask = Path(folder) / 'first.txt'
        chosen = set(reps)
        mask.write_text(f'{1 << model.b}\n'
                        + ' '.join(str(int(v in chosen)) for v in range(1 << model.b)) + '\n')
        for first in reps if firsts is None else firsts:
            proc = subprocess.Popen([str(ENGINE), str(source), '--prefix', str(first), '--ack', '1',
                                     '--canonical', '1', '--symmetry', str(mask)],
                                    stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
            summary = None
            for line in proc.stdout:
                obj = json.loads(line)
                if obj['type'] == 'summary':
                    summary = obj
                    continue
                result = solve(model, f, obj['X'], find_all=True)
                assert result['status'] == 'COMPLETE' and result['complete']
                for s in result['solutions']:
                    low, n6, n7 = counts(model, f, s['adapted_columns'])
                    if low >= mu(profile) and (n6, n7) == profile:
                        raise RuntimeError(f'class {index} {profile}: {obj["X"]} gives a code')
                proc.stdin.write('OK\n')
                proc.stdin.flush()
            proc.stdin.close()
            assert proc.wait() == 0 and summary['status'] == 'COMPLETE'
            total['partitions'] += 1
            total['nodes'] += summary['nodes']
            total['leaves'] += summary['leaf_count']
    return total
