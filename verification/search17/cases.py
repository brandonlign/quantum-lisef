"""The rank-one search: which tasks exist, and how one task is run.

A task fixes the shortened code C, the subspace N, the local kernel H, one
radical identification and one chunk of at most 64 first images. The engine
lists every compatible choice of the Z-class images; each such leaf is then
handed to a completion solver for the Y-class images.
"""
import hashlib
import json
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

from kernels import identification_orbits, kernel_contexts, normalize_word
from model import (ExtensionModel, coordinates, gram, lift_coordinate, nullspace,
                   reduced_basis, span, symp, weight)
from symmetry import automorphisms, suffix_slice, syndrome_orbits

HERE = Path(__file__).resolve().parent
ENGINE = HERE / 'build' / 'rank_one'
CHUNK = 64
BRANCH_HULL = {(1, 0): 1, (2, 2): 1, (2, 0): 3, (3, 2): 3}
KERNELS = json.loads((HERE / 'data/local-kernels.json').read_text())
JOINT_PROFILES = {0, 8}


def classes():
    return json.loads((HERE / 'data/nine-qubit-dim5.json').read_text())


@lru_cache(maxsize=8)
def target(C):
    model = ExtensionModel(17, 3, 6, 8, [255 << 8], list(C))
    assert model.C_distance >= 6
    return model


def quotient_input(model, N):
    """Syndromes orthogonal to N, in a basis of the quotient by N."""
    N = reduced_basis(N)
    ell = len(N)
    Ncoords = [coordinates(v, model.P) for v in N]
    assert all(gram(model.P + [v], model.f)[-1] == 0 for v in N)
    full, quotient = list(Ncoords), []
    for i in range(model.b):
        v = 1 << i
        if len(reduced_basis(full + [v])) > len(full):
            full.append(v)
            quotient.append(v)
    assert len(full) == model.b
    units = [sum(((coordinates(1 << i, full) >> (ell + j)) & 1) << i for i in range(model.b))
             for j in range(model.b - ell)]
    labels = [lift_coordinate(v, units) for v in range(1 << (model.b - ell))]
    assert len(set(labels)) == len(labels)
    assert all(all((old & n).bit_count() % 2 == 0 for n in Ncoords) for old in labels)
    Q = [lift_coordinate(v, model.P) for v in quotient]
    return dict(units=units, labels=labels, distances=[model.distances[v] for v in labels],
                Gamma=gram(Q, model.f))


def payload(model, data, reps, context=None):
    rows = [[model.m, len(data['labels']), model.d], data['distances'], data['Gamma']]
    if context is not None:
        rows += [[context['g'], context['t']], context['radical_coeff'], context['tags'],
                 context['Gram']]
    rows += [[len(reps)], reps]
    return '\n'.join(' '.join(map(str, row)) for row in rows) + '\n'


# ----- which N to try ------------------------------------------------------

def orbit_partition(items, maps, image):
    lookup = {v: i for i, v in enumerate(items)}
    parent = list(range(len(items)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for apply in maps:
        moved = [lookup[image(apply, v)] for v in items]
        assert sorted(moved) == list(range(len(items)))
        for i, j in enumerate(moved):
            a, b = find(i), find(j)
            if a != b:
                parent[max(a, b)] = min(a, b)
    groups = {}
    for i in range(len(items)):
        groups.setdefault(find(i), []).append(items[i])
    return [groups[k] for k in sorted(groups)]


def plane_screen(plane):
    """The two plane tests (more than two light words; the recentering test). None means search it."""
    ws = [weight(v, 9) for v in plane]
    supports = [(v & 511) | (v >> 9) for v in plane]
    if sum(w < 8 for w in ws) > 2:
        return 'three light words'
    if any(ws[a] == 8 and any(b != a and supports[b] & ~supports[a] == 0 for b in range(3))
           for a in range(3)):
        return 'weight-eight word whose support holds another word'
    return None


def branches(C):
    """Every (q, t, N) the paper searches for this shortened code."""
    model = target(tuple(C))
    rad = [lift_coordinate(c, C) for c in nullspace(gram(C, 9), 5)]
    assert len(rad) == model.hull
    if model.hull == 1:
        return [(1, 0, [(0, [])]), (2, 2, [(0, rad)])]
    maps, _ = automorphisms(C, 9)
    key = lambda plane: tuple(sorted(plane))
    if model.hull == 3:
        words = sorted(w for w in span(rad) if w)
        lines = orbit_partition(words, maps, lambda f, w: f(w))
        planes = sorted({key((a, b, a ^ b)) for a in words for b in words if a != b})
        assert len(planes) == 7
        plane_orbits = orbit_partition(planes, maps, lambda f, p: key(f(v) for v in p))
        return [(2, 0, [(i, [o[0]]) for i, o in enumerate(lines)]),
                (3, 2, [(i, list(o[0][:2])) for i, o in enumerate(plane_orbits)
                        if plane_screen(o[0]) is None])]
    words = [lift_coordinate(i, C) for i in range(32)]
    planes = sorted({key((a, b, a ^ b)) for a in words[1:] for b in words[1:] if a != b})
    assert len(planes) == 155
    plane_orbits = orbit_partition(planes, maps, lambda f, p: key(f(v) for v in p))
    return [(3, 0, [(i, list(o[0][:2])) for i, o in enumerate(plane_orbits)
                    if plane_screen(o[0]) is None])]


# ----- one task --------------------------------------------------------------

@lru_cache(maxsize=64)
def slice_setup(C, N, H, p, q, t):
    model = target(C)
    data = quotient_input(model, list(N))
    assert model.hull == BRANCH_HULL[(q, t)] and len(reduced_basis(list(N))) == q - 1
    assert len(data['Gamma']) == 14 - q and len(reduced_basis(data['Gamma'])) == 14 - 2 * q + t
    H = [normalize_word(h, p, 8) for h in H]
    assert len(reduced_basis(H)) == q + 1 and min(weight(w, 8) for w in span(H) if w) >= 6
    H, order, contexts = kernel_contexts(H, 8, data['Gamma'], with_group=True)
    assert all((c['g'], c['t']) == (q - t, t) for c in contexts)
    return model, data, H, contexts, identification_orbits(H, 8, contexts)


def digest(ss):
    key = json.dumps(dict(eligible=ss['eligible'], orbits=ss['orbits'],
                          reps=ss['first_representatives']), sort_keys=True)
    return hashlib.sha256(key.encode()).hexdigest()


def tasks(cls, C):
    """Every task of one shortened code, in the order the search ran them."""
    for q, t, Ns in branches(C):
        for oi, N in Ns:
            if q == 3 and t == 0:
                model = target(tuple(C))
                data = quotient_input(model, N)
                first = syndrome_orbits(model, data, N)['first_representatives']
                yield dict(cls=cls, q=q, t=t, orbit=oi, N=N, model=model, data=data,
                           first=first, kind='projection')
                continue
            for k in (k for k in KERNELS if (k['q'], k['t']) == (q, t)):
                model, data, H, contexts, io = slice_setup(tuple(C), tuple(N), tuple(k['H']),
                                                           k['p'], q, t)
                for o in io['orbits']:
                    ci = o['representative']
                    ss = suffix_slice(model, N, data, contexts[ci])
                    reps = ss['first_representatives']
                    # The weight-two-plane case ran each (N, H) as one task.
                    size = len(reps) if q == 3 else CHUNK
                    for chunk in range(max(1, -(-len(reps) // max(size, 1)))):
                        yield dict(cls=cls, q=q, t=t, orbit=oi, profile=k['index'], context=ci,
                                   chunk=chunk, N=N, model=model, data=data, H=H,
                                   c=contexts[ci], first=reps[chunk * size:(chunk + 1) * size],
                                   digest=digest(ss), kind='kernel')


def name(task):
    if task['kind'] == 'projection':
        return '{cls}_{orbit}'.format(**task)
    if task['q'] == 3:
        return '{cls}_{orbit}_{profile}'.format(**task)
    return '{cls}_q{q}t{t}_{orbit}_{profile}_{context}_{chunk}'.format(**task)


def engine(task, flags):
    model, data = task['model'], task['data']
    cmd = [str(ENGINE), '--gamma', '--avoid-radical', '--first-orbits'] + flags
    with tempfile.TemporaryDirectory() as folder:
        c = task.get('c')
        if c is not None:
            group = Path(folder) / 'group.txt'
            group.write_text(f'{len(c["group"])} {model.m - 1}\n'
                             + '\n'.join(' '.join(map(str, a)) for a in c['group']) + '\n')
            cmd += ['--prefix-group', str(group)]
        out = subprocess.run(cmd, text=True, input=payload(model, data, task['first'], c),
                             capture_output=True, check=True)
    stats = json.loads(out.stderr)
    leaves = [tuple(map(int, line.split()[1:])) for line in out.stdout.splitlines()]
    assert stats['status'] == 'COMPLETE' and len(leaves) == stats['leaves'] == len(set(leaves))
    return stats, leaves


def run(task):
    """Search one task and return its counts. Raises if any leaf completes to a code."""
    if not task['first']:
        return dict(nodes=0, leaves=0)
    units = task['data']['units']
    if task['kind'] == 'projection':
        from solve_signed import solve_extension
        stats, leaves = engine(task, ['--projection'])
        for xs in leaves:
            answer = solve_extension(task['model'], [lift_coordinate(x, units) for x in xs],
                                     minimum_stabilizer_weight=6)
            if answer['status'] != 'EXCLUDED':
                raise RuntimeError(f'{name(task)}: leaf {xs} gave {answer["status"]}')
    else:
        from solve_kernel import solve
        flags = ['--kernel-data'] + (['--mitm4', '65536'] if task['profile'] in JOINT_PROFILES
                                     else [])
        stats, leaves = engine(task, flags)
        for xs in leaves:
            answer = solve(task['model'], task['H'], [lift_coordinate(x, units) for x in xs])
            if answer['status'] != 'COMPLETE' or not answer['fixed_z_excluded']:
                raise RuntimeError(f'{name(task)}: leaf {xs} completes to a code')
    return dict(nodes=stats['nodes'], leaves=stats['leaves'])
