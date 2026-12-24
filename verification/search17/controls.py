"""Positive controls: the extension criterion and the completion solver on known codes.

1. [[5,1,3]]: a rank-two local stabilizer. The map recovered from the code passes the
   criterion and the direct centralizer test.
2. [[16,4,5]]: split at a weight-six stabilizer. The recovered map passes the criterion.
3. [[16,1,6]] (from codetables.de): split at a weight-six stabilizer. Given the true Z
   images, the completion solver used for the hull-5 tasks finds a completion, and the
   code it builds has stabilizer minimum weight at least 6.

Run: python3 controls.py (a few seconds).
"""
import sys
from pathlib import Path

from model import coordinates, embed, recover_extension, reduced_basis, span, weight
from solve_signed import solve_extension

HERE = Path(__file__).resolve().parent


def pauli(text):
    n = len(text)
    return sum((c in 'XY') << i for i, c in enumerate(text)) | (
        sum((c in 'ZY') << i for i, c in enumerate(text)) << n)


def read_rows(path, n):
    rows = []
    for line in path.read_text().splitlines():
        x, z = line.split('|')
        rows.append(sum(int(c) << i for i, c in enumerate(x.split()))
                    | (sum(int(c) << i for i, c in enumerate(z.split())) << n))
    return rows


def split_at_lightest(S, n):
    """Move a minimum-weight stabilizer to Z on the first m qubits."""
    mask = (1 << n) - 1
    p = min((v for v in span(S) if v), key=lambda v: weight(v, n))
    sites = [i for i in range(n) if ((p & mask) | (p >> n)) >> i & 1]
    rest = [i for i in range(n) if i not in sites]
    m, f = len(sites), n - len(sites)
    out = []
    for v in S:
        x, z = v & mask, v >> n
        px = pz = 0
        for j, i in enumerate(sites):
            a, b = (p >> i) & 1, (p >> (n + i)) & 1
            qx, qz = (1, 0) if b else (0, 1)
            u = (((x >> i) & 1) * b + ((z >> i) & 1) * a) & 1
            rem = (((x >> i) & 1) ^ (u * qx), ((z >> i) & 1) ^ (u * qz))
            assert rem in [(0, 0), (a, b)]
            px |= u << j
            pz |= int(rem != (0, 0)) << j
        suffix = (sum(((x >> i) & 1) << j for j, i in enumerate(rest))
                  | sum(((z >> i) & 1) << j for j, i in enumerate(rest)) << f)
        out.append(embed(px | (pz << m), suffix, m, f))
    return out, m


def main():
    S5 = [pauli(s) for s in ['XZZXI', 'IXZZX', 'XIXZZ', 'ZXIXZ']]
    five, M5 = recover_extension(S5, 5, 1, 3, 4)
    assert five.r == 2 and five.criterion(M5) and five.direct_property(M5)
    print('[[5,1,3]]: rank-two local stabilizer, recovered map passes the criterion')

    S16, m = split_at_lightest(read_rows(HERE.parent / 'release16/search/q1645.txt', 16), 16)
    assert m == 6
    control, M = recover_extension(S16, 16, 4, 5, 6)
    assert control.r == 1 and control.criterion(M)
    print('[[16,4,5]]: split at a weight-6 stabilizer, recovered map passes the criterion')

    S6 = read_rows(HERE / 'data/control-16-1-6.txt', 16)
    assert len(reduced_basis(S6)) == 15
    S6, m = split_at_lightest(S6, 16)
    assert m == 6
    model, M = recover_extension(S6, 16, 1, 6, m)
    assert model.r == 1 and model.criterion(M) and model.direct_property(M)
    xs = [model.map_value(coordinates(1 << (m + i), model.R + model.E) >> model.r, M)
          for i in range(m - 1)]
    result = solve_extension(model, xs, node_limit=20000, minimum_stabilizer_weight=m)
    assert result['status'] == 'FOUND', result['status']
    assert model.direct_property(result['model_columns'])
    found, _ = model.construct(result['model_columns'])
    low = min(weight(v, 16) for v in span(found) if v)
    assert low >= m
    print(f'[[16,1,6]]: the completion solver finds a code from the true Z images '
          f'(stabilizer minimum weight {low})')
    print('all positive controls passed')


if __name__ == '__main__':
    sys.exit(main())
