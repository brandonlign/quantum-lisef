"""Bases of the local quotient R-perp / R and their coset weights.

A coset is written e = z | (x << p).
"""
from dataclasses import dataclass
from functools import lru_cache

from model import (coordinates, dual, gram, lift_coordinate, nullspace, reduced_basis, span,
                   symp, weight)


def xor_table(columns):
    out = [0]
    for c in columns:
        out += [v ^ c for v in out]
    return out


@dataclass
class Frame:
    m: int
    R: list
    E: list
    costs: list
    name: str = 'control'

    @property
    def p(self):
        return len(self.E) // 2

    @property
    def cost(self):
        q = 1 << self.p
        return [self.costs[x*q:(x+1)*q] for x in range(q)]

    def model_columns(self, model, columns):
        """Change domain coordinates, leaving suffix syndrome labels unchanged."""
        assert model.m == self.m and model.R == self.R
        return [lift_coordinate(coordinates(v, self.R + self.E) >> len(self.R),
                                columns) for v in model.E]

    def adapted_columns(self, model, columns):
        assert model.m == self.m and model.R == self.R
        return [lift_coordinate(coordinates(v, model.R + model.E) >> model.r,
                                columns) for v in self.E]


def adapted_frame(m, R, name='control'):
    R = reduced_basis(R)
    assert all(symp(u, v, m) == 0 for u in R for v in R)
    p = m - len(R)
    Z, seen = [], list(R)
    for z in nullspace([r & ((1 << m)-1) for r in R], m):
        w = z << m
        if len(reduced_basis(seen + [w])) > len(seen):
            Z.append(w)
            seen.append(w)
    if len(Z) != p:
        raise ValueError('The pure-Z quotient is not a full Lagrangian')
    # Fixed labels, ordered once by their physical singleton costs. In the
    # target frames this places a cost-one vector first without sorting images.
    translates = span(R)
    Z.sort(key=lambda w: (min(weight(w ^ r, m) for r in translates), w))
    available = span(dual(R, m))
    F = []
    for i in range(p):
        F.append(next(w for w in available
                      if all(symp(z, w, m) == int(i == j)
                             for j, z in enumerate(Z))
                      and all(symp(f, w, m) == 0 for f in F)))
    E = Z + F
    assert gram(E, m) == ([1 << (i+p) for i in range(p)]
                          + [1 << i for i in range(p)])
    costs = [min(weight(w ^ r, m) for r in translates) for w in xor_table(E)]
    return Frame(m, R, E, costs, name)


@lru_cache(maxsize=8)
def standard(m):
 p=m-1;R=[((1<<m)-1)<<m];E=[1<<(m+i) for i in range(p)]+[(1<<i)|(1<<p) for i in range(p)]
 costs=[min(weight(w^r,m) for r in span(R)) for w in xor_table(E)]
 return Frame(m,R,E,costs,'fixed_kernel')
