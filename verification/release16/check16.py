#!/usr/bin/env python3
"""The computations in the proof that no [[16,5,5]] stabilizer code exists.

Section numbers refer to the five-logical-qubit manuscript cited in the LISEF paper.  The program checks, in order:

  1. the five weight-enumerator certificates (Proposition 3.2) and the parity
     congruence (Lemma 3.3);
  2. the length-eight lemma (Lemma 4.1): no additive (8, 2^7, >=5) code;
  3. the lists of 43 additive (7, 2^4, >=5) and 1,579 additive (8, 2^6, >=5) codes:
     each listed code is admissible, the listed codes are pairwise inequivalent, and
     the marked-mass identity of Appendix B holds, starting from the five types of
     (6, 2^2, >=5) codes; this proves both lists complete;
  4. the label elimination of Section 6 for m = 6 and 7 (one or two moved qubits)
     and m = 8, and an anticommuting pair (Lemma 6.4) for every label set left.

The 1,579 eight-qubit codes are stored compressed in EIGHT.  Python 3.10 or later,
standard library only, exact integer arithmetic; about 20 seconds.  Do not run it
with python -O.  Expected output: EXPECTED_OUTPUT.txt.
"""
from collections import Counter, defaultdict
from hashlib import sha256
from zlib import decompress
from base64 import b85decode
from itertools import combinations, permutations
import json
if not __debug__:
    raise SystemExit("Do not run this verifier with python -O.")

from itertools import product
from math import comb, prod

N_QUBITS = 16
N_STAB = 2048  # |S| = 2^(16-5)


def kraw(n, a, i):
    """K_a^n(i) = [u^a] (1+3u)^(n-i) (1-u)^i."""
    return sum((-1) ** h * 3 ** (a - h) * comb(i, h) * comb(n - i, a - h)
               for h in range(max(0, a - (n - i)), min(a, i) + 1))


def parse_pauli(word):
    x = z = 0
    for k, ch in enumerate(word):
        if ch in "XY":
            x |= 1 << k
        if ch in "ZY":
            z |= 1 << k
        assert ch in "IXYZ", word
    return x, z


def coset_patterns(m, generators):
    """Weight histograms of the R-cosets in the normalizer of R in V_m."""
    gens = [parse_pauli(g) for g in generators]
    assert all(len(g) == m for g in generators)
    symp = lambda u, v: ((u[0] & v[1]).bit_count() + (u[1] & v[0]).bit_count()) & 1
    assert all(symp(g, h) == 0 for g in gens for h in gens), "R not isotropic"
    R = {(0, 0)}
    for g in gens:
        R |= {(x ^ g[0], z ^ g[1]) for x, z in R}
    normal = [(x, z) for x in range(1 << m) for z in range(1 << m)
              if all(symp((x, z), g) == 0 for g in gens)]
    seen, patterns = set(), {}
    for v in normal:
        if v in seen:
            continue
        coset = {(v[0] ^ r[0], v[1] ^ r[1]) for r in R}
        seen |= coset
        hist = [0] * (m + 1)
        for x, z in coset:
            hist[(x | z).bit_count()] += 1
        patterns[tuple(hist)] = patterns.get(tuple(hist), 0) + 1
    assert sum(patterns.values()) * len(R) == len(normal)
    return patterns


def check_farkas(spec):
    path = spec["name"]
    blocks, f = spec["blocks"], spec["suffix_sites"]
    assert sum(b["sites"] for b in blocks) + f == N_QUBITS
    sizes = [b["sites"] for b in blocks] + [f]

    # Variables: one coset-pattern choice per block, plus a suffix weight.
    block_patterns = []
    for b in blocks:
        m = b["sites"]
        pats = coset_patterns(m, b["generators"]) if b["generators"] else None
        if b["variables"] == "coset_patterns":
            assert pats is not None
            want = {tuple(p): c for p, c in b["patterns"]}
            assert pats == want, f"coset patterns differ in {path}"
            block_patterns.append(sorted(pats))
        else:  # "cells": the variables are the split counts H themselves
            assert b["variables"] == "cells"
            block_patterns.append([tuple(int(a == k) for a in range(m + 1))
                                   for k in range(m + 1)])
        b["_patterns"] = pats
    columns = list(product(*[range(len(p)) for p in block_patterns], range(f + 1)))
    cells = list(product(*[range(n + 1) for n in sizes]))
    assert len(columns) == spec["expected"]["columns"]

    # Per-column factors: H_c(y) = prod P_i[c_i] * [c_f == b];
    # T_c and SH_c are the tensor-Krawtchouk transforms of H.
    def block_vecs(i, P, signed):
        n = sizes[i]
        s = [(-1) ** a if signed else 1 for a in range(n + 1)]
        return [sum(kraw(n, a, j) * s[j] * P[j] for j in range(n + 1))
                for a in range(n + 1)]
    tvec = [[block_vecs(i, P, False) for P in pl] for i, pl in enumerate(block_patterns)]
    svec = [[block_vecs(i, P, True) for P in pl] for i, pl in enumerate(block_patterns)]

    def H(c, col):
        return prod(block_patterns[i][col[i]][c[i]] for i in range(len(blocks))) * (c[-1] == col[-1])

    def T(c, col, signed=False):
        v = svec if signed else tvec
        sfx = kraw(f, c[-1], col[-1]) * ((-1) ** col[-1] if signed else 1)
        return prod(v[i][col[i]][c[i]] for i in range(len(blocks))) * sfx

    def cell(row):
        c = tuple(row["cell"])
        assert len(c) == len(sizes) and all(0 <= c[i] <= sizes[i] for i in range(len(c)))
        return c

    # Build each labelled row as (coefficients over columns, rhs).
    def build(row):
        t = row["type"]
        if t == "unit":                       # H_0 = 1
            return [H((0,) * len(sizes), col) for col in columns], 1
        if t == "total":                      # sum_c H_c = 2048
            return [sum(H(c, col) for c in cells) for col in columns], N_STAB
        if t == "low":                        # T_c - 2048 H_c = 0, 1 <= |c| <= 4
            c = cell(row)
            assert 1 <= sum(c) <= 4
            return [T(c, col) - N_STAB * H(c, col) for col in columns], 0
        if t == "zero":                       # H_c = 0 for |c| in {1,3} (Lemma 1)
            c = cell(row)
            assert sum(c) in (1, 3)
            return [H(c, col) for col in columns], 0
        if t == "weight":                     # sum_{|c|=w} H_c = A_w
            w, value = row["w"], row["value"]
            assert value >= 0 and [w, value] in spec["weight_assumptions"]
            return [sum(H(c, col) for c in cells if sum(c) == w) for col in columns], value
        if t == "incl":                       # 2048 H_c - T_c <= 0
            c = cell(row)
            return [N_STAB * H(c, col) - T(c, col) for col in columns], 0
        if t == "cnonneg":                    # -T_c <= 0
            c = cell(row)
            return [-T(c, col) for col in columns], 0
        if t == "shadow":                     # -SH_c <= 0
            c = cell(row)
            return [-T(c, col, signed=True) for col in columns], 0
        if t == "weight_ge":                  # -sum_{|c|=w} H_c <= -A  (i.e. A_w >= A)
            w, value = row["w"], row["value"]
            assert value >= 0 and [w, value] in spec["weight_ge_assumptions"]
            return [-sum(H(c, col) for c in cells if sum(c) == w) for col in columns], -value
        if t in ("coset_eq", "coset_le"):     # sum_a w_a H_{a,b} (= or <=) 0 on block 0
            assert len(blocks) == 1
            weights, b = row["weights"], row["suffix_weight"]
            pats = blocks[0]["_patterns"]
            for P in pats:                    # implied by every coset pattern
                val = sum(w * p for w, p in zip(weights, P))
                assert (val == 0) if t == "coset_eq" else (val <= 0), (t, P)
            return [sum(w * H((a, b), col) for a, w in enumerate(weights))
                    for col in columns], 0
        raise ValueError(t)

    eq_types = {"unit", "total", "low", "zero", "weight", "coset_eq"}
    le_types = {"incl", "cnonneg", "shadow", "coset_le", "weight_ge"}
    residual = [0] * len(columns)
    nu_rhs = 0
    for row in spec["certificate"]:
        mult = row["multiplier"]
        assert isinstance(mult, int) and mult != 0
        if row["type"] in le_types:
            assert mult > 0, "inequality multipliers must be nonnegative"
        else:
            assert row["type"] in eq_types
        coeffs, rhs = build(row)
        for k, v in enumerate(coeffs):
            residual[k] += mult * v
        nu_rhs += mult * rhs  # inequality rows have rhs 0 except weight_ge

    assert all(r >= 0 for r in residual), f"negative residual in {path}"
    assert nu_rhs < 0
    exp = spec["expected"]
    positive = sum(r > 0 for r in residual)
    assert nu_rhs == exp["nu_rhs"] and positive == exp["positive_residuals"]
    print(f"PASS {path}: {len(columns)} columns, "
          f"{len(spec['certificate'])} multiplier rows, "
          f"{positive} positive residuals, nu.rhs = {nu_rhs}")



def basis(gens):
 p={}
 for x in gens:
  while x:
   hi=x.bit_length()-1
   if hi in p:x^=p[hi]
   else:p[hi]=x;break
 return sorted(p.items(),reverse=True)
def span(gens):
 out=[0]
 for g in gens:out += [x^g for x in out]
 return out
def wt(x,L): return ((x&((1<<L)-1))|(x>>L)).bit_count()
def quotient(L,G):
 P=basis(G); free=[i for i in range(2*L) if i not in dict(P)]
 def syn(x):
  for i,y in P:
   if x>>i&1:x^=y
  return sum(((x>>i)&1)<<j for j,i in enumerate(free))
 assert len(free)==10 and len(P)==len(G)
 assert min(wt(x,L) for x in span(G)[1:])>=5
 steps=[syn(e<<i) for i in range(L) for e in (1,1<<L,(1<<L)|1)]
 assert len(set(steps))==3*L
 # Weight<=2 representatives must all have distinct syndromes.
 dist=bytearray([255])*1024;dist[0]=0
 q=[0]
 for x in q:
  k=dist[x]+1
  for s in steps:
   y=x^s
   if dist[y]==255:dist[y]=k;q.append(y)
 assert len(q)==1024
 return dist


from functools import reduce
from operator import xor

def spans(vectors, target):
    # Vector addition in F_2 is XOR. The 11th bit stores the parity.
    pivots={}
    for u in vectors:
        while u:
            h=u.bit_length()-1
            if h not in pivots:
                pivots[h]=u; break
            u^=pivots[h]
    while target:
        h=target.bit_length()-1
        if h not in pivots: return False
        target^=pivots[h]
    return True

def can_complete(fixed, candidates, m):
    missing=m-len(fixed)
    if len(candidates)<missing: return False
    target=(missing%2)<<10
    for x in fixed: target^=x
    return spans((1024|x for x in candidates),target)

def peel_small(d,m,use_pairs):
    deep=[s for s in range(1024) if d[s]>=4]
    adjacent={x:{y for y in deep if d[x^y]>=3} for x in deep}
    while True:
        changed=False
        for x in list(adjacent):
            if can_complete((x,),adjacent[x],m): continue
            for y in adjacent[x]: adjacent[y].remove(x)
            del adjacent[x];changed=True
        if use_pairs:
            for x in adjacent:
                for y in sorted(adjacent[x]):
                    if y<=x: continue
                    candidates={z for z in adjacent[x]&adjacent[y] if d[x^y^z]>=2}
                    if can_complete((x,y),candidates,m): continue
                    adjacent[x].remove(y);adjacent[y].remove(x);changed=True
        if not changed:return sorted(adjacent),sum(map(len,adjacent.values()))//2


def ids(mask):
    while mask:
        bit=mask&-mask;mask^=bit
        yield bit.bit_length()-1

def peel_octads(d,m,counts):
    rays=[i for i in range(1024) if d[i]>=4]
    n=len(rays);bit={v:1<<i for i,v in enumerate(rays)}
    bits=[1<<i for i in range(n)]
    E=[sum(bit[y] for y in rays if d[x^y]>=3)for x in rays]
    # Given two rays with XOR t, the possible third ray must have d(t+z)>=2.
    near=[i for i in range(1024) if d[i]<2]
    good=[~sum(bit.get(t^h,0)for h in near)for t in range(1024)]
    # (v,1) spans a subspace of 11-bit labels. If only 0 or 1
    # available rays would be omitted, their XOR is known exactly.
    def can(V,r,t):
        n=V.bit_count()
        if n<r:return False
        target=t|((r%2)<<10)
        if n<=r+1:
            missing=t
            for i in ids(V):missing^=rays[i]
            return missing==0 if n==r else bool(V&bit.get(missing,0))
        piv=[0]*11
        for j in ids(V):
            y=rays[j]|1024
            while y:
                h=y.bit_length()-1
                if not piv[h]:
                    piv[h]=y
                    if target.bit_length()-1==h:
                        while target and piv[target.bit_length()-1]:
                            target^=piv[target.bit_length()-1]
                        if not target:return True
                    break
                y^=piv[h]
        return not target
    def pair_lives(i,j):
        x,y=rays[i],rays[j];t=x^y
        V=E[i]&E[j]&good[t]
        while can(V,m-2,t):
            dead=0
            for h in ids(V):
                z=rays[h]
                # For any fourth ray w, every triple must have right depth
                # >=2; for m=8 four rays must not XOR to zero.
                W=V&E[h]&good[x^z]&good[y^z]
                if m==8:W&=~bit.get(t^z,0)
                if not can(W,m-3,t^z):dead|=bits[h]
            if not dead:return True
            V^=dead
        return False
    live=(1<<n)-1
    while live:
        changed=False
        for i in ids(live):
            if not can(E[i],m-1,rays[i]):
                live^=bits[i];changed=True
                for h in ids(E[i]):E[h]^=bits[i]
                E[i]=0
        for i in ids(live):
            for j in ids(E[i] & ~((1<<(i+1))-1)):
                counts['conditional pair visits']+=1
                if not pair_lives(i,j):
                    E[i]^=bits[j];E[j]^=bits[i];changed=True
        if not changed:break
    return [rays[i]for i in ids(live)],{rays[i]:{rays[j] for j in ids(E[i])}for i in ids(live)}

def residual_sets(rays,adj,d,m):
    n=len(rays)
    if not n:return
    # These are the only sizes occurring. For 12 rays, fix 3 omitted
    # rays; the fourth omitted ray is prescribed, not an octad search.
    assert 8<=n<=12
    S=set(rays);total=reduce(xor,rays,0);missing=n-m
    cuts=[()] if missing==0 and total==0 else []
    if missing:
        cuts=(prefix+(last,) for prefix in combinations(rays,missing-1)
            for last in (reduce(xor,prefix,total),) if (not prefix or last>prefix[-1]) and last in S)
    for cut in cuts:
        C=tuple(sorted(S-set(cut)))
        if all(y in adj[x]for x,y in combinations(C,2)) and all(d[x^y^z]>=2 for x,y,z in combinations(C,3)) and all(x^y^z^w for x,y,z,w in combinations(C,4)):
            yield C


def sig(G,L):
 W=span(G);Z=(1<<L)-1
 supports=Counter(((x&Z)|(x>>L)) for x in W)
 f=lambda i:1<<i
 general=tuple(sorted(Counter((k.bit_count(),v) for k,v in supports.items()).items()))
 vs=[tuple(sorted(Counter((k.bit_count(),v) for k,v in supports.items() if k>>i&1).items())) for i in range(L)]
 # two rooted coordinate histograms, no canonical labeling
 es={(i,j):tuple(sorted(Counter((k.bit_count(),v) for k,v in supports.items() if k>>i&k>>j&1).items())) for i,j in combinations(range(L),2)}
 # easy support hypergraph 1-WL
 V=[(v,tuple(sorted((vs[j],es[tuple(sorted((i,j)))]) for j in range(L) if j!=i))) for i,v in enumerate(vs)]
 # weight/signature on subcodes requiring a fixed nonzero letter at one site
 letters=[]
 for i in range(L):
  A=[[0]*(L+1) for _ in range(4)]
  for x in W:
   w=((x&Z)|(x>>L)).bit_count()
   A[((x>>i)&1)+2*((x>>(L+i))&1)][w]+=1
  letters.append((V[i],tuple(sorted(tuple(x) for x in A[1:]))))
 return (general,tuple(sorted(vs)),tuple(sorted(V)),tuple(sorted(letters)))

P=[(0,*p) for p in permutations((1,2,3))]
def more(G,L):
 W=span(G); M=(1<<L)-1; weight={x:((x&M)|(x>>L)).bit_count() for x in W}
 R=[]
 for i,j in combinations(range(L),2):
  c=[[[0]*(L+1) for _ in range(4)] for _ in range(4)]
  for x in W:
   a=(x>>i&1)+2*(x>>(L+i)&1); b=(x>>j&1)+2*(x>>(L+j)&1)
   c[a][b][weight[x]]+=1
  c=[list(map(tuple,r)) for r in c]
  R.append(min(*(tuple(c[a][b] for a in p for b in q) for p in P for q in P),
               *(tuple(c[b][a] for a in p for b in q) for p in P for q in P)))
 return tuple(sorted(R))

FRAME = ((1, 8, 9), (2, 16, 18), (4, 32, 36), (7, 64, 71))
# fifth plane (first two nonzeros), orbit size, extension vertices, edges, triangles
CERT = (
    (1, 120, 16, 0, 0, 0),
    (3, 120, 12, 0, 0, 0),
    (8, 112, 64, 6, 0, 0),
    (10, 112, 192, 36, 0, 0),
    (24, 96, 48, 16, 0, 0),
    (24, 97, 96, 48, 0, 0),
    (24, 104, 96, 36, 0, 0),
    (24, 105, 96, 54, 0, 0),
    (28, 97, 48, 122, 56, 4),
    (28, 104, 192, 122, 56, 4),
)
def require(truth, msg):
    if not truth:
        raise ValueError(msg)

def plane(a,b):
    return tuple(sorted((a,b,a^b)))

def images(vectors):
    out=[0]
    for v in vectors:
        out += [x^v for x in out]
    return out

def span_planes(planes):
    return frozenset(images([x for p in planes for x in p[:2]]))

def fills(V,p):
    # V has at most 6 dimensions. Test span_planes(V,p) = F_2^7 via quotient.
    return ((len(V)==64 and any(x not in V for x in p))
            or (len(V)==32 and all(x not in V for x in p)))

def common_extensions(fixed,candidates):
    triples = {span_planes(s) for s in combinations(fixed,3)}
    return [p for p in candidates if all(fills(V,p) for V in triples)]

def check_length_eight_lemma():
    planes = {plane(a,b) for a in range(1,128) for b in range(1,a)}
    require(len(planes)==2667, "all binary planes")
    good = set(common_extensions(FRAME,planes))
    # Permute the four lines and, independently, change the unmarked basis
    # b_i to b_i+a_i. The relation a_1+a_2+a_3+a_4=0 is preserved.
    perms=[]
    for inds in permutations(range(4)):
        for mask in range(16):
            a=[FRAME[i][0] for i in inds]
            b=[FRAME[i][1]^((mask>>k&1)*a[k]) for k,i in enumerate(inds)]
            perm=images(a[:3]+b)
            require(len(set(perm))==128,"frame action must be invertible")
            perms.append(perm)
    seen=set(); stats=[]
    for a,b,o,v,e,t in CERT:
        p=plane(a,b)
        orbit={plane(h[a],h[b]) for h in perms}
        require(len(orbit)==o and orbit<=good and not seen&orbit, "bad fifth orbit")
        seen.update(orbit)
        fixed=FRAME+(p,)
        vertices=common_extensions(fixed,good-{p})
        # q--r iff any four among fixed + q + r span.
        adj={}
        for q in vertices:
            newly_needed = [span_planes((q,x,y)) for x,y in combinations(fixed,2)]
            adj[q]={r for r in vertices if r!=q and all(fills(U,r) for U in newly_needed)}
        edge=sum(map(len,adj.values()))//2
        require(all(q in adj[r] for q in vertices for r in adj[q]),"edge symmetry")
        triangles=[(q,r,s) for q in vertices for r in adj[q] if q<r
                   for s in (adj[q]&adj[r]) if r<s]
        require((len(vertices),edge,len(triangles))==(v,e,t),"wrong graph totals")
        require(all(len(span_planes(tri))==16 for tri in triangles),
                "triangle not contained in a four-dimensional subspace")
        stats.append((o,v,e,t))
    require(seen==good and len(good)==860,"incomplete fifth-plane cover")
    return stats


PURITY = {'w1_stabilizer': {'name': 'w1_stabilizer',
                   'code': '[[16,5,5]]',
                   'description': 'S contains a weight-1 word (WLOG Z)',
                   'blocks': [{'sites': 1,
                               'generators': ['Z'],
                               'variables': 'coset_patterns',
                               'patterns': [[[1, 1], 1]]}],
                   'suffix_sites': 15,
                   'weight_assumptions': [],
                   'weight_ge_assumptions': [],
                   'expected': {'columns': 16, 'nu_rhs': -11520, 'positive_residuals': 11},
                   'certificate': [{'type': 'unit', 'multiplier': -349440},
                                   {'type': 'total', 'multiplier': 165},
                                   {'type': 'low', 'cell': [0, 4], 'multiplier': 1},
                                   {'type': 'low', 'cell': [1, 1], 'multiplier': 36},
                                   {'type': 'low', 'cell': [1, 2], 'multiplier': 14},
                                   {'type': 'low', 'cell': [1, 3], 'multiplier': 4}]},
 'w2_stabilizer': {'name': 'w2_stabilizer',
                   'code': '[[16,5,5]]',
                   'description': 'S contains a weight-2 word (WLOG ZZ)',
                   'blocks': [{'sites': 2,
                               'generators': ['ZZ'],
                               'variables': 'coset_patterns',
                               'patterns': [[[0, 0, 2], 2], [[0, 2, 0], 1], [[1, 0, 1], 1]]}],
                   'suffix_sites': 14,
                   'weight_assumptions': [],
                   'weight_ge_assumptions': [],
                   'expected': {'columns': 45, 'nu_rhs': -374784, 'positive_residuals': 30},
                   'certificate': [{'type': 'unit', 'multiplier': -3741696},
                                   {'type': 'total', 'multiplier': 1644},
                                   {'type': 'low', 'cell': [0, 1], 'multiplier': 221},
                                   {'type': 'low', 'cell': [0, 2], 'multiplier': 193},
                                   {'type': 'low', 'cell': [0, 3], 'multiplier': 33},
                                   {'type': 'low', 'cell': [0, 4], 'multiplier': 15},
                                   {'type': 'low', 'cell': [1, 0], 'multiplier': -57},
                                   {'type': 'low', 'cell': [1, 1], 'multiplier': 77},
                                   {'type': 'low', 'cell': [1, 2], 'multiplier': 1},
                                   {'type': 'low', 'cell': [1, 3], 'multiplier': 6},
                                   {'type': 'low', 'cell': [2, 0], 'multiplier': -27},
                                   {'type': 'low', 'cell': [2, 1], 'multiplier': 3},
                                   {'type': 'low', 'cell': [2, 2], 'multiplier': 3},
                                   {'type': 'shadow', 'cell': [2, 1], 'multiplier': 24}]},
 'w3_stabilizer': {'name': 'w3_stabilizer',
                   'code': '[[16,5,5]]',
                   'description': 'S contains a weight-3 word (WLOG ZZZ)',
                   'blocks': [{'sites': 3,
                               'generators': ['ZZZ'],
                               'variables': 'coset_patterns',
                               'patterns': [[[0, 0, 1, 1], 12],
                                            [[0, 1, 1, 0], 3],
                                            [[1, 0, 0, 1], 1]]}],
                   'suffix_sites': 13,
                   'weight_assumptions': [],
                   'weight_ge_assumptions': [],
                   'expected': {'columns': 42, 'nu_rhs': -5662720, 'positive_residuals': 28},
                   'certificate': [{'type': 'unit', 'multiplier': -48179200},
                                   {'type': 'total', 'multiplier': 20760},
                                   {'type': 'low', 'cell': [0, 1], 'multiplier': 3894},
                                   {'type': 'low', 'cell': [0, 2], 'multiplier': 2480},
                                   {'type': 'low', 'cell': [0, 3], 'multiplier': 597},
                                   {'type': 'low', 'cell': [0, 4], 'multiplier': 182},
                                   {'type': 'low', 'cell': [1, 0], 'multiplier': 8232},
                                   {'type': 'low', 'cell': [1, 1], 'multiplier': 1918},
                                   {'type': 'low', 'cell': [1, 2], 'multiplier': 365},
                                   {'type': 'low', 'cell': [1, 3], 'multiplier': 209},
                                   {'type': 'low', 'cell': [2, 2], 'multiplier': 137},
                                   {'type': 'low', 'cell': [3, 0], 'multiplier': 290},
                                   {'type': 'low', 'cell': [3, 1], 'multiplier': 352},
                                   {'type': 'shadow', 'cell': [2, 1], 'multiplier': 340},
                                   {'type': 'shadow', 'cell': [3, 0], 'multiplier': 200}]},
 'w4_A4ge2': {'name': 'w4_A4ge2',
              'code': '[[16,5,5]]',
              'description': 'S contains ZZZZ and A4 >= 2',
              'blocks': [{'sites': 4,
                          'generators': ['ZZZZ'],
                          'variables': 'coset_patterns',
                          'patterns': [[[0, 0, 0, 0, 2], 8],
                                       [[0, 0, 0, 2, 0], 24],
                                       [[0, 0, 1, 0, 1], 24],
                                       [[0, 0, 2, 0, 0], 3],
                                       [[0, 1, 0, 1, 0], 4],
                                       [[1, 0, 0, 0, 1], 1]]}],
              'suffix_sites': 12,
              'weight_assumptions': [],
              'weight_ge_assumptions': [[4, 2]],
              'expected': {'columns': 78, 'nu_rhs': -7294976, 'positive_residuals': 48},
              'certificate': [{'type': 'unit', 'multiplier': -185212928},
                              {'type': 'total', 'multiplier': 98136},
                              {'type': 'low', 'cell': [0, 1], 'multiplier': 24073},
                              {'type': 'low', 'cell': [0, 2], 'multiplier': 16539},
                              {'type': 'low', 'cell': [0, 3], 'multiplier': 3587},
                              {'type': 'low', 'cell': [0, 4], 'multiplier': 1493},
                              {'type': 'low', 'cell': [1, 0], 'multiplier': 7063},
                              {'type': 'low', 'cell': [1, 1], 'multiplier': 5669},
                              {'type': 'low', 'cell': [1, 2], 'multiplier': 967},
                              {'type': 'low', 'cell': [1, 3], 'multiplier': 500},
                              {'type': 'low', 'cell': [2, 0], 'multiplier': 1403},
                              {'type': 'low', 'cell': [2, 1], 'multiplier': 353},
                              {'type': 'low', 'cell': [2, 2], 'multiplier': 37},
                              {'type': 'low', 'cell': [3, 0], 'multiplier': 673},
                              {'type': 'low', 'cell': [3, 1], 'multiplier': 158},
                              {'type': 'low', 'cell': [4, 0], 'multiplier': 313},
                              {'type': 'weight_ge', 'w': 4, 'value': 2, 'multiplier': 11532288},
                              {'type': 'shadow', 'cell': [0, 1], 'multiplier': 2216},
                              {'type': 'shadow', 'cell': [1, 0], 'multiplier': 4162},
                              {'type': 'shadow', 'cell': [1, 2], 'multiplier': 208},
                              {'type': 'shadow', 'cell': [1, 3], 'multiplier': 68},
                              {'type': 'shadow', 'cell': [2, 0], 'multiplier': 740},
                              {'type': 'shadow', 'cell': [2, 1], 'multiplier': 1182},
                              {'type': 'shadow', 'cell': [2, 2], 'multiplier': 146},
                              {'type': 'shadow', 'cell': [3, 0], 'multiplier': 1906},
                              {'type': 'shadow', 'cell': [4, 2], 'multiplier': 144}]},
 'w5_pure': {'name': 'w5_pure',
             'code': '[[16,5,5]]',
             'description': 'A1=A2=A3=A4=0 and S contains a weight-5 word (WLOG ZZZZZ)',
             'blocks': [{'sites': 5,
                         'generators': ['ZZZZZ'],
                         'variables': 'coset_patterns',
                         'patterns': [[[0, 0, 0, 0, 1, 1], 80],
                                      [[0, 0, 0, 1, 1, 0], 120],
                                      [[0, 0, 1, 0, 0, 1], 40],
                                      [[0, 0, 1, 1, 0, 0], 10],
                                      [[0, 1, 0, 0, 1, 0], 5],
                                      [[1, 0, 0, 0, 0, 1], 1]]}],
             'suffix_sites': 11,
             'weight_assumptions': [[1, 0], [2, 0], [3, 0], [4, 0]],
             'weight_ge_assumptions': [],
             'expected': {'columns': 72, 'nu_rhs': -8192, 'positive_residuals': 32},
             'certificate': [{'type': 'unit', 'multiplier': -163840},
                             {'type': 'total', 'multiplier': 76},
                             {'type': 'low', 'cell': [0, 1], 'multiplier': 3},
                             {'type': 'low', 'cell': [0, 2], 'multiplier': 11},
                             {'type': 'low', 'cell': [0, 3], 'multiplier': 1},
                             {'type': 'low', 'cell': [0, 4], 'multiplier': 1},
                             {'type': 'low', 'cell': [1, 0], 'multiplier': 3},
                             {'type': 'low', 'cell': [1, 1], 'multiplier': 11},
                             {'type': 'low', 'cell': [1, 2], 'multiplier': 1},
                             {'type': 'low', 'cell': [1, 3], 'multiplier': 1},
                             {'type': 'low', 'cell': [2, 0], 'multiplier': 11},
                             {'type': 'low', 'cell': [2, 1], 'multiplier': 1},
                             {'type': 'low', 'cell': [2, 2], 'multiplier': 1},
                             {'type': 'low', 'cell': [3, 0], 'multiplier': 1},
                             {'type': 'low', 'cell': [3, 1], 'multiplier': 1},
                             {'type': 'low', 'cell': [4, 0], 'multiplier': 1},
                             {'type': 'weight', 'w': 1, 'value': 0, 'multiplier': -137216},
                             {'type': 'weight', 'w': 2, 'value': 0, 'multiplier': -38912},
                             {'type': 'weight', 'w': 3, 'value': 0, 'multiplier': -59392},
                             {'type': 'weight', 'w': 4, 'value': 0, 'multiplier': -18432},
                             {'type': 'shadow', 'cell': [1, 0], 'multiplier': 22},
                             {'type': 'shadow', 'cell': [1, 2], 'multiplier': 2},
                             {'type': 'shadow', 'cell': [2, 1], 'multiplier': 2},
                             {'type': 'shadow', 'cell': [3, 0], 'multiplier': 2}]}}
EIGHT = (
'c-n=XUAk<Y4uw0kFAx#h@;#^j-8cxdX00-Yb^FF&L`0~${`*hjzgQ*xi&<O#C#A?gX%_!!h}Qo15A&RAxbVz)k#ymbc>TP8y?ng1'
'Zx=3<Yb~^YD&fNOg;&mVy7aGIxH8`V>{32n`Y)U(+P{>!ep7B#zaew|b`JDgLJG|OoyQb}@syB#Imh<DIkJD}-Tw7bKW!h|*D4R^'
'cXPYcpQ!%&{H6;pbbjFcPM%wie13B-m-cV{*9(uA_CfjFT4DC(9NU-k?ta3BSH>l2WE}fn=h*&MdFa1Z|DgYQIMt76ytFS|ztBFN'
'WBZ$&*x%+U^7@f|)L@1AC+FBcoa6ob;hAx~zi!Uk$NTGQANr?N9`0WckC*ys|M2`jyf7YfDZG4R`X~0Y<{$d6r+<1Wf8#)Z7Bn&c'
'<Xln-jAQ$A-u;s?j_qre*FyV`<D*?(Y5my0Je=wW+t<=Bw4YtRG5rzydD?FmuDpKazcd74_Te1+C+FCHoMZb~T#^1(`%wR@|CyJM'
'*;xOG{=Gb2zt$~}uCK|l{+yHbw>aA0os;!9IriVqL(7$puayh8M91Hn(*B1`$6o^4KRcI;{)NR)&T;(ioa$fL{<=Atf4S&irhW_O'
'<yJmj+GqXiK@RUfoj>Q9aSN?nIPHJ84`5%~Jv;SplVkgEj?ZsTd1D;U|HEnj@cd3r=Euup{VpES`J-5)`g4x$ca?|z-yGTJQ@;^T'
'#_#2^|8YJJ2#n_t8!wOigY&L`+I|TI&7YM>_ut8Jd^Y*ePiEy~qve_XEso~zY2P>(rQ-{{|6PCeQeGIx^C!8`{n<J8AI?dBbk)z>'
'C;8LezVY_cjSFob=SMfE<Hzy+Y9Hr6S9!Gyr~SwA|I`1=_!H|Ni66Z@jvsgV1mlNUKH~VNT;k7ii9eV91jcdx^C@2$$NT3~KkYxZ'
'uhl+2|0%Z*=j8mSeEyeyVSZuqVINd~IKRDlE|>P(r98H;e6g?0&nJVE{J`S8es+EtoW;+xe;RrF(0{G=nf+v%KiKtCPVxhb8|@#-'
'ANc&i{N}?e;Vl2K+ONvXCvIObf7Rp9a*5Are$+YkUk|U0<Nen;wqNHozAwx^S9zEpUE|03kIf6!FV2sw@{RS6_^*f8OaI{gOEi9e'
'7mfLshiAsw{amE+)h>_k=OW#|oa6KR=J0&9%d`Ho^Uva<7apm8Ldu+9%X9q&ix-aX->CgKr}uMqxu2u)zjJzjXP5gsYM;A(a=&Nn'
'{I<r|(D{FtH`+cve{ZgOX<skx)A8Z_&(d$uTY1W{eObtj-=7Rl;_Jz=e{xRZ@69XYB!B7sgY&<}hx3Pnv;5!UqL=n5@BV>~59eo|'
'@|5HJ%fsRQQ&t)uPfqPaFZQAQ{%vq-KT6MMtA35Vem*{Szc=-R^Vfru{L|83tKm}rrF~W2zT7y~54B%q{%h$E=f5Y%`PZjBwJ*HC'
'rl$1$lXGl;&ar=bcx4>>r`<lX&t0C65634Dr~SkC7rT5cjN|<J;*skQ?{824<TAbs7p`A?zm^)mA51*Hn4Ik&iN_C5{gmVRcTVo7'
'c6rLl{gm_L{I+2KB;)tDAFlPZem=a^)B1VWf11B{`IG<rs-KrXzMp-yf6TAE#uswBl&`$J^7@bYo3H*y#{2xrrG2^dAMmw5S)e?b'
'M#_^=-u+`>ybr%Ho~<=rKGFVT`&s?ZwGuw^2g=IFY;^p6en9yW(uhwBDnEIT@2W74_3s?7Z|8V@JIC|4>qqN*achycANA5cSU>Ch'
'W~cb&!?Atu^LgdGG-X_@RK~IX7l-;;=RfEl*ZEQltsmRpI)6r_pOqhj`gM-=yYqX<zE^&+E12=_pAY@do!3y{`R2pV=bH~d$A53m'
'%YXKFYf}D|6#k{|(z;}9@n4R%t3Tpo<x;v4oMp$3M=Ve1i%PS$({r#pSDqT{T1?t#X`@}MnQ2Yx&RPG#eMCZ(>bR>#jyScNduiPc'
'72wQDi|*z2gROged0uNA@o7q|XeQS3!l(Iumrhj(?zUEW<>`o1ijB1WU?I3$OD4FhB_45CSNCIL)(GwqjIz?G=MN4HAC|$pZKU(v'
'wSD=4aN^^xv~A0LU~odmd|MTUky;$5XV*L8_#Em1#^w;oz#Kzs@fF(bTnO&gVytvO5VF$GZR;<VQ93HYco9tuy~C;;Ds^ILOuKSH'
'l@HI<dmafUT^ktM`NCLhM!myooAw;qc@uA1F@;v{We+>#SIx%Cg0;KbMSWJ<D?Rs0OO(ge{#wZw{&kjbY`+`x3-_Ki-gYFo_xxPB'
'JFHW*^NlmXC#Ajc$zi=PR10?V@2=IrN_UTBta1Zdd$u=TS}U*oqVvYb9XW=T3)i_2OWmcd@yd<hzIQUrW^DRW&8+8Wl{^7x<KvDL'
'g9&|hKZc>spPg4(<wz~7a>MI85=&ien`B=4GVaF5jiy8zwYBBxg<xV#voy9Ap-$673e@&GaD<o%&LJ08IqKSum5{q%r3=HNg|(g4'
'Dj#>@_}q4ET1MqSYmR%@jN!v^<y|>a>M9))>zY^#wC6xAt8^beQj5&43By`hX&fAQ2#I{^3SZH<p8yni2M+?FXIdd7avmNdBIglX'
'5o!)a=zJHU^Ih1uJ(g2#m_m2GsgatIA$eH^>!(qt)2&ST@=?A%M(H4xl}0Yhqgw@A(4s{MMUFTInMZ{xl=qN=a;&vgKiY&Ahg<t@'
'ANjl(^Y}5S)M$+3{yUFmnbr@-x9Ugn-iH^?k#Fnc_r#ts-scaLkJ6OtXY<T>*B|G2{EMUUrD$m^3=514bTrPR70UbCLHdnxZd|Cm'
'^R6G@jY3Q3wCoGR{eEMml}mzSE7NvMV?4oab#WLlgqVcu#yMI$&WY`AUMWXwud8Qfj#UU|Q`5Na8`FKa3*}>vblp8%E*!1vJomB$'
'{j&SDgd(n9e)x@4k?o|AY58a~TogEdkJ&UZ-nVhEQ^!<?`a?pdJKPHG-rN*Zgv~2$e(ai1yB$X|c*n5weQd^5A6q}piYPFxTDoOO'
'k5?nbCcJcExFn_cWYwX4ZY3(gr)2I6pVM@o%8w`QPiZR*pK{#aJ#V~g%5gbje4p~daNN(Og))rB{bbUFmevbqU4vSC5>A=m^U><T'
'VkbNQRDMi;_>@FadZ%q-AQ;X!%Z)r3cI`=>q;uOVeUTVW$AITkS}8tV9Bd5kiQgERB0KF)Y%pc?U}&l9#EE>%I&mIu9p9xxP7EuU'
'5<fQv$(TY*+h<+W?YR%3!u0s`;n4Fu+|FGe$B*HfYKn}XL(DH;7{~qZ$Ad=OUp#>F?D+8ExPSY2fOro<Gpm2|Yx&B!AV2g8@z3?Q'
'7z9PB1BZFIJ06~9X&huZHiBb6oxnI{6fZfWNMmBrJ4TU44@BCGa!yx?!)}`IdP;ELkPE{2VMqJC5{d+$GQ=+oE`I0EGbdaCZdT9s'
'`obr7@W$uYGEe0aBEY_P6fo|l!;~ckg2B6w;U*P0nr~bvwhVM0We&Wd36Hr<4(z3$#^y3j=dty5Hi`!cuzC;|JMXJp=f!x1<^3Qp'
'jCZS0#=#SfPyL68<l&L4Cn;CY7+y$9@X1T9xvgcM#n9k#8p==E81F6;4t|_u6H$)M*dQ0iVf%iR>?ct$_|h%&cw94S&pR(YJgE5K'
'<9myRBY4X3!lx%m1ACl$x_0r>`|9J|_I?Qx098_UXAe?4Yh@gfD{%jtgRSY!PrJ((KWt8&*M06ego_ie=QoF7b7BuRkI$_ftAa;M'
'6NiRQ@TK;J<a^ucR%qh2=hyK5al!goQLOc!b?-knePLXlfbz_Xe0^NwhpT)&Za<XI%F8F(zf!f)^7ZS-D=)4g%zSec#`{^IF>WzX'
'-ra%G`c*UIwIKbh_Dd4Zqw)SpzVxqL^cT7QGALg{tnafH;L6L_qO^RUA7vc(fAf^iyawx$LJ75AxH8`7*BDQ^HO9Ms(E1DAb7l>t'
'Fpm4@{Ii{%dEZSV<Jf*z`y~`!9?h@w`2BH}L;t=$?s6Jm<oap6{njet8YYj7WB;<aX3DXDS?y=L)Q|N$IGex0vH#gT+NJ$+89yzL'
'*YBf$xIRmn+!)99>73eEVE)ZHZr?dwzu~fer+tWUp4z2<75T^1xc^?fF^>J8b3DIY|FnMR%s-dL{L88z+NX2opS^wJKa~52tlU2g'
'PVGb4_*ebJzs&v-|Ka78jt|EdPkGvZtly{q#>d~_{F?Fgzc}_U%Gb9lU*G-`DAD@a`c>uo^Wc4brAzs8=|A4zgxlBPJ^m_;<M_@w'
'?Y~_5FWmmTeJy-^jh4s$X=Jp=?>J+<30PnP<MYOe3iLA+7ceQA3gA=LuA%Z#jB^&R0Uy+sKy3l&VdngZB0VP<QZUM)8l7V$bslGV'
'BYezby_Bc*_x20pwbJ&-6oK+FNR4!gT!2hbkdgW#hUNk)$eS$zJcupOP(1Yr1hQNjn<p0-FW?HTfppRZa8e<rm4h@ckSj{N>>8}0'
'VM-nc4>C*_AbnT@X1oTRJBm5a;5nhg@e&ZLMg{Io81mnvlREX#xB&DEE<hIUr-ncUJ~wATpwC6Q2o&Cj&m$rz(CpR+<pR_mlp5`>'
'q3WduxLfWTpxJkOm{%)!`H!m|sX0;sx?4_xD(zAOj0v^?+3UvrRPQ9pO05elVziGypaM8Cy997%_7T8A!4&9T5Y#YltH;6;!pYgo'
'IoT1tJoeLm&xQ~0OMnDMkHEEt#sy#kay&_xqqIZ?=sfVq<Rg%&08x|+;Hma2&&#rF)K5PGi3(7Q9s;D3ImJM?#4S)R0x%sMC63!m'
'wjH?u*-Ul~ya{~dSpxV>ylWua(GtMhkvBoMquqq^8sNpi7QnlWrjeTJ=X)x^yzHtWaRC-8dJQB3a)G`r=bM000b+8i5AcXS1QOj$'
'TmUE0mjFH`KLVLIky5_YKoymys_j+-7a(W#RYSORlBl{QrPmEhfGoX70MDi*>g}fhH`-AH>Esefmm0|OUjhN1HGA!m<z==2^VLg0'
'xd1+VNW7dBrvOXMcn!qlN-FVU4~36n3E<`51=_`;mO!Nfd}Z0q%NbiZR-@2Y0F&dWUX6!g&Tr+hmV5h^<t?0J4XIgRF`RQ8ne6f?'
'igeD#XMx$k!z<_I!jb-pim>?6InLrcC$BtI8+|1*Ihnu7v3}>juw+@{$w`)Ya&k*CIX-i)_KALT<ocZt_K1Ene}yyu1roW1*TQcJ'
'Cdc*n`K8;UbG*KK{eiv$n4G)<n4H|wPLBPHb8KI||KT#eaIufX^{<Kde{j6MJI`D{^DQsF1)iMQ&n%DqkA^~DAx)0$YjgNY$?M1d'
'cXDzv47FV{+f#rfg`OIC6XY200zDk5OrQsL@W2yWXf&M>YPHKKs?jsH3$P4-t$M3LFNzuhbh4`FV+#{tigJM#(XDo?B{F-Oe3WN='
'OeK2tRfX<HV<rpF`D}qm1!xnIuIX4pFq+j~0{9fr1!!0nv;TsO+)=c0$!ZS)GLxeZ{4C=FB)EM943DDFCR~7o=u=?aZ3Zg9EV_uz'
'{99rIBU_TW0JPZ{=Rf0NCN~906H{O$WJnE>=cJbaUKeGq%q)Ql^ge(Zs@BG)qK%(KlXW%u=s@KhJ=kdDch_XAoP5+zEFs@4!3D4-'
'B>Lvf1&9t~wnSg;xB%<J7Qop*8yRVqvzh`d%P|C4AGQEA*Cl{gWw#T#HDNTD>jFfRPYqmvo$iMKGng%aFRM%CeqJm_YP3^eI3HqB'
'^qry$u!Zk6kf@;x@U++z;P#L+&yx%RZV#gd;zD-~un&DM67w%zV7?f~lQjkCWR-TgfY<_!3y^((2(a1o8cwr0-qMBfZWO$Wese1+'
'a~|zdzcPNxh&k^I+V5y8=NcHt?Js^v8#=GSzvqJV<NWmQ^UYODyVMW*=kMlE7Y1*Ba_?_`dbj`Pr#t$u`VX1>%{B4<X=3)_{NzlY'
'_T7Gj@jiaaul2+E-|x~h)^EP_5BzTB&1wH;M#Av=GG;#-g0S^dLosgOgERXceEe6KOa0isLB{aSyZ$2M%)T<nSblLf|HAyAb38xJ'
'@%a1tS607sT)*=gGwi?WWqr<f&q~WP|FYgiH`@N;g6rXazm*ur{?j@3|BDAP+CH5BCfUx<5Z>Hs1?AV5MyenMJ_0RJfqociR6r{l'
'<L9Yop#oZwm9Ebf@*4D<82l1Aor=E%`hk%P^iDP^P+LHK(A?5F39<xI9={vMv%LgPd6q8$vD$6|dJ{mZmhAsX#3~msXi;4cN^9r>'
';MdH51uivUJ-EQ<*WN!13qERl^FG-?kN%-Tym2g!*QI}ACZr(9+@kP>o1)EQZ#E`CoZAw>-hJ0_cwzl?QX^k>{-o`YX8sZ&eTaR4'
'^9)j`KtKLdfuTt>ikxDi>(T|XgvbS895<d(<?{>ck3gk;Z~@YX($Ac1FIobpN8EeS%y(A(&}vXX=y7Pj#GnF7hpFT97i_v+;FKr%'
'j6%){^A*!tHMaDfWAB7-Ip16*R?gv>$?H!jW|;qoj>UXc!28R+9$Kh$GYz$7HiB_!;cv5%CFNG>7)Evj-6+(NI>Cv9KRk2(8~D9>'
'4~%d1moxW+wH1ksAAgYe&4uw}UUl;IgZfiK^2JpxGTt3lyp+#~YhvTW2k)nT^n>yjFC_@$ef|=!Uvc}H_3t_O+J$GvY5(jpetUnp'
'9+fBKlZ$-_c+d9YbbjMGG4kek{o#Yrn=}2PgPHT^XM7QHbg**1PCdsL<ZprFug~5BeKW}y0kp=SCKB(%@s{5O{5$ujv)iWz5JbKO'
'#wgG*=dp;@u+DBZH!47e`JDcg3Yb7u=e$B6V6OeVP(f_81vCU+!xT7vqUkMgyq|V~ey|eon*_I6Ka)f_ne$9>jD)wI;{0)JPR0br'
'@5mb!IK|SBzzVjZ8WKvGehJ{vU<BKIY3B7==@7X<YG^W791Gp=7C8N4(gjM=`6V`m_L4-wecu#N8{bI9?xX1V-1+g72JRvKu_l~K'
'=fneh`C1ZeztJ5+=l9k~|4Lx(_xfpsvBF?j-Z?HmqTI1siW(K@F&+`fOhqohYUum(aKFU@6c~q*U~sjFe}UQHiVa1^9bSWOr^k54'
'6ge)Q3uvOnHewwCmnfUhSUX0_!L!1LgJ<n6t&eYki_nK3SHk86emv{pMVnlBW*mGR<jr~ep(e(`$4?#(el9b4DNO&H<Ng)@xLCVz'
'+<$Zyd-2$+LHn?2Uz9WZ7(cwwP!i+Ev&f4dW7QW2Z)6^RjFrE5YK((l`Fz@k`rDUqxPR;8JJ5bixPDA7_A9J^`->Rox2i5Mf4p0b'
'3-k~Z3}FR`$B^MIaE$-n0^m3EE@1PWW@{ILN(B6yx2O;6N6c^~t%PnDfK8<F`X*$JRN#2<eG7d4@!vrpCbk?&wsi@VR0@23^9Zme'
'9s!{O;4$e(0B=g3ZAHIYdj!a~&;=}9Iyrx&2p#u|bEzKIqchM+|HW31<_qMJ*|gOZs2XDn2H);=0e`}cJFt0G*gy>6OtdQS--I>F'
'Pgj$xfqwM#QyZED`t<orK$rkg(unaCz7=zURL)uTZ7C*+?E&M}U8Vxvnn@Iv$x|oi_$kuE@sD>N-lKrPc;AHz<QZf{UmWd%`FV<R'
'-o^9tROGyxGt20`IEqs8&e)xQ9QSZM{^zMkV4U^OGjh379t7}}krM;;e=>3j3q<%$hmXK96XgQy9m4r1`X7OQ;)_(^^wi-?ptewu'
'fPW<<1%U!XQKS!RV@ZZavA?H)Ooe~Tzy;=y+s}`cUjnQN!C&b32*i{w0<e>QkJr~Dn2Nr4;qTf^J`*s|Ae~F%<-zOPH%AUn3;s2%'
'bGeicto_b2{E67)n((o2^JCK0$G7h(3*+FMlMg2jVa5*Qni344Rq}J=Rl&RnRp>D4_*bArK-NFOE^sxMf`2SH`slx7Dac5jqqDU)'
'5SS8T*PqcYZUN{n=FWb61wJlw>pI`7o*xm`&m&Da^L0yc^6Xy%r_T{?0b$Py>dvj72Dt>V!*T)l7U=m!U90)@;grRfwJYl3N=HV8'
'J+yOx5J#TQ>gP&U5YNYB{;Ry6o(paM*<TYC`2DoyBk=5wpbPs`A3r~v_!fBmlaHT4Xi29JaewpQO=I&~$9L;m`8$n2JP<zqaoKPC'
'uMgGd=O5FZ`R`Bc|Caw7CI8_k{p=6r9{<tAH~)>Y|CUe2c#pzC{o9CszV;GdU-i_}Z;<{9{QTx5em>fHeghf*eoyMKlHT8P!dlpm'
'kbc~He17R3g{f(*_L<W9n`ikW@cR?XDbT|D3HaF(Ujm1$*(1=8mB)*=E#M#RKUYxNYdMP{fw-PG7a*`M;`CPy-RXt-MFUyp{=feN'
'ow@%<'
)
def pairing(v,w,L):
    return (((v & (w >> L)) ^ (w & (v >> L))) & ((1 << L)-1)).bit_count() & 1

def residual_pair(G,L,circuit,pair):
    pivots=dict(basis(G))
    free=[i for i in range(2*L) if i not in pivots]
    def word(s):
        return sum(((s>>i)&1)<<j for i,j in enumerate(free))
    t,u=pair
    assert 0<=t<1<<(2*L) and 0<=u<1<<(2*L)
    assert all(not pairing(a,b,L) for a in pair for b in G)
    assert all(not pairing(a,word(s),L) for a in pair for s in circuit)
    assert pairing(t,u,L)==1

def mod_parity():
    for w in range(17):
        c=-740+sum(v*(kraw(16,j,w)-2048*(w==j))
                    for j,v in enumerate((0,-265,-81,-19,-3)) if j)
        c+=(-1)**w*(80+10*kraw(16,1,w)-2*kraw(16,3,w))
        assert c%4096==(2048 if 1<=w<=4 else 0)
    assert (-740*2048)%4096==0
    assert all((2048*x)%4096==0 for x in (80,10,-2))


import math
SEVEN = [[62, 7936, 333, 8850], [62, 7936, 333, 8854], [62, 7936, 333, 9862], [62, 7936, 333, 9870], [62, 7936, 333, 9876], [62, 7936, 333, 10882], [62, 7936, 333, 10886], [62, 7936, 333, 10908], [62, 7936, 843, 9612], [62, 7936, 843, 9618], [63, 8064, 460, 8850], [63, 8064, 460, 8854], [63, 8064, 460, 9749], [63, 8064, 460, 10781], [63, 8064, 461, 9876], [63, 8064, 461, 9877], [63, 8064, 461, 10886], [63, 7936, 460, 8850], [63, 7936, 460, 8854], [63, 7936, 460, 9749], [63, 7936, 460, 9877], [63, 7936, 460, 10755], [63, 7936, 460, 10759], [63, 7936, 460, 10761], [63, 7936, 460, 10777], [63, 7936, 460, 10782], [63, 7936, 841, 9491], [63, 7936, 841, 9616], [63, 7936, 841, 9618], [63, 7936, 841, 10503], [63, 7936, 841, 10630], [63, 7936, 843, 9618], [63, 7936, 843, 10632], [61, 7682, 460, 8723], [61, 7682, 460, 8850], [61, 7682, 460, 8854], [61, 7682, 460, 10887], [61, 7682, 587, 9362], [61, 7682, 587, 9366], [61, 7682, 714, 9492], [61, 7682, 714, 10521], [61, 7682, 718, 10629], [61, 7682, 845, 10634]]
RESIDUAL = [(8, 23, (278, 466, 632, 707, 777, 839, 925, 940), (20941, 65040)), (8, 46, (103, 213, 539, 593, 653, 761, 809, 933), (45716, 64832)), (8, 78, (250, 357, 539, 600, 639, 823, 835, 983), (40601, 51860)), (8, 219, (103, 221, 540, 601, 715, 734, 888, 914), (46089, 1478)), (8, 1093, (106, 249, 380, 465, 562, 678, 879, 965), (64317, 17326)), (8, 1363, (116, 170, 331, 466, 540, 550, 821, 840), (45689, 51474)), (8, 1363, (170, 381, 540, 550, 597, 821, 874, 999), (60037, 55056)), (8, 1374, (102, 375, 461, 496, 599, 621, 709, 979), (24010, 41804)), (8, 1380, (85, 105, 199, 425, 674, 732, 751, 963), (50837, 17752))]

def deep_planes(d):
    H=[k for k,n in enumerate(d) if n>=4]
    return H,[(x,y,x^y) for i,x in enumerate(H) for y in H[i+1:] if x^y>y and d[x^y]>=4]

def seeds():
    for s in (-1,0,1,2,3):
        if s==-1:
            cols=[(0,0)]+[(1,2)]*5
            label_count=6*6**5//6
        else:
            cols=[(v,0) for v in (1,2,3)[:s]]+[(1,2)]*(6-s)
            label_count=math.comb(6,s)*math.perm(3,s)*3**s*6**(6-s)//6
        G=uncols(cols,2)
        yield G,label_count

def uncols(cols,k):
    n=len(cols)
    return [sum((a>>i&1)<<j | (c>>i&1)<<(j+n) for j,(a,c) in enumerate(cols)) for i in range(k)]

def trans(G,n):
    return [(sum(((g>>i)&1)<<j for j,g in enumerate(G)),sum(((g>>(n+i))&1)<<j for j,g in enumerate(G))) for i in range(n)]

def colsets(G,n):
    return [tuple(sorted(set((0,a,b,a^b))-{0})) for a,b in trans(G,n)]

def autom(G,n):
    """Compute the order of the physical stabilizer from column subspaces."""
    k=len(G); m=1<<k
    sub=colsets(G,n)
    multi=Counter(sub)
    local=math.prod(math.factorial(q) for q in multi.values())*math.prod({0:6,1:2,3:1}[len(S)] for S in sub)
    ws=[wt(c,n) for c in span(G)]
    # Fourier weight histogram of all binary functionals; invariant under a message coordinate change.
    # Fast Hadamard of weight shells, packed in noninterfering digit positions.
    X=[1<<(w*(k+2)) for w in ws]
    step=1
    while step<m:
        for j in range(0,m,step*2):
            for i in range(j,j+step):
                a,b0=X[i],X[i+step]; X[i]=a+b0; X[i+step]=a-b0
        step*=2
    hist=Counter(X);cand={v:[x for x in range(1,m) if X[x]==v] for v in hist}
    order=sorted(range(1,m),key=lambda v:(hist[X[v]],v))
    us=[0]; blocks=[]
    for v in order:
        if v not in us:
            blocks.append((v,tuple(us)));us += [u^v for u in us]
    def rec(i,img):
        if i==len(blocks):
            T=dict(zip(us,img))
            return int(Counter(tuple(sorted(T[x] for x in S)) for S in sub)==multi)
        x,dom=blocks[i]
        z=0
        for y in cand[X[x]]:
            if y in img:continue
            ext=tuple(t^y for t in img)
            if all(X[t^x]==X[w] for t,w in zip(dom,ext)):
                z+=rec(i+1,img+ext)
        return z
    return local*rec(0,(0,))

def rsites(G,n):return sum(len(S)==3 for S in colsets(G,n))

def prove_distinct(table,n):
    clusters=defaultdict(list)
    for G in table:clusters[sig(G,n)].append(G)
    for rows in clusters.values():
        if len(rows)>1:assert len({more(G,n) for G in rows})==len(rows)

def labelled(G,n):
    group=math.factorial(n)*6**n;a=autom(G,n)
    assert (group % a)==0
    return group//a

def verify():
    B7=SEVEN
    B8=json.loads(decompress(b85decode(EIGHT)))
    B6=list(seeds())
    for n,reps,seeds0 in [(7,B7,B6),(8,B8,[(G,labelled(G,7)) for G in B7])]:
        prove_distinct(reps,n)
        marked=0
        for G in reps:
            assert len(G)==2*n-10 and all(0<g<1<<(2*n) for g in G)
            assert len(basis(G))==len(G)
            assert min(wt(w,n) for w in span(G)[1:])>=5
            assert rsites(G,n)>0
            marked+=rsites(G,n)*labelled(G,n)
        generated=n*6*sum(cnt*len(deep_planes(quotient(n-1,G))[1]) for G,cnt in seeds0)
        print(n,'representatives',len(reps),'labelled full-site-marked mass',marked,'by shortening',generated,flush=True)
        assert marked==generated
    return B7,B8

def rays(d,H,planes):
    sums=[(x,1) for p in planes for x in p]
    if len(planes)==2:
        sums.extend((x^y,2) for x in planes[0] for y in planes[1])
    def at_least(x,n):
        return d[x]>=n and all(d[x^s]>=n-c for s,c in sums if c<n)
    R=[v for v in H if at_least(v,4)]
    return R,at_least

def carrier(G,planes,rays):
    L=8+len(planes)
    def widen(x):
        return (x&255)|((x>>8)<<L)
    taken=dict(basis(G)); free=[i for i in range(16) if i not in taken]
    def lift(t):
        return widen(sum((1<<pos) for j,pos in enumerate(free) if t>>j&1))
    # Embed the shortened rows, then append two rows per marked suffix site.
    B=[widen(g) for g in G]
    for j,p in enumerate(planes,8):
        B.extend((lift(p[0])^(1<<j),lift(p[1])^(1<<(L+j))))
    B.extend(lift(r) for r in rays)
    # Compute a basis of all right halves orthogonal to B. Pairing = dot after X/Z swap.
    mask=(1<<L)-1
    dualrows=[((x&mask)<<L) | (x>>L) for x in B]
    piv=basis(dualrows); cols=dict(piv)
    K=[]
    for j in range(2*L):
        if j not in cols:
            x=1<<j
            for i,y in reversed(piv):
                if (x&y).bit_count()%2: x^=1<<i
            assert all(not ((x&y).bit_count()%2) for y in dualrows)
            K.append(x)
    assert len(K)==2*L-len(piv)
    for x,y in combinations(K,2):
        if pairing(x,y,L):return x,y
    return None

def peel(R,D,m):
    ad={x:{y for y in R if D(x^y,3)} for x in R}
    while True:
        before=sum(map(len,ad.values())),len(ad)
        for x in list(ad):
            if can_complete((x,),ad[x],m):continue
            for y in ad[x]:ad[y].remove(x)
            del ad[x]
        if not ad:break
        for x in ad:
            for y in tuple(ad[x]):
                if x>=y:continue
                V=[z for z in ad[x]&ad[y] if D(x^y^z,2)]
                if can_complete((x,y),V,m):continue
                ad[x].remove(y);ad[y].remove(x)
        if before==(sum(map(len,ad.values())),len(ad)):break
    return ad

def verify_smaller_cuts(table):
    stats=Counter();terminal=[]
    for i,G in enumerate(table):
        d=quotient(8,G)
        H,P=deep_planes(d)
        marked=[(p,) for p in P]
        marked.extend((p,q) for p,q in combinations(P,2) if all(d[x^y]>=3 for x in p for y in q))
        for planes in marked:
            m=8-len(planes)
            stats[m,'marked']+=1
            R,D=rays(d,H,planes)
            if len(R)<m:continue
            stats[m,'size']+=1
            ad=peel(R,D,m)
            if not ad:continue
            assert len(ad)==m and all(len(v)==m-1 for v in ad.values())
            r=tuple(sorted(ad)); assert reduce(xor,r)==0
            pair=carrier(G,planes,r)
            assert pair is not None,(i,planes,r)
            terminal.append((i,planes,r,pair));stats[m,'terminal']+=1
    print(sorted(stats.items()));print('terminal length8 bases',Counter(t[0] for t in terminal))
    return stats,terminal

def pauli(v,L):
    return "".join("IXZY"[(v>>i&1)|2*(v>>(L+i)&1)] for i in range(L))

def run():
    for cert in PURITY.values(): check_farkas(cert)
    mod_parity()
    assert len(check_length_eight_lemma())==10
    print("PASS: purity, parity and common local-rank lemma.",flush=True)
    _,B8=verify()
    stats,terminal=verify_smaller_cuts(B8)
    assert (stats[6,'marked'],stats[7,'marked'],len(terminal))==(883,21759,5)
    for i,planes,r,(a,b) in terminal:
        L=8+len(planes)
        print(f"  m={8-len(planes)} class {i}: r = {pauli(a,L)}, r' = {pauli(b,L)}")
    obs=Counter()
    buckets=Counter()
    annotated={(i,c):p for m,i,c,p in RESIDUAL}
    seen=set()
    for i,G in enumerate(B8):
        d=quotient(8,G);R,adj=peel_octads(d,8,obs);buckets[len(R)]+=1
        for c in residual_sets(R,adj,d,8):
            key=i,c;assert key not in seen and key in annotated
            residual_pair(G,8,c,annotated[key]);seen.add(key)
    assert seen==set(annotated)
    print("m=8: core sizes",dict(buckets),"terminal witnesses",len(seen),"visits",dict(obs))
    for m,i,c,(a,b) in RESIDUAL:
        print(f"  m=8 class {i}: r = {pauli(a,8)}, r' = {pauli(b,8)}")
    print("PASS: every label set is ruled out; no [[16,5,5]] code exists "
          "(with the [15,5,9] theorem of Bierbrauer et al. for m >= 9)")
if __name__=='__main__':run()
