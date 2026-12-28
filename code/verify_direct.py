#!/usr/bin/env python3
"""Independent verification, no model files used.

Enumerates every 7-vertex pattern up to swapping colours 2 and 3
(every colour composition (a,b,c,d) with c>=d, colours sorted, and
every one of the 2^21 pair-bit graphs) and applies Seijo's rule
directly to each of the seven 6-subsets, with class A = colour 0 and
class B = colours 1,2,3 merged.  Asserts every pattern has a selected
6-subset.  Also recomputes the density exactly with fractions:
a = #(colour 0) ~ Bin(6, 1/2), selected fractions by a are
[1, 0, 5/16, 3/16, 5/16, 0, 1], giving 121/512.  The fractions
themselves are re-derived by enumerating all 2^15 pair-bit graphs
for a = 2, 3, 4.
"""
from fractions import Fraction
from math import comb
import itertools
import numpy as np

pairs6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
p6 = {p: k for k, p in enumerate(pairs6)}
pairs7 = [(i, j) for i in range(7) for j in range(i + 1, 7)]
p7 = {p: k for k, p in enumerate(pairs7)}

def bit(e, i, j):
    if i > j:
        i, j = j, i
    return (e >> p6[(i, j)]) & 1

def rule_vec(edel, A):
    """edel: array of 15-bit graphs on vertices 0..5; A: list of A-positions."""
    a = len(A); B = [i for i in range(6) if i not in A]
    if a in (0, 6):
        return np.ones(len(edel), dtype=np.int32)
    if a in (1, 5):
        return np.zeros(len(edel), dtype=np.int32)
    if a == 2:
        A, B = B, A; a = 4
    if a == 4:
        c = [bit(edel, i, B[0]) ^ bit(edel, i, B[1]) for i in A]
        w = c[0] + c[1] + c[2] + c[3]
        cross = np.zeros(len(edel), dtype=np.int32)
        for i, j in itertools.combinations(range(4), 2):
            cross += (c[i] ^ c[j]) & bit(edel, A[i], A[j])
        return (((w == 0) | (w == 4)) | ((w == 2) & (cross % 2 == 0))).astype(np.int32)
    # a == 3
    v = [((bit(edel, i, B[0]) ^ bit(edel, i, B[1])) << 1) |
         (bit(edel, i, B[0]) ^ bit(edel, i, B[2])) for i in A]
    distinct = (v[0] != v[1]) & (v[0] != v[2]) & (v[1] != v[2])
    inside = np.zeros(len(edel), dtype=np.int32)
    for T in (A, B):
        for i, j in itertools.combinations(T, 2):
            inside += bit(edel, i, j)
    return (distinct & (inside % 2 == 1)).astype(np.int32)

# selected fractions by a, from full enumeration of 2^15 graphs
e15 = np.arange(1 << 15, dtype=np.int64)
frac = {}
for a in range(7):
    sel = rule_vec(e15, list(range(a)))
    frac[a] = Fraction(int(sel.sum()), 1 << 15)
print('selected fractions by a:', [str(frac[a]) for a in range(7)])
assert [frac[a] for a in range(7)] == [Fraction(1), Fraction(0), Fraction(5, 16),
                                       Fraction(3, 16), Fraction(5, 16),
                                       Fraction(0), Fraction(1)]
D = sum(Fraction(comb(6, a), 64) * frac[a] for a in range(7))
print('density D =', D, '=', float(D))
assert D == Fraction(121, 512)

# coverage: all patterns
N = 1 << 21
bitsK = ((np.arange(N, dtype=np.int64)[:, None] >> np.arange(21)[None, :]) & 1).astype(np.int32)
del_e = []
for v in range(7):
    verts = [i for i in range(7) if i != v]
    src = [p7[(verts[a], verts[b])] for a, b in pairs6]
    del_e.append(bitsK[:, src] @ (1 << np.arange(15)))
total = 0
for a in range(8):
    for b in range(8 - a):
        for c in range(8 - a - b):
            d = 7 - a - b - c
            if c < d:
                continue
            colors = [0] * a + [1] * b + [2] * c + [3] * d
            score = np.zeros(N, dtype=np.int32)
            for v in range(7):
                verts = [i for i in range(7) if i != v]
                A = [pos for pos, i in enumerate(verts) if colors[i] == 0]
                score += rule_vec(del_e[v].astype(np.int64), A)
            assert int(score.min()) >= 1, ((a, b, c, d), int(score.min()))
            total += N
            print('comp', (a, b, c, d), 'min score', int(score.min()), flush=True)
print('patterns checked', total)
print('DIRECT VERIFY PASS')
