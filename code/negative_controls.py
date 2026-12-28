#!/usr/bin/env python3
"""Negative controls: the checks must reject broken variants.

1. Removing any single selected type that is a sole coverer of some
   constraint leaves that constraint uncovered.  We verify that every
   selected type of the rule is in fact a sole coverer somewhere
   (so the rule is inclusion-minimal in the 4-colour model), and
   explicitly exhibit uncovered constraints after removing three
   sample selected types.
2. The perturbed a=4/a=2 rule (select only when c is constant, dropping
   the 2-2 even-cross case) has lower density but fails coverage.
3. A wrong density claim (120/512) is rejected by exact arithmetic.
"""
import itertools, json
import numpy as np
from fractions import Fraction
from math import comb

vars_ = json.load(open('data/vars.json'))
W = np.load('data/W.npy'); U = np.load('data/uniq.npy')
x = np.load('data/x_rule.npy'); scores = np.load('data/scores_rule.npy')
assert int(scores.min()) >= 1

# sole-coverer count per selected type
sole = np.zeros(len(W), dtype=np.int64)
tight = U[scores == 1]
for s in range(0, len(tight), 500000):
    chunk = tight[s:s + 500000]
    sel_entries = chunk[x[chunk] == 1]
    np.add.at(sole, sel_entries, 1)
sel = np.where(x == 1)[0]
print('selected types', len(sel), 'min sole-coverer count', int(sole[sel].min()))
assert int(sole[sel].min()) >= 1
for v in sel[:3]:
    x2 = x.copy(); x2[v] = 0
    sc = np.zeros(len(U), dtype=np.int32)
    for s in range(0, len(U), 500000):
        sc[s:s + 500000] = x2[U[s:s + 500000]].sum(axis=1)
    print('removed type', int(v), 'uncovered constraints', int((sc < 1).sum()))
    assert int((sc < 1).sum()) >= 1

# perturbed a=4/a=2 rule: select only when c is constant
pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
pidx = {p: k for k, p in enumerate(pairs)}
def edge(e, i, j):
    if i > j:
        i, j = j, i
    return (e >> pidx[(i, j)]) & 1
def seijo4_const(e):
    c = [(edge(e, i, 4) + edge(e, i, 5)) % 2 for i in range(4)]
    return 1 if sum(c) in (0, 4) else 0
def swap_e(e, pos):
    inv = [0] * 6
    for new, old in enumerate(pos):
        inv[old] = new
    return sum(edge(e, i, j) << pidx[tuple(sorted((inv[i], inv[j])))] for i, j in pairs)
x3 = x.copy()
for idx, v in enumerate(vars_):
    if v[0] == 4:
        x3[idx] = seijo4_const(v[4])
    elif v[0] == 2:
        x3[idx] = seijo4_const(swap_e(v[4], [2, 3, 4, 5, 0, 1]))
sc = np.zeros(len(U), dtype=np.int32)
for s in range(0, len(U), 500000):
    sc[s:s + 500000] = x3[U[s:s + 500000]].sum(axis=1)
print('perturbed const-only a=4/2: weight', int(W @ x3), 'uncovered', int((sc < 1).sum()))
assert int((sc < 1).sum()) >= 1

frac = [Fraction(1), Fraction(0), Fraction(5, 16), Fraction(3, 16),
        Fraction(5, 16), Fraction(0), Fraction(1)]
D = sum(Fraction(comb(6, a), 64) * frac[a] for a in range(7))
assert D == Fraction(121, 512) and D != Fraction(120, 512)
print('NEGATIVE CONTROLS PASS')
