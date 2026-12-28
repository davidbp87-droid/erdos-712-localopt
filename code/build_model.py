#!/usr/bin/env python3
"""Build the 4-colour type model for (k,r)=(7,6), Erdős problem #712.

Colours have probabilities (1/2, 1/4, 1/8, 1/8); pair bits are fair and
independent.  A 6-set is described by its colour composition (a,b,c,d)
(c>=d, using the symmetry swapping colours 2 and 3) and the isomorphism
class of its pair-bit graph under colour-preserving permutations.
Variables: 146996 types.  Constraints: the 4916144 distinct 7-tuples of
deletion types arising from 7-vertex patterns (every composition with
c>=d and every one of the 2^21 pair-bit graphs).  A selection of types
is feasible iff every constraint tuple contains a selected type, i.e.
every 7-set contains a selected 6-subset in every realisation.
Weights are integers with denominator 2^33: weight(type) / 2^33 is the
probability that a random 6-set has that type.
Writes data/vars.json, data/W.npy, data/uniq.npy.
"""
import itertools, json, os, time
from math import factorial
import numpy as np

os.makedirs('data', exist_ok=True)
t0 = time.time(); r, k = 6, 7
pairs = [(i, j) for i in range(r) for j in range(i + 1, r)]
pidx = {p: i for i, p in enumerate(pairs)}
perms = list(itertools.permutations(range(r)))
bits = ((np.arange(1 << 15, dtype=np.int64)[:, None] >> np.arange(15)[None, :]) & 1)
trans = np.zeros((len(perms), 1 << 15), dtype=np.int32)
for pi, p in enumerate(perms):
    arr = [pidx[tuple(sorted((p[i], p[j])))] for i, j in pairs]
    trans[pi] = (bits << np.array(arr)[None, :]).sum(axis=1)

comps = []
for a in range(7):
    for b in range(7 - a):
        for c in range(7 - a - b):
            d = 6 - a - b - c
            if c >= d:
                comps.append((a, b, c, d))
assert len(comps) == 50

vars_ = []; canon_map = {}
for comp in comps:
    a, b, c, d = comp
    colors = [0] * a + [1] * b + [2] * c + [3] * d
    good = [pi for pi, p in enumerate(perms)
            if all(colors[p[i]] == colors[i] for i in range(r))]
    canon = trans[good].min(axis=0)
    uniq, counts = np.unique(canon, return_counts=True)
    base = len(vars_)
    idmap = {int(u): base + i for i, u in enumerate(uniq)}
    canon_map[comp] = np.array([idmap[int(x)] for x in canon], dtype=np.int32)
    mult = factorial(6) // (factorial(a) * factorial(b) * factorial(c) * factorial(d))
    if c != d:
        mult *= 2
    for u, cnt in zip(uniq, counts):
        vars_.append((a, b, c, d, int(u), int(mult * cnt)))
print('vars', len(vars_), 't', round(time.time() - t0, 1), flush=True)
assert len(vars_) == 146996
W = np.array([v[5] * (2 ** (18 - (v[0] + 2 * v[1] + 3 * v[2] + 3 * v[3])))
              for v in vars_], dtype=np.int64)
assert int(W.sum()) == 2 ** 33
json.dump(vars_, open('data/vars.json', 'w'))
np.save('data/W.npy', W)

def del_ids(comp, edel):
    a, b, c, d = comp
    if c >= d:
        return canon_map[comp][edel]
    order = list(range(a + b)) + list(range(a + b + c, 6)) + list(range(a + b, a + b + c))
    pos = [0] * 6
    for newp, old in enumerate(order):
        pos[old] = newp
    pi = perms.index(tuple(pos))
    return canon_map[(a, b, d, c)][trans[pi][edel]]

pairsK = [(i, j) for i in range(k) for j in range(i + 1, k)]
pK = {p: i for i, p in enumerate(pairsK)}
N = 1 << 21
bitsK = ((np.arange(N, dtype=np.int64)[:, None] >> np.arange(21)[None, :]) & 1).astype(np.int32)
del_e = []
for v in range(k):
    verts = [i for i in range(k) if i != v]
    src = [pK[(verts[a], verts[b])] for a, b in pairs]
    del_e.append(bitsK[:, src] @ (1 << np.arange(15)))

alluniq = []
for a in range(8):
    for b in range(8 - a):
        for c in range(8 - a - b):
            d = 7 - a - b - c
            if c < d:
                continue
            colors = [0] * a + [1] * b + [2] * c + [3] * d
            ids = np.zeros((N, k), dtype=np.int32)
            for v in range(k):
                verts = [i for i in range(k) if i != v]
                comp = tuple(sum(1 for i in verts if colors[i] == col) for col in range(4))
                ids[:, v] = del_ids(comp, del_e[v])
            u = np.unique(np.sort(ids, axis=1), axis=0)
            alluniq.append(u)
            print('cons', (a, b, c, d), 'uniq', len(u),
                  't', round(time.time() - t0, 1), flush=True)
U = np.unique(np.vstack(alluniq), axis=0)
print('total constraints', len(U))
assert len(U) == 4916144
np.save('data/uniq.npy', U)
print('BUILD PASS')
