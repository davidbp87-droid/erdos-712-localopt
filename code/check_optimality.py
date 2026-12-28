#!/usr/bin/env python3
"""Exact composition-optimality of Seijo's 121/512 rule in the 4-colour model.

The rule (Daniel Seijo, EPAD submission lz6jgt, VERIFIED 27 Dec 2026):
colour 0 is class A (probability 1/2), colours 1,2,3 merged are class B.
For a 6-set with a vertices in A: a in {0,6}: always select; a in {1,5}:
never; a=4 (B={y,y'}): c(i)=e(i,y)+e(i,y') mod 2 over A; select iff c is
constant, or c is 2-2 and an even number of pair bits join the c-classes;
a=2 symmetric; a=3 (B={y1,y2,y3}): v(i)=(e(i,y1)+e(i,y2), e(i,y1)+e(i,y3))
mod 2 over A; select iff the three v(i) are distinct and the number of
pair bits inside A plus inside B is odd.  Density 121/512.

Claim checked here: in the 4-colour (1/2,1/4,1/8,1/8) type model built
by build_model.py, for each of the 50 colour compositions, no change of
the selected types within that composition alone (all other compositions
kept as in the rule) can keep feasibility and lower the total weight.
For each composition this is an exact set-cover MILP (HiGHS via
scipy.optimize.milp); we assert its dual bound is >= the rule's cost in
that composition.  49 compositions solve to gap 0; composition (2,1,2,1)
reaches dual bound equal to the rule's cost within the time limit
(its primal heuristic solution is worse, which is irrelevant).
"""
import itertools, json, os, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy import sparse

vars_ = json.load(open('data/vars.json'))
W = np.load('data/W.npy'); U = np.load('data/uniq.npy')
pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
pidx = {p: k for k, p in enumerate(pairs)}

def edge(e, i, j):
    if i > j:
        i, j = j, i
    return (e >> pidx[(i, j)]) & 1

def seijo4(e):
    A = [0, 1, 2, 3]; y, y2 = 4, 5
    c = [(edge(e, i, y) + edge(e, i, y2)) % 2 for i in A]; w = sum(c)
    if w in (0, 4):
        return 1
    if w == 2:
        cross = sum(edge(e, i, j) for i in A for j in A if i < j and c[i] != c[j])
        return 1 if cross % 2 == 0 else 0
    return 0

def seijo3(e):
    A = [0, 1, 2]; B = [3, 4, 5]
    v = [((edge(e, i, B[0]) + edge(e, i, B[1])) % 2,
          (edge(e, i, B[0]) + edge(e, i, B[2])) % 2) for i in A]
    inside = sum(edge(e, i, j) for T in (A, B) for i, j in itertools.combinations(T, 2))
    return 1 if len(set(v)) == 3 and inside % 2 == 1 else 0

def swap_e(e, pos):
    inv = [0] * 6
    for new, old in enumerate(pos):
        inv[old] = new
    return sum(edge(e, i, j) << pidx[tuple(sorted((inv[i], inv[j])))] for i, j in pairs)

x = np.zeros(len(vars_), dtype=int)
for idx, v in enumerate(vars_):
    a, e = v[0], v[4]
    if a in (0, 6):
        x[idx] = 1
    elif a in (1, 5):
        x[idx] = 0
    elif a == 4:
        x[idx] = seijo4(e)
    elif a == 2:
        x[idx] = seijo4(swap_e(e, [2, 3, 4, 5, 0, 1]))
    elif a == 3:
        x[idx] = seijo3(e)
assert int(W @ x) == 121 * 2 ** 24, int(W @ x)   # density 121/512, denom 2^33
scores = np.zeros(len(U), dtype=np.int32)
for s in range(0, len(U), 500000):
    scores[s:s + 500000] = x[U[s:s + 500000]].sum(axis=1)
assert int(scores.min()) >= 1
print('rule feasible, weight', int(W @ x), '= 121/512 of 2^33, selected', int(x.sum()))
np.save('data/x_rule.npy', x); np.save('data/scores_rule.npy', scores)

comps = sorted(set(tuple(v[:4]) for v in vars_))
assert len(comps) == 50
results = []
for comp in comps:
    t0 = time.time()
    S = np.array([i for i, v in enumerate(vars_) if tuple(v[:4]) == comp])
    curcost = int(W[S] @ x[S])
    pos = np.full(len(W), -1, dtype=int); pos[S] = np.arange(len(S))
    sub = np.zeros(len(U), dtype=np.int32)
    for s in range(0, len(U), 500000):
        chunk = U[s:s + 500000]
        sub[s:s + 500000] = np.where(pos[chunk] >= 0, x[chunk], 0).sum(axis=1)
    need = np.where(scores - sub < 1)[0]
    if len(need) == 0:
        assert curcost == 0
        print(comp, '|S|', len(S), 'need 0, cost 0: optimal')
        results.append({'comp': comp, 'size': int(len(S)), 'need': 0,
                        'rule_cost': 0, 'dual_bound': 0.0, 'status': 'need0'})
        continue
    Un = U[need]; P = pos[Un]; mask = P >= 0
    rr, cc = np.where(mask)
    A = sparse.coo_matrix((np.ones(len(rr)), (rr, P[mask])),
                          shape=(len(need), len(S))).tocsr()
    A.sum_duplicates()
    cons = LinearConstraint(A, lb=np.ones(len(need)),
                            ub=np.full(len(need), np.inf))
    res = milp(W[S].astype(float), integrality=np.ones(len(S)),
               bounds=Bounds(0, 1), constraints=cons,
               options={'time_limit': 60, 'mip_rel_gap': 0})
    dual = float(res.mip_dual_bound)
    print(comp, '|S|', len(S), 'need', len(need), 'rule_cost', curcost,
          'dual_bound', dual, 'gap', res.mip_gap,
          't', round(time.time() - t0, 1), flush=True)
    assert dual >= curcost - 0.5, (comp, dual, curcost)
    results.append({'comp': comp, 'size': int(len(S)), 'need': int(len(need)),
                    'rule_cost': curcost, 'dual_bound': dual,
                    'status': int(res.status), 'gap': float(res.mip_gap)})
os.makedirs('results', exist_ok=True)
json.dump({'density': '121/512', 'weight': int(W @ x), 'denominator': 2 ** 33,
           'selected_types': int(x.sum()), 'compositions': results},
          open('results/results.json', 'w'), indent=1)
print('OPTIMALITY PASS: all 50 compositions, dual bound >= rule cost')
