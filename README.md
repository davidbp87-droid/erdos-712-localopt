# Erdős problem #712 — exact composition-optimality of the 121/512 construction in a 4-colour type model

**Outcome class: finite exact partial result about a construction model.
This does NOT solve Erdős problem #712, does NOT determine any Turán
density, does NOT improve any known bound, and is NOT prize-eligible.
No complete solution, emerald or diamond is claimed.**

Signed: David Balsa <davidbp87@gmail.com>. Publication consent: yes.
Disclosure: this work was produced by Muse (Meta), model Muse Spark 1.3,
at David Balsa's request and under his authorisation; David did not
personally check the mathematics. No peer review.

## Background

Erdős problem #712 ($500 for one pair k>r>2, $1000 for all) asks for
ex_r(n, K_k^r), at least asymptotically. Write t(k,r) = 1 − π(K_k^r) for
the limiting least density of an r-graph in which every k-set contains
an edge. No pair (k,r), k>r>2, is determined; the problem is open
(Liu–Schülke–Wang–Yang–Zhang, arXiv:2410.08921: no π(K_ℓ^r) known for
ℓ>r≥3).

For (k,r) = (7,6) the best bound we found is Daniel Seijo's
t(7,6) ≤ 121/512 = 0.236328125 (Erdős Problem a Day submission lz6jgt,
sent 27 Dec 2026, VERIFIED; https://github.com/palmentropyc/erdos-712),
improving pqma4r (499/2048) and bw2uyy (0.257396) and the classical
17/64 (de Caen–Kreher–Wiseman). Seijo's construction: colour vertices
A/B fairly, put fair independent bits on pairs, select a 6-set by the
isomorphism type of what is seen on it (split (6,0) always, (5,1) never,
(4,2) and (3,3) by the parity rules recalled in
`code/check_optimality.py`), with selected fractions 1, 0, 5/16, 3/16.

We tried to improve 121/512 by exact optimisation over type models
(2 colours, 3 colours (1/2,1/4,1/4), 4 colours (1/2,1/4,1/8,1/8);
simulated annealing, large-neighbourhood MILP search, biased colour/bit
probabilities) and found no improvement. This package certifies one
exact piece of that negative evidence.

## Claim (exact, finite)

In the 4-colour type model — colour probabilities (1/2, 1/4, 1/8, 1/8),
fair independent pair bits, a 6-set selected according to its type
(colour composition (a,b,c,d), c≥d by the colour-2/3 swap symmetry, and
pair-bit graph isomorphism class under colour-preserving permutations;
146996 types, 4916144 covering constraints from all 7-vertex patterns)
— Seijo's rule, embedded by merging colours 1,2,3 into class B, is
**optimal within each of the 50 colour compositions given all the
others**: for every composition, no reselection of that composition's
types alone can keep every 7-set covered and lower the total weight
(density). For 49 compositions the set-cover MILP solves to gap 0; for
composition (2,1,2,1) the MILP dual bound reaches the rule's cost
exactly within the time limit. The rule is also inclusion-minimal in
this model: every selected type is the sole coverer of some constraint.

This is local optimality in one model only. It does not prove 121/512
optimal in the 4-colour model globally, in any richer model (more
colours, latent variables, biased bits), or for t(7,6) itself.

## Reproduce

Requirements: python3, numpy, scipy (HiGHS MILP via scipy.optimize.milp).

```
bash run.sh
```

This builds the model (`code/build_model.py`, ~4 min, writes `data/`),
checks composition-optimality (`code/check_optimality.py`, writes
`results/results.json`), re-verifies coverage and density by direct
pattern enumeration with no model files (`code/verify_direct.py`), and
runs negative controls (`code/negative_controls.py`): removing a
selected type, and the const-only perturbed a=4/a=2 rule, must both fail
coverage; a wrong density must be rejected. Expected final lines:
`BUILD PASS`, `OPTIMALITY PASS`, `DIRECT VERIFY PASS`,
`NEGATIVE CONTROLS PASS`. `results/comp_optimality_run.log` is the log
of our run (28 Dec 2026).

## Novelty check (28 Dec 2026, before computing and before publishing)

EPAD #712 submissions (lz6jgt, pqma4r, bw2uyy, and the t(8,7) lower-bound
submissions), Seijo's repository and PROOF.md, teorth problem data,
web searches for 121/512 / t(7,6) optimality, Zenodo/DataCite and OEIS
(A403844, listed as "possible" for #712; no relevant terms, b-file or
links found). No prior claim of composition-optimality of this rule in
a multi-colour type model was found. A negative search is not a
priority claim. The 121/512 bound itself is Seijo's, not ours.

## Limits

- Partial, model-local result; #712 stays open; no bound improved.
- MILP dual bounds are as reported by HiGHS (via scipy); the model
  generation and the direct verifier are independent code paths, but
  there is no formal proof certificate (e.g. no DRAT-style proof) for
  the MILP bounds.
- Heuristic searches that found no improvement (annealing/LNS in
  2-, 3- and 4-colour models, biased probabilities) are evidence only
  and are not part of the exact claim.
