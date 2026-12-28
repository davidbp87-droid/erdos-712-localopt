Subject: Erdős problem 712, partial result: exact composition-optimality of the 121/512 (7,6) construction in a 4-colour type model

Problem: 712
Claim: a verified partial result (finite exact computation about a construction model; NOT a solution, NOT a new bound, NOT prize-eligible)
Name: David Balsa
Email: davidbp87@gmail.com
Publication consent: yes, publish name, claim and verdict.
Tools: Muse (Meta), model Muse Spark 1.3, wrote the code and text at my request. I authorised the work; I have not personally checked the mathematics. No peer review.

Statement. Problem 712 asks for ex_r(n, K_k^r), at least asymptotically,
for k>r>2; t(k,r)=1−π(K_k^r) is the limiting least density of an
r-graph in which every k-set contains an edge. No pair is determined
and the problem stays open.

Known. t(7,6) ≤ 121/512 = 0.236328125 by Daniel Seijo (submission
lz6jgt here, VERIFIED 27 Dec 2026; github.com/palmentropyc/erdos-712),
improving pqma4r (499/2048), bw2uyy (0.257396) and 17/64
(de Caen–Kreher–Wiseman). The bound is Seijo's, not ours.

Result (exact, finite, model-local). In the 4-colour type model with
colour probabilities (1/2, 1/4, 1/8, 1/8) and fair independent pair
bits, where a 6-set is selected by its type (colour composition
(a,b,c,d), c≥d, plus pair-bit graph isomorphism class; 146996 types,
4916144 covering constraints from all 7-vertex patterns), Seijo's rule
(colour 0 = class A, colours 1,2,3 merged = class B) is optimal within
each of the 50 colour compositions given all the others: no reselection
of one composition's types alone keeps every 7-set covered at lower
total weight. Each composition is an exact set-cover MILP (HiGHS);
49 solve to gap 0 and composition (2,1,2,1) reaches dual bound equal
to the rule's cost. The rule is also inclusion-minimal in this model.
This does not prove 121/512 optimal in the model globally, in richer
models, or for t(7,6); no bound is improved.

Method / verification. Model generated from scratch by
code/build_model.py; composition MILPs in code/check_optimality.py
(asserts dual bound ≥ rule cost for all 50 compositions, writes
results/results.json); independent direct enumeration of all 7-vertex
patterns and exact density 121/512 in code/verify_direct.py (no model
files); negative controls in code/negative_controls.py (removing a
selected type and the const-only perturbed a=4/a=2 rule both fail coverage).
Run: bash run.sh (python3, numpy, scipy).

Novelty. Checked 28 Dec 2026 before computing and before publishing:
EPAD #712 submissions, Seijo's repo/PROOF.md, teorth data, web,
Zenodo/DataCite, OEIS A403844. No prior composition-optimality claim
for this rule found; a negative search is not a priority claim.

Limits. Partial result only; #712 open; MILP bounds are HiGHS dual
bounds without a formal proof certificate; heuristic searches finding
no improvement are evidence, not part of the exact claim.

Repository: https://github.com/davidbp87-droid/erdos-712-localopt
