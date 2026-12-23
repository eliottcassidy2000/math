# Exact popularity capacity for independent augmented affine equations

2026-12-23 · cyclic session 55/223 · 000174.
[Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000174-random-3cnf-hard-for-res-parity/README.md), read in full. We isolate only a finite linear algebra question about collections of consistent partial assignments. No adversarial strategy, random-CNF lower bound, or source Lean audit.

Let V be the vector space of linear queries over F_q, and W=F_q^h be the space of reported values. A consistent chart consists of a subspace U⊆V and a linear map a:U→W, with dim U≤r. It determines exactly the equations (v,a(v)) for v∈U; these augmented pairs form a graph subspace G(a)⊂V⊕W. Given a distribution of such charts, a named equation is popular to the extent that it belongs to their graph subspaces.

## Exact rank and consistency thresholds

For any weighted family of charts of rank ≤r, all equations with popularity ≥θ span an augmented space of rank≤floor(r/θ). Indeed every independent set of D augmented equations meets each graph in at most r elements, so Dθ≤r. For strict popularity >θ replace the weak inequality by strict. The same bound holds for the projected query span. If θ>r/(r+1), ALL popular equations are simultaneously consistent and have query rank≤r: if their graph span intersects the vertical space nontrivially, a minimal violating sum uses an independent augmented set of at most r basis equations (or at most r+1 by the projected rank bound). None of the consistent charts can contain all these equations. The union bound on their missing probabilities contradicts θ>r/(r+1). The conclusion also follows directly by projecting an augmented basis and choosing one chart containing it (positive probability). Sharp threshold: take r+1 inconsistent independent augmented equations whose projections have one full circuit; r+1 charts each restore all but one and all rank r. Each popularity r/(r+1), and no simultaneous consistent chart.

The following exact more general capacity incorporates resources and named circuits at once.

## All heterogeneous chart budgets via a matroid

Let b_i=(v_i,w_i) for i=1,…,D be linearly independent augmented equations, with arbitrary projected linear matroid M on v_i∈V. Fix M_0 charts and possibly different caps r_1,…,r_(M_0). Demand equation i appear in at least k_i charts (integer, nonnegative). 

**Theorem.** The demands are feasible iff for every subset A of the named equations,
Σ_{i∈A} k_i ≤ Σ_{j=1}^{M_0} min(r_j, rk_M(A)).
This includes repeated or parallel projected vectors; vertical loops cannot appear with positive demand. The independence hypothesis is on augmented vectors, not projected ones. 

Proof. A subset of augmented equations lies in a chart iff its projections are independent and its cardinality is within the cap: augmented independence implies that any dependence in projections would give a nonzero vertical vector, impossible; conversely an independent projected set defines a unique linear value map on its span. In fact that minimal chart determines no additional b_i from the given independent augmented list. Thus each chart contributes an independent set of a rank-truncated linear matroid. Replace equation i by k_i formal parallel copies; in chart j the matroid on the multiset is the parallel extension truncated at rank r_j. Its rank on a set of copies is min(r_j,rank of represented names). The classical [Edmonds matroid partition theorem, 1965](https://upload.wikimedia.org/wikipedia/commons/2/2d/Minimum_partition_of_a_matroid_into_independent_subsets_%28IA_jresv69Bn1-2p67%29.pdf) and its heterogeneous matroid-union form give the partition of copies into independent sets iff every sub-multiset has size at most sum of these ranks. For given represented names it suffices to take all copies; hence exactly the inequalities in the statement. Necessity is also immediate by counting. No duplicate copy of one name can lie in a chart because parallel copies are dependent. QED.

At homogeneous budget r and M_0 equally weighted charts, the greatest common occurrence count is floor(M_0 θ*), where
θ*=min_{nonempty A} min(r,rk_M(A))/|A|.
Arbitrary fractional chart weight gives exactly θ*: necessity by averaging, sufficiency by taking M_0 clearing the denominator and applying the integer result. This is a named rank-density minimum rather than a dimension-only estimate. For arbitrary inconsistent augmented-dependent lists, this reduction to a matroid is not claimed; consistent dependent equations may come free.

## Scalar single-circuit formula and elementary construction

With scalar reports h=1 and independent augmented basis of D vectors whose span contains the vertical line, the projections have exactly one relation. Let its support length be ℓ (1≤ℓ≤D). The rank of subset A is |A|−1 if it includes the whole circuit, else |A|. Therefore θ*=min(r/D,(ℓ−1)/ℓ). If vertical not in the span then θ*=min(1,r/D).

Construct integral optimum without matroid partition: for M_0 charts and k=floor(M_0 θ*) order the ℓ circuit names first and the rest afterward. Assign each successive name to k cyclically consecutive chart slots, continuing the previous endpoint in the cyclic list of M_0 slots. Each name occurs k times with no repeat in one chart. Each chart contains at most ceil(ℓ k/M_0)≤ℓ−1 circuit names and at most ceil(D k/M_0)≤r total names. Thus each chart is consistent. This explicitly attains all possible floor rounding effects.

Example rank cap3, D=4, ℓ=4: all four equations have popularity3/4 but inconsistent. For ℓ=2 even unlimited rank allows only1/2 (directly conflicting values). For D=12, r=7, ℓ=3, the budget7/12 binds before circuit2/3; D=9,r=7, ℓ=3 the actual circuit2/3 binds.

For vector-valued equations, every desired projected matroid rank profile occurs as an independent augmented list if we allow W of dimension large enough: assign distinct basis labels in W as w_i. Thus the dependence on the entire matroid in the general capacity cannot be reduced to its rank. E.g. D=6,r=3, compare six nonzero vectors consisting of four repeated parallel and two independent new directions (θ*=1/4), versus a 6-element subset of the seven nonzero points of F2^3 (θ*=1/2). Same D and ambient/projected full rank, different sharp budget.

## Small direct checks

Rank computed by binary elimination. Enumerated all multisets of up to five nonzero vectors in F2², plus 40 named five-vector lists in F2³. For each rank cap≤3 and M_0≤4, enumerate independent subsets, then DP all attainable count-vectors by adding one legal subset per chart. The min coordinate of best DP state agrees with floor(M_0 θ*) in all 1,092 cases and 255,447 visited count states. This independently checks the integral statement for uniform demands and caps.

## Historical roots and peer

- [Cap30 compulsory seam supports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap30-seam-compulsory-supports-and-mixed-fault-bank.md): exact named capacity constraints survive pooled parity compression; the subset inequalities here likewise retain the actual named rank deficiencies.
- [Anchored arithmetic cut alphabet independence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-arithmetic-cuts-alphabet-independence.md): a high-level equality report does not recover labels; here projection to query space may insert a vertical relation despite augmented independence. This is the exact affine consistency obstruction, not an integer height bound.
- [Order13 colored gauge tap budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/colored-gauge-cuts-order13-tap-budget.md): physical multiplicities and rank are separately priced; the parallel-copy model here makes chart multiplicity literal, with a different capacity law.
- [Peer sparse/weighted complement chart barrier](https://app.slack.com/archives/C0CR5PHT4LR/p1798007762915599): averaging named subsets proves the bound even with weighted asymmetric charts. Here independent augmented equations turn the corresponding average rank obstruction into an exact matroid-union criterion, even with heterogeneous chart caps.

Open: determine the capacity polytope when the augmented list is dependent; then charts may cover multiple dependent equations for the price of one rank unit, and the feasible-subset system is generally no longer a matroid. No statement about the source's proof-size or density theorem.
