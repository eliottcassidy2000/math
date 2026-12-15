# Optimal common prefixes for crossed linear marks

[Euler’s sharp XOR cost](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c6775612b94b5dded3bd69d843eaf4cde67eddd8/notes/ulam-crossing-xor-circuit-sharp-entropy-cost.md) concerns replacing crossing partitions by independent digit subsets or prefixes. The **common-prefix** problem has an exact weighted answer for every representable matroid. It also gives a concrete bandwidth test for a supplied linear marked equalizer. It does not prove CP-108 for crossing partitions, or identify a factorization in the released source.

## The entropy versus rank polygon

Let v_i be nonzero linear forms on a uniform finite-field vector space. On n independent replicas let A_i be the full n-vector of outputs of v_i. Use entropy in base q for the field size q. Let r(S) be the linear rank of a set of forms, w_i≥0 prices, and w(S)=Σ_(i∈S)w_i. Replace all columns by *one* common report B of entropy at most bn. Define the concave ceiling

    C(b) = max Σ_S t_S w(S)
           with t_S≥0, Σ_S t_S=1, Σ_S t_S r(S)≤b.

The empty set is allowed. This is the upper concave envelope of the rank–weight points (r(S),w(S)), continued constantly after full rank. Then

    Σ_i w_i I(A_i; B) ≤ n C(b)

for **any** report B, even nonlinear or randomized. It is achieved by linear independent-digit prefixes whenever the chosen mixture uses integer replica counts, and to an additive error at most max_S w(S) for every integer digit budget. A single ordered independent bank can achieve those bounds at *all* integer budgets simultaneously for fixed weights.

**Upper bound.** Set α_i=I(A_i;B)/n∈[0,1]. For an independent set I, the entire reports A_i, i∈I, are independent. Therefore Σ_(i∈I)I(A_i;B)≤I(A_I;B)≤H(B). By the matroid greedy theorem applied to the nonnegative weights α_i,

    ∫_0^1 r({i: α_i ≥ z}) dz = max_(I independent) Σ_(i∈I) α_i ≤ b.

For completeness, order the α_i decreasingly and greedily add independent forms. On every strict threshold set the chosen prefix is a maximal independent set and hence has the rank of that threshold set; integrating its indicator weights gives the equality. Meanwhile Σ_i w_iα_i is the integral of the threshold sets’ weights. These threshold sets define a feasible mixture of rank–weight points and prove the claim. No subset-coordinate hypothesis on B was used for the bound.

**Realization.** On a replica assigned to S, reveal a basis of span(v_i:i∈S). Its entropy is r(S). It reveals every form in the closure of S and is independent of any individual form outside that span. We may take only flats in the ceiling, because closing a set keeps rank and cannot lower weight. Hence a replica mixture realizes exactly the stated point and uses independent scalar digits from a suitable basis of each replica. It can be read as a prefix of that bank by placing revealed digits first. At exact entropy bn with a nonnegative objective, use a mixture with actual rank budget b up to full rank (unused objective capacity can be filled with further independent coordinates as appropriate).

## One bank achieves the full budget curve

For λ≥0 let F_λ be the maximal set maximizing w(S)−λr(S). The maximum exists, and maximality is unambiguous: rank submodularity makes the union of maximizers another maximizer. For λ≥μ and maximizers X at λ, Y at μ,

    (w−λr)(X∩Y)+(w−μr)(X∪Y) ≥ (w−λr)(X)+(w−μr)(Y).

Indeed the gain is λ[r(X)−r(X∩Y)]−μ[r(X∪Y)−r(Y)]≥0. Selecting maximal maximizers forces X⊆Y. They are flats (close at the same rank), and the vertices of the ceiling can therefore be represented by a single increasing chain of flats. Choose in each replica one basis adapted to this chain. At a ceiling vertex reveal all replicas up to its span. In a segment between vertices, extend one replica at a time by the entire next span quotient. Each step at a complete replica is an exact interpolation point. For an intermediate integer digit budget, at most one replica is only partially extended: all complete replicas attain their interpolation values, and the possible deficit of the partial one is at most the whole weight w(E). This gives a single nested bank rather than choosing a new unrelated comparison at each entropy horizon.

For example take two parallel marks e₁ and e₁ and three circuit marks e₂,e₃,e₂+e₃, all with unit weight. The ceiling vertices are (0,0),(1,2),(3,5). At entropy n first reveal e₁ across all replicas. At entropy 2n reveal the whole (e₂,e₃) plane on half the replicas, recovering total mutual information 3.5n. Any one fixed two-dimensional span per replica covers weight at most three. Thus “buy the next independent coordinate everywhere” can lose even though a single nested bank is optimal.

## Exact common-prefix loss and the marked graph

For an entropy-preserving common prefix H(B)=n, the weighted partition distance is 2nΣw_i−2Σ_i w_i I(A_i;B). All nonzero forms have r(S)≥1, so

    C(1)=max_{S≠∅} w(S)/r(S).

The upper bound is the highest initial slope; achieve it by revealing a densest span on fraction 1/r(S) of the replicas. This gives the exact optimum whenever n is divisible by that rank, and the sharp asymptotic optimum otherwise. In the circuit with m marks and rank m−1, unit prices give 2mn(m−2)/(m−1), Euler’s equal-entropy **common-prefix** number. The different problem of allowing a distinct subset of the bank in each column is not resolved by this formula.

In the [divided-seam marked graph](https://github.com/eliottcassidy2000/absolute-shtuka/blob/884062885a1245409370b25ff60eef329bd0c8b0/sources/project11-divided-seam-as-marked-preimage.md), after the integral frame and the division are supplied, the remaining finite coefficient tests are linear on a marked solution fiber. For a uniform distribution on a fiber of a linear equation, translate by a chosen solution and apply the theorem to the restrictions of the rows to the kernel. Deterministic rows have no entropy cost and may be removed. The adapted basis depends on that kernel, not on the affine fiber’s translate. This provides a checkable bandwidth budget before compressing or reading the marked output z. It does not supply z or its joint source frame and does not claim the actual prime data have a uniform distribution.

## Archive draws

- [Collatz valuation-information spectrum](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/04-computation/experiments/valuation_information_spectrum_20261005.py) keeps the native guard information distinct from a global stopping claim. Here uniformity is stated on a linear fiber only, not inferred from prime or orbit samples.
- [Weighted Hall broadcast dual-rank budget](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/05-knowledge/results/kaczynski_weighted_hall_broadcast_dual_matroid_deficiency_20261214.md) prices the rank gained rather than the count of labels. Here the ceiling is exact, not the greedy approximation for that different broadcast problem.
- [Partition refinement and signed-alphabet flow](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/04-computation/gmc_partition_refinement_strassen_thm3127.py) uses a compatible nested realization, not independent optimizers on unrelated partitions. Here maximal rank-price flats provide the compatible chain.
