# Exact positive-measure threshold for cap-three walls with erasures

Combine the [essential-interval fibre theorem](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-cap-three-wall-fibres-record-zero-runs.md) with the [finite robust weighted repair criterion](https://github.com/eliottcassidy2000/math/blob/26ca6faab79ed88232f9321f0eeed32b87d8b73d/research/gilbreath-cap-three-weighted-mark-repair-and-fault-radius.md). Fix an infinite binary wall with a first one and condition on the required protected prefix. Sample all remaining middle marks independently, with common density θ in (0,1). Under up to e adversarial erasures of the free marks, the probability that the prescribed wall survives is positive **if and only if** no essential interval has length ≤e and
```
Σ_k ΔL_k · k^e (1−θ)^k < ∞,
```
where ΔL_k is the number of fresh essential intervals from the record zero run beginning at k. For θ=1/2 the factor k^e is exact at the level of summability. With a fixed finite wall whose longest deficiency interval is length k, the exact criterion remains at least e+1 marks per essential interval not already protected.

## Proof: the overlap charge is bounded even after erasure allowance

Index the essential free intervals I_i in increasing order of their left endpoints, with strictly increasing right endpoints. Write q_i=P(|I_i∩M|≤e) for the deficiency probability. The exact deterministic condition is that none be deficient: e erasures can clear any one deficient interval, and cannot clear any nondeficient interval. If some q_i=1 the desired probability is zero. If Σq_i<∞ and all q_i<1, positive association of the increasing success events gives a lower bound ∏(1−q_i)>0.

For divergence, ignore at most one interval whose predecessor is in the protected prefix. Put A_i={I_i is deficient and its immediately preceding free site is marked}. Then P(A_i)=θ q_i. For fixed i and j>i, if the supports I_i plus its predecessor and I_j plus its predecessor intersect, the predecessor of I_j lies inside I_i. On A_i at most e such predecessors can be marked, since they are distinct sites in I_i. Hence the pointwise inequality
```
Σ_{j>i, extended supports intersect} 1_{A_i}1_{A_j} ≤ e·1_{A_i}.
```
All other pairs have disjoint supports and are independent. The count X_N of occurring A_i in a finite initial list therefore satisfies Var(X_N)≤(1+2e)E X_N. When Σq_i diverges, E X_N→∞, and Chebyshev bounds the probability of avoiding every such event by (1+2e)/E X_N→0. For common θ, q_i=P(Bin(|I_i|,θ)≤e) is comparable to |I_i|^e(1−θ)^|I_i| for lengths above e. There are ΔL_k intervals of length k. This proves both directions.

The same argument gives the exact criterion Σq_i<∞, q_i<1 for independent *unequal* mark densities bounded below by a positive number, and for nonuniform bounded demands e_i+1, provided the interval list retained is genuinely the whole required domain after deleting implied rows. Replace θ by the site-specific predecessor probability and e by max e_i in the variance argument. In the variable model no common k^e(1−θ)^k formula is asserted. An infinite last zero run has zero robust mass at constant θ because infinitely many translates of its fixed-length test remain.

There is a strict hierarchy: take θ=1/2 and a prescribed wall whose successive record runs start at sufficiently large increasing k_j, with increments comparable to 2^{k_j}/k_j^{e+2}. Insert enough ones to separate the runs. The series for e converges, whereas the series for e+2 diverges even if the k_j grow very fast. The wall can start its first tested run after e+2 so no finite short interval spoils the lower fault budget. This is a theorem for independent hidden marks in the cap-three model, not for actual prime gaps.

Archive comparisons used in this bundled pass: [the cap-two interval projection](https://github.com/eliottcassidy2000/math/commit/0bc6e4d51aa030fda6179bde180a0fdefaacaced) shows why an interval's full initial support must stay named; [coherent Frobenius banks](https://github.com/eliottcassidy2000/math/commit/04ee94c4c080e512f483082bc2b3c2c8181d2a9a) use named supports rather than cardinality alone; [Paley cross-block stabilizers](https://github.com/eliottcassidy2000/math/commit/eb63f6b24d11e18c4d6c6da028d6c749b0c1440d) likewise distinguish a marked contact from an aggregate.
