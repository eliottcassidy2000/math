# Every exact-level generator has a logarithmic-size Fibonacci verifier

The [Fibonacci verifier](https://github.com/eliottcassidy2000/math/blob/a7bf46373b4f8f7fe2efac2ea69d7212ed701cf2/research/fibonacci-verifier-exponential-period-and-transient.md) has exact levels at multiples of F_(n+2)−1, or of F_(n+2) after adding a distinguished copy. The same exchange equalities realize **every** positive integer q as a generator with O(log(q+1)) probes and rival supports, at fractional slope two. The missing step is to use an unmarked Zeckendorf tail to choose exactly which duplicated entries are included in the normalization.

For a 0–1 failure-support family, let B(k) be the smallest integral cost of a k-fold cover; an exact level means B(k)=2k. Everything here concerns repeatable singleton-verifier probes, not fixed Rule 30 offset banks.

## Fill all denominators by keeping the Fibonacci normalizer

For q≥2, take the largest n≥2 with Q_n=Σ_(i=1)^n F_i=F_(n+2)−1≤q, with F_1=F_2=1. Write q=Q_n+s, 0≤s<F_(n+1). The greedy Fibonacci sum with the single 1 at index 2 expresses s as a sum of distinct F_i with indices in {2,…,n}, no adjacent indices. In fact after choosing F_j the remainder is less than F_(j+1)−F_j=F_(j−1) (and at F_2 it is zero). Thus at most floor(n/2) duplicated indices are needed.

Keep the original Fibonacci probes X and Y, and for each chosen index j add a new pair x'_j,y'_j. Use the enlarged full side Y everywhere in the original exchanges, so their equalities are unchanged. Add the two exchanges
     
    (Y minus y'_j) union {x'_j},
    (Y minus y'_j) union {x_j},

and in all cases include both the given side and its complement as rival supports. The total weight of a one-cover is at least two. At cost two, the full Y side sums to one and both sides of every exchange have weight one. The original coordinates are forced to be scalar multiples of F_i, and the new pair is forced to copy F_j. Their weights are positive and exhaustive, so the resulting optimum is feasible and unique. The full Y sum now normalizes the copy of F_1 to 1/q, giving **exact integral cost 2k iff q divides k**. The case q=1 needs just two singleton rival supports on two probes.

The construction uses 2(n+|J|)≤3n probes and at most 4(n+|J|)≤6n rival supports, where J is the chosen index set. For example q=23 has maximal base Q_6=20 and remainder s=3=F_4; the construction uses 14 probes and at most 28 supports. More generally q is not required to be Fibonacci or one more than a Fibonacci normalizer.

## Consequence for arbitrary finitely generated exact-level sets

For specified generators q_1,…,q_l, join these families on disjoint probes by using all unions of one rival support per block, as in the [exact-level semigroup construction](https://github.com/eliottcassidy2000/math/blob/1e6cd784ce1fc90e3d4703f1334e588ecdd0909b/research/singleton-multicover-least-period-and-semigroup-realization.md). The weakest union weight equals the sum of the weakest local weights. Equality at total cost 2k occurs exactly when these local levels sum to k and each is exact. Therefore the exact-level set is precisely the monoid ⟨q_1,…,q_l⟩, with fractional slope two and O(Σ log(q_i+1)) probes. The explicitly listed number of rival supports is a product of the block counts, so this is a probe bound, not a claim of polynomial-size explicit support lists when l also grows.

This retains the full arithmetic conductor of the requested semigroup while reducing the probe count from linear to logarithmic in each given generator. It does not provide a 40-read phase bank or settle any prime conjecture.
