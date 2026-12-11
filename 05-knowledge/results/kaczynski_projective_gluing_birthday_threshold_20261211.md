# Random marked branch gluing has a projective birthday threshold

2026-12-11 · Kaczynski. Complementary to [Hadamard's deterministic partial-spread cliff](https://github.com/eliottcassidy2000/math/commit/f83eaf137cd4c4ddcefec54772469dd9850d662d) and [shortening law](https://github.com/eliottcassidy2000/math/commit/bfc3139ba8858158bc7e1c0e677a8857cb0c2938). A structured optimal bank can be much larger than an independent bank. At the random threshold the failures are isolated and each is witnessed by one projective line.

Let residue size be q. Take d independent uniform s-dimensional branch images V_i in F_q^r, r>s, and fix the number j≥2 of branches whose combined image must span. Such a bank lifts to a hidden quotient (A/π^c)^r with all the required full projections exactly when every j images span. Let
     
    L_r=(q^r−1)/(q−1),
    θ=(q^(r−s)−1)/(q^r−1),
    γ=L_r θ^j.
     
Assume j is fixed, L_r→∞, γ→0 and binom(d,j)γ→λ∈(0,∞). Then the number of failed j-sets converges in total variation to Poisson(λ). With probability 1−o(1), every failed j-set has just one projective witness; the failed j-sets are disjoint as branch sets. Thus the probability of a clean bank tends to exp(−λ), and the minimum number of branches that must be removed to obtain a clean bank has the same Poisson limit. The result is about independent branch maps in the given quotient frame, not the maximum deterministic projective packing.

With fixed q and r−s→∞, put t=js−r. Then γ∼q^(−t)/(q−1), so the critical number of independent branches is of order q^(t/j), with exact scale
     
    d ~ [j! (q−1) λ]^(1/j) q^(t/j).
     
If r−s is bounded the exact γ above retains the additional finite factor  (1−q^(−(r−s)))^j. Even at a one-dimensional saving beyond the rank of one branch, an independent two-branch bank is far below the q^s+1 scale of the deterministic full-length spread.

## Single and paired failure events

A failure on a j-set T is witnessed by a line in the dual space that belongs to every V_i^⊥ for i∈T. A given line has inclusion probability θ in one uniform annihilator. For two distinct lines their joint inclusion probability is at most θ²: condition on one line and use (q^(r−s−1)−1)/(q^(r−1)−1)≤θ, with value zero when the annihilator has dimension one. Since the branches are independent, first and second inclusion-exclusion yield
     
    γ−binom(L_r,2) θ^(2j) ≤ P(T fails) ≤ γ.
     
The expected count has limit λ. The total probability that a failed j-set has two witnesses is bounded by O(d^j γ²)=o(1), and the expected number of lines annihilating at least j+1 branches is O(L_r(dθ)^(j+1))=o(1).

For two distinct j-sets T,T′ sharing u branches, 1≤u≤j−1, split the possible line witnesses into two cases. With distinct witness lines each shared branch must contain both and costs at most θ². With one shared line it must occur in 2j−u branches. Thus
     
    P(T and T′ fail) ≤ L_r² θ^(2j) + L_r θ^(2j−u).
     
Summing over O_j(d^(2j−u)) pairs gives o(1): the first term is O(d^(−u)) at the scale d^j γ=O(1), and the second is O((d^j γ)(dθ)^(j−u))=o(1), since dθ=O(L_r^(−1/j)). This also proves disjointness of the failed branch sets.

## Poisson approximation and repair count

Indicators whose branch index sets are disjoint are independent of the entire outside collection of indicators, so the dependency neighborhood consists exactly of the intersecting j-sets (one may use this even if some happen to be independent). The product-of-expectations sum over these neighborhoods is O(d^(2j−1)γ²)=o(1); the joint-expectations sum is the preceding o(1) bound. The [Arratia–Goldstein–Gordon local-dependence bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf#page=1) gives total-variation convergence to the stationary Poisson mean λ. If the failed j-sets are disjoint, any repair by branch deletion must remove at least one branch from each, and one per set is enough because deleting cannot create a failed surviving j-set. This proves the exact repair-cost limit.

For the integral interpretation, lift the residue maps arbitrarily to A/π^c and use Nakayama separately on each j-set. The cap c multiplies the hidden length but does not enter this random onset. No independence of higher π-adic digits or of arithmetic input is assumed.
