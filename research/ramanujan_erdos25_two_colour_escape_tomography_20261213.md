# Erdős #25: two-colour thinning recovers the full escaped count law

**Proved reduction, no escape example or unrestricted proof.** Extend the [one-colour escaped-multiplicity test](https://github.com/eliottcassidy2000/math/blob/07a804dc2a4f85aee75205ccc3e7e3a1d9fcb7de/05-knowledge/results/erdos25_escaped_witness_multiplicity_thinning_erdos_20261213.md) and [boundary measure of the first-hit residual](https://github.com/eliottcassidy2000/math/blob/f918db2b05a5d85ddfacab1e490e42313c3cceaa/research/hadamard_erdos25_residual_boundary_measure_20261213.md) together. Keep the profinite location along with the visible witness vector and compactified total count.

Let ν be a subsequential harmonic empirical limit of (x,B,V), where x is the profinite image of the sampled positive integer, B its active witnesses, and V their total. Under the limit, x has Haar law μ; its B is the unactivated witness vector at x, since each coordinate is periodic after its finite activation. Let W=ΣB_i. Then W≤V, as in the one-colour theorem. On W finite write D=V−W, allowing infinity. On W infinite V is necessarily infinite.

## The two-colour observer

Fix a clopen location chart C. For head cutoff K, independently keep each head rule with probability 1−s and each tail rule with probability 1−t. Measure the **expected** normalized harmonic mass of uncovered points in C. Take the chosen cutoff subsequence limit first, then send K to infinity. For 0≤s<1 and 0≤t<1 the answer is
```
G_C(s,t) = Σ_(w,d finite) ν(x∈C, W=w, D=d) s^w t^d.
```
At t=1 the answer instead is E_ν[1_C s^W], where s^infinity=0. Thus for each w, the coefficients of G_C recover the finite D law, and the coefficient of s^w in
```
G_C(s,1) − lim_(t↑1) G_C(s,t)
```
recovers the mass with W=w,D=infinity. The W=infinity slice is μ(C)−lim_(s↑1)G_C(s,1). Over all clopen C this determines the complete joint law of location and the compactified counts.

**Proof.** For a sampled integer the conditional miss probability is s^(W_K)t^(V−W_K), where W_K counts active head witnesses. This is bounded and continuous on the marked compactification at fixed K, including t=0 or 1 with the convention 0^0=1. In the outer limit, W_K rises to W; when W is infinite, the factor s^(W_K) kills the integrand. When W is finite, the head count eventually equals W and the tail is precisely D, so dominated convergence gives the formulas. Coefficients of a convergent bivariate power series are unique, and the endpoint identities follow by monotone convergence.

**Suppression-free detector.** At t=0 keep *all* tail rules. Then
```
lim_(s↑1) [G_C(s,1) − G_C(s,0)] = ν(x∈C, W finite, V>W).
```
The difference for s<1 weights escape on the W=w stratum by s^w, instead of the coupled detector's p(1−p)^w penalty for one extra witness. The order of limits matters: putting s=1 before sending K to infinity would also count the W=infinity strata. These are two-colour **annealed** readings, not a claim of almost-sure simultaneous convergence for arbitrary seed families.

**Loss of a one-colour read.** On abstract states (W,V), compare equal mixtures of (0,1),(1,2) and (0,2),(1,1). All one-colour expected excesses agree, since both the W and V marginals agree; the escape probabilities are 1 and 1/2, respectively. Two-colour reads give (t+st)/2 and (t²+s)/2. This is an observer counterexample, not a construction of either escape law on actual residue systems.

## A boundary ladder for hidden multiplicities

Let U_j be the open union of points with at least j unactivated witnesses (a union over finite j-fold cylinder intersections). Then for finite w and r≥1 the measure with W=w,D≥r is supported on {W=w}∩∂U_(w+r) and is dominated there by Haar. In particular
```
ν(x∈C, W=w, D≥r) ≤ μ(C ∩ {W=w} ∩ ∂U_(w+r)).
```
Indeed, a positive integer sampled with V≥w+r necessarily belongs to the unactivated U_(w+r), since activation only removes witnesses. Passage to the weak limit puts that joint event inside its closure, and at W=w the limiting point lies outside U_(w+r). The joint-event location marginal is bounded by μ. The usual startup boundary is the slice w=0,r=1. If every U_j has Haar-null boundary, all hidden count escape vanishes; ordinary union-boundary nullity alone addresses only the w=0 slice. The new target is to control these strata logarithmically, not to claim they are null for arbitrary CRT systems.

**Archive transfer.** [Dyadic donor repair](https://github.com/eliottcassidy2000/math/blob/bede7609a6a0d27941fcb95edd4500da379a8fbb/01-canon/theorems/THM-3343-shifted-donor-rotation-bisects-exactly-the-dyadic-annuli.md) keeps layer membership separate from repair capacity. Here using separate head and tail discounts keeps two otherwise merged marked counts distinguishable. The [truncated congruence sieve formulation](https://www.ulam.ai/research/erdos25.pdf) supplies the actual activation setting. No Gilbreath or donor theorem is invoked in the proof.
