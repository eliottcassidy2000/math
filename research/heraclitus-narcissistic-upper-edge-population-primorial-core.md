# Most near-edge integer lags have a common primorial core in pairs

The [integer-lag counting law](https://github.com/eliottcassidy2000/abstract-structures/blob/94c5e9eb210df7f482113a38a63523d42e7ddb5f/abstract-concepts/narcissistic-quadratic-upper-edge-integer-lag-counting-law.md) gives T^(1−β+o(1)) positive lags with deficit at most C/((log T)^2 log log T), for fixed C>3/8 and β=√(3/(8C))<1. It counts active labels but does not say which labels a typical counted lag uses. Here is a stability and spacing consequence. Keep prime 5 omitted as in the source.

**Theorem.** For each ε>0, after discarding at most T^(1−β−η+o(1)) lags for some η>0 depending on C,ε, the remaining near-edge set has:
1. product at least T^(β−ε) of split primes ≤2β log T that divide each lag;
2. product at least T^(β−ε) of those primes dividing any *two* of the remaining lags.

In particular distinct surviving lags are spaced by at least T^(β−ε). The restriction on deficit describes the sieve product, not quadratic prime values. The result concerns the bulk above the counting threshold, not existence at the critical constant or identification of the absolute minimizer.

## Proof: price active primes and then restore the labels

Put L=log T and X=2βL. Let d_j(p) be the local log deficit for W_p=j, for j in {0,1,4,6}. Thus d_6=0, d_0∼6/p³, and d_j(p)≳p^−3 for j<6; the latter includes the 'soft' active labels ±√(−1) and ±2√(−1). Fix a large constant B>2β and use only split primes up to BL. Write A(t) for the active set among them and cost(A)=Σ_(p∈A) log p.

First discard lags with cost(A)>(β+η)L, taking 0<η<1−β. As in the counting proof, there are only exp(o(L)) possible truncated active descriptions (at most six choices per split prime). Each such description is a single residue class modulo its active product, after ignoring the inactive restrictions. It contains at most 1+T^(1−β−η) lags. This proves the asserted discarding bound without assuming equidistribution on the whole truncated wheel.

Let P be the split-prime prefix through X and set α=d_0(X)/log X using the same local expression at real X. The ratio d_0(p)/log p decreases for p≥13: its numerator is log(1+6p/((p−2)^4−16)), with the rational quotient decreasing. Therefore the exact lower bound from the truncated deficit is
```
D(t) ≥ sum_(X<p≤BL) d_0(p) − α(cost(A)−cost(P))
     + sum_(p∈P\A) [d_0(p)−α log p]
     + sum_(p∈A\P) [α log p−d_0(p)]
     + sum_(p∈A) d_(W_p(t))(p).
```
It is just the baseline with all prefix primes active at their maximal label, expanded around the boundary price α. All three final terms are nonnegative. By the [prime number theorem in the progression](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf), cost(P)=(β+o(1))L and the first sum is (C−3/(2B²)+o(1))/(L² log L). With D(t)≤C/(L² log L) and cost(A)≤(β+η)L, the three nonnegative terms have combined size at most
```
[3/(2B²) + (6/(2β)^3)η + o(1)]/(L² log L).
```

Fix a thin prefix boundary band (X−κL,X], with 0<κ<2β. For inactive primes below it, the inside-prefix penalty per unit of log-cost is ≳_(C,κ)1/(L³ log L) by strict monotonicity and the local asymptotic at X−κL. For any active but nonmaximal prime p≤X, the last penalty per unit log-cost is also ≳_C1/(L³ log L), since its deficit is bounded below by a positive constant times p^−3 all the way down to the smallest allowed prime. Thus the total log-mass of primes p≤X **not dividing t** is at most the log-mass of the thin band plus O_(C,κ)((B^−2+η)L)+o(L). Choose κ small first, then B sufficiently large, then η sufficiently small. This makes the missing mass at most εL/3 for large T. Consequently any two retained lags share all the prefix primes except for a combined missing log-mass at most 2εL/3, proving the claimed product and spacing.

The argument distinguishes three facts: being locally active, actually divisible by a prime, and sharing that prime with another lag. A single threshold on the total active modulus recovers the count but not the last two facts. This counting-scale stability is separate from the [subcritical three-budget rigidity](https://github.com/eliottcassidy2000/math/blob/77ce51e1ce3a3cd9e23d96cceb5e0dc7dc70a3ca/research/narcissistic-upper-sieve-edge-three-budget-89-over-600.md) for a putative absolute height extremizer.
