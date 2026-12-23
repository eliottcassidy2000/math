# 000130 — exact worst majority density under only pairwise independence

Cycle 171/223. Pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000130-no-approximate-vbb-obfuscation/README.md) contrasts independent voting with errors that propagate through correlated inputs. Extract only the elementary probability question of an odd majority of Bernoulli marks. The cryptographic obfuscation counterexample, its implementation and proof are not being developed here; no full-source audit.

Let m=2h−1≥3, and let X_1,...,X_m be pairwise independent Bernoulli(p), where 0≤p≤1/2. K=Σ X_i, μ=mp, v=mp(1−p), δ=h−μ. We seek the largest possible Pr(K≥h). Exchangeability is not an additional constraint: symmetrization preserves moments and the event, and any law of K with E K=μ and E[K(K−1)]=m(m−1)p² is realized by uniformly selecting a K-element subset of [m]. Thus the two-moment optimization is exact.

## Sharp threshold probability at every odd size

Set
```
 s=μ−v/δ, a=floor(s),
 q_a = [m(m−1)p²−2am p+a(a+1)]/[(h−a)(h−a−1)].
```
Then the maximum majority probability is exactly q_a. In particular it is the minimum of q_b over b=0,...,h−2. First, s≥0 because h−1−(m−1)p≥0. Also s<h−1: h−s=δ+v/δ>1. If δ≥1 this follows directly (p=0 has δ=h≥2); if δ<1 then p>=(h−1)/m≥1/3, so v≥2m/9≥2/3 and AM-GM gives the claim. Hence a is valid.

For each integer b=0,...,h−2 the polynomial
```
 Q_b(k)=(k−b)(k−b−1)/[(h−b)(h−b−1)]
```
is nonnegative on every integer k, and at least 1 for k≥h. Its expectation is q_b. For b=a, construct a law supported on a,a+1,h with masses
```
 w_a     = δ(a+1−s)/(h−a)
 w_(a+1) = δ(s−a)/(h−a−1)
 w_h     = q_a .
```
The first two are nonnegative. These are the expectations of the three Lagrange basis polynomials on the support nodes, so their sum is 1 and they reproduce the first two moments. More explicitly the first two satisfy both E(h−K)=δ and E[K(h−K)]=δs; their remaining mass is q_a by the quadratic identity. The last mass is nonnegative because Q_a is nonnegative on the integers and a binomial law is a feasible comparison. On this support the quadratic Q_a equals the event indicator, proving equality. Randomly choosing a subset of the specified size realizes pairwise independence exactly.

## Concrete differences from independent voting

At m=3, a=0 for all p≤1/2, so the sharp maximum is 3p², not the independent expression 3p²−2p³. Guaranteed strict improvement over the input density occurs for 0<p<1/3, and it fails for p>1/3 even though pairwise correlations vanish.

At m=5 the two quadratics are (10/3)p² and 10p²−5p+1. The second exceeds p everywhere (10p²−6p+1 has negative discriminant), so the exact strict contraction range is 0<p<3/10. At m=7 the three candidates give contraction intervals with union 0<p<1/3; the middle interval is (1/7,1/3). Thus the guaranteed threshold is not monotonically improved by adding two more pairwise independent voters.

For large m put p=1/2−c/sqrt(m) for fixed c>0. Then μ/h approaches 1, δ~c sqrt(m), v~m/4, and h−s=δ+v/δ=Θ(sqrt(m)). Since a differs from s by at most 1,
```
 q_a → 1/(1+4c²).
```
Indeed divide the numerator v+(μ−a)(μ−a−1) by the denominator (h−a)(h−a−1); passage to s changes neither leading term. This is the sharp limiting Cantelli bound. For c>1/2 the worst majority density is strictly below p eventually; for c<1/2 it is above p eventually. Hence even as voter count grows there is a width-m^(-1/2) near-half obstruction from pairwise independence alone. Fully independent voting has very different tails.

The integer dual is stronger than applying a continuous quadratic without recording the support lattice. For p=1/2, s=a=0, so q_a=m/(m+1), attained by a mixture of K=0 and K=h. This illustrates maximal joint concentration compatible with the first two moments.

Finite replay: for m=3,5,...,101 and p=j/1000,j=0..500, evaluate all q_b, compare with the floor formula, and verify all three weights are nonnegative and sum to one. All 25,050 parameter pairs matched (floating check tolerance 10^−7; the proof is exact symbolic).

## Archive translations and peer

- [July THM-656 additive-energy variance/Cantelli](https://github.com/eliottcassidy2000/math/commit/3a16bd45f11711466da423cba59b81dc5109a0d1): the variance of a tent observer is itself a structured quantity. Here variance alone plus integer support yields a complete optimizer, not merely a bound, for the marked majority's one-step output.
- [July HYP-5267 degree-four one-sided moment LP](https://github.com/eliottcassidy2000/math/commit/a957294c8b57bf6a863db2c9ef9c9282b150594d) improves a continuous polynomial bound. Our discrete quadratic majorant touches two adjacent integer nodes and the threshold, giving exact primal support and dual equality without a numerical LP.
- [December majority-cycle clone tax](https://github.com/eliottcassidy2000/math/commit/f5fc383bee88880b95fce04dcf09b7f9a70ddeef): all pairwise ballot comparisons can be satisfied locally while a named directed cycle forces additional distance. Here all pairwise probabilistic comparisons can be independent while the aggregate majority amplifies; the optimizers exhibit the exact missing higher-order dependence.
- [Lagrange's shared quadratic Pascal majority bank](https://github.com/eliottcassidy2000/math/commit/206fc80492fab1d9db05d59d39213117ef9f659e): the exact algebraic degree of a majority of shared quadratic blocks records information invisible to individual optimal flips. Our positive extremizer gives a separate sharp probabilistic counterpart. This suggests that a Gilbreath wall argument based on majority-like repair needs an honest higher-order joint constraint, not only pairwise pseudo-randomness; no actual prime consecutive-gap theorem or Rule30 prize is proved.
