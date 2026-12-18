# Rare doubling has an all-orders flat correction

Replace fair bits in the [subtract-one/double first-hit process](https://github.com/eliottcassidy2000/math/blob/a8bb051e21ac74f0babd73750695724561271a6f/research/gilbreath-prefix-lacunary-dominant-root-and-fair-hit-tail.md) by a probability p of doubling and u=1−p of subtracting. For each 0<p<1 the probability of eventually hitting zero but not by step m has one dominant exponential factor λ(p)^m, with u<λ(p)<1. As p↓0 it satisfies
```
λ(p) = 1−p/2 + O_N(p^N)     for every fixed N.
```
Thus every algebraic-order correction to the half-rate vanishes. The correction is not identically zero: at p=1/2 the bracketed fair factor is about 0.741073110523, not 0.75. This is a claim about the synthetic integer automaton.

## Biased first-hit series and its first pole

Put y=uz and β=p/u. The counting recurrence becomes H_n=yH_(n−1)+βyH_(2n). As in the [unweighted lacunary proof](https://github.com/eliottcassidy2000/math/blob/46b3f0aa2af5d540ebc4ce051109910d4e96db11/research/gilbreath-prefix-first-hit-lacunary-series.md), its solution is y^n Ψ(y^n)/Ψ(1), where the coefficient recursion for Ψ at degrees j_k=2^k−1 multiplies each previous coefficient by −β y^(j_k+1)/(1−y^j_k). Consequently the pole is at the smallest positive zero of
```
F(y,β) = 1 + Σ_(k≥1) ∏_(h=1)^k [−β y^(j_h+1)/(1−y^j_h)].
```
A finite return core has growth strictly above u: from state a, first double to 2a, subtract to any b in {a+1,…,2a}, double to 2b, then subtract to a. These are a distinct first-return words with total generating weight aβ² at z=1/u. Choose aβ²>1. The core Perron bound thus crosses before z=1/u. Use the same weighted tail elimination as in the [Bayes pole proof](https://github.com/eliottcassidy2000/math/blob/a5e308a74d4ebed49ae5d77ae3283f0f9e311bda/research/gilbreath-switching-prefix-bayes-exact-exponential-rate.md), choosing the weight q^n with u/λ_core<q<1 and taking the core sufficiently large that u/q+p q^(N+1)<λ_core. This gives a simple dominant pole, positive residue and no other on its circle (the lengths 2 and 5 still occur). The probability generating function at z=1 is at most one, ruling out λ≥1 by positivity of the residue. There is no canceled denominator zero before the first pole: at any such y<1 the numerator for large starting n is nonzero since Ψ(y^n)→1.

## Every Taylor coefficient cancels at the nominal rate

At λ₀=1−p/2 we have y=u/λ₀ and β=2(1−y)/y. Write y=e^(−s) and d_k=∏_(h=1)^k j_h. Then
```
F(y,β) = Σ_(k≥0) (-2)^k/d_k · Π_(h=1)^k r_(j_h)(s),
r_j(s)=j(1−e^(−s))/(e^(js)−1).
```
Set L(t)=log(t/(e^t−1)). The logarithm of the factor product is
```
−k s + Σ_(h=1)^k [L(j_h s)−L(s)].
```
The linear coefficient is −(2^k−1). The function L(t)+t/2 is even near 0. At every higher even order the coefficient is a constant times Σ_(h=1)^k (j_h^(2m)−1), which is polynomial in 2^k: the constant term in (2^h−1)^(2m) cancels and the remaining geometric sums are polynomials. Exponentiation shows that the coefficient at each order in the factor product is polynomial in 2^k. Therefore each coefficient of F is a linear combination of
```
Σ_(k≥0) (-2^(b+1))^k/d_k = ∏_(j≥1) (1−2^(b+1)/2^j) = 0,   b=0,1,… .
```
The product identity follows by comparing coefficients in P(x)=(1−x/2)P(x/2). All derivatives may be passed through the sum on a right neighborhood of zero: r_j is the ratio of ∫_0^1 exp(−st)dt to ∫_0^1 exp(jst)dt, takes values at most one, and its m-th logarithmic derivative is bounded by a constant depending on m times j^m (differentiate the tilted bounded moments). Product derivatives grow at most as O_m(2^(km)), dominated by d_k. Thus F at the nominal rate is O_N(s^N) for every N.

Finally set w=β/(1−y). For w near 2 and β→0, the denominator and its first w-derivative converge locally uniformly to P(w)=∏_(j≥1)(1−w/2^j); the termwise factors are w/j_h times a factor bounded by 1 with uniformly controlled derivatives. P has its first positive simple zero at w=2. For small w no earlier zero escapes the limit (the absolute sum of nonconstant terms is less than one uniformly for sufficiently small w). Thus the true first root has derivative bounded away from zero in w and is near 2. The nominal w=2/y is already superpolynomially close by the preceding cancellation and the mean value theorem. Converting back from w to λ preserves that bound.

The lacunary indices and the first-pole mechanism are the same as for fair prefixes. The new phenomenon comes from the rare-doubling weights: the entire power series at the candidate rate is canceled by dyadic product zeros, not by a finite-order fit.
