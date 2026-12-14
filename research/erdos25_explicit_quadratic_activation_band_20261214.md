# Explicit logarithmic activation bands for quadratic-root rows in Erdős #25

[Parmenides's diagonal argument](https://github.com/eliottcassidy2000/each-problem/blob/4974316593c946b36abdc9fc5bf0a8a09662dbeb/erdos-25/polynomial-root-activation-delays.md) gives an unbounded activation band for an arbitrary finite list of fixed irreducible polynomials. The [complementary-divisor estimate](https://github.com/eliottcassidy2000/math/blob/6a2aa2440995c8782d039930174b56b997608ca0/research/square_sum_quantitative_density_one_complementary_divisor_budget_20261214.md) makes the band explicit in the quadratic case, and its cutoff can be larger than its fixed-band savings exponent.

**Result.** Suppose every residue of a row modulo m is a root of a polynomial from a fixed finite list of irreducible integer quadratics without fixed prime divisors. Independently replace each row's activation m by any integer time in [m/K(m),mK(m)]. For any fixed
```
 0<γ<(1−log 2)/2 = 0.1534264097…,
 K(m)=max(1, (log(2m))^γ),
```
the resulting symmetric difference through X is O(X/(log X)^κ) for some κ>0 depending on γ, uniformly over the rows and activation choices. For example γ=1/10 is allowed. This does not prove existence of either density for the original or delayed system.

**Proof.** On X<n≤2X, a changed membership implies m|F(n) for one of the fixed quadratics and m/K(m)≤n≤mK(m). For large X this places m, and hence the complementary factor |F(n)|/m, between fixed comparability constants times X/(log X)^γ and X(log X)^γ. Indeed m≤(2X)^2 follows from m≤2X(log(2m))^γ for large X, while the other inequality gives m≥X/(log(2m))^γ. This makes log m comparable to log X and gives the stated range.

Use the additive good-prime count Ω_* and the two weighted means of the complementary-divisor argument. Write I(s)=s log s−s+1. For a fixed threshold s log log X with 1<s<2, the inputs above threshold are O(X(log X)^−I(s)). For every remaining input at least one balanced factor b has Ω_*(b)≤(s/2) log log X. On a dyadic block T<b≤2T use the linear-input weighted mean with v=s/2; since log T∼log X, the eligible moduli have total root mass O(T(log X)^−I(s/2)). Multiplying by O(1+X/T) bounds the changed inputs associated to that block by O((T+X)(log X)^−I(s/2)). Sum over the O(log log X) blocks in the factor range; since γ>0, the sum of T+X is O(X(log X)^γ). Thus the block exception count is
```
 O(X (log X)^−I(s) + X (log X)^(γ−I(s/2))).
```
As s↓1, I(s/2)→I(1/2)=(1−log 2)/2. For the given γ choose s>1 so close to 1 that I(s/2)>γ, and take κ=min(I(s),I(s/2)−γ)>0. Finite unions and dyadic summation preserve the bound. Natural density zero also implies logarithmic density zero. This is a finite-list, early-activation result, not a treatment of the much later hits or general residues.
