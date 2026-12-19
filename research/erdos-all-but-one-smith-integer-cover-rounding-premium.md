# Exact grid-cover premium for rounding the all-but-one menu

[Hadamard's neutral-repair theorem](https://github.com/eliottcassidy2000/math/blob/6bb5f0c23b9fe382500d4b3a88877b67442a61b2/research/erdos-all-but-one-smith-denominator-price-neutral-repair.md) finds the only price-neutral added column. [Euler's rounded-fill result](https://github.com/eliottcassidy2000/math/blob/17966a9e63ba3a3891c18d9e268f8dca246b4f0e/research/erdos-all-but-one-smith-cheapest-rounded-repair.md) gives the premium among exact fills. Here **covers with surplus** get the same optimum when the rounded price is small, and the old menu's much larger integer rounding cost has an exact formula.

Use n=D+1 distinct odd primes p_i, r=∏p_i, costs c_i=r+p_i, old columns all-ones except at row i, and scaled integer demands B_i=L/(p_i−1). Write
```
S=ΣB_i, T*=S/D, C=(r+Σp_i)/D, η_i=C−p_i,
e=S mod D, δ=D ceil(T*)−S.
```
Assume T*>max B_i (the strictly positive old optimum). Prices below are excess above that fractional optimum in the **scaled** problem. The old dual prices η_i are positive.

## Without an added column: exact integer cover

For old integer masses z_i with total T, surplus at row i is σ_i=T−z_i−B_i. Feasibility requires T≥ceil(T*) (and T≥max B_i). At the smallest admissible total T₀=ceil(T*), the surpluses have sum δ and upper bounds T₀−B_i. They always fit, since the sum of the capacities is δ+T₀. Any such cover has premium ∑η_i σ_i by duality. Hence at T₀ spend surplus capacity first at the largest prime (cheapest η), then at the next largest, and so forth until δ is spent.

Larger T cannot improve the answer. It adds at least D surplus units, and even if all were charged at η_min=C−p_max, their extra cost Dη_min exceeds the worst spread among the first δ surplus units, δ(p_max−p_min). Indeed Dη_min=r+Σp_i−D p_max and r/p_max is the product of D distinct odd primes, hence exceeds 2D−1. This proves the exact greedy premium. If the largest-prime capacity covers δ, it is simply δ(C−p_max).

## With an upward repair: covers, not just fills

Add the cheapest full-coverage remainder s≥C coprime to r, and optionally all other nonnegative-reduced-price remainders. If
```
e(s−C) < C−2p_max,
```
then the best integer cover has **zero surplus and excess exactly e(s−C)**. Indeed the dual objective gap charges every positive surplus by at least η_min, while every positive mass of a column missing two or more rows costs reduced price at least C−2p_max. Either one would already exceed the candidate. A column missing exactly one row is a duplicate support costing at least the old prime column, so may be discarded. Only old columns and upward full columns remain, and the least possible total full-column mass in a nonnegative integral exact fill is e. To see feasibility, take W=floor(S/D)≥max B_i, set old masses W−B_i and add e units on the new column. Their effective coverage is W−(W−B_i)=B_i because old mass sums to W−e. This is the cheapest cover even when surplus is allowed.

## Uniform near-neutral repair despite the mod-four obstruction

For every D divisible by four, choose all n primes ≡−1 mod D. Then r+Σp_i≡−2 mod D, so s=ceil C=(r+Σp_i+2)/D and the price step is exactly 2/D. These progressions also force gcd(S,D)=1: at odd primes dividing D the normalized B_i are equal nonzero units mod that prime, and at 2 they are all odd. Thus the old mass denominator remains exactly D.

Choose the primes arbitrarily large in close relative bands, with D in a low band and one in a slightly higher band as in Hadamard's construction. Make the low band sufficiently narrow that each low prime lies a fixed proportion below the overall mean, and the high prime lies above it. Then the ratios (Σ_(j≠i)p_j+2)/p_i are close enough to D to admit no other integer value, and the separated bands exclude exactly D even after adding 2. Since p_i>D this proves gcd(s,r)=1. The old primal stays strictly positive by closeness, and the displayed small-price condition holds for all sufficiently large such primes. The [prime number theorem in fixed arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html) supplies the bands. The repair premium is exactly **2e/D < 2**, even though the unaugmented integer premium grows with the bank.

Example D=4: primes 103,107,127,131,139 give L=169721370, S=7147489, e=1, C=6371634252.5, and admissible s=6371634253. The old menu pays 19114902340.5 above its fractional optimum. One upward full column instead gives the exact minimum *cover* premium 1/2. These are scaled comparison prices, not logarithmic height or integer-start realizations.

The [forced denominator in crossing menus](https://github.com/eliottcassidy2000/math/blob/82d06c10c7c4dd43c02f77dd1493a1464dea3d7a/research/erdos-higher-full-crossing-channel-optimal-grid-unbounded.md) motivates measuring the old grid price; the [laminar half-grid](https://github.com/eliottcassidy2000/math/blob/59e542f8a1a3fb9b59014ca1ac8768ecee55ee8b/research/erdos-higher-full-laminar-overlaps-half-grid-ramification.md) contrasts with this non-laminar obstruction; the [weighted odd split](https://github.com/eliottcassidy2000/math/blob/86309735e15b8d9d8c90677bb7223b09fa7b557a/research/gauss-erdos-odd-overlap-uneven-two-prime-channel-threshold.md) is another place where the cheapest marginal coordinate can differ from equal splitting. None of these formal integer covers resolves the all-start powerful-part bounds.
