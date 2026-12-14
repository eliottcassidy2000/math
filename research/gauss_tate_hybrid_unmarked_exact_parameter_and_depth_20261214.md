# Recovering the Tate parameter from two kinds of unmarked local data

The [tame classification](https://github.com/eliottcassidy2000/math/commit/3e370b8beaefa74bcb2357021bb54444c4575f36) leaves m→p^(2j)m when the pairings are preserved and no line generator is marked. Our [comparison calculation](https://github.com/eliottcassidy2000/math/commit/fe5a3413b8c0b218492260e0186d227a2ed0bb06) also shows that without pairings the ambiguity is m→p^j m; both retain the Teichmüller unit. The joint tame and p-primary data below resolve the remaining ambiguity **even without pairings**.

**Theorem.** Over the fixed base ℚ_p, all full integral Galois modules T_ℓ(E_q), for all coefficient primes including p, determine the split Tate parameter q. No chosen frame, pointwise cyclotomic labels, or Weil pairings are needed. More economically the whole unpolarized tame family, together with just the two p-adic invariants
```
v_p(m),       log_p(u)/m          (p odd)
```
determines q=p^m ωu. At p=2 also retain the sign of the principal unit, or simply use its Kummer class at p. Any *finite* set of coefficient primes, even including p and even with pairings, remains insufficient without a size constraint.

## Why two readings suffice

For every coefficient prime the cyclotomic line in the integral rank-two representation is intrinsic: all images of g−1 lie inside it, and at least one is nonzero. At ℓ≠p one uses nontrivial tame inertia; at p one can use an element with cyclotomic character different from 1. The saturation of a nonzero image is the line. Here the quotient action is trivial. With the line and quotient scaled by units a,d, the change-of-basis equation identifies the Kummer classes precisely when [q′]=(a/d)[q] in the relevant completed Kummer group. This is an integral criterion, derived from the [Tate curve exact sequence](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf).

For ℓ≠p this forces v_ℓ(m′)=v_ℓ(m); hence m′/m=p^j. On the Teichmüller part the scalar is p^j, acting trivially, and so ω′=ω. At p, the thickness coordinate in the completed Kummer group is m∈ℤ_p. Its valuation is intrinsic under unit scaling and forces j=0. Once m′=m>0, the scalar is exactly one in ℤ_p. This fixes the principal unit because 1+pℤ_p embeds in the p-adic completion of ℚ_p×. At odd p the p-adic logarithm identifies principal units with pℤ_p; it can be read relative to the nonzero thickness coordinate without choosing the common Kummer scaling. At 2 the log loses the sign; the Kummer torsion component and the log on 1+4ℤ₂ together avoid that loss.

It is not a contradiction that each local module forgets a scale. At p an allowed scale is a p-unit. Across all the other coefficients the remaining common rational scale is a power of p. Their intersection on positive thicknesses is {1}. This is a local arithmetic version of calibrating a transition by two complementary readouts.

## Exact first p-primary depth for thickness, and unit precision after it

At odd p the cyclotomic line at level p^k is itself intrinsic: take g whose cyclotomic character is not 1 mod p; its image under g−1 is the whole line. Write b=log_p(u)/log_p(1+p)∈ℤ_p. At level p^k the unpolarized Kummer coordinates (m,b) are therefore known up to multiplication by one unit. If t=v_p(m), then the all-tame family plus the unmarked level p^(t+1) determines m exactly, because it detects the first nonzero p-digit of m. No lower level works uniformly: q and p^(p²m)ωu have the same polarized tame family and identical p-primary extensions modulo p^k for k≤t. The upper bound also works without any polarization on the tame family.

If m is held fixed and k>t, retaining pairings or forgetting them gives the same unit precision: 
```
b′ ≡ b mod p^min(k, k−t+v_p(b)).
```
Indeed any common multiplier fixing m mod p^k must be 1 mod p^(k−t). Since p is odd and k−t≥1, all those multipliers are squares too. Multiplication by this subgroup gives exactly the displayed congruence class of b mod p^k (if b≡0 mod p^k, it stays zero). Thus the exact loss of unit digits relative to depth k is max(0,t−v_p(b)), capped by k. This describes what a bounded local comparison can read, even when tame thickness has already been pinned down.

Finally, given any finite coefficient set S, choose R>1 with R≡1 modulo the product of primes in S and p. Then q and q^(R²) have different positive thicknesses but indistinguishable polarized T_ℓ for all ℓ∈S: in each Kummer group the multiplying unit R² is a square and every extension comparison is integral. Distinguishing the original q requires a nonlocal constraint on the set of coefficient primes or an external height bound. No global height result is asserted.
