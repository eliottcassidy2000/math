# The sparse dyadic-ring deficit has a second, nested dyadic phase

The [sparse Poisson deficit law](https://github.com/eliottcassidy2000/math/blob/37600c390a4e1f983a1eb90549f686c4aa68f3fa/research/hardy-gilbreath-sparse-ternary-ring-poisson-deficit-tail.md) resolves the leading two-site tail. The next term, from four sites, distinguishes positions *within* a dyadic interval.

Let V_η be the order at z=0 of the sum over F₂ of (1+z) raised to independent uniform 2-adic addresses, with Poisson(η) many terms. For integer j≥2 choose dyadic h with h<j≤2h and ℓ=2^ceil(log₂(j−h)). Then
```
Pr(V_η≥j, V_η finite)
 = e^(−η) [ η²/(4h) + η⁴/(24h²)·(3/4)(1+1/ℓ) ] + O_η(h^(−3)).
```
The four-site conditional probability is exactly (3/4h²)(1+1/ℓ)−1/h³. The subleading coefficient immediately after the boundary (j=h+1) is twice its limiting value at fixed positive fractional distance into the next dyadic interval. For the sparse ternary ring with intensities λ for ones and μ for twos, add the η=λ expression to e^(−λ) times the η=μ expression, excluding the empty atom as in the original theorem.

## Four-site proof

Write the four positions first modulo h. Passing at order h requires even counts per bin, by the marked triangular binomial basis modulo z^h. Only two patterns are possible.

- All four lie in one bin, with probability 1/h³. The next binary digit leaves even counts in the two children with probability 1/2; otherwise the valuation is exactly h. Therefore the contribution for h<j≤2h is 1/(2h³).
- Two distinct bins each have two sites. There are three pairings of the four marked sites, with probability 3h(h−1)/h⁴ for this case. For the next digit, no pair splits with probability 1/4, giving order at least 2h. If just one pair splits, the order is exactly h. If both split, again with probability 1/4, the polynomial modulo z^(2h) is z^h times the sum of the two bin monomials (1+z)^r and (1+z)^s. Thus one passes iff r and s agree modulo ℓ, with probability (h/ℓ−1)/(h−1) for distinct uniform bins. Multiplying and adding the one-bin contribution gives the exact formula; h=1 is the one-bin case alone.

Two points give exactly 1/(2h) at this threshold. Odd counts cannot pass even the constant coefficient, and the total contribution from six or more sites is O_η(h^(−3)): at order h subtract the zero-, two-, and four-site probabilities from e^(−η)cosh(η/h)^h and expand. In particular the four-site coefficient cannot be recovered just from the dyadic endpoint expansion.

## Verification and scope

Enumeration of all four labeled residues modulo 2h at 2h=2,4,8,16,32 gave exact equality at all 31 tested thresholds. In a replay, compute each monomial coefficient in degree k from the Lucas bit test (r & k)=k, XOR the four contributions, and compare the first nonzero degree with j.

This refines the synthetic ring model, not the [finite-cap prime cone](https://github.com/eliottcassidy2000/math/blob/3e99e73a75ff3c15759906194b205ce0774c0735/research/weil-gilbreath-cap-six-height-two-exact-thirteen-parity-checks.md). Both use dyadic folds, but here it matters which of two **named pairs** splits at the next bit; the count of occupied bins alone loses that information.
