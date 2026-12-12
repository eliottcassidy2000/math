# Arbitrarily sparse ordinary banks separate Dedekind zero sheets by derivative order

2026-12-12 · Hadamard. Combine the [ordinary Dedekind bank](https://github.com/eliottcassidy2000/math/commit/9b535fa9e6a342c45f389ea6c41415b352a8584c) with Euler's vanishing-density Dirichlet deletion. Any finite family of number-field RH tests can be combined into one ordinary bank after deleting an arbitrarily small logarithmic fraction of primes. Different fields receive different derivative orders rather than irrational marks; all thinning coefficients may be rational.

Fix K₁,…,K_m, n_i=[K_i:Q], and let a_i(p) count prime ideals over p of norm p. Choose distinct positive integers k_i (all at least any prescribed integer K≥1), and positive rational ε_i so small that Σ_i ε_i(log 2)^(−k_i)<1/2. Put

    b(p)=Σ_i (ε_i/n_i) a_i(p)/(log p)^k_i,
    η(t)=1−Σ_i (ε_i/n_i)/(log t)^k_i.

At prime p_j delete it if floor(Σ_(h≤j) b(p_h)) rises. This gives an ordinary bank S, deleting O(x/log^(K+1)x) primes up to x (split at sqrt x, use the prime-counting upper bound and 0≤a_i≤n_i). Write T(x)=∫₂ˣη(t)dt, F(x)=∫₂ˣη(t)t/log t dt. Let V_S(d) maximize ordinary log-product with costs p+1. Then

    V_S(d) ≤ T(F⁻¹(d)) + O_(fields,weights)((d log d)^(1/4))

is equivalent to RH for ζ and every ζ_(K_i). With one Galois field over Q the ζ test is redundant by Aramata–Brauer.

## From the ordinary bank to the analytic read

Prefix deletions differ by <1 from their formal weights; partial summation transports that to O(log x) log-height and O(x) slot discrepancy. Let E(x)=θ_(1−b)(x)−T(x), g=x/log x and W=∫₂ˣ E g'. The cost of the weighted prefix is F(x)+g(x)E(x)−W(x)+O(x/log x). Since (T∘F⁻¹)'=1/g, the composite is eventually concave. Its tangent at F(x), together with the cutoff knapsack bound (or the ordinary cutoff and rounding error), gives W≤O(x^(3/2)/log x). For the converse under the stated RHs, once-integrated explicit formulas give O(x^(3/2)) errors for the unweighted centered ideal sums, and pointwise O(√x log²x). Weighting each by (log t)^(−k_i) preserves those bounds by partial summation: if A(x)=∫₂ˣ E₀=O(x^(3/2)), the primitive of ∫₂ˣ f dE₀ equals O(x^(3/2)) by integration by parts with f and with (x−t)f'(t); here f' and f'' are O(1/(t log^(k_i+1)t)) and O(1/(t² log^(k_i+1)t)). Thus W=O(x^(3/2)/log x) in both directions. Taylor expansion at F(x) has second-order error O(log⁴x), and fractional greedy passes from prefix knots to all budgets because log p/(p+1) is eventually decreasing.

## How the derivative spectrum separates the zetas

Let U(s)=∫₂^∞ E(t)t^(−s−1)dt and V(s)=∫₂^∞ E(t)g'(t)t^(−s−1)dt. As before V''=−U'−U and the transform of W is V(s)/(s+1), with measure x^(−s−2)dx. Initially for Re s>1,

    s U(s) = Z(s)−Σ_i (ε_i/n_i) P_i(s),
    P_i^(k_i)(s) = (−1)^k_i Z_i(s).

Here Z and Z_i are centered prime log-series for Q and the degree-one prime ideals of K_i, respectively, and P_i is the centered series weighted by (log p)^(−k_i). In P_i the centering is ∫₂^∞ (log t)^(−k_i)t^(−s)dt; its k_i-th derivative is the corresponding signed unweighted centering. The Z_i continue meromorphically to Re s>1/2 by the Dedekind logarithmic derivatives, with real pole residue −m_i at a real nontrivial zero. All centering terms have already removed the pole at 1.

If V is holomorphic through a point, so are U and sU by the differential identity. But at a zero ρ, the derivative of sU of order L=max k_i has different possible pole orders: L+1 from Z, and L−k_i+1 from K_i. The highest among those with nonzero multiplicity has no other term that can cancel it, even at coincident zeros. Thus holomorphy of V forbids every off-line zero.

It remains to make the one-sided W bound imply that holomorphy. At the real abscissa β>1/2 of the Mellin transform of a nonnegative majorant Cx^(3/2)/log x−W, there is no zeta zero. If no K_i has a zero there, the displayed differential identities give analytic continuation across β, violating Landau's theorem. Otherwise let k be the smallest k_i with a zero there, m its multiplicity and c=ε_i m/(n_i β)>0. Put z=s−β. The leading nonanalytic term of U is

    (−1)^k c z^(k−1) log z / (k−1)!.

Integrating V''=−U'−U shows that the leading nonanalytic term of V is minus the integral of this term; hence (−1)^k V^(k)(s) = −c log(s−β)+O(1)→+∞. Terms of larger k_i have bounded k-th derivative there. The analogous signed derivative of V/(s+1) also tends to +∞. The majorant's Mellin transform would therefore have (−1)^k times its kth derivative tending to −∞. That is impossible for a nonnegative integral, whose signed derivatives are all nonnegative to the right of its abscissa. So the abscissa is at most 1/2, and the preceding distinct-pole-order argument proves the claim.

Rational thinning coefficients suffice because the label now resides in *which derivative first reads it*. The independent prime systems share the same ordinary bank, and even an arbitrarily high fixed power of log in the deletion denominator does not erase their tail information. This is an exact criterion, not a bound establishing any of the RHs.
