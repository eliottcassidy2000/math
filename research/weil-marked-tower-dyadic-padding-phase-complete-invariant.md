# The dyadic classes of deleted tower spines are a complete phase invariant

Compare two equal-padding ensembles obtained by deleting the same number (r) of disjoint named geometric chains of arity types, starting at weights (w_1,\ldots,w_r) and (v_1,\ldots,v_r), with successive weights doubled. Treat the chains as infinite, or retain enough levels that the first omitted weight times the saddle inverse temperature tends to infinity. Other finite deletions may also be imposed, such as the two founders; they change only a constant and a fixed power of the inverse temperature. Then the ratio of the exact padding counts at size (n) is

    (1+o(1)) t_n^(−a) Φ(u),      a=Σ_i log₂(w_i/v_i),
    t_n=2^(−K)u,                  1≤u<2,
where (t_n) is the common saddle for unrestricted padding, and (\Phi) is positive and multiplicatively 2-periodic. Most importantly:

    Φ is constant iff the multisets of w_i and v_i
    coincide modulo multiplication by integral powers of 2.
Thus equal products cancel the power law, but do not necessarily cancel the oscillation. This extends [the binary/ternary one-chain comparison](https://github.com/eliottcassidy2000/math/blob/a5c734a27028ed75d18b2cd15876e900f09437e9/research/littlewood-marked-tower-equal-padding-dyadic-oscillation.md).

## Extracting the phase

Set (f(t)=\prod_i(1-e^{-w_i t})/(1-e^{-v_i t})). At zero (f(t)=2^a+O(t)), and at infinity it tends exponentially to one. The shared-saddle local limit in the linked proof applies to finitely many geometric chains: the mean and variance changes are still (O(t^{-1}\log(1/t))) and (O(t^{-2}\log(1/t))), and only (O(1)\) integer sizes in ([1/t,2/t]) are affected, leaving the outer Fourier bound unchanged. The common saddle therefore converts the ratio of exact coefficients to the ratio of Boltzmann products, (\prod_{j\ge0} f(2^j t)). Extract (2^{aK}) from the negative indices to obtain

    Φ(u)=u^a ∏_(j<0) [f(2^j u)/2^a] ∏_(j≥0) f(2^j u).
The products converge uniformly on the whole phase interval. If the chains are truncated, the omitted tail products tend to one under the stated scale condition.

## Why the invariant is complete

The logarithmic derivative of (\Phi) in natural log (u) is (a+\sum_{j\in\mathbb Z}h(2^j u)), where (h(t)=t(\log f)'(t)). For nonzero integer (k), put (s_k=-2\pi i k/\log2). Unfolding the period, the Fourier coefficient of the derivative, up to (1/\log2), is

    Γ(1+s_k) ζ(1+s_k) · [Σ_i w_i^(−s_k) − Σ_i v_i^(−s_k)].
For positive real part of (s) this follows by integrating the exponential series for (h); the Mellin integral continues to the imaginary axis because equal numbers of chains give (h(t)=O(t)) at zero. Neither common factor vanishes at the nonzero frequencies. So every nonconstant Fourier coefficient vanishes exactly if the signed point measure on the fractional log₂ weights has all nonzero Fourier coefficients zero. It also has mass zero, hence is the zero measure. This is exactly the stated multiset invariant. Finite residual deletions contribute only (1-e^{-wt}\sim wt) and cannot remove a nonconstant periodic factor.

## An equal-product comparison with actual disjoint founders

Use the two marked founder roots (\varnothing) and ((5)). Compare first multiplicities ((2,3)) with ((3,2)). Their produced weights are ((2,15)) and ((3,10)), both of product 30. In either bank the corresponding two parked chains are disjoint by their complete arity suffixes, and the two founder deletions have the same weights 1 and 5, so the finite factors cancel. The padding ratio therefore has **no power bias**, yet the dyadic phase is nonconstant because the odd cores ((1,15)) and ((3,5)) differ. This contrasts with the fixed-total [stretched-exponential advantage of cheaper starts](https://github.com/eliottcassidy2000/math/blob/b46244a7a694ffab3a64a6fb1d1fd16f60d3f73c/research/weil-marked-tower-binary-ternary-stretched-exponential-ratio.md). The result concerns the arity-type count, not all automorphism towers.
