# Half the prime sum, a Gaussian correction, and one largest prime

**Theorem (cost optimized within weighted singleton stars, without the full-denominator constraint).** For the first s primes p₁<…<pₛ, write P=Σpᵢ and σ²=Σpᵢ²/4. Let C* be the least normalized exact cost among their same-sign singleton-shift stars, with a nonnegative integer center amplitude. Then
```
C* = P/2 + sqrt(2/π) σ + pₛ + o(pₛ).
```
This is not an asymptotic for the cheapest trade of full dyadic denominator. It is a sharp benchmark for that harder parity-constrained optimization.

This develops the [exact star cost and median rule](https://github.com/eliottcassidy2000/math/blob/243bb6057a9b4b0f5dba71f2d3adba9cedb5756b/research/ramanujan_mixed_prime_same_sign_star_all_dimensions_20261214.md). The atlas method is [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md): a smooth scalar median can be priced without retaining every sign mark, but a discrete denominator condition cannot be inferred from that smooth price.

## Reduction to a centered absolute moment

Choose a subset of the sheets uniformly. Let W be its prime sum and M its maximum (zero on the empty subset). The residual is R=W−M. The published exact cost of center c is
```
C(c) = P+c−2 E[min(c,R)] = P−E R+E|R−c|.
```
By the [prime number theorem](https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/), the ratio of the j-th largest prime in the bank to pₛ tends to one for each fixed j. The largest selected prime has geometrically decreasing rank from the top, so dominated convergence gives E(pₛ−M)=o(pₛ). Uniformly in c the difference between E|W−pₛ−c| and E|R−c| is bounded by this same o(pₛ). The law of W is symmetric around P/2, hence the unconstrained absolute deviation for W−pₛ is minimized at P/2−pₛ. The nearest nonnegative integer there costs only O(1) more for all sufficiently large s. Consequently
```
C* = P/2 + pₛ + E|W−P/2| + o(pₛ).
```
A routine central limit theorem would estimate the absolute moment to o(σ) only; here σ/pₛ tends to infinity, so that does not distinguish the largest-prime term.

## The stronger absolute-moment error uses a whole interval of prime sizes

Put Y=(W−P/2)/pₛ and v=σ²/pₛ². Its characteristic function is φ(u)=∏ cos(u pᵢ/(2pₛ)). For a real integrable symmetric random variable the [first absolute-moment identity](https://www.cambridge.org/core/journals/journal-of-the-australian-mathematical-society/article/formulae-for-absolute-moments/DCED57CF9328A0C38DE39C20A83A9812) gives E|Y|=(2/π)∫₀∞(1−φ(u))u⁻² du; equivalently integrate the elementary cosine identity for |x|. Compare with the centered Gaussian of variance v.

- At 0≤u≤1, log cos z=−z²/2−O(z⁴), with nonnegative quartic error in the exponent. Since Σ(pᵢ/(2pₛ))⁴≤v/4, the product difference from exp(−v u²/2) is at most C v u⁴ exp(−v u²/2). Its weighted integral is O(v⁻¹ᐟ²)=o(1).
- Fix T>1. For 1≤u≤T, a positive proportion (depending on T) of the prime weights pᵢ/pₛ lie in [1/(4T),1/(2T)] by the prime number theorem. All those cosine factors are uniformly bounded in absolute value below one, since their arguments lie in [1/(8T),1/4]. Thus φ and the Gaussian term both tend uniformly to zero on this interval.
- Above T the difference contributes at most 2/T under the u⁻² weight. Take s large first and then T large.

This proves E|Y|=sqrt(2v/π)+o(1), which is the required error o(pₛ) on the original scale. The same argument works for non-prime sequences of increasing weights if a positive proportion lie in every fixed interval used above and the selected maximum has expected deficit o(maximum). A few exceptional large weights can spoil this transfer.

## Finite parity audit, not an inference from the Gaussian

The exact residual generating polynomial is 1+Σⱼ ∏_{i<j}(1+z^{pᵢ}): choose the largest sheet of a nonempty subset, and choose any subset of its predecessors. Thus both the convex cost curve and parity can be computed from integer polynomial coefficients. In the [exact replay](https://github.com/eliottcassidy2000/math/blob/0e5ea4fc945803c77a47dc2c15db2086b17eb1f3/research/mixed_prime_singleton_star_prime_bank_gaussian_cost_replay_20261214.js) for the first s primes, 3≤s≤120, every **rightmost integer unconstrained minimizer** was within three center units of a center with full denominator; distance three occurred only at s=28 and s=35. This checks that the parity restriction can be cheap in the tested range, not that it costs o(pₛ) for all banks or even for all initial prime segments. Proving that would transfer the displayed asymptotic to the full-denominator singleton-star optimum. No unrestricted collision lower bound or conclusion about Erdős #600 follows.
