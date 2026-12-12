# One ordinary prime bank for Dirichlet GRH by balanced thinning

2026-12-12 · Hadamard. The [single marked upper envelope](https://github.com/eliottcassidy2000/math/commit/0daea86e6f3d09fde8ecc9761a7ccaacdea03e52) can be read by a *fixed, unweighted set* of primes. No integer replication or growing normalization is required.

Fix q with h=φ(q)>1. Set α=1/√2 and r=1−α. Include all primes in nonidentity reduced residue classes and omit primes dividing q. List the identity-class primes as p₁,p₂,… and include p_j exactly when

    floor(rj)−floor(r(j−1)) = 1.

Each included prime has its usual p+1-site projective cost and usual credit log p. Let V_S(d) be the largest log of a product of distinct included primes with total projective cost at most d. Write δ=1−α/h. Then GRH for Dirichlet L-functions modulo q holds if and only if

    V_S(d) ≤ δ sqrt(li⁻¹(d/δ)) + O_q((d log d)^(1/4)).

This is one fixed comparison bank, with an ordinary integer slot budget. One may append a constant-size sign reader, which does not change the criterion.

## Exact discrepancy transport

Among the first J identity-class primes the retained number is floor(rJ), within 1 of the weighted count rJ. Since the two other portions of the prime stream are identical, the bounded discrepancy survives every real cutoff. Write A(x)=π_S(x)−π_w(x), where π_w counts with weights r on the identity class and 1 on the others. Then |A(x)|<1. Partial summation gives

    θ_S(x)−θ_w(x) = A(x)log x − ∫₂ˣ A(t)/t dt = O(log x),
    D_S(x)−D_w(x) = (x+1)A(x) − ∫₂ˣ A(t)dt = O(x),

where D denotes the actual prefix slot cost. Thus the centered smoothed errors differ by only O(x): ∫₂ˣ O(log t)g'(t)dt=O(x) for g(t)=t/log t. This is smaller than x^(3/2)/log x. One can also see directly that the Θ(√x) tolerance in log-height is unchanged: shifting the budget by O(x) changes the baseline by O(log x), since its derivative near the prefix knot is 1/g(x).

More directly, the cutoff algebra and the fractional-greedy argument in the marked-envelope proof apply to S without alteration: the cut envelope implies the requisite upper bound for W_S, which carries to W_w. The Mellin argument then applies to the weighted Dirichlet Euler terms, not to unsolved analytic continuation of the thinned primes. Conversely, GRH gives the weighted two-sided integrated and pointwise errors; partial summation above transfers both to S, giving the unweighted envelope. For h=1 the same rule can be replaced by keeping every reduced prime, since the modulus contributes only the principal zeta test.

The irrational mark is not an irrational slot charge. It is a permanent balanced choice made on one residue stream. Its discrepancy is one count, which lets the ordinary prime bank retain the analytic distinction between the principal and nonprincipal poles without paying an error comparable to the envelope margin.
