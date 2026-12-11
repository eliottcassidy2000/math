# The grazing singular series averages to four, uniformly on the simplex scale

2026-12-11. This continues the [four-form residue calculation](kaczynski_erdos49_grazing_contact_exact_local_obstruction_20261211.md). It is a statement about the congruence weights of the actual contact addresses, not a prime asymptotic.

Write D=δ+4r, C=2(1+u) at the grazing addresses r,u≥0, 2r+u≤e, δ=1 or 3. Let S(D,C) be the singular product for p,q,(p−1)(q−1)−D,pq+C, with the factor 4 at 2 included. Then as e→∞,

    (1/#contacts) Σ_(2r+u≤e) S(D,C) = 4 + O(1/log log(e+3)).

The same asymptotic with the same relative error scale holds after multiplying by a fixed nonnegative Lipschitz function of (r/e,u/e) with nonzero integral, and dividing by its empirical weight sum. Among locally admissible contacts only, the unweighted mean is 9/2+o(1), since the exact 3-gate passes 8/9+o(1) and kills every other contact. In particular the congruence losses do not alter the macroscopic contact profile after consistent normalization.

## Proof

For any odd prime ℓ, average its normalized factor as (r,u) range over a full grid mod ℓ. Because 2,4 are units, D,C are independent uniform residues. Conditional on fixed nonzero p,q the two last forms are independent uniform, so the raw proportion over all p,q,D,C with four nonzero readings is precisely (1−1/ℓ)^4. Thus the average normalized local factor is 1, for every odd prime, including 3 and regardless of δ. The product over a finite set of odd primes has average 1 over the full (r,u)-grid mod their product by CRT.

Write z=(log(e+3))/10 and M=∏_(3≤ℓ≤z)ℓ. Chebyshev's elementary estimate θ(z)≤2z for large z gives M≪e^(1/5). In a fixed residue class (r,u) mod M the simplex contains its area divided by M² plus O(e/M+1) grid points (slice into rows of step M, or count boundary mesh boxes). With a fixed Lipschitz weight, the corresponding area is the weighted integral at scale e and the error remains O(e/M+1) by a mesh Riemann sum. Because the finite product is nonnegative and sums to M² over the residue classes, its summed error is O(eM+M²). This gives the mean 1+o(1) of the finite odd factor, with a power remainder, with or without the weight.

The omitted tail is uniformly 1+O(1/log log(e+3)) at all contacts. In fact the explicit local count gives

    |local factor −1| ≪ ℓ^(−2) + 1_(ℓ|CD)/ℓ

for ℓ>z (the D=1 case still has only an O(ℓ^(−2)) difference). Both C,D are positive and at most O(e). The number of their prime divisors >z is O(log e/log z), so their total reciprocal contribution is O(log e/(z log z)); all other tails sum O(1/z). The tail factors are positive once z≥5. If the finite product vanishes the full product does too. This proves the uniform multiplicative comparison, and the claimed results follow from the finite mean and the constant factor at 2.
