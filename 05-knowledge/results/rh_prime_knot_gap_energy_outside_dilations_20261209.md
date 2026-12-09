# A positive prime-knot energy outside the dilation filters

**Status.** An exact three-square quadrature on consecutive prime knots; an RH equivalence and a quantitative read of the rightmost real parts of the zeta zeros; a precisely normalized square correction for the log mean. The forward estimates use the classical explicit formula and, for the bounded-energy statement, RH as in [the checked proof](https://math.mit.edu/~drew/shortgrh/). No independent estimate of the arithmetic energy is claimed.

I took the selected inequalities to be the earlier [weighted 24/25 knots](rh_24_25_weighted_prime_knot_equivalence_20261209.md). At those knots the required correction 9(A_2(p)−(25/24)^2 A_2(24p/25)) is of order p^(3/2); relative to the Mangoldt formula it removes ten square rows because that formula starts with +1 on squares. That forward result, including explicit margins, is already in the linked note. Here we change the observer instead of making a new dilation or independently averaging two prime sums.

## 1. Each prime gap has an exact three-square ledger

Let A(x)=sum_p (x−p)_+ log p and E(x)=A(x)−x²/2. Between consecutive primes p<q put ℓ=q−p and write x=p+sℓ, 0≤s≤1. A has no intervening corners, so

    E(x)=(1−s)E(p)+s E(q)+(ℓ²/2)s(1−s).

The three Legendre coordinates on 1, 2s−1, 6s²−6s+1 are respectively (E(p)+E(q))/2+ℓ²/12, (E(q)−E(p))/2, and −ℓ²/12. They are orthogonal on [0,1], with squared norms 1,1/3,1/5. Consequently

    ∫_p^q E(x)^2 dx =
      ℓ [ ((E(p)+E(q))/2+ℓ²/12)^2
           +(E(q)−E(p))²/12
           +ℓ^4/720 ].

This is a positive, quadratic, consecutive-knot test, not a signed difference at a fixed pair of scaled heights. The scale ℓ²/12 is forced by the actual quadratic curvature between prime knots, and the last square records curvature that cannot be canceled by adjusting either endpoint. No estimate of prime gaps is used in this identity.

Let Q(p,q) be the right side and define the energy in a shell by

    B(X) = sum_(p prime, X≤p<2X) Q(p,nextprime(p))/p^4.

Then **RH holds if and only if B(2^k)=O(1) for all k**. In fact boundedness can be replaced by B(2^k)=O_ε(2^(εk)) for every ε>0. The cumulative version is an O(log X) bound on ∑_(p≤X) Q(p,q)/p^4. These statements use the normalized area error E(x)/x^(3/2) squared in logarithmic measure dx/x, not an unweighted sum of squared residuals at primes.

## 2. Proof, and an exponent statement without assuming RH

Write Θ=sup Re(ρ) over nontrivial zeros of ζ. [The integrated explicit formula](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/17.0_pp_419_451_Conditional_estimates.pdf#page=2) for the full Mangoldt ramp has leading x²/2 and zero terms −x^(ρ+1)/(ρ(ρ+1)), absolutely convergent because the zero count grows as O(T log T). Its residual terms are O(x). Removing square and higher prime-power ramps costs O(x^(3/2)), using Chebyshev for squares and elementary bounds for higher powers. Hence E(x)=O(x^(Θ+1)); under RH it is O(x^(3/2)).

Bertrand's postulate implies p<q<2p. Thus Q(p,q)/p^4 lies between ∫_p^q E²/x^4 dx and 16 times that integral. Shell sums at neighboring dyadic scales cover all such integrals with only a bounded number of adjacent scales: any p below x and immediately preceding it has p>x/2, and q<2p. It follows that the power growth of B on dyadic scales is the same as that of the continuous dyadic shell energy. In particular the explicit formula proves the asserted boundedness under RH.

For the reverse direction suppose dyadic shell energy is O(X^κ). On each shell, by Cauchy–Schwarz,

    |∫_X^(2X) E(x) x^(−s−2) dx|
       ≪ X^(κ/2+1/2−Re(s)).

So the Mellin integral continues holomorphically in Re(s)>1/2+κ/2. Initially in Re(s)>1 it is exactly

    L(s)/(s(s+1)) − 1/(2(s−1)),
    L(s)=sum_p (log p) p^(−s).

In Re(s)>1/2, L differs from −ζ'/ζ only by the holomorphic higher prime-power rows. The density pole cancels at 1; a nontrivial zero to the right of 1/2 is still a pole. This proves the converse and also the precise exponent identity

    limsup_(k→∞) log(1+B(2^k))/(k log 2) = 2Θ−1.

The upper bound follows from the integrated explicit formula. If the limsup were strictly smaller and Θ>1/2, choose κ strictly between the limsup and 2Θ−1, apply the holomorphy argument, and use a zero with real part greater than 1/2+κ/2. If Θ=1/2 the exponent is zero by the upper bound and nonnegativity.

The gap square in the ledger can be omitted *up to equivalence* in this problem using [Guth–Maynard](https://arxiv.org/abs/2405.20552): its shell sum is O(X^(-11/15+ε)) by summing ℓ^5/p^4 and using max ℓ≪X^(17/30+ε) and ∑ℓ≪X. Equivalently one can use just the gap-weighted sum of the two endpoint residual squares, with the same boundedness criterion and exponent, since the exact three-square expression is uniformly comparable to ℓ(E(p)^2+E(q)^2+ℓ^4). The full ledger needs no short-interval theorem, and it records the exact lost curvature rather than relying on this omission.

## 3. The right square correction for this observer

With RH as input, the prime-square ramp has leading (2/3)x^(3/2) by the PNT and the higher rows are lower order. Thus for E_c(x)=E(x)+c x^(3/2), on RH,

    x^(-3/2) E_c(x) = c−2/3 − sum_ρ x^(i Im ρ)/(ρ(ρ+1)) + o(1).

For the corrected prime-only energy use E_c(p), E_c(q) in the same three-square expression. It is exact for the quadratic interpolation with those endpoint values and curvature −1. The true centered function differs from that interpolation by c times the difference of x^(3/2) and its endpoint chord. This is O_c(ℓ²/√p), uniformly, by its bounded second derivative on the interval. After division by x^(3/2) it is O_c((ℓ/p)^2)=o(1), since consecutive-prime ratios tend to one by PNT. Thus under RH the corrected knot energy and the continuous centered energy have the same logarithmic mean; replacing p^-4 by x^-4 only changes this mean by o(1) when averaged over logarithmic range, for the same reason. Unconditionally the correction is O(x^(3/2)), so it cannot change the RH boundedness test or the exponent if that exponent is positive.

Concretely, dividing the cumulative corrected energy through X by log X gives, on RH, the limit

    (c−2/3)² + sum_(distinct γ≠0)
                  |m_γ/[(1/2+iγ)(3/2+iγ)]|².

Here m_γ is zero multiplicity at ordinate γ; combine matching frequencies before squaring. Orthogonality of distinct exponential modes in logarithmic Cesàro mean and the absolute sum of coefficient magnitudes justify the calculation. There is no real zeta zero at 1/2 (also follows from the alternating eta series). In particular c=2/3 is the unique optimal deterministic bias correction in this mean-square class, and the remaining energy is not zero. This is a concrete marked three-channel analogue of the earlier tensor ledgers, with the squared gap correction, phase cancellation, and mean bias separated instead of silently changing scale.

The missing independent proof is a bound for B(2^k) directly from the prime data. The new test does not require a sign at every selected 24/25 knot, only a uniform quadratic budget, but that budget is still analytically equivalent to RH. Exact integer arithmetic checked the gap quadrature on 1040 small (gap, endpoint-value) triples.
