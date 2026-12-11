# The seven-color orientation has exactly one leading deep-fiber TV crossover

**PROVED** (for the first orientation-sensitive deep-fiber correction).
In the [lifted prime-power simplex](hadamard_collatz_full_unit_early_color_minimizers_20261211.md),
take a seven-clock base with three distinct nonpositive correlations
r1,r2,r3 of sum −1/2. Compare it to a reflection of these correlations.
They have identical likelihood variance at every signal. For large
numbers of independent fibers the first correction that distinguishes
their TV distances changes sign at **exactly one positive energy**,
for every fixed reflected pair. This sharpens the two-end reversal test.
It does not assert uniqueness of a zero of the finite-depth TV
difference, or an all-window optimizer among all allocations.

## 1. Reduce the orientation comparison to one symmetric function

Write t=2λ, E=exp(t), (x,y,z)=exp(t(r1,r2,r3)), u=xyz,
s1=x+y+z and s2=xy+yz+zx. Let M_j, M_j' be the two raw j-th
moments of one seven-rotation likelihood, and Δ denote their difference.
For B independent fibers, put v=M_2−1=M_2'−1. The
[deep-fiber Fourier integral](hadamard_collatz_deep_prime_power_lift_all_signal_optimizers_20261211.md)
expanded through order B^-1 gives

    sqrt(B) TV = sqrt(v/(2π)) [
        1 + (κ3²/v³ − κ4/v²)/(24B) + o(B^-1) ].

Here κ3,κ4 are cumulants of one fiber. Briefly, standardize that
fiber to mean zero and variance one and expand its characteristic
function at t'/sqrt(B). In the real part of the normalized sum's
characteristic function the B^-1 terms are
exp(−t'²/2)[(κ4/v²)t'^4/24 − (κ3²/v³)t'^6/72].
The imaginary cubic cannot enter the absolute-value integral.
Integrate the difference from exp(−t'²/2) against
−(2/π) dt'/t'² to obtain the expression. This termwise expansion is
valid at every fixed positive energy: all fiber moments are finite,
and the distribution is absolutely continuous. To see the latter,
condition on all but one Gaussian coordinate on which a rotated
mean is nonzero; the remaining sum of exponentials is strictly
convex in that coordinate, and has at most two monotone pieces.
The characteristic function therefore tends to zero at infinity.
The outer region after a fixed cutoff in the one-fiber frequency
contributes exponentially little, and the Gaussian bound near zero
dominates truncation of the cumulant expansion. This is an
asymptotic statement in B at fixed energy, not a simultaneous limit.

The signed difference of the first corrections has the sign of

    ΔM3 · [M_3+M_3'−2 M_2 − (M_2−1) (ΔM4/ΔM3)].

This follows from κ3=M_3−3M_2+2 and
Δκ4=ΔM4−4ΔM3. The identities from the seven-position census are

    M_2 = (E+2s1)/7,
    49(M_3+M_3') = 2E³+12E(s1²−2s2)+6s1s2+6u,
    ΔM4/ΔM3 = [2E(s1²+s2)+4u]/7.

The ΔM3 term is a nonzero signed multiple of the Vandermonde
in x,y,z, so its sign is fixed for t>0. The census uses ordered
tuples (i1,...,ij) in Z/7; its monomial is the product of the
correlation factors for the binom(j,2) position pairs, using E for
a coincidence and x,y,z at distances 1,2,3. Divide by 7^j.
In particular the reflected-census difference at j=3 is
42(x²y+y²z+z²x−x²z−z²y−y²x) before division.
At j=4 the difference is this polynomial times
2E(s1²+s2)+4u, before division. The latter is an exact identity
between four-variable integer polynomials, not a numerical moment fit.

Thus the orientation crossing is the zero of the symmetric function

    P(t) = 2E³+12E(s1²−2s2)+6s1s2+6u −14(E+2s1)
            − (E+2s1−7)[2E(s1²+s2)+4u].

The sign of the correction difference is sign(ΔM3 · P(t)).

## 2. A one-sign-change Taylor certificate on the whole simplex

Put a_i=−r_i (so a_i≥0, Σa_i=1/2), and let e2,e3 be the elementary
symmetric functions of the three numbers 2a_i, which sum to 1.
Use w=t/2 just for the following derivatives. Expanding the displayed
P using Newton sums gives P(0)=P'(0)=P''(0)=0, and

    d³P/dw³ at 0 = −264 + 12e2 − 36e3,
    d⁴P/dw⁴ at 0 = −240 + 672e2 − 1200e3 − 240e2²,
    d⁵P/dw⁵ at 0 = 3480 + 8180e2 − 1300e3 − 1700e2² − 1380e2e3.

The first two displayed derivatives are strictly negative and the
last strictly positive, using 0≤e2≤1/3 and 0≤e3≤1/27.
For example, generate the derivatives of s1(w) from the Newton
powers of the 2a_i with alternating signs; those of s2(w) are the
powers of −(1−2a_i). E(w)=exp(2w) and u(w)=exp(−w), and multiplying
derivative lists uses the binomial convolution.

For every derivative order k≥6, return to t and expand with T=s1²+s2:

    P = 2E³ − 2E²T
        + E[12(s1²−2s2)+14T−4s1T−4u−14]
        + 6s1s2+34u−28s1−8s1u.

The positive E terms have nonnegative exponents. From 2E³ get 2·3^k.
The magnitude of the adverse 2E²T contribution is at most

    10·2^k + 12·(3/2)^k + 2.

Indeed its derivative is a sum with positive coefficients of
(2−a_i−a_j)^k, convex on the nonnegative simplex, maximized
at a vertex (1/2,0,0); at that vertex the displayed coefficient
counts are exact. All other terms that can have a negative
k-th derivative cost at most 240+118·2^(−k): the terms
−4E s1T, −4Eu, −14E, −8s1u and potentially +6s1s2 have
absolute exponent at most 1 and total coefficient mass 240;
−28s1 and potentially +34u have absolute exponent at most 1/2
and total mass 118. The upper bound for the adverse sum is
strictly below 2·3^k at k=6, and each ratio to 3^k decreases
afterward. Hence every derivative of order k≥5 is positive.

It follows that P(t)/t⁴ is strictly increasing for t>0:
the cubic term contributes a negative constant divided by t,
the quartic term is a negative constant, and all following terms
are positive powers with positive coefficients. It goes from
−∞ to +∞. Its single zero is simple. Thus every nontrivial
reflection has one threshold at this order; there is no sequence
of repeated re-crossings in the first deep-fiber correction.

## Exact example

For (r1,r2,r3)=(−1,−2,−3)/12 and the reflection (−1,−3,−2)/12,
the threshold is λ≈0.5640191219. Put X=exp(−t/12) and substitute
(E,x,y,z)=(X^-12,X,X²,X³) in P. The unique root has
X≈0.9102798612. The signed ΔM3 is positive on (0,1) in this
orientation. For any fixed λ below the threshold the first
allocation has the smaller TV at sufficiently large lift depth;
for any fixed λ above it the ranking reverses. By continuity there
is at least one finite-depth crossing for sufficiently large B,
but the result here does not preclude extra finite-depth crossings
in a shrinking neighborhood of the threshold.
