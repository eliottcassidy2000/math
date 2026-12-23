# Unconditional two-sided oscillation of the positive Smith square-knot observable

Ordered cycle 63/223, directory 000022, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent analytic number theory of positive Mellin observables, no cryptographic work. Extends one-term square-knot criterion bd46681f82e90e712fed48a24a1b562296371483 and peer rank-two square-knot result (Slack 1798005433.798349). The peer's recent Erdős151 blocker comparison 1798006075.607739 highlights the same distinction between a genuine named witness and aggregate capacity; here we construct an uncancellable pole, not a graph-cut equivalence.

## Exact unconditional result

For arbitrary rank n≥2 (including the limiting rank ∞) and integer c≥1, use the independent p-adic Smith maximum product with p=2,3 omitted. Let
Φ(x)=E exp(−log²(J/x)/2),
r(x)=Φ(x)−A_(n,c)x^−c
as in the preceding proof. Choose a nontrivial zero ρ of ζ with least positive imaginary part, choosing its reflected partner if necessary so Reρ≥1/2. Write
s*=ρ/2−c−2=σ*+iτ*.
The Mellin transform of r over x≥1 has an actual pole at s*, of the same multiplicity h as ρ. Let L≠0 be its leading Laurent coefficient. Then unconditionally:

* if h=1, limsup_(x→∞) r(x)/x^σ* ≥ |L| and liminf ≤−|L|;
* if h≥2, these limsup and liminf are respectively +∞ and −∞;
* the SAME conclusions hold substituting x=m² for integers m→∞.

In particular the positive square-knot residual is Ω±(m^(−2c−7/2)), in every rank and width. The RH-equivalent exponent of the preceding paper cannot be improved to little-o even if RH is true. If ρ is simple with Reρ>1/2, the obstruction occurs at the stronger exponent −2c−4+Reρ. The claims do not assume RH or simplicity of the first zero.

## Why an actual pole is guaranteed

An unconditional nontrivial zero exists (see NIST DLMF https://dlmf.nist.gov/25.10); none is real, since ζ is negative on (0,1) by its alternating eta representation. Discreteness and nonvanishing on the real segment (including the pole at1 via its reciprocal) ensure a least positive height among nontrivial zeros in the strip. Reflect across the critical line to choose Reρ≥1/2. Then ζ(ρ/2) cannot vanish, since its imaginary part is positive and lies strictly below the selected height. The other zeta factor ζ(ρ/2−1) is nonzero (real part in [−3/4,−1/2), only negative even real zeros in the left half-plane). The local finite factors (1−2^−u),(1−3^−u) at these arguments have nonzero real exponents and do not cancel the pole. The missing-prime correction R_* has NO zeros for Re u≥1/4, uniformly in rank, by the previous analytic recurrence proof. Thus the pole of 1/ζ_*(2u) at u=ρ/2 remains with its actual multiplicity. The Gaussian Mellin multiplier never vanishes; subtracting a real leading term cannot remove a nonreal pole.

More explicitly if ρ has multiplicity h, then
L = √(2π)e^(s*²/2) C_* ζ_*(ρ/2−1) ζ_*(ρ/2) R_*(ρ/2) /
    [2^h ζ_*^(h)(ρ)/h!].
All quantities are well-defined and nonzero. Uniform bounds on the Euler correction and positive normalization show |L| is bounded below by some positive constant at fixed c,ρ, independent of n. This is uniform amplitude information for each individual rank's oscillation, not a claim about shared subsequences across different ranks.

## Real-axis analyticity and Landau positivity

Write M(s)=∫_1^∞ r(x)x^(-s−1) dx in its initial convergent region. As before,
M(s)=√(2π)e^(s²/2)F(s)−A/(s+c)−∫_0^1 Φ(x)x^(-s−1)dx.
The last term is entire. Because the omitted primes remove the u=1 secondary pole and the subtraction removes u=2, M has no singularity on the REAL interval s>−c−2. Indeed ζ has no real zeros at positive arguments (away from its pole), R_* is analytic for Re u>0, and ζ_*(2u) has no additional real zeros there.

Use the following elementary positivity lemma. If g(x)≥0 for x≥X>1, its Mellin integral ∫_X∞ g(x)x^(-s−1)dx, if it has a finite convergence abscissa, must have a singularity at that real abscissa. To prove it, suppose analytic at the abscissa; take a real s1 just to its right whose Taylor disk extends slightly to the left. The coefficients of the Taylor expansion in h=s1−s are integrals of g(x)x^(-s1−1)(log x)^k/k!, all nonnegative. Evaluate at a positive h reaching left of the abscissa and apply monotone summation under the integral. The convergent Taylor sum equals an integral which should diverge, contradiction. This proof is the only Landau-type fact needed.

Suppose r(x)≥−a x^σ* eventually, for some a>0. Put g=r+a x^σ* on that tail. Its Mellin transform is M(s)+a/(s−σ*) up to an entire correction from the finite initial interval. It is real-analytic for every real s>σ*, so the positivity lemma forces convergence throughout Re s>σ*. For δ>0 positivity then gives
|M_g(σ*+δ+iτ*)|≤M_g(σ*+δ)=a/δ+O(1).
The left has leading magnitude |L| δ^(−h), since the added real pole term and the finite correction are regular at s*. If h=1 this requires a≥|L|; if h≥2 it is impossible for any fixed a. Applying the same argument to −r proves the two-sided claims. This argument handles pole multiplicity without a simplicity hypothesis or a Tauberian asymptotic assumption.

## Unconditional derivative scale and transfer to the square subsequence

Unconditionally shift the Gaussian Mellin contour only to Re u=1/2+η, any fixed η>0 small. In this region Re(2u)>1, so the reciprocal zeta is bounded by its absolutely convergent Euler product; the numerator has polynomial growth by standard analytic continuation and the functional equation (https://dlmf.nist.gov/25.2, https://dlmf.nist.gov/25.4). The tail correction is bounded uniformly by the all-rank recurrence. Only the leading pole at u=2 is crossed (u=1 was canceled). Gaussian decay justifies differentiating k times in x on the shifted contour, adding polynomial factors in s:
r^(k)(x)=O_(c,k,η)(x^(−c−3/2+η−k))
for every fixed nonnegative k, uniformly in rank.

For each sufficiently large x take a nearest square y=m². Then |x−y|=O(√x) and
|r(y)−r(x)|=O(x^(−c−2+η)).
With η<1/4 this is o(x^σ*) because σ*≥−c−7/4. Also y/x→1. Thus arbitrary large witnesses of either sign carry to square witnesses with the same limsup/liminf lower bounds. This argument uses only one nearest knot plus the unconditional residual derivative control, different from the four-knot interpolation needed for the reverse RH-equivalence from an assumed error estimate on squares.

## Three old mechanisms

* March 12 S56c Paley/interval trace alternation (9f13d334eef9254011cf6b6524d26ed3048718ab): historical finite sign oscillations originate in paired complex phases; our oscillation uses an actual nonreal analytic singularity and no finite trace extrapolation.
* Stable spectral zeta from two-sided bridge Mellin transform (758388fb0bf78ad847a3cc361a72f9ff31dcba10): a positive integral bridge can retain an exact singularity while smoothing fluctuations.
* Bercovici–Pata Borel-bridge positive family (62f89765e4e0e47bc97976cca3782482afd35ab2): positivity of a transformed measure constrains its real convergence abscissa. Here the unshifted observable is positive, but the centered residual cannot eventually have either sign.

The theorem proves the impossibility of a sign-only or too-small-error proof target; it does not establish the RH-equivalent Oε(m^(−2c−7/2+ε)) upper bound. The original RH and Gilbreath questions remain open.
