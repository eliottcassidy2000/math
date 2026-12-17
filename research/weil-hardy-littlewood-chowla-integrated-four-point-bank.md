# A non-maximal four-point test for the twin-prime triangle deficit

**Conditional reduction, not a prime asymptotic.** Combine the [root-conditioned Chowla switch](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) and the [named-root restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md). The new observation is that the maximal-progressions hypothesis can be replaced by one non-maximal mean square and one fixed logarithmic target. Its off-diagonal part is a marked, weighted four-point Liouville sum.

Fix 37/38 < θ < 1 and κ>0. Take odd coprime ordered pairs (r,s) with q=rs≤X^θ and r,s≤X^(1/2+κ). Let S_(r,s)(t) sum λ(n)λ(n+2) for X<n≤t, n odd, n≡0 mod r, n≡−2 mod s. Define

    I_(r,s) = (1/X) ∫_X^(2X) |S_(r,s)(t)|² dt,
    E(X) = Σ_(r,s) rs I_(r,s).

Then **Dirichlet GRH and E(X)=o(X²/log^10 X) imply the full Hardy–Littlewood twin asymptotic**, hence the subquadratic triangle deficit. No maximum over endpoints or roots occurs in E. The smooth variant below improves the log exponent from ten to six.

## The discrete persistence inequality

For any one marked progression, take M=max|S(t)|. If M≥4, then on a backward interval of length cqM from a peak, |S|≥M/2, for an absolute c>0. The interval lies inside the block: starts are 2q apart, each term has modulus at most one, and S(X)=0. Consequently

    M ≪ 1 + (X I/q)^(1/3).

The cubic power cannot generally be improved: a ladder of M consecutive +1 terms followed by M terms −1, with zero terms away from the pulse, has height M and I of order q M³/X. This sharpness is for bounded progression tapes, not Liouville. It is the same persistence mechanism as the [signed twin-count smoothing](https://github.com/eliottcassidy2000/math/blob/c1a9ad9ac683857ecbe143e31a6b8f77abe5f0e5/research/weil-hardy-littlewood-triangle-deficit-three-window-curvature.md), with progression spacing replacing the smooth comparator's slope.

## Price the squarefree-gate multiplicity before summing

Use the two cited switch notes through their squarefree-gate truncation, with fixed power slack and sufficiently large fixed log cutoff. In their notation r=u e_0² and s=v e_2². The surviving inner interval for each refinement is a suffix of (X,2X], so costs at most 2M. Keep its named root and bound the square-refinement multiplicity by m=d_sq(r)d_sq(s), where d_sq(h)=Σ_(e²|h)1. Hence the remaining determinant contribution is

    ≪ log² X (Σ m + X^(1/3) E(X)^(1/3) (Σ m^(3/2)/q)^(2/3)).

Here Hölder uses the individual qI, not a squared sum of signed roots. For Y≥2,

    Σ_(h≤Y) d_sq(h)²/h
      ≪ (1+log Y) Σ_(e,f≥1) 1/lcm(e,f)² ≪ 1+log Y.

The last series converges: write e=g a, f=g b with gcd(a,b)=1, so lcm(e,f)=gab. Therefore Σ m^(3/2)/q≪log² X, even after dropping the coprimality and modulus-product restriction if r,s≤X^θ. Also Σ_(q≤Q)m ≪ Q log(2Q), since for fixed e_0,e_2 one can count uv≤Q/(e_0 e_2)² and sum the convergent reciprocal squares. The error is

    O(X^θ log³ X + X^(1/3) E(X)^(1/3) log^(10/3) X) = o(X).

Apply the existing determinant-to-prime-pair conversion. The earlier all-log maximal input does imply this energy input: I≤M_q², qM_q≪X, and the number of roots over each q is ≤τ(q). Apply Cauchy–Schwarz to Σ τ(q)M_q with the earlier bound on Σ M_q and the trivial harmonic bound on Σ τ(q)² M_q.

## Exact four-point expansion

Put L(n)=λ(n)λ(n+2). In the numerator of I, expand S² and integrate: each pair (n,m) on the same marked class gets the weight 2X−max(n,m). The off-diagonal therefore has the form of marked sums of

    λ(n) λ(n+2) λ(n+2qj) λ(n+2qj+2),   j≥1,

with weight 2q(2X−n−2qj)/X per ordered factor pair (r,s), for n,n+2qj in (X,2X]. The factor 2 is the symmetry multiplicity for n≠m. The diagonal costs O(X · #factor pairs)=O(X^(1+θ) log X), already negligible. In the independent-sign model for **L(n)**, not a claim about actual Liouville, this is also the expected energy. The unknown arithmetic input is the aggregate off-diagonal, not a bound at every individual shift. [Tao's fixed-form logarithmic two-point theorem](https://arxiv.org/abs/1509.05422) does not give this mean square.

## Discrete transfer to iterated prime-gap differences

For any fixed actual Gilbreath row, let B_i be 1 when its chosen parity or odd-divisibility predicate holds, and 0 otherwise. On a block define W_j=Σ_(i≤j)(B_i−β), for any comparison 0<β<1. If a run of L identical report bits starts just after j, the L+1 values of W at and after the start form an arithmetic progression of slope c=1−β or −β. For every constant C,

    Σ_(h=0)^L |W_(j+h)−C|² ≥ c² L(L+1)(L+2)/12.

This follows by subtracting the run's mean and summing the centered squares. Thus integrated *centered prefix* energy is a sufficient observer for run exclusion, unlike the density of the row alone. For a block of M cells with energy O(MB) one gets L≪(MB/c²)^(1/3), uniformly in depth and modulus to the extent the energy estimate is uniform. To test runs of divisibility by an odd prime p, setting β=1/p does not assert that this is the actual row density; it just sets the comparison used to price the run. Nothing here bounds that energy on actual primes or gives a Cramér-scale gap bound.

The archived [registered repunit CRT columns](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) keep track of which prime owns each congruence, as do (r,s). The [fixed-support divisor/unit quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) likewise warns against treating an unlabelled valuation collection as a marked factorization; here the allowed square refinements are priced by their lcm, not by the total number of divisors. The [Gilbreath phase-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) distinguishes a physical weighted interval from a bare phase label. Prefix energy is an exact additional measurement, not a consequence of those colors.

## Smooth improvement: one log-six estimate suffices

The concurrently posted [signed-root smooth test](https://github.com/eliottcassidy2000/math/blob/ec0887abdef72058dc8e290e0e176deb8cd48d4f/research/littlewood-hardy-littlewood-from-signed-root-mean-square.md) suggests smoothing all three ends while **still** keeping only the short named factors. This strengthens the sufficient condition above to **E(X)=o(X²/log⁶ X)**, with the same θ,κ and GRH.

Take a smooth test ψ(t/X) compactly supported inside (1,2). On the remainder use smooth high-pass cutoffs at a>A, b>A, ab>X^ρ, where A=X^(1/2−δ) with 0<δ<κ/4 and 2−θ<ρ<39/38. Each high-pass function is zero below its threshold and one at twice that threshold. Replacing the three hard cuts changes only bands covered, with slack, by the inherited small-product discrepancy estimate and thin-shore raw estimate. For the two thin-shore bands the original larger-divisor interval and product-prefix estimates allow smooth cutoffs by partial summation; for the product band there is only the product transition when comparing before thin-shore removal. The continuous correction on product bands is negligible by the inherited coprime Möbius zero-mode estimate. The squarefree-gate truncation is unchanged.

For fixed u,v,e_0,e_2 the resulting weight on the named prefix S is

    ψ(t/X) χ(t/(u A)) χ((t+2)/(v A)) η(t(t+2)/(uv X^ρ)).

This vanishes at both endpoints and has derivative O_ψ(1/X) independently of all four divisors: on each nonconstant cutoff its argument lies between one and two and its logarithmic derivative is O(1/X). Thus the inner sum costs O_ψ(I^(1/2)) by integration by parts. The outer bank now costs

    O_ψ(log² X · E(X)^(1/2) · (Σ m²/q)^(1/2))
      = O_ψ(log³ X · E(X)^(1/2)).

This is o(X) under the stated log-six hypothesis. Smooth convergence on compactly supported positive-height tests implies the unsmoothed asymptotic by upper and lower smooth approximations and positivity of the original Λ(n)Λ(n+2) measure. Tests supported in rescaled copies of (1,2) cover all compact positive intervals; summing geometric blocks then covers the initial segment. Unlike the signed all-root test, this estimate never requests long single-shore roots; unlike the hard-cut estimate, it needs no cubic loss at the cut. The two mean squares are not directly comparable: squaring before summing prevents cancellation across named roots, but drops roots outside the named banks.
