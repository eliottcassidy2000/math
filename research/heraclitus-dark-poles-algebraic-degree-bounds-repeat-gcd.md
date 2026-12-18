# A short marked gap bounds the effective repeat gcd of dark poles

The [mixed-phase return theorem](https://github.com/eliottcassidy2000/math/blob/36d1f92f4250cdf8a4c071a25e29998dfaa6046b/research/tournament-clock-mixed-phase-dark-poles-single-period-test.md) cuts the number of mark polynomials to at most p, but the added prefix at pg can still be long. Over rational masses its length can be bounded independently of the long repeats if one actual marked interval stays short.

Take positive rational p-periodic masses and the normalized recurrence x₀=0, x₁=1, x_(j+1)=(2−λm_j)x_j−x_(j−1). Include both endpoints in the mark bank. Let g>0 be the shared gcd of within-phase gaps in periods, and d the shortest successive physical gap anywhere in the full mark bank. If d=1 there are no dark poles. Otherwise put D=d−1 and

    e(q) = φ(q)/2   if q is odd,
           φ(q)     if q is even,
    L_D  = lcm { q ≥ 2 : e(q) ≤ D }.

**Exact size-free replacement:** on roots of the shortest-gap polynomial, keep the phase representative tests and replace the synthetic prefix pg by the prefix at p gcd(g,L_D). A sharper implementation tests the one-period lock directly or uses only the finitely many real cyclotomic trace factors indexed by q|g with e(q)≤D. The largest possible projective order is at most 8D², so the list of factors is polynomially bounded even when L_D itself is large.

## Proof and sharpness

A common zero at both ends of the shortest gap supplies its interior Dirichlet polynomial (degree D over Q, with nonzero leading coefficient). Thus a genuinely dark λ has algebraic degree at most D. Keep that gap polynomial as a guard **if its roots are not already the candidate domain**. Equivalently, one can omit the extra guard if there is a phase representative polynomial of degree at most D already being read, or substitute its degree for D in the theorem. This guard matters: the shortened return alone can admit a higher-degree spurious candidate. Formally the exact replacement asserts equality of spectra on the roots of the shortest gap, and with that guard it is an unconditional test on all λ.

Let T(λ) be the common period trace. By the return theorem, once representative checks pass, the additional check is M(λ)^g preserving the initial Dirichlet line. If M already preserves it (the locked branch), every positive return passes. Otherwise a finite return is possible only for an elliptic monodromy with eigenvalues exp(±π i k/q), 0<k<q and gcd(k,q)=1; the projective order is q. Its trace is ζ+ζ^(-1). The order of ζ is either 2q (k odd) or q (k even, requiring q odd). In either case its real cyclotomic degree is e(q): for odd q, φ(2q)=φ(q); for even q, k is odd and φ(2q)=2φ(q). Indeed ζ satisfies a quadratic over the real trace field and is not real, so the real trace has half the cyclotomic degree. Since T∈Q(λ), e(q)≤D. Now q|g iff q|gcd(g,L_D). A nonelliptic unlocked line has no positive return in the old or new check (also at T=±2, by the Jordan formula). This proves both directions. The elementary bound φ(n)²≥n/2 follows by factoring φ(n)²/n into prime-power factors; only 2¹ can contribute a factor <1. Apply it to the order of ζ.

For q to be detectable it cannot in general be dropped merely on degree grounds: with period one and constant mass one, λ=2−2cos(π/q) has degree exactly e(q), and the marks at multiples of q exhibit this order. The uniform examples prove optimality of the degree-only order list, not of the minimal check for an individual material word.

| Degree ceiling D | Allowed projective orders | L_D |
| --- | --- | --- |
| 1 | 2,3 | 6 |
| 2 | 2,3,4,5,6 | 60 |
| 3 | 2,3,4,5,6,7,9 | 1260 |
| 4 | 2,3,4,5,6,7,8,9,10,12,15 | 2520 |

In particular an actual two-site marked gap forces λ rational. Its unlocked trace must be −1, 0 or 1, so all repeat tests reduce to a phase-zero mark at a divisor of six periods. The [corrected period-three example](https://github.com/eliottcassidy2000/math/blob/f117bab942ba91fdf115638cbc52b87275702dc7/research/tournament-clock-mixed-phase-dark-pole-compression.md) has T=−1 and q=3: the hidden mode can pass the nine-site repeat, not the original three-site repeat. The [mixed-phase Cauchy proof](https://github.com/eliottcassidy2000/math/blob/62e48b632317004453aa213d0bed2028979b681b/research/cauchy-tournament-clock-mixed-phase-dark-pole-compression.md) keeps its separate locked branch unchanged.

## Integral limit: a short gap does not bound prime-power congruence depth

[Littlewood's full-gcd compression](https://github.com/eliottcassidy2000/math/blob/59d18c8a54561daf12bb14e405ed93fd0d72c401/research/littlewood-tournament-clock-one-synthetic-phase-zero-mark.md) preserves the ideal over arbitrary rings. The *further degree cut in this note does not*: the difference persists at every power of any prime ℓ≥5.

Use p=3, positive integer masses (1,1,2), and the bank (0,2,3g) with g=ℓ^k. At λ=2, the three recurrence coefficients are (0,0,−2), trace is 2, x₂=0 and x₃=−1. Thus x_(3g)=−g by Cayley–Hamilton, exactly (not just modulo ℓ). The original mark ideal specializes at λ=2 to (ℓ^k); the degree-cut bank uses gcd(g,6)=1 and its ideal specializes to the unit ideal, since x₃=−1. Both banks have **no real dark pole**, as x₂ forces λ=2 and neither final integer value vanishes. The degree cutoff is therefore exact for real roots but cannot be substituted into an integral Frobenius or congruence ledger. This is an explicit parabolic example rather than an inference from a possible divisibility accident.

## What transfers to arithmetic geometry

The mechanism is a degree guard supplied by an independently marked short interval. It bounds a projective return order, not the period of the integer coefficients and not the overall periodicity of the absolute-shtuka comparison. Contrast the older all-order Frobenius ledger: in an unrestricted ledger primitive phase readings can erase a block. Here it is the rationality and actual short-block polynomial that allow us to cap the orders before reading any trace. An unguarded trace test cannot make the same reduction.
