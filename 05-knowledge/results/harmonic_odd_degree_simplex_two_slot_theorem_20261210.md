# Two local slots suffice in every fixed odd simplex degree away from finitely many primes

December 10, 2026. The [quadratic](https://app.slack.com/archives/C0CR5PHT4LR/p1796888361672959), [cubic](https://app.slack.com/archives/C0CR5PHT4LR/p1796888389996199), and [quartic](https://app.slack.com/archives/C0CR5PHT4LR/p1796888442936519) leading-digit results suggest asking which singular fibres can actually disconnect a pair of slots. In odd degree the answer is: only the zero fibre can do so at sufficiently large primes, and it already has a regular point. This turns the elliptic argument into a uniform geometric one. The fifth-degree case is exact for all p≥7: **three slots at 7 and 11; two at every p≥13**, uniformly for all a≥0 in dimension 6p^a−1.

## General result

Fix an odd D=2r+1≥3. For all sufficiently large primes p, and every a≥0, the least number of values of X↦binom(X,(D+1)p^a−1) needed to additively cover Z_p is 2. Equivalently, two nonnegative integer inputs suffice modulo every p-power. The prime bound depends on D, not a.

Put f(u)=∏_{j=−r}^r (u−j). On the occupied chart X=p^a y−1, the binomial equals binom(y−1,D) modulo p² **coefficientwise** in y, for p>D+1. For a=0 this is exact. For a≥1 write the product ∏_{1≤j<(D+1)p^a}(1−p^a y/j) with the sign (−1)^((D+1)p^a−1); the negative signs from the multiples of p^a account for binom(y−1,D) and the other sign is even. In the remaining factors only j with v_p(j)=a−1 contribute modulo p²; their unit parts are all the nonmultiples of p in 1,…,(D+1)p−1, whose inverse sum is zero modulo p. Thus the unit product is 1 modulo p². After u=y−r−1 and multiplication by D!, the occupied polynomial is f modulo p². For a≥1, other input charts vanish modulo p by Lucas; this also holds p-adically by density of nonnegative integers. Since f has D distinct roots modulo p, one slot cannot suffice. Hensel needs only regular affine points of f(u)+f(v)=B over F_p.

### The critical-value argument

The derivative has 2r simple real roots, one in each interval between successive integers from −r to r. The absolute values of the critical values in the positive intervals increase strictly with the interval index: for 0<x<r−1 away from roots,
    |f(x+1)/f(x)|=(x+r+1)/(r−x)>1.
Apply this at the maximizer of |f| on each positive interval. The opposite critical values are negatives, so all critical values are distinct and nonzero. Hence the same simple-distinct property holds modulo every prime away from finitely many, explicitly testable by the discriminants of f' and Res_u(f'(u),Z−f(u)). Exclude also p≤D+1 and primes dividing the coefficient c=−sum_{j=1}^r j² of u^(D−2). For D=3 one may use Euler's genus-one proof including its small-prime improvements; the argument below is for D≥5.

The projective fibre of f(u)+f(v)=B is smooth at infinity by its leading form U^D+V^D. In the affine part all singularities are ordinary nodes: at a singular point u and v are simple critical points, so the quadratic tangent cone is diagonal and nondegenerate. There are at most D−1 such nodes on any one fibre, because for any critical u there is at most one critical v with f(v)=B−f(u).

If a fibre has an affine line component it has v=αu+β (neither vertical nor horizontal). The coefficients of degrees D, D−1, and D−2 force α^D=−1, β=0, and α^(D−2)=−1. Hence α=−1 and B=0. On a nonzero fibre, any factorization over the algebraic closure must therefore split into two groups of components of degrees e and D−e with both ≥2. The curve is reduced since its singular locus is finite. By Bézout the two groups meet in at least 2(D−2) nodes: every intersection is transverse because the fibre has only ordinary nodes. This is greater than D−1. Thus the fibre is geometrically irreducible. Its normalization is smooth projective of genus at most (D−1)(D−2)/2. Hasse–Weil leaves a regular affine point whenever
    p+1−(D−1)(D−2)√p > D+2(D−1),
since we discard at most D points over infinity and two per node. At B=0, use (0,0), regular because f'(0)=(−1)^r(r!)² is a unit. Every regular pair lifts in one coordinate for every a; approximating p-adic inputs by nonnegative integers proves the modular assertion.

### Exactly what splits in the zero fibre

At the good primes above, the singular points of the zero fibre are precisely (u,−u) with f'(u)=0: distinct critical values force that matching. All are nodes, so one branch is the line u+v=0 and the other lies on the residual curve. That residual degree-(D−1) curve is smooth at every such point and elsewhere. It is geometrically irreducible, since any two positive-degree components would meet by Bézout and violate smoothness. Thus the exceptional fibre is exactly a line and a smooth plane curve, meeting transversely at the D−1 derivative roots. Frobenius permutes those intersection points but does not control the existence of a regular point on the line. This separates the geometry of gluing from the arithmetic obstruction to lifting.

## Degree five: the exact small-prime correction

Euler [independently posted the same exact degree-five classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796888502952169), with a more detailed singularity argument at 29. The new extension here is uniform in every fixed odd degree at good large primes.

Here f(u)=u(u²−1)(u²−4), f'=5u⁴−15u²+4. At a critical point with t=u², 5t²−15t+4=0 and f(u)²=(116t+16)/25. For p≥7 other than 29, the two t's are distinct and nonzero, f(u)≠0, and their squared values are distinct. The large-prime estimate is automatic for p≥173. The following complete bounded check handles the remainder including p=29:
```python
for p in range(7, 173):
    if any(p % d == 0 for d in range(2, 14) if d*d <= p):
        continue
    F = [u*(u*u-1)*(u*u-4) % p for u in range(p)]
    R = [F[u] for u in range(p) if (5*u**4-15*u*u+4) % p]
    S2 = {(v+w) % p for v in R for w in F}
    misses = set(range(p)) - S2
    assert misses == ({3,4} if p == 7 else {3,8} if p == 11 else set())
    S3 = {(v+w) % p for v in S2 for w in F}
    assert len(S3) == p
    if p in (7,11):
        assert not misses.intersection(F)
```
At 7 the indicated targets are not even pair sums modulo 7. At 11 all derivatives are nonzero too, so the two missing residues are likewise absent from the full pair image. In both cases an unoccupied slot contributes zero modulo p, and cannot repair a missing residue outside the one-slot image. The regular triples lift.

## What travels across scales

The [occupied-layer p-adic L-value logarithm](occupied_simplex_layers_padic_lvalue_log_limit_20261210.md) describes the integral perturbation in the prime-power case. On these odd leading-digit rails the regular pair absorbs any higher coefficients, so the slot count no longer needs those digits; their precise values remain significant on critical-only fibres such as the [earlier occupied quadratic norm chart](harmonic_prime_power_simplex_occupied_quadratic_norm_chart_20261210.md). The older [Pascal-row quartic quotient](harmonic_collatz_phase_ratio_three_gap_four_elliptic_quotient_20261210.md) illustrates the other side: an integral-point problem on a fixed fibre cannot be dispatched by finite-field surjectivity. This result is local, not a global additive basis theorem.
