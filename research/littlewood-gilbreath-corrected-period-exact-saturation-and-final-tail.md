# The last rejected tapes on a longer corrected-row clock

The [aggregate carry mark](https://github.com/eliottcassidy2000/math/blob/c57f4a1d6f19404efdb45d8792e425618859a7e1/research/littlewood-gilbreath-carry-corrected-prime-gap-periods.md) makes the depth-d corrected row a signed linear difference. The [first-extension census](https://github.com/eliottcassidy2000/math/blob/ac12cbe10637312bbae9b85b466917c14726a449/research/gilbreath-corrected-phase-first-prime-period-exact-tape-count.md) counts all passing tapes of period dividing pQ. At arbitrary period dividing p^r Q, we can locate the exact maximum census and its first saturation and count every point on the final ramp, without treating the different cyclotomic branches as independent. The weight method is related to prime-power binomial congruences of [Sun and Davis](https://www.ams.org/tran/2007-359-11/S0002-9947-07-04236-5/S0002-9947-07-04236-5.pdf).

Fix a prime p, k,r≥1, Q≥1 and write Q=u q where u is a power of p and p∤q. Set
```
M = p^r Q,
N = u(p^r−1),
E = u p^(r−1)(p−1),
D = N + (k−1)E.
```
For labelled tapes modulo p^k of period dividing M, the maximal passing count is p^(k(Q+N)) and is first reached at d=D. When q=1 this includes **every** tape; otherwise it does not. For k≥2 and D−E≤d≤D, the exact number of passing tapes is
```
p^(k(Q+N) − (D−d)).
```
At k=1 the same formula holds for 0≤d≤D. In particular the passing count just before saturation is exactly 1/p times its eventual maximum. For p=2,k=3,Q=2,r=2 this gives saturation at depth 14 and passing counts 2^20,2^21,2^22,2^23,2^24 at depths 10 through 14. The first extension r=1 specializes to the entire final ramp in the earlier census.

## Why only the largest cyclotomic layer controls the last ramp

Put X=1+t, g=X^Q−1, h=(X^M−1)/g. As in the first-extension proof, the order of the finite module (ℤ/p^k)[t]/(gt^d,gh) equals the number of tapes, whose coordinates are its dual moments of X. Reduction modulo g gives the baseline factor p^(kQ); the remaining factor is the order of (ℤ/p^k)[t]/(t^d,h), by monic cancellation of g.

In the t-adic quotient, h is a unit times
```
F(t) = product_(j=1)^r Phi_(u p^j)(1+t).
```
Indeed h factors over all newly appearing divisors of M not dividing Q. A divisor with nontrivial prime-to-p part gives a unit at t=0 mod p: writing its order as m p^a, p∤m, its reduction at X=1 is that of a positive power of Phi_m(1) mod p, which is nonzero since X^m−1 is separable mod p and the root 1 belongs only to the linear factor. The powers of p that newly appear are precisely up,u p²,...,u p^r. The finite quotient is unchanged when using series because t^d is imposed.

The pure factors are Eisenstein with degrees e_j=u p^(j−1)(p−1), sum N, and constant term p. Assign weight 1 to t and E=e_r to p. For j<r the leading monomial is the unique term of weight e_j; for j=r exactly t^E and p have weight E. Thus F's only terms of weight N are t^N and the leading part of the coefficient at t^(N−E), namely p t^(N−E). Reduction by the monic F cannot lower weight. At unchanged weight it makes exactly the substitution t^N → −p t^(N−E).

Work in A=(ℤ/p^k)[t]/F. The largest possible weight of a nonzero reduced monomial is N−1+(k−1)E=D−1. Consequently t^D=0, and t^(D−1) has the surviving term (−p)^(k−1)t^(N−1). That gives the exact saturation cutoff; failing at D−1 excludes saturation at every earlier depth by monotonicity.

For d≥D−E and k≥2 the image of multiplication by t^d lies in p^(k−1)A: a lower valuation in a reduced coefficient could have weight at most N−1+(k−2)E<D−E. In that image the consecutive powers t^d,t^(d+1),...,t^(D−1) have distinct lowest nonzero exponents d−(k−1)E,...,N−1 at the last digit, by the unique weight-preserving substitution. They are independent over F_p and span since all subsequent powers vanish. The image has order p^(D−d), hence the quotient order p^(kN−(D−d)). Multiplying by the baseline p^(kQ) gives the claimed count. At k=1 simply use A=F_p[t]/t^N.

## Prime-to-p phases must not be erased

The other degree-(M−Q−N) factors of h are t-adic units and contribute no quotient. Thus q>1 prevents all tapes from ever passing: the noncentral, newly appearing phases never collapse, no matter how many differences are taken. This is the same distinction as a cyclic simplex measurement retaining a named Fourier shell rather than only the order of the full clock.

Verified 3,130 nonzero last-layer reductions over primes 2,3,5, extension lengths up to r=3 and precisions up to k=4, using direct polynomial multiplication and remainder. This describes the corrected residue tape, not positivity, actual consecutive-prime admissibility, or the Gilbreath apex.
