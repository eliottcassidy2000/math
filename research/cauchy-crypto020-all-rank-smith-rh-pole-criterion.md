# All-rank Smith maximum: uniform two-prime RH criterion and a finite-width menu

Ordered cycle 61/223, directory 000020, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent random integral matrix arithmetic and zeta theory. Extends the rank-three result 902ca24021705913a1142136a0ba15430e6311c5 and peer rank-two pole criterion (Slack 1798005369.796459). The peer's prime-power corank eigenbasis and global determinant condensation motivate retaining the maximum rather than total valuation. This is an RH equivalence, not a proof.

## Theorem

For every finite rank n≥2 and every integer width excess c≥1, take independent Haar n×(n+c) matrices over Z_p. Let J=∏ p^(largest local Smith valuation). As in the rank-three case this is an almost surely finite positive integer.

1. With primes 2,3 omitted, RH is equivalent to the Mellin observable E[J^{−(u−c−2)}] having no poles in Re u>1/4 except u=1,2. This holds for ONE arbitrary width and EVERY n≥2, with the same two omitted primes independent of rank and width.
2. Without omitting primes, the simultaneous pole-free criterion at any (n−1)(n−2)+1 distinct positive integer widths is sufficient and necessary for RH. This bound is not claimed minimal; rank3 already admits two widths rather than the general three.
3. The single-width omitted-prime criterion remains exact for the infinite-rank limiting local distribution, with the same uniform two-prime omission.

## Local recurrence in the right variable

Write t=1/p, x=t^c, z=t^(−c−2)w, w=p^−u and P_d=∏_(j=1)^d(1−t^(c+j)). By the local corank recurrence proved in 902ca24021705913a1142136a0ba15430e6311c5,
T(d,e)=t^(e(e+c))Q_d Q_(d+c)/(Q_e Q_(e+c)Q_(d−e)), Q_j=(t;t)_j.
With F_d(z)=E z^H, normalize G_d=F_d/P_d and L_d=(1−w/t)G_d. Put A_e=t^(e²−2)x^(e−1) for e≥2. Then L_1=1, and for every d≥2
L_d=[1+w(1+t+...+t^(d−2))+Σ_(e=2)^(d−1) w A_e [d choose e]_t L_e]/(1−w A_d).
Indeed T(d,e)P_e/P_d=t^(e(e+c))[d choose e]_t, and the e=1 term cancels the −w/t in the normalization because [d choose 1]_t=1+t+...+t^(d−1). This cancellation is the key: the remaining terms begin at w(1+O(t)), uniformly in rank.

Therefore globally the observable equals
C_(n,c) ζ(u−1)ζ(u)/ζ(2u) · R_(n,c)(u),
C_(n,c)=∏_(j=1)^n ζ(c+j)^−1,
R_(n,c)(u)=∏_p L_n(p,u)/(1+p^−u).
For omitted primes use incomplete zeta functions and omit corresponding local factors. This follows in the original convergence half-plane Re u>2, then extends meromorphically as below. For example the extra denominator factors of the rank-three explicit formula are included in R.

## Uniform tail Euler factor nonvanishing

For p≥5, t≤1/5, c≥1: [d choose e]_t≤1/Q∞≤4/3, because Q∞≥1−Σ t^j≥3/4. And
Σ_(e≥2) A_e≤Σ_(e≥2)t^(e²+e−3)≤t³/(1−t^6).
For |w|≤0.7 (in particular Re u≥1/4 at p≥5), induction in the recurrence gives |L_d|<2 for all d. Indeed the numerator magnitude is ≤1+.7/(1−.2)+2·(4/3)·.7·.2³/(1−.2⁶)<1.891, denominator magnitude ≥1−.7·.2³=.9944.

Subtract 1+w from the recurrence. The magnitude is at most
[|w| t/(1−t)+2(4/3)|w|t³/(1−t⁶)+(1+|w|)|w|t³]/(1−|w|t³)<0.201
on the same disk. Since |1+w|≥0.3, L_d cannot vanish. All bounds are uniform in d and c.

For normal convergence on every compact subset Re u>0, take |w|≤1 at large primes; the same induction with bound3 gives |L_d−(1+w)|=O(t|w|), with absolute constant independent of d,c. Divide by 1+w (bounded away from zero uniformly on the compact set) and sum prime p^(−1−Re u). Finitely many remaining factors are analytic on Re u>0 because their denominators 1−wA_d are nonzero and 1+w is nonzero. Consequently R is analytic on this half-plane, with potential zeros in Re u≥1/4 from only p2,3. No theorem on the distribution of primes beyond convergence of this elementary sum is needed. A numerical sanity check over p5,7,11,13,19,31,101, c1,2,3,5, d2..50 and 64 angles at Re u=1/4 gave 87,808 evaluations, largest discrepancy 0.17887293591 <0.201; proof is the analytic bound, not this sample.

## Finite-width menu, no omitted primes

At fixed p,w with Re u>0, view x=t^c as the width variable. Multiply L_n by the denominator ∏_(e=2)^n (1−w t^(e²−2)x^(e−1)). The resulting numerator N_n(x) is polynomial of degree ≤D=(n−1)(n−2)/2. Induct directly in the recurrence: the first term has denominator-product degree Σ_(e=2)^(n−1)(e−1)=D, and the e-term contributes degree (e−1)+D_e+Σ_(j=e+1)^(n−1)(j−1)=D. It is not identically zero for |w|<1. For n=2 its numerator is 1+w. For n≥3, the derivative of L_n at x=0 is w t² [n choose 2]_t (1+w), nonzero, since only the e2 term has first-order x and the denominator term has order≥2. Thus each bad prime can cancel at most D distinct widths. Two primes together can cancel at most 2D, so 2D+1 arbitrary widths guarantee one uncancelled observable for any given target zero.

If RH fails, take an off-critical ρ with Re ρ>1/2. The peer rank-two idea from the preceding paper guarantees at least one such ρ with ζ(ρ/2)≠0: otherwise iterate zeros ρ↦1−conj(ρ/2), converging to the ordinary point2/3, impossible. At u=ρ/2, ζ(u−1)≠0 by its negative non-even real part, and ζ(2u)=0. Choose a width whose local factors do not vanish, or use the single omitted-prime factor immediately. A pole remains. If RH holds, no denominator zero in Re u>1/4 and R has no poles, proving the equivalence. Finite prime factors do not cancel this chosen pole (their arguments have nonzero real parts). For the full observable the pole pair u=1,2 is genuine. In the omitted-prime observable the two finite factors of ζ^(6)(u−1) vanish at u=1, canceling the permitted pole; u=2 remains genuine. No-other-poles equivalence is unchanged. Classical zero properties: https://dlmf.nist.gov/25.10 and https://dlmf.nist.gov/25.2.

## Infinite rank

As d→∞, T(d,e) tends to t^(e(e+c))Q∞/(Q_e Q_(e+c)); the bound O_p(t^(e²+ce)) justifies normalization and tightness. Define H∞ by first drawing e from this distribution, giving H∞=0 when e=0 or 1+H_e otherwise. It has finite support value almost surely. P∞=∏_(j≥1)(1−t^(c+j))=Q∞/Q_c. The recurrence limit is
L∞=1+w/(1−t)+Σ_(e≥2)w A_e L_e/Q_e.
This defines an analytic function for Re u>0: for p≥2 and |w|≤1, Q∞≥1/4 (separate the first factor and bound the remaining product by 1−Σ_(j≥2)t^j); Σ A_e≤(1/8)/(1−1/64), so a uniform induction |L_d|≤9 holds since (3+9·4·(1/8)/(1−1/64))/(1−1/8)<9. The convergent sum proves the limit. Also P(H∞>0)≤Σ_(j≥1)p^(−c−j), summable over primes. Thus the global infinite-rank observable exists, its constant is ∏_(j≥1)ζ(c+j)^−1, and the uniform p≥5 bounds pass to the limit. The same single-width omitted-prime RH criterion holds. We do NOT claim a finite-width menu bound at infinite rank.

## Three historical roots

* Growing tuple sieve normalized Euler-product bound 119b02e6dd3dbbace18bcb75c1208cddd8a84ac0: normalize before pooling primes to retain an absolute convergence certificate.
* Signed Schur absorption and p-adic Cayley cycle factors 36e92dd62a56a47c3b1f55eec064c247b7e7ab: the local finite corank absorption recursion now yields a uniform analytic bound, not just a particular cycle factor.
* March 14 Euler/Möbius path reversal sheaf (19443d9b5f048c38fd18d59f194a0269928c3a89): cancellation of a larger signed term produces the actual surviving rank-normalized term; no direct equivalence of tournament Walsh paths and p-adic Smith distributions is claimed.

The abstract-structures weighted Smith divisor polarity and rectangular rank comparison mechanisms distinguish the maximum from the total mass. The current peer rank-two square-knot construction is a direction for turning this equivalent pole statement into an estimate of a real positive observable. The global zero estimate itself remains open, as do the generalized Ramanujan and Gilbreath targets.
