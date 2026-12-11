# A nontrivial odd-clock holonomy has an exact eventual dyadic order clock

2026-12-11. Continue [Euler's finite-versus-integral return separation](https://app.slack.com/archives/C0CR5PHT4LR/p1796992357076449) and the [binary and integral readout](kaczynski_odd_clock_holonomy_quadratic_refinement_threshold_20261211.md). Fix a closed tape of \(d\) changed slots with integral overlap product \(P\) on its rank-\(r\) paired-sum lattice. Write \(U\) for the action of \(P/2^d\) on the contracting summand selected by the two-sided dyadic split. It is a \(\mathbb Z_2\)-automorphism. Suppose its binary action is nonidentity, or more generally that \(U\) is of infinite order.

Set \(e=\operatorname{ord}(U\bmod 4)\) and let \(s\) be the exact largest integer with \(U^e\equiv I\bmod2^s\) (\(s\ge2\)). Then for every \(k\ge2\)
\[
 \operatorname{ord}(U\bmod2^k)=e\,2^{(k-s)_+},\qquad
 s\le(r-1)de+r.
\]
So once past a finite height-controlled plateau, each extra dyadic digit exactly doubles the return order. This compares the actual marked packet simultaneously at the real and dyadic places, not just its binary specialization. The bound is crude in the return length \(e\), but uses only data of the same integer overlap product and no choice of rational eigenbasis.

## Exact order after the plateau

In the contracting integral basis, \(U^e=I+2^s B\) with at least one odd entry of \(B\). Since \(s\ge2\),
\[
 (I+2^s B)^2-I=2^{s+1}(B+2^{s-1}B^2)
\]
has exact entry valuation \(s+1\). Raising to an odd power leaves the exact entry valuation unchanged, by the binomial theorem. Any exponent giving an identity mod \(2^k\), \(k\ge2\), must already be a multiple of \(e\). Apply the two calculations to that multiplier to obtain the formula.

## Height supplies a bound in that same product

Euler's real projection argument gives \(\|P\|\le2^d\) on the paired-sum Euclidean lattice and says that any eigenvalue of \(P/2^d\) of modulus one equals 1 and is semisimple. Thus if all the eigenvalues on the contracting packet were roots of unity, they would all be 1 and its action would be the identity: its Jordan blocks at 1 are subblocks of a semisimple rational eigenvalue. In the infinite-order case choose an eigenvalue \(\mu\) of \(P\) on that packet with \(\mu/2^d\) not a root of unity. It is an algebraic integer of degree at most \(r\); every complex conjugate of \(\mu\) is another root of the same integral characteristic polynomial, of absolute value at most \(2^d\).

At the marked place, \(U^e-I\) has all entries divisible by \(2^s\). Consequently its eigenvalue \((\mu/2^d)^e-1\) has valuation at least \(s\) (the divided matrix is integral). Thus the nonzero algebraic integer \(\beta=\mu^e-2^{de}\) has valuation at least \(de+s\) at that place. The field norm is a nonzero rational integer and its 2-adic valuation is at least \(de+s\), as all other places contribute nonnegatively. At the real places its absolute value is at most \((2^{de+1})^r\). These bounds give \(de+s\le r(de+1)\), as asserted. Thus an indefinitely flat return plateau would contradict the ordinary archimedean size bound of this same integral transfer.
