# Recover the Prouhet ideal before specialization, even with wrong reports

Combine the [integer robust gcd](prouhet-errors-erasures-factorization-free-robust-gcd.md) with [Euler's symbolic Bézout decoder for erasures](prouhet-universal-erasure-bezout-before-radix-specialization.md). The larger result needs neither a PID nor correct labels for erroneous reports. The decoder is an ideal construction, not a claim that a canonical generator exists for arbitrary noisy inputs.

## Local-unit theorem

Let R be any commutative ring with identity, a in R, and true reports a u_i. Allow e disclosed erasures and t arbitrary surviving reports to be replaced by arbitrary ring elements. Set r=e+2t+1. Compute the following from the received elements w_i:
```
D = sum_{I: |I|=t+1} intersection_{i in I} (w_i).
```
If each maximal ideal of R excludes at least r of the original u_i, then D=(a) for every allowed fault pattern. When a is a nonzerodivisor, this condition is also necessary for this decoder.

For sufficiency, each (t+1)-set contains at least one honest report, so D is contained in (a). Fix a maximal ideal m. After the faults, at least t+1 honest u_i are still units in R_m. For that subset the product of the u_i times a belongs to the intersection; this places a in D_m. Since ideal equality is detected at all maximal localizations, D=(a). No flatness, primality of the ring or cancellation of a is needed here. For necessity, if a maximal m excludes fewer than r of the u_i, erase and overwrite enough of these reports (overwrite by zero) to leave at most t outside m. An intersection including a report overwritten by zero is zero; any other subset includes an honest generator in a m. Thus D is contained in a m, strictly smaller than (a) for a nonzerodivisor. This also shows why correctly recorded literal values at only a few integer radices do not test all the needed primes and closed points.

## Literal polynomial switches

Take R=Z[z], a=(1-z)^k, and r+1 polynomials. Their divided responses must be pairwise comaximal, since the local condition permits at most one nonunit at each maximal ideal. Cross-coprime step families satisfy this by Euler's geometric-sum Euclidean argument. Translations leave the criterion valid if only one report is shifted and all others have unit constant term: each unshifted quotient is comaximal with z. With e+2t+2 total reports, occupancy at slot zero must be at least e+2t+1 by the maximal ideal (2,z), and this construction attains it. The same library and rule work after specializing z to an arbitrary element of an arbitrary commutative ring: the local-unit condition follows by specializing the comaximality certificates. Recompute the ideal expression in the new ring; this does not assert that ideal intersections in general commute with specialization.

The exact symbolic seventh-moment mark cost is therefore 256r+16, as in the integer model. For the sixth moment the symbolic cost lies in {128r+14,128r+16}. The lower bound follows by looking at (2,z+1) instead: r odd values of the divided response at z=−1 force r switches of 128 marks. One extra switch is necessary (otherwise all r quotients are units in Z[z], inconsistent with the signed-unit coefficient constraint on a), and Newton identities require at least 14 marks for it. For the upper bound use the seven-step sparse product with lengths 1,2,3,4,5,7,11. Its positive support is {0,5,6,13,22,23,31,32} and its negative support is {1,2,10,11,20,27,28,33}. Take r superincreasing companion families of seven prime lengths, with no step primes shared across families or with the sparse product. This supplies the required pairwise comaximality. Using 14 marks in the extra switch over all rings is not settled by the integer-radix construction: the [named Frobenius orbits](prouhet-cyclotomic-norms-exact-witt-lift-depth.md) are explicit examples of points that the integer-only test can miss.

## Cross-transfer

The robust criterion is a local hitting condition, just as the [cap-42 bipartite erasure cover](gilbreath-cap42-global-robust-fingerprint-and-dual-erasure.md) requires distinct names after physically deleting a shift. The objects differ: one cover is evaluated at each maximal ideal, the other at each finite alias and erased offset. K4/XOR parity or the aggregate resultant alone does not identify these local witness sets. No prime-weighted sum is estimated here.
