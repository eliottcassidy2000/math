# Sharp rank versus width for a symmetric quadratic Smith alias

The [width-two golden example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0278f9a339354d72fb820130608587ce6f10ed8f/sources/marked-smith-clock-prescribed-algebraic-alias-bank.md) has rank ten. At the *same* probe, rank eight is possible if the radius grows to three, and no wider spectrum can do better. This is the symmetric counterpart to the [fixed-rank rational probe bound](https://github.com/eliottcassidy2000/math/blob/dffdcc29cfe848ea7634263e1629bb4c9624d31c/research/marked_smith_exact_rational_probe_rank_threshold_20261215.md). The [clock-versus-cokernel register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) suggests separating the phase question from this single-phase read.

**Theorem.** Let z>1 satisfy z+z⁻¹=A/B with gcd(A,B)=1 and A≥3B>0. Among distinct symmetric integer-offset spectra of equal rank whose exponential evaluations agree at z, the least rank is 2(A+B). Radius three attains it. At radius two the least rank is 2(A+2B), with no alias of radius at most one. Both examples distinguish at the second moment. The lower bounds do not impose a width cutoff except where stated.

## Rank lower bound

Subtract the spectra to get a nonzero reciprocal Laurent polynomial C over the integers. Its coefficient sum is zero, and its positive and negative coefficient masses each bound the common rank from below. Gauss's lemma and the equation at z give
```
C = [B(x+x^(-1))−A] Q,      Q in Z[x,x^(-1)].
```
To see divisibility even if z is rational, exploit reciprocity: 1/z is a second, distinct root. Clearing a monomial and dividing by the primitive polynomial Bx²−Ax+B then works in either case. The quotient is reciprocal and Q(1)=0. Thus q0 is even and the common positive and negative coefficient mass T of Q is a positive even integer.

If T≥4, select the sign of Q that does not contain the center (or either sign if q0=0). Negate Q if necessary to make it the negative sign. That negative support has at least two runs, one on either side of zero. On the indices in those runs, summing c_i=B(q_(i−1)+q_(i+1))−Aq_i gives at least (A−2B)T+4B: each run contributes two missing inward neighbor terms worth at least B apiece, and outside neighbors are nonnegative. Therefore C has mass at least 4A−4B≥2(A+B).

If T=2, the only options up to negation are a positive pair and a negative pair at distinct radii i<j, or a center coefficient +2 and a pair −1 at radius j. For two pairs take the positive pair at i. Adjacent radii give the positive coefficient A+B at ±j; separated radii give A at ±j plus total 2B at ±(i−1), counted as a single 2B at the center if i=1. In the center case, j=1 gives A+2B at ±1. For j≥2 the negative coefficient −2A at zero plus −B at ±(j+1) already forces the claimed mass.

## Equality and the golden replay

At radius three take Q=2−x²−x⁻². In C the positive side is ±1 each with multiplicity B and ±2 each with multiplicity A; the negative side is 0 with multiplicity 2A and ±3 each with multiplicity B. This specializes to rank eight for z=(3+√5)/2: the second moments are 26 and 18. The construction uses four rank-two blocks per side and the same single-field localization from the [width-two construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0278f9a339354d72fb820130608587ce6f10ed8f/sources/marked-smith-clock-prescribed-algebraic-alias-bank.md); on even powers all offsets are zero.

At radius at most two, Q has radius at most one, because multiplication by the reciprocal factor extends the outer support by exactly one in both directions. The zero-sum condition forces Q to be an integer multiple of x+x⁻¹−2, so the primitive mass is 2(A+2B). At radius at most one, the quotient would be constant and zero-sum, hence zero. For both primitives Q(e^t) has its first nonzero coefficient at t² and the other factor has nonzero constant 2B−A. This distinguishes the second moments.

These are sharp rank bounds for symmetric spectra. They do not identify the width, symmetry type, or marked order of the actual Project 11 quotient.
