# Isolated LRC(14) witnesses lie on gcd clocks

**Status: PROVED** for the point components of the good-time set. This is an adaptive endpoint decoder, not a lower bound on loneliness. In contrast to a [fixed prime bank](riemann_lrc14_three_shell_short_transfer_20261210.md), the clocks depend on the actual speed pairs. For the setting of tight instances see [Goddyn–Wong](https://www.sfu.ca/~goddyn/Papers/063tight_lonely_runner.pdf).

Take positive integral relative speeds V and t modulo 1. A good time has every distance at least 1/14. A contact speed has distance exactly 1/14, and its sign is + for fractional part 1/14 and - for fractional part 13/14.

## Sparse generator for point components

A good time is isolated iff there are contact speeds of both signs. The derivative of a contacting distance is the positive speed for sign + and its negative for sign -, since 1/14 is away from integer and half-integer cusps. Opposite signs therefore block both one-sided perturbations. If only one sign is present, perturb to the other side of its bound: all contacts move strictly in and the noncontacts retain their margin. If there are no contacts, the time is already interior.

For a pair v,w, write delta=gcd(v,w), u=v/delta and b=w/delta. An opposite-contact time exists iff
`u+b = 0 mod 14`.
In this case u and b are units mod 14 because gcd(u,b)=1. For the sign choice + at v, - at w, the complete candidate clock is
`delta*t = u^(-1)/14 mod 1`,
and reversing signs negates the right side. Indeed the two congruences are u*delta*t=1/14 and b*delta*t=-1/14 modulo 1. Adding the cross-multiplied equalities gives 14|(u+b). The displayed value then satisfies both equations, and any two solutions differ by a common period of the coprime speeds u,b, so differ by an integer in delta*t.

Each nonempty signed pair clock contains exactly delta candidates modulo 1. To recover all isolated good times, retain only those candidates passing the other speed inequalities and take the union. In particular no pair of the specified shape means no isolated witnesses; it does not distinguish a genuine good interval from an empty good set. Moreover every isolated witness has reduced denominator divisible by 14.

## Collision rule between marked clocks

For clocks delta*t=a/14 and eta*t=c/14 modulo 1, with a,c units mod 14, put g=gcd(delta,eta). They overlap iff
`(eta/g)*a = (delta/g)*c mod 14`.
When they do, their intersection is one translate of (1/g)Z modulo 1, so has exactly g elements. Necessity is by eliminating t; sufficiency follows from Bezout for delta/g and eta/g (or from the ordinary two-modulus CRT on a common time grid). If the 2-adic or 7-adic valuations of delta and eta differ, the equality cannot hold: exactly one reduced coefficient vanishes modulo that prime. Thus many candidate clocks can be deduplicated or kept disjoint at the marked level, without evaluating the full 13-speed predicate. Replacing signed residues by clock lengths would lose this test.

## Primitive examples with linearly many isolated points

Let D=14m and use the 13 speeds {1,D,2D,...,12D}. They are primitive. For k in {3,5,9,11}, choose t=(j+k/14)/D. All twelve scaled speeds are good because k is a unit mod 14, and both contact speeds among them are present: the inverse of k mod 14 and its negative lie between 1 and 12. The speed 1 has strict margin precisely when t lies strictly between 1/14 and 13/14. For j=m,...,13m-1 this holds, giving 12m isolated good times per k and hence at least 48m distinct times. So the point component count is not bounded solely by the number of speeds or by primitivity.

The interval components require a different evaluation. In particular the pair filter does not justify discarding an interval just because its endpoints have no opposite-sign witness.
