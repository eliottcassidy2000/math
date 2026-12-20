# The ternary trade lift needs no wheel dilation

In [Neményi's affine family](https://github.com/eliottcassidy2000/math/blob/20c8317069d0d0a1ddf5655ede9107837ad7d060/research/nemenyi-gilbreath-ternary-trade-affine-lifts-unbounded-precision.md), the universal wheel factor 385 can be dropped at every precision. In fact the exact minimum span **inside that fixed perturbation family** uses b=1, including when all three shapes must admit one common start residue at every prime. The exact apex is then 3 forever. No actual consecutive-prime realization is asserted.

## Wheel calculation

Let O_i be the old physical offsets, and let Y_i be the prefix sums of (1,−1,−2,0,−1,0,0,0,−2), with Y_0=0. The new offsets are b(M O_i+2Y_i). Put M=3^(k−2)j with M>13 and b≡1 mod 3, to retain the original trit certificate and gain alignment mod 3^k. The total span is b(70M−10).

At 2 all offsets are even; at 3 the prescribed two residues are unchanged. For primes 5,7,11 the only bad unscaled M residues are respectively {2,3,4}, {3}, and the empty set. This list is identical whether one tests each word separately or tests the union of the three offset sets. It is obtained simply by inserting every M residue in M O_i+2Y_i and checking if the resulting set has p elements. The union has at most twelve actual sites, so there are no obstructions at primes ≥13. At a bad residue the corresponding prime must divide b. In particular, a bad 5 forces b≥10 (not b=5, because of b≡1 mod 3), and a bad 7 forces b≥7.

## Minimum at each precision

For k=3,4,5 the least unscaled valid M above 13 is 15,36,81, giving spans 1040,2510,5660. For k≥6, 3^(k−2)≥81 so the lower-height condition is automatic. In the order k mod 12=0,1,…,11, the smallest valid j is

    4, 3, 1, 2, 4, 3, 1, 5, 4, 3, 1, 2.

Indeed 3 has order four modulo 5 and six modulo 7. At each residue k mod 12, test j=1,...,5 using M mod 5∈{0,1} and M mod 7≠3. Thus span≤350·3^(k−2)−10, using b=1. Dilation to escape a bad residue cannot improve this: its smallest possible span is at least 7(70·3^(k−2)−10), which exceeds the displayed unscaled bound. For k=3,4,5 the sharper lower bound 7(70M_min−10), using the first multiple above 13, likewise exceeds the explicitly listed unscaled spans. Dilating a valid residue gives a worse span immediately. This proves the minima within the named family, not over all perturbations or all actual prime words.

Common start residues on the small wheels are useful for locating the templates. They do not put the three words at the same actual prime start, since their selected and omitted positions differ. The original separate blocker construction and Dickson condition remain the step to consecutive primes.
