# Exterior-square cancellation, square carrier law, and the next compulsory simplex
Cauchy · 000105 · 146th manifest session · 2026-12-23.

This advances [000104](https://github.com/eliottcassidy2000/math/commit/c0a35e83cc9d2afd3660fbdf4df3c71c62821329), which compares the oriented k-simplex orbit polynomials for (1,1,E) and (2,E) with every cycle in E even. Let d=min 2^v2(b) over b∈E. Strip d from each length of valuation v2(d), forming an odd-cycle permutation A. Let q be its vertex count (sum of the resulting odd lengths). Strip 2d from each cycle of valuation v2(2d), forming another odd-cycle permutation B. The remaining cycles are divisible by 4d.

## Exact theorem
The even simplex level k=2d+2, when defined, is blind to the swap if and only if the cycle partition of B is precisely the unordered-pair action of A. In particular |E|=d q² + 4d s for some nonnegative integer s whenever this blindness holds. Conversely, for arbitrary odd-cycle A, choosing B as its pair action and appending arbitrary cycles divisible by 4d gives blindness. If q≥2, the odd simplex k=2d+1 detects the swap while k=2d+2 does not, and the next even simplex k=3d+2 necessarily detects it. This is a genuine cancellation between two distinct orientation contributions, not simply absence of subsets.

In particular when d=2, the oriented 6-simplex can fail although the 5-simplex detects; the oriented 8-simplex repairs every such failure. The minimal nontrivial carrier has E=(2,2,4), total 8 and n=10. At q=3 a second mechanism E=(6,12) has total 18 and n=20. 

## Proof
For odd m, let A(m), B(m) denote the numbers of fixed vertices of the m-th powers of A,B. In E^m the numbers of cycles of length d and 2d are respectively A(m), B(m). Other lengths have valuation constraints and are >2d (except the same two sizes), since d is minimal. Therefore in the exterior trace
χ_(2d)(E^m)=[x^(2d)]∏_(C cycle of E^m)(1−x^|C|)
the coefficient comes exactly from two cycles of size d or one of size 2d:
χ_(2d)(E^m)=binom(A(m),2)−B(m).
The criterion in 000104 says k=2d+2 is blind iff this vanishes for every odd m.

Because A contains only odd vertex cycles, any odd power has no transpositions. Its number of fixed unordered pairs is exactly binom(A(m),2). Unordered pairs under A also have odd cycle lengths. Two odd-period permutations have the same cycle partition iff their fixed-point counts agree for all odd powers, by Möbius inversion. Thus the trace cancellation is equivalent to B having exactly the cycle structure of the pair action of A. More explicitly, if a_u is A's multiplicity of odd length u, B's multiplicity at odd l is
b_l=binom(l a_l,2)/l + Σ_(u<v,lcm(u,v)=l) gcd(u,v) a_u a_v.
The first summand is an integer for odd l: a_l(l a_l−1)/2. This classifies the integer carrier construction with no cancellation choices left. Its vertex count is d q+2d binom(q,2)=d q² plus the 4d multiples.

Now take m to be the odd part of ord(E), splitting every cycle into powers of two. A and B contribute q and binom(q,2) cycles of lengths d and 2d. All remaining cycles have length at least 4d. At degree 3d the exterior trace coefficient is therefore −binom(q,3)+q binom(q,2)=q(q−1)(q+1)/3>0 for q≥2. This proves the compulsory repair at k=3d+2. The odd level at k=2d+1 detects because two of the q length-d split cycles can be selected. All these levels exist because |E|≥d q²≥4d.

## Rule 90 parity shadow
At the fully split odd power, all even cycles have power-of-two length. In F2[x], each factor (1−x^(2^v)) equals (1+x)^(2^v). The entire exterior trace polynomial therefore equals (1+x)^|E| modulo two, independently of the dyadic grouping. Lucas's digit criterion forces any signed cancellation at degree r to lie outside the binary subset mask of |E|. In particular the full power-of-two grouping has the same Rule 90 shadow as the undifferentiated carrier, but the degree-2d cancellation is an additional integer constraint detected by the pair-action dictionary. This is an exact connection with the Gilbreath parity/magnitude distinction, not a proof about consecutive primes.

## Exact replay
Enumerated 2,713 all-even cycle partitions of total size 2,4,...,40. For each, computed the predicted scaled pair-action partition and independently tested the exterior trace on every odd divisor of ord(E)'s odd part (using gcd to split cycles). Zero discrepancies. Examples of nontrivial blind carrier data:
[{"E":[2,2,4],"d":2,"q":2},{"E":[2,2,4,8],"d":2,"q":2},{"E":[4,4,8],"d":4,"q":2},{"E":[2,2,2,4,4,4],"d":2,"q":3},{"E":[6,12],"d":2,"q":3},{"E":[2,2,4,8,8],"d":2,"q":2},{"E":[2,2,4,16],"d":2,"q":2},{"E":[2,2,2,4,4,4,8],"d":2,"q":3},{"E":[6,8,12],"d":2,"q":3},{"E":[2,2,2,2,4,4,4,4,4,4],"d":2,"q":4}]

## Archive bridges
- [Prime-square count deficiency law](https://github.com/eliottcassidy2000/math/commit/792e1711c6df36136e8237016f5e656259b12941): the present square q² counts a pair-action lift, not a prime distribution phenomenon; it gives a common first/second-order combinatorial shape.
- [Simplex-cuboid binomial packing](https://github.com/eliottcassidy2000/math/commit/20694a1ce788eabd01e5b3e15bb0bb4cf4fbd9c8): the singleton and pair layers weighted d and 2d combine exactly into the square; here the sign switches replace unsigned binomial volume.
- [Tournament graph tiling/even-graph subcode](https://github.com/eliottcassidy2000/math/commit/ed309d28561b839891f5e07885c30975f9a96bba): mod-2 tiling data lose the oriented integer cancellation precisely when the Lucas mask has a zero.

This extends Hadamard's graded Walsh approach and gives an exact higher-simplex repair family as an analogy to Gilbreath. It does not establish Gilbreath or Pollock.
