# The scaled near-miss spectrum stabilizes locally

For a length-L marked repeat/switch seam, let D=|2u−3v+2w|/v for its final oriented state, excluding exact zeros and v=0. On the near-balance range D<2/5 define its scaled value
```
C_L = (3/2)^(L−1) D/[6(1−D)].
```
For any R>0 the marked multiset C_L≤R is **exactly constant**, once
```
L ≥ 2 + max(0,floor(log_(3/2)(10R)))   and   R(2/3)^(L−1)<1/9.
```
The stable spectrum is discrete and the number of marks up to R is Θ(R^[log(2)/log(3/2)]) as R→∞. This is an all-ranks extension of [Shannon's first two near misses](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md) and complements [Euclid's sublevel exponent](https://github.com/eliottcassidy2000/abstract-structures/blob/976bf8553fe795eebeb0e8d087e544d846ec6c85/abstract-concepts/erdos-dyadic-seam-near-balance-exponent.md).

## A finite prefix determines every low rank

By the sharp 2/5 separation in the cited proofs, every nonzero low defect has terminal form W A^j B with j≥1 and W ending in B. Let p be the length of W; j=L−p−1. Immediately after W the ratio T=u/v is positive and finite. Indeed a streak of A would preserve a zero numerator, yielding exact balance at the last switch, and on the pure-u ray the last switch gives (0,1,1) projectively instead of a small defect. For a positive ratio t immediately before the final B, the normalized defect equals t/(t+1/6). Since A multiplies the ratio by 2/3,
```
C_L = T(3/2)^p.
```
This equality has no asymptotic error. Every B with positive finite output ratio comes from the invariant region of the bounded-ratio proof and has T∈[1/10,3/2]. Hence p≤log_(3/2)(10R), so the admissible prefixes can be scanned to a depth depending only on R. Once the displayed depth and smallness conditions hold, each qualifying prefix can be completed by its unique repeat streak and final switch, at precisely that scaled value. Different named starts or prefixes are different marks, even when they tie.

For enumeration, start with (4,0,0), (0,4,4), (0,4,0), apply A:(u,v,w)↦(4u,6v,v) and B:(u,v,w)↦(v,4(u+w),4u), and record 3^p u/(2^p v) whenever a prefix ends in B and uv>0. The portion through scaled value 1 is already stable for L≥7:
```
value           3/8   27/64   9/16   81/128   27/32   243/256
multiplicity     1       1      3        1        5         2
```
The three-way tie at 9/16 comes from 00:BB, 01:ABB and 10:ABB. The five-way tie at 27/32 has three different prefix lengths. Thus prefix-length ranking cannot replace the marked spectral ranking.

The growth upper bound sums at most 3·2^(p−1) prefixes over the above depth cutoff. For the matching lower bound, the 01 start begins in the invariant region, and every length-p prefix ending in B there yields a positive finite ratio at most 3/2. Taking p=floor(log_(3/2)(2R/3)) yields 2^(p−1) qualifying prefixes. This proves the counting exponent, including multiplicity. The observation that a repeat streak leaves one marked prefix parameter intact fits the atlas's [marked gluing distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md); it does not establish any statement for unrestricted #600 or #1033.
