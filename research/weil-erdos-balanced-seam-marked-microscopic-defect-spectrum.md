# Microscopic near-balance spectrum with the dyadic addresses retained

Use [the normalized separation theorem](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md) for the three-state scalar defect Δ=|2u−3v+2w|/v. It gives the first two levels. Here all fixed windows at the smallest-defect scale have an exact finite address dictionary. In particular, the second-best seam converges to **5/8**, a point at distance **1/8** from the closure of the exact balanced set. Small scalar defect at arbitrary depth need not mean small Euclidean distance from any truly balanced seam.

For a repeat/switch word of length L define the cost read
```
C_L=(3/2)^L · Δ/[9(1−Δ)]
```
on 0<Δ<2/5. Keep the original marked dyadic seam address. For a fixed cutoff R, the multiset of costs 0<C_L≤R stabilizes **exactly** at sufficiently large L. The surviving labels are the marked prefixes of length p ending with B and leaving u_p,v_p positive, evaluated at
```
c(P)=(3/2)^p u_p/v_p ≤ R.
```
There are finitely many for each R. A prefix's Euclidean limiting position is obtained by repeating its last bit forever. At minimal depth m=L+2 its actual seam lies exactly 3·2^(−m) from that limit: to the right if the prefix ends in bit 0, to the left if it ends in bit 1.

## Proof

The separation theorem says a nonzero defect below 2/5 is possible only with word P A^(L−p−1) B as above. The ratio immediately before the final B is t=c(P)(2/3)^(L−1), and Δ=t/(t+1/6), giving C_L=c(P) exactly. The positive finite u_p/v_p after a switch lies between 1/10 and 3/2: before that switch the invariant-region denominator 4(t+s) is at most 10, and the two exceptional pre-entry rays cannot give positive finite t. Thus c(P)≥(3/2)^p/10. For a bounded R it suffices to enumerate p≤log_(3/2)(10R), and then choose L large enough for one intervening A and Δ<2/5 uniformly. Conversely every such prefix yields one eligible seam. The final two bits are 11 when extending an infinite constant-0 tail, or 01 when truncating an infinite constant-1 tail. Their represented values give the stated displacements.

For R=1, only p≤5 need be inspected. Applying A:(u,v,w)→(4u,6v,v) and B:(u,v,w)→(v,4(u+w),4u) gives the following 13 marks:
```
cost       limiting positions
3/8        1/2
27/64      5/8
9/16       1/4, 7/8, 9/8
81/128     5/16
27/32      1/8, 7/16, 15/16, 17/16, 11/8
243/256    5/32, 43/32
```
For example the first two prefixes are 01:B and 01:BBB. The first coordinate limit is a true accumulation point, but the second lies strictly inside the empty interval (1/2,13/16) of [the exact balance closure](https://github.com/eliottcassidy2000/math/blob/15e00597e1d1791d4ff6f0878eb634f33d12c6c9/research/weil-erdos-balanced-seam-double-accumulation-tube-law.md), hence the claimed positive distance. The third cost already has multiplicity three, with two of its limiting positions lying in gaps of the exact closure.

If N(R) counts marks with cost ≤R over all prefix lengths, then N(R)=Θ(R^β), β=log 2/log(3/2). For the upper bound sum the number of binary words through the upper cutoff for p. For the lower bound use the 01 start with first and last letters B: any intervening word keeps positive u,v, and all 2^(p−2) such prefixes at one length have cost ≤(3/2)^(p+1). This is a count of fixed microscopic levels, distinct from the [bulk near-balance exponent](https://github.com/eliottcassidy2000/abstract-structures/blob/976bf8553fe795eebeb0e8d087e544d846ec6c85/abstract-concepts/erdos-dyadic-seam-near-balance-exponent.md) and from [leading-profile mass weighting](https://github.com/eliottcassidy2000/math/blob/940a3c36b98e46de0474e3d8fd42df8dfccad2ae/research/erdos-balanced-dyadic-seams-count-and-profile-weighted-limits.md). All statements concern the reference omission host.
