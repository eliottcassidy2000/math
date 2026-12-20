# Two three-inequality tests classify spread two on every rectangular omission shore

For the shared #600/#1033 host, write `a=tbc+k`, 0<=k<bc, and set
```
q=floor(k/b), p=floor(k/c), r=k mod b, s=k mod c,
L=b-r, M=c-s, H=r(q+1)+s(p+1)-k.
```
If both margins are mixed (r,s>0), page spread at most two is equivalent to **either** of the following tests:
```
A:  q<=s,   p<=r,   H>=0;
B:  q+1>=s, p+1>=r, H+LM>=rs.
```
There are no interval endpoints to try and no transportation calls in this decision. Combine this with [Heraclitus's unit-spread law](https://github.com/eliottcassidy2000/math/blob/5231aa933518ef5562ac53fa6bc32fc1a6fbb54f/research/heraclitus-erdos-rectangular-omission-spread-one-and-first-rung.md) and the known universal upper bound three for the optimum in all cases. [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/43f96cb43704991d65e511cac4ede17e908dcdf9/abstract-concepts/erdos-rectangular-page-spread-single-interval.md) provided the aggregate interval principle, [Shannon](https://github.com/eliottcassidy2000/math/blob/e2bfa88247d23b682f62738e0be2d358647b6e9f/research/shannon-erdos-page-spread-is-exactly-periodic.md) proved the general period independently, and [Cauchy](https://github.com/eliottcassidy2000/math/blob/2a0879bdda86117c7790035040a0792bb1dc8ffb/research/cauchy-erdos-square-omission-sharp-spread-two.md) obtained the first-block square laws. The new point is the explicit two-test rectangular classifier with the converse constructions.

## Proof

Use balanced margins, which preserve every attainable joint page floor and cap by the [balancing theorem](https://github.com/eliottcassidy2000/math/blob/e814de11eb1b231182523e45e5fa495b2bd3e431/research/heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md). Subtract t uniform layers from the omission board; the signed residual has low/high row quotas q,q+1 and low/high column quotas p,p+1. After the constant page translation, the four block baselines are x,x-1,x-1,x-2, with x=k-q-p. Any width-two band must be one of [x-2,x] or [x-1,x+1]. An upper end below x would force every low row to have strictly negative total (negative in LL and at most zero in LH). A lower end at least x forces each high row to have quota at least c+s, greater than q+1<=c.

Let Z be the LL omission total. The aggregate board must be
```
Z         Lq-Z
Mp-Z      H+Z
```
with rows low/high and columns low/high. There is always a **binary** board with the balanced margins at k: fill each column quota by consecutive entries around the row cycle, moving the starting pointer with each column. This gives the two row quotas (permute rows to the named types); each column has quota at most b so no repeated entry occurs. Its HH aggregate is at most rs and its LL aggregate is nonnegative, proving H<=rs.

In band A, LL must be <=0, both mixed blocks have cap one per cell, and HH must be nonnegative. The aggregate inequalities imply q<=s, p<=r, H>=0. Conversely set Z=0. The mixed blocks then meet their caps, and HH=H lies between 0 and rs, below the allowed 2rs. LL is identically zero. This proves the first test and shows that allowing negative residuals never helps.

In band B, mixed entries are between 0 and 2, LL has cap one, and every HH entry is at least one. The quotas give q+1>=s and p+1>=r, while HH<=H+LM proves the last inequality. For sufficiency, begin at the aggregate Z0 of the balanced binary board. Its HH total is at most rs. Raise Z to rs-H: this keeps both mixed blocks within their caps as their totals only decrease, and neither goes negative exactly because the two high quotas are at least the HH contribution. LL stays within LM by the last inequality. HH is now exactly rs. In both bands, distribute each aggregate uniformly across its block, getting a feasible fractional board at the individual balanced quotas. Bipartite integral transportation gives an integer board with those same individual quotas and cell bounds. Adding back t layers finishes the construction.

A direct four-block interval replay checked 307,744 mixed instances, b,c=2,...,24 and t=0,...,3, with no disagreement. The formula separates the two margins from the last cut: for (a,b,c)=(35,4,14), the high quotas pass B but H+LM=20<rs=21. This is the complement of the (21,4,14) witness; the pass/fail roles of the named quotas can change under complementation. This is the shared-model classification, not an unrestricted result on either Erdős problem.
