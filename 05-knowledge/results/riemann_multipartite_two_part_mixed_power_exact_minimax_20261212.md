# Mixed real powers can force an interior midpoint in the two-part inverse

2026-12-12. [Euler's finite modulus](https://github.com/eliottcassidy2000/math/commit/fb6889f776bdc8e48267df9864c27a4c32bc6f5e) addresses a single sampled power above two. Here is the complementary case below two and the exact finite choice when several real power readings compete.

Let j sorted slots lie below the unresolved adjacent pair and ℓ above, all in [0,1], with total T. The exterior entries agree across the two profiles and the pair sum is fixed within each comparison. Fix a displacement r>0 and read any finite collection of powers λ>1 with positive weights w_λ. The measurement cost is the largest weighted absolute power-sum difference. The feasible midpoint interval is
```
M_- = max(r,(T−ℓ+jr)/(j+2)),
M_+ = min(1−r,(T−ℓr)/(ℓ+2)).
```
No such comparison exists if M_->M_+. Otherwise the exact minimum measurement cost is
```
min_(M∈[M_-,M_+]) max_λ  w_λ D_λ(M), 
D_λ(M) = (M+r)^λ+(M−r)^λ−2M^λ.
```
This is attained by the balanced/spread comparison (M,M) versus (M−r,M+r), for an optimizing M.

The optimum is explicit as a single monotone crossing: let U be the maximum over λ>2, V the maximum over 1<λ<2, and W the (constant) λ=2 cost, treating an absent group as zero. U is increasing when present, V decreasing when present. If U(M_-)≥V(M_-), choose M_-; if V(M_+)≥U(M_+), choose M_+; otherwise choose the unique crossing U=V. Taking the maximum with W changes the error value but never invalidates that optimal choice. In particular a lone sampled power **below two** requires the largest midpoint, the reverse of a power above two.

## Proof

Write the pair half-spreads as s and s+r at a common midpoint M. For every λ>1 the even function (M+s)^λ+(M−s)^λ is convex in s, so its increment over a length-r interval is minimized at s=0. Balancing the inner pair only relaxes every exterior ordering requirement simultaneously. At the resulting outer spread r, the exterior sums range independently over [0,j(M−r)] and [ℓ(M+r),ℓ]. Adding 2M and imposing 0≤M−r≤M+r≤1 gives exactly the displayed interval. Every point is attainable, for example by using constant entries separately in the lower and upper blocks.

The derivative D_λ'(M) is the centered second difference of the function λ x^(λ−1). This function is concave below λ=2 and convex above; the sign is strict if λ≠2 and r>0. Thus the two envelopes are monotone in opposite directions, proving the crossing prescription. The boundary λ=2 gives exactly 2r². This treats arbitrary real λ>1 without an integer-moment approximation.

## An exact interior optimizer

Take j=ℓ=1, T=7/4, and r=3/8. The point M=25/64 lies strictly inside [3/8,11/24]. Its spread endpoints are 1/64 and 49/64. The two raw errors at λ=3/2 and λ=3 are respectively 47/256 and 675/2048, by the squares 1,25,49 and the identity D₃(M)=6Mr². Give the first reading weight 256/47 and the second weight 2048/675. They meet at weighted error 1, and the balancing point is genuinely interior. Exterior values 0 and 62/64 witness feasibility. No endpoint midpoint attains this mixed-power optimum.

This exact comparison optimizes over lists with the specified T,j,ℓ,r, not over a fixed exterior list, where the midpoint is already determined by its sum. It is an inverse problem for multipartite moments, not a bound for the #600 threshold.

**Receipt.** The replay checks the rational power values, physical feasibility and centered cubic identity using only integer arithmetic. Monotonicity and minimax sharpness are proved above. Run in Node; success is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
// Midpoint 25/64, displacement 24/64, endpoints 1/64 and 49/64.
const M=25n,r=24n,B=64n;
const cube=(M+r)**3n+(M-r)**3n-2n*M**3n;
const threehalves=7n**3n+1n**3n-2n*5n**3n;
ok(2048n*cube===675n*B**3n,"cube discrepancy");
ok(256n*threehalves===47n*8n**3n,"three-halves discrepancy");
ok(24n<M&&3n*M+3n*r<112n+2n*r&&3n*M+r<112n,"midpoint feasibility");
ok(2n*M+62n===112n&&62n>=M+r&&62n<=B,"actual spectator");
ok(6n*M*r*r===cube,"cube identity");
```
