# Positive folded runs: sharp four-gap span and a cheaper fourteen-period tape

This extends the [two-parity gap packing bound](https://github.com/eliottcassidy2000/math/commit/45dbbc08ecdf986eeb34c828612588dd08c4a92d). Let G be a sequence of positive integer half-gaps and put B_i=|G_{i+1}−G_i|. Assume B_i≡r mod Q for 0<r<Q and B_i≠B_{i+1}. The latter condition means that the next folded row is strictly positive at the marked sites.

## Sharp local improvement

Every four consecutive half-gaps sum to at least **2Q+4+2r**. This is sharp without a wheel or periodic continuation: use (1+r,1,1+Q+r,1+Q). Hence n=4k+s half-gaps cost at least k(2Q+4+2r)+s in half-span; when s=3, add Q+2r to the remainder bound. For three sites the two step magnitudes are at least r and Q+r. If the middle site is a trough the minimum sum is Q+2r+3. If it is a peak, the sum is at least 2Q+r+3, and a monotone block costs at least Q+3r+3. Multiply by two for physical span. The added 2r per full block is not just a count of large gaps.

Write the three step magnitudes as x,y,z. If any two successive signed steps have the same sign, the associated length-two displacement is at least Q+2r and the other length-two displacement at least Q, by reverse triangle inequality. Summing the two disjoint endpoint pairs proves the bound. Otherwise, reverse the four sites if necessary so the signs are +,−,+. Each length-two displacement is at least Q. If the two smaller endpoints on the parity edges are adjacent, their difference is at least r. If they are not, they are the exterior endpoints, with x>y>z, and their difference is x−y+z≥Q+r. In either case their sum is at least 2+r. Adding twice that sum to the two displacements gives the result.

## Periodic minimization is not a four-state problem

For odd Q, every four-period admissible tape (including the join at the boundary) has mean half-gap at least **1+Q/2+r**, attained by (1,1+r,1+Q+2r,1+Q+r). To prove this, the signed steps must have two plus and two minus signs: a 3:1 split would give 2r≡0 mod Q. Subtract the minimum gap and rotate so it starts at zero. If the signs alternate, the other trough c is a positive multiple of Q, since it equals a difference of unequal step sizes. Both peaks are at least c+r, and the peaks differ by at least Q, so the translated sum is at least 4Q+2r ≥2Q+4r. Otherwise the signs after rotation are +,+,−,−. Let their magnitudes be x,y,z,w. The sum of the four translated heights is (x+y)+(x+w)≥2Q+4r, since x differs from both y and w. Restore the minimum gap, which is at least one.

But for **every integer Q≥3** with r=Q−1 there is a valid period 14:
```
(3Q,1,2Q,3Q−1,Q,1,3Q,Q+1,2,3Q+1,Q+2,2Q+1,2,Q+1).
```
Its cyclic folded row, in units B=r+Qk, has
```
k=(2,1,0,1,0,2,1,0,2,1,0,1,0,1).
```
Every neighboring pair is unequal, including wraparound. The mean is (20Q+11)/14, strictly below the best four-period mean 3Q/2 when Q>11, saving (Q−11)/14. In particular at Q=105 the saving is 47/7 per half-gap. No claim that 14 is the global optimal period. At Q=105 this particular tape actually fails the mod-3 wheel: the partial sums of its physical gaps hit all three residue classes. So its cheaper cost applies to the folded-run constraint by itself, not to consecutiveness or even to wheel-admissible realization.

The two parity paths are the archive's [marked square-sum endpoint comparison](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) in the limited sense that keeping endpoints separate makes the sum sharp. The four-site saturation is a [cross-fold Rule 30 read](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7): adjacent step magnitudes constrain the minima of two otherwise separate pairs. And the 14-period search is a physical-cost version of the [clock versus cokernel distinction](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc), with a different carrier: the shortest visible period need not minimize a marked cost. None of these tape bounds is a proof of the leading Gilbreath wall.
