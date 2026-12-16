# Complete mixed read budget at all isolated-bit Gilbreath scales

[Neményi's two families](https://github.com/eliottcassidy2000/math/blob/673b73dac9fb14e6cbd8aea2a74d9fb8de805ec9/research/gilbreath-rule90-penultimate-window-budget-and-binary-gap.md) distinguish the penultimate pooled budget at scales 21 and 37. The argument below handles *any* pattern of isolated binary ones, not only a low consecutive run plus one high pair.

Let s>0 have no adjacent binary ones, b=2^popcount(s), and assume a two-value tape. Its apex index set is B=Sub(3s) and a depth-s pooled window at shift u is u+P, P=Sub(s); known endpoints are 0 and 3s. With up to r pooled windows the smallest number of direct reads is:
```
 b²−2−rb                         if 0≤r≤b−2,
 b−2                             if r=b−1 and s=2^a(4^t−1)/3 (t≥1),
 b−1                             if r=b−1 and s is any other isolated-bit scale,
 0                               if r≥b.
```
The middle two alternatives concern the *entire* binary pattern: one extra empty bit between any two ones forces the larger budget, no matter how many other runs lie above or below it. These costs apply with feedback as well.

## Maximal savings means a disjoint interior packing

The exact raw budget for chosen windows is the least Hamming weight remaining after adding a subset of their parities to the apex row and deleting known endpoints. At any leaf of an adaptive protocol, that row must lie in the span of observed parities, else some two inputs give the identical leaf and opposite apex. Each window saves at most b reads. Achieving the count b²−2−rb requires r mutually disjoint windows entirely in the apex interior: any overlap, any mark outside the target, or any hit on a known endpoint wastes some of its b incidences.

Because s has isolated ones, the bits of s and 2s are disjoint. Thus shifts Sub(2s) give b disjoint canonical translates partitioning B. Avoid the two endpoint translates for r≤b−2. At r=b−1 skipping just one endpoint translate leaves b−1 direct reads, so the penultimate answer is either b−2 or b−1. At r=b all are covered. In a single alternating run, normalize by 2^a and write 3s=4^t−1: B is the full interval. Delete the canonical block containing the right endpoint; it also contains the adjacent position. Shift the remaining partition by 1, as in Neményi's construction. It avoids both endpoints and proves b−2 (including the one-bit case).

## Any split between runs blocks the penultimate packing

Normalize the lowest bit to zero. Choose a gap of at least three between occupied bit positions, and write s=ℓ+Qh, where Q is the power of two at the first high bit and ℓ,h≥1. Since the highest low bit is at most log₂(Q)−3 and the low bits are isolated, 4ℓ<Q. In the labelled low/high coordinates the entire apex is the product
```
B_L × B_H = Sub(3ℓ) × Sub(3h),
```
and every translate of P wholly in B is a rectangle of two translated masks P_L=Sub(ℓ), P_H=Sub(h). Indeed its lowest address has low component ≤3ℓ, adding the low footprint moves by at most ℓ, and 4ℓ<Q prevents any carry into the high coordinate. Put b_L=|P_L| and b_H=|P_H|, so b=b_L b_H.

Suppose b−1 wholly interior disjoint windows exist. Exactly b_L b_H points remain uncovered. In each low-coordinate fiber the number uncovered is a multiple of b_H, and in each high-coordinate fiber it is a multiple of b_L, because each window meets that fiber in a full translated factor. Thus at most b_L low coordinates and b_H high coordinates can be missing anything. Their product has at most b_L b_H points, so the missing set is **exactly** a rectangle U×V of sizes b_L and b_H. Since the two endpoints are missing, U contains 0 and 3ℓ, while V contains 0 and 3h.

Now a fully covered high-coordinate fiber is a disjoint tiling of B_L by translates of P_L. That tiling is unique: write supports as polynomials over F_2 and divide (1+X)^(3ℓ) by (1+X)^ℓ. The shifts are forced to be Sub(2ℓ). Therefore any rectangle whose low translate is *not* canonical must avoid all those fully covered high fibers. Its high translate must lie entirely inside V, and by cardinality must equal V. But a high translate has diameter h, and V includes 0 and 3h, a contradiction. It follows that all low translates are canonical. In any high-coordinate fiber of V exactly one canonical low block is absent, so U would be a single translate of diameter ℓ. This contradicts its containing 0 and 3ℓ. Hence no such packing exists.

If the original scale had a power of two factored out, a fully contained shift must be divisible by that power, so the same argument applies after dividing. Exhaustive disjoint-packing tests at all 33 eligible scales ≤128 with at most three ones agree. Example: scale 85 is one long alternating run and 15 marks leave 14 direct reads; scale 165 has two separated alternating runs and 15 marks leave 15. This is a theorem for the binary read model, not an integer prime-wall bound.
