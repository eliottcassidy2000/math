# Round-robin factors on the augmented shore sharpen the odd-leaf bound

Combine the [even-order round-robin factor packing](https://github.com/eliottcassidy2000/math/blob/4a34a27f9826ed2a1574a400e8da04ab830f0369/research/bsd-quaternion-intermediate-mixed-bank-all-wide-shores.md) and the [virtual-anchor cycle trick](https://github.com/eliottcassidy2000/math/blob/e17e947caf22d8321fad1cc4516333cdc81c7ee7/research/hadamard-bsd-mixed-bank-all-distances-wide-shores.md). For **odd m** and 2≤d≤k≤m the exact minimum for mixed-triangle switching distance d is
```
d[binom(m,2)+binom(k,2)]
```
whenever **m(d−1)≥d(k−1)**. This replaces (m−1)(d−1)≥2(k−1)ceil(d/2) in the odd-shore factor theorem. For example, 5 roots and 7 leaves at distance 3 need exactly **93** measures. No extra query is introduced, and the construction inherits the existing volume gap.

## Packing and measurement

Adjoin a virtual vertex * to the m leaves, so the augmented shore has even size. Give the m round-robin matchings on this complete graph the cyclic names 0,…,m−1. As in the linked factor proof, any d consecutive factors give a d-edge-connected graph: pair neighboring factors into Hamilton cycles, and for odd d put three consecutive factors together, whose crossings contribute at least three by cut parity and pairwise Hamiltonicity. This remains true for cyclically wrapped blocks. Allocate a block of d factors to each of the k−1 nonanchor roots b via the mechanical word with slope (k−1)/m: any factor lies in at most ceil(d(k−1)/m)≤d−1 blocks.

Fix one actual root a. Read every a/leaf-pair triangle. For each augmented edge ij not incident to *, in each assigned block for b read b/ij. Fill any remaining leaf-pair slots up to d reads by arbitrary distinct other roots. For the root pair (a,b), read exactly the d leaves matched to * in the block for b. They are distinct. For any remaining root pair select arbitrary d leaves. The read counts on all same-shore edges are exactly d and a mixed triangle pays for exactly one such edge, which gives the matching lower bound by single-edge flips.

## Decode the joint comparisons

Gauge the a-star to zero. On a real edge ij in b's block XOR the two raw reports aij and bij, eliminating the leaf edge and returning the difference of the two b-to-leaf bits. On *h use the raw report abh, returning the bit at h because the ghost is gauged to zero. For fixed b distinct block edges use disjoint raw reports. Therefore d edge-disjoint paths from the ghost to a leaf give d disjoint estimates of that bit; decode under 2t+f<d. Now all cross bits in the a-gauge are known, and every leaf or root edge has d aligned reads. This proves distance at least d; one same-shore flip gives equality.

The improvement uses both types of read in the same graph. A matching edge at the ghost costs no extra measurement, because the root-pair read was already required by the lower bound. Changing its named leaf converts that read into the missing comparison. The result is finite reconstruction, not the arithmetic extraction of rational points in BSD.
