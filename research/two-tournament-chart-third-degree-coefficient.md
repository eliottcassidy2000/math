# The third simple-degree coefficient of the synchronized two-layer chart

Let B=binom(m,2), p=2^(−2m+4), e=0 or 1 for the frozen vertex colors, and C the number of chart classes under common relabeling of both tournament layers. For single-layer flips with the other layer and colors unchanged, the complete expansion through rank three is
```
2E/C = 2B − B p 2^(−e) − 18(m−2) binom(m,3) p² 2^(−2e)
  − 2^(−6m+13−3e) [192 binom(m,4)
                    +16 binom(m,3) binom(m−3,2)
                    −B binom(m,3)]
  + O(poly(m) 2^(−8m)).
```
The first term with four active sites is positive in the deficit, unlike the ordinary one-layer parallel ledger. These are reduced chart flips, not physical single-arc flips in the unfolded tournament.

## Local degree and rank

For each vertex partition π and its Young subgroup, let D_π be 2B minus the number of distinct flip-neighbor classes under the subgroup (restrict to color-preserving permutations). Let A_π be the number of actual chart automorphisms there. Use the partition Möbius difference of A_π D_π; for a block split into k subblocks the local factor is (−1)^(k−1)(k−1)!.

The only permutations needed to compute the statistic are those at distance zero or two in the two arc arrays, since matching two one-coordinate flips requires distance at most two, and total distance is even. If these near permutations in π have join partition η strictly refining π, the difference vanishes: on every refinement σ the same statistic depends only on σ meet η. Möbius inversion on the downset gives zero outside the downset of η. Rank means sum of block sizes minus number of blocks. For rank one, the common twin accounts for one duplicate, giving mean Bp2^(−e).

For rank two the shape [2,2] vanishes: simultaneously swapping two pairs already spends four mismatches on their internal arcs. On a named triple with all outside columns uniform in both layers, two cyclic layers occur on 4 of 64 internal configurations. They give a shared C3 stabilizer and a duplicate deficit 4(m−2), weighted by 3. A cyclic and a transitive layer occur on 24 of 64; they give one duplicate but no stabilizer. Finally with both layers cyclic and one exterior anomaly in one layer, exactly one duplicate occurs, from the two majority contacts, and there are 6(m−3) ways relative to the probability that both layers have all uniform columns. The equal-color factor is 2^(−2e). These three values give the second coefficient previously reported in discussion.

## Rank three, all exterior columns uniform

The shape [2,2,2] vanishes by additivity over single common twins. The two remaining shapes have these local sums, with constant colors within each block:
```
shape    summed weighted internal difference       summed exterior slope
4        384 over 4096 internal masks              0
3+2      128 over 2^20 internal masks               0
```
On shape 4 there are 192 masks with difference +2 and all other masks give zero. On shape 3+2 only uniform cross blocks in both layers contribute; 64 of the 1024 masks with uniform cross blocks give +2. This is a common cyclic triple adjacent to a separate common twin. The twin gives one duplicate, weighted by 3 jointly versus 1 in isolation. Any even 4-cycle stabilizer is impossible, so exterior flip identifications from actual stabilizers already belong to triple refinements. They contribute no slope on shape 4 or 3+2.

Here is a compact replay algorithm for the table. For each internal orientation mask F and each refinement, enumerate all permutations g in the refinement subgroup. Let g(e) be the image coordinate within its own layer, and relabel the oriented F retaining sign reversals. Compute D as the total number of internal coordinates minus the number of distinct values
`min_g [(gF) xor unit(g(e))]`
over coordinates e. Count A by the number gF=F. Add the weighted Möbius differences A·D. For the exterior slope at each refinement use A times the number of ordinary moved-site orbits lost, doubled for the two layers. Equivalently that slope is 2rA minus twice the sum of fixed sites over all actual stabilizers, for r active sites. For shape 3+2 enumerating only uniform cross blocks leaves the omitted masks with zero difference as justified below.

## Why no rank-three anomalies were omitted

An external nonuniform column cannot be seen by an odd permutation at distance two: it must spend at least one mismatch in each layer, whereas moving a nonuniform exterior column changes an even positive number of contacts in that layer. It must be seen by a 3-cycle; two transpositions cost too much. In the affected layer this 3-cycle is cyclic and the one anomalous exterior column spends both mismatches. Every other vertex outside that triple is uniform to it in the affected layer.

For shape 4, call the fourth vertex u. In that same layer a bridging transposition cannot be a twin because u has uniform contacts to the triple and any triple vertex has opposite contacts to its two triple neighbors. A bridging 3-cycle contains u and is transitive; it already spends two mismatches internally and has a mixed contact to the omitted old triple vertex. A 4-cycle would move the anomalous column and so is impossible. No generator can span the fourth vertex.

For shape 3+2, the second block can be joined by a transposition, or by the product of a 3-cycle and that transposition. The product has odd sign and must spend its single mismatch in each layer on the pair's internal arc. Its action is transitive on the 3-by-2 cross block, forcing that block uniform in each layer, and it allows no exterior anomaly. For separate generators, the transposition makes the two columns of the pair identical. A triple rotation can afford at most one mixed exterior column across both layers, so it forces the cross block uniform as well. If a triple exterior anomaly is present, the triple stabilizer is trivial and the extra twin is additive, giving Möbius difference zero. Shape 2+2+2 has no anomalous generator.

## Normalization and the remainder

The uniform exterior probabilities are 2^(−6(m−4)) for shape 4 and 2^(−6(m−5)) for shape 3+2; both have color factor 2^(−3e). Multiplying the table averages gives the first two terms in the rank-three bracket. Uniform class sampling divides the weighted labeled mean by E A = 1 + binom(m,3)2^(−4m+9−2e) + O(poly(m)2^(−8m)); multiplication by the leading rank-one term gives the subtraction B binom(m,3).

A join of rank ≥4 either has one high-defect permitted permutation or a tuple of at most four bounded-support near permutations witnessing that rank. For bounded support, contacts at each untouched exterior vertex must satisfy at least four independent equalities in each layer except at a bounded set of mismatch columns. This costs O(poly(m)2^(−8m)). For one permutation moving q≥16 sites, the two-layer arc-orbit loss gives at least q(m−2)/2 constraints, with polynomial choices of the two mismatch positions, and summing over q yields the same bound. The uniform-class weight does not spoil it: the number of actual automorphisms is at most 3 plus twice the number of actual automorphisms other than identity and single 3-cycles. To see this, multiply other 3-cycles by a fixed one; two-support overlap would yield an impossible double transposition, and disjoint or one-site overlap maps injectively into the higher defect set. Those actual automorphisms start at rank four and have total mean O(poly(m)2^(−8m)). Truncating the partition ledger after rank three on this exception costs at most a polynomial factor. This proves the stated expansion, without using an asymptotic extrapolation of the finite table.
