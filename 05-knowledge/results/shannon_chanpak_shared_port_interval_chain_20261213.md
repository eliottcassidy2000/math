# Exact Latin contact counts with three blocks and shared-apex chains

This extends the [six-site Latin contact-cut baseline](chanpak_second_gap_latin_switch_and_parallel_tests_20261209.md) and the [one-apex and single-cross-contact analysis](shannon_chanpak_apex_triangle_contact_sharp_gaps_20261212.md). It concerns a sparse ordered sector, not all Chan–Pak values.

Order directed triangles C_1,...,C_k and point all interblock arcs forward except at most one reversed arc across each *adjacent* cut. A mixed directed cycle visits a contiguous interval of r≥2 blocks. It must use the unique descending edge at every cut it crosses. At an interior block, write I for the ingress of that descending path and O for its egress. The directed internal path from I to O is unique, and let t∈{1,2,3} be its number of vertices (1 if I=O). The descending segments must occur contiguously as a chain: after one descent, any path from a lower block back above that cut would need that same descending edge again in order to complete the cycle. Thus until the chain reaches the left endpoint it can only follow the indicated internal path and the next descending edge.

The chain uses B=r+Σ(t−1) vertices, summing over interior blocks. The return path is weakly increasing in block order. A left or right endpoint has a unique choice with 0,1 or 2 extra vertices. An interior block has 3−t unused vertices, and each subset of those gives one directed return segment (there are at most two such vertices). With R=Σ(3−t), the return polynomial is (1+z+z²)²(1+z)^R. Its even/odd evaluation gives exactly
```
number of odd mixed cycles on this interval
= [9·2^R − (−1)^B · 1_(R=0)]/2 .
```
For r=2 the unavailable immediate reverse return would give a length-two cycle and is not counted by the odd filter.

Two mixed intervals sharing a cut cannot coexist. If they just touch at one middle block, the descending paths use the distinct endpoints only if I≠O. Classifying the allowed extensions in that directed triangle gives: none for t=1; only both extensions empty for t=2; both empty or either one having its unique one-site extension for t=3. In the last case the one-site extensions use the same spare vertex, so they cannot both be chosen.

## The exact three-block sector

With both links active on three blocks, pure-triangle packings contribute 27 by the [odd-cycle packing formula](https://arxiv.org/abs/2307.05569). A single mixed cycle across one of the two adjacent cuts, with optional pure triangle on the third block, contributes 48 in total. Spanning-cycle contributions for t=1,2,3 are respectively 36,18,10. Compatible pairs of touching mixed odd cycles contribute respectively 0,4,20 after the weight four for choosing the pair. For t=2 both touching endpoint extensions are zero, and oddness forces the other endpoint extension to be one in each, giving one pair. For t=3, for each touching extension of length 0 the far endpoint must use length 1 (one option), and for length 1 it can use 0 or 2 (two options); thus 1+2+2=5 pairs.

The exact spectrum with both links active is therefore **97,105,111**, and the sharp minimum 97 exceeds the disjoint-pair lower bound 51. Direct endpoint/subset DP gives the same counts (111,97,105) for the three t profiles; rotations of each directed triangle account for all 81 choices of endpoints. Turning off one link gives 51 and turning off both gives 27. This is a true integer obstruction, not congruence testing alone.

## Coincident ports at all scales

If every interior block uses the same vertex for ingress and egress, a mixed interval consumes the marked site of every block it meets. Thus packing splits into disjoint weighted intervals, a pure single block having total weight 3. Let H_k be the Hamilton-path count with all k−1 cuts active and H_0=1. Then
```
H_k = 3 H_(k−1) + 8 H_(k−2) + Σ_(r=3)^k 9·4^(r−2) H_(k−r)
Σ_(k≥0) H_k z^k = (1−4z)/(1−7z+4z²−4z³).
```
Terms with negative indices are omitted. An inactive cut factors the count across it. Consequently the entire mask spectrum is exactly the products of H at the lengths of active runs (counting blocks, including isolated ones). There are at most as many outputs as integer partitions of k, despite 2^(k−1) masks. This bounds the interval capacity of this sector; it does not rule out broader models with several reverse contacts or different kinds of block.
