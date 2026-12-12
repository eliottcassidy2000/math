# Two smallest singleton populations set the physical seam floor

December 12, 2026. In a six-type full ternary seam, let (s_1\le s_2\le s_3) be the three singleton-word populations in increasing order and let (\ell) be the least double-word population. Assume all six are positive. Write the physical red count as (m^2+D+E), where (m) is the total population and (D) counts the doubled diagonals. Then
```text
E >= s1*s2 + s1*ell.
```
Equality is attainable **if and only if** a singleton pair with product (s_1s_2) has its corresponding double at population (\ell). In particular, if the doubled populations are equal, the six-schedule formula is exact for arbitrary singleton populations. This improves [Euler's unequal-seam floor](https://github.com/eliottcassidy2000/math/blob/431611e270a9eef3914ba20f618df2c0591f4948/05-knowledge/results/euler_erdos151_physical_two_level_seams_all_ratios_20261212.md) whenever the smallest singleton population is unique.

Use Gauss's type order (a,b,c,d,e,f) = (ABC, ACB, BAC, BCA, CAB, CBA). The corresponding double for singleton pair (b,c) is a, for (c,f) it is d, and for (b,f) it is e.

## Nonnegative contacts

As before set (e_{ij}) to the six cross-edge red count between two layers minus two. Suppose all (e_{ij}\ge0). Take one representative per type. On this six-layer restriction let (S,C,B) be the sums of excess on singleton–singleton, mixed, and double–double pairs respectively. [Euler's six-layer certificate](https://github.com/eliottcassidy2000/math/blob/e3e499b6c5ba1289aa5ff5d0ee77fe00ad5c35c5/05-knowledge/results/euler_erdos151_separately_balanced_six_type_seam_20261212.md) proves (S\ge1) and, if (C=0), then (S\ge2) and (B\ge1).

Give each sampled pair the product of its two populations as weight. If (C\ge1), the weighted excess is at least (s_1s_2+s_1\ell): each positive singleton contact costs at least (s_1s_2), and each positive mixed contact at least (s_1\ell). If (C=0), the weighted excess is at least (2s_1s_2+\ell^2), which is strictly larger, because
```text
s1*s2 + ell² − s1*ell >= (ell−s1)² + s1*ell > 0.
```
Average the product-weighted samples; this gives the entire cross-type excess, and same-type excesses are nonnegative. Equality forces each sampled signature to have (S=C=1,B=0), with the two positive charges at their minimum products. The [six minimum sample signatures](https://github.com/eliottcassidy2000/math/blob/7132a375125547b3b78afd2b0c4312f95a9d7646/05-knowledge/results/riemann_erdos151_full_seam_sharp_sampling_ratio_2_plus_sqrt3_20261212.md) are exactly the choices of a singleton pair and one incident mixed contact with its corresponding double. Conversely, when the stated population condition holds, the tied clone charging the smaller singleton in that pair attains the bound.

## Negative contacts cost strictly more

A negative contact joins distinct double types. By the [three-layer charging inequality](https://github.com/eliottcassidy2000/math/blob/d9cb46a74e5178c80afdc65316ac2769fcfead5d/05-knowledge/results/kaczynski_erdos151_skew_full_seam_sampling_gap_exact_20261212.md), removing its two layers costs at least (m-3), since every other layer pays at least one unit on the two contacts and the removed pair contributes minus one. The singleton populations are unchanged. If (\ell\ge2), use induction on (m): each remaining double population is at least (\ell-1), so the remaining floor is at least (s_1s_2+s_1(\ell-1)).

If (\ell=1), the same remaining floor (s_1s_2) holds even if a double type disappears. The singleton-only board pays at least (s_1s_2) by its three-type test and nonnegative singleton contacts. The excess on all other pairs is nonnegative: with at least three remaining double layers, their internal sum is nonnegative by averaging triples. If exactly two doubles remain and have a negative pair, use any singleton layer and its mixed contacts to absorb it. Fewer than two doubles have no negative internal pair. All other mixed contacts are nonnegative.

Thus any negative contact forces
```text
E >= s1*s2 + s1*ell + (m−s1−3),
```
a strict improvement since all six types were present. This justifies the equality criterion without assuming a nonnegative lift in advance.

For instance (a,b,c,d,e,f)=(1,2,3,20,7,10) has physical excess 8, while the previous floor using the smallest singleton twice gave 6. The unrestricted six-dimensional optimum is still open off the certified regions.
