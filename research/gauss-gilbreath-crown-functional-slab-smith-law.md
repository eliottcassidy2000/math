# Crown slab Smith law with branches and unedited sinks

The [permutation-cycle law](https://github.com/eliottcassidy2000/math/blob/b8e1cdfe407eb8250c06f18f280ef8529b8d2c12/research/gauss-gilbreath-crown-derangement-slab-smith-law.md) extends to every **partial functional graph**, not just disjoint bare cycles. Unlike the bare cycles, branches can kill torsion without buying back any rational rank. This is a finite anonymous Gilbreath support calculation, not a prime adjacency claim.

Let m≥3 and odd K≥3. From the inventory Boolean support delete the slab a_i=b_f(i)=(K+1)/2 for each i in the domain of a partial map f of the m colors, with f(i)≠i. Distinct sources give disjoint slabs, even when targets repeat, since a cannot have two entries greater than K/2. Every slab cell was allowed because its two large coordinates occur at distinct colors.

## Exact result

Each weak component terminates in a directed cycle or an unedited sink. Let E and O count the even and odd cycles. Let L count the vertices at odd distance from an unedited sink (distance follows arrows). In each even-cycle basin choose a cycle root and put α equal to the number of vertices an even number of arrows from it minus the number an odd number away. The sign of α depends on the root, but |α| does not. Let n_C be the size of a cycle basin C, and let N be their total size. Set D=mK(K+1)/2−K². In all cases the rational rank is mK−E.

* If O=0, set B=D−L−Σ_even (n_C−α_C)/2. The torsion is cyclic of order gcd(B, all α_C).
* If O>0, put g=gcd(2D−2L−N, all α_C), and let t count the odd-cycle basins whose **whole basin size** is odd. If t≤1 the torsion is (Z/2)^(O−1) × Z/g. If t≥2 it is (Z/2)^(O−2) × Z/(2g).

Cyclic groups of order one may be omitted. In particular an even-cycle basin with sides differing by one kills the large cyclic factor g. Swapping the even-cycle root changes B by a multiple of α_C, so the stated result is intrinsic. The group presentation gives Smith factors by putting the cyclic orders in divisibility order (combining the last coprime order with a factor 2 if necessary).

## Integral proof

Use [Heraclitus's integral slab reduction](https://github.com/eliottcassidy2000/math/blob/3655ed876a1ab8e8e287a556e3c4b49b4ed95cef/research/heraclitus-gilbreath-crown-inventory-slab-edits-small-smith-reduction.md). Put z_j=0 for unedited colors. The equations are z_i+z_f(i)+λ=0 at edited colors and Σz_i+Dλ=0. Unit elimination propagates z,−z−λ along arrows toward any chosen root (following a vertex all the way to that root, not merely to the first vertex of the cycle). An unedited sink therefore contributes −Lλ in total. An even basin contributes α z−(n_C−α)λ/2 with no root relation. An odd basin puts 2z+λ=0. Subtract integer multiples of this relation to rewrite its contribution as β z−(n_C−β)λ/2, where β=n_C mod 2.

With no odd basin only the one row (α_C,B) remains; B>0 since D>m and L+Σ(n_C−α_C)/2≤m. With odd basins select one as root reference, preferring β=1 if any. Eliminate λ=−2z_1 and let u_j=z_j−z_1 for the other odd roots. The new rows are 2u_j=0 and
```
Σ_even α_C z_C + Σ_{j≥2} β_j u_j − (2D−2L−N) z_1 = 0.
```
A column gcd reduces the free-variable part of this last row to g. With at most one odd-sized odd basin all β_j vanish and the diagonal splitting is immediate. Otherwise some u_j occurs with coefficient 1; eliminate that variable, then use the other 2u rows to obtain one factor 2g and O−2 independent factors 2. The free-variable gcd is nonzero because 2L+N≤2m<2D. Both reductions leave exactly E free variables in the small presentation, and the rank offset recovers mK−E.

## Same rank, four distinct answers

For m=4, K=9, D=99. Every example below has rank 35; the displayed list of targets uses zero-based names and a dash for an unedited source.

| Targets f(0),f(1),f(2),f(3) | Basin description | Torsion order |
| --- | --- | --- |
| 1,2,3,0 | Balanced four-cycle | 97 |
| 1,0,0,0 | Two leaves attach to the same cycle vertex | 2 |
| 1,0,0,– | One leaf attaches and one color is unedited | 1 |

For completeness, add the fourth witness 1,0,–,–, of order 98. These exhaust rank 35 for such partial-map removals: there is one even cycle and no room for a separate odd cycle. For a two-cycle, the remaining colors are either uncycled (zero or one odd sink vertex), one added leaf (imbalance one), or two tree vertices (imbalance zero or two). Substituting gives respectively 98 or 97 when **both colors are outside the even basin**, 1 with one added leaf, and 97 or 2 with two. Thus the full spectrum is **1, 2, 97, 98**.

More generally the largest rank deficit achievable *with torsion-free cokernel* in this partial-map family is floor((m−1)/2). For attainability use that many transpositions and attach one extra edited color to one cycle vertex, leaving any unused colors unedited. Saturation follows from α=±1. The only way to exceed this bound is even m with m/2 bare transpositions, which has cyclic torsion D−m/2>1.

The branch rule is the integral analogue of pooling signed named slopes: bulk component counts forget the bipartition difference, while the terminal row retains exactly that difference. Compare the [reflected tensor-seam parity ledger](https://github.com/eliottcassidy2000/math/blob/8a67fffd9381b444e0931ac4c1613a941b0fbced/05-knowledge/results/littlewood_loopless_tensor_reflected_seam_parity_torsion_20261212.md). This complements the [disconnected forbidden-palette frontier](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md): that frontier counts independent reads in closed zero rectangles; this one tracks integral saturation of the whole modified support.
