# Boolean cross-color removals: exact Smith law indexed by permutation cycles

Use the anonymous crown support matrix on m colors, with odd inventory total K≥3. Put s=(K+1)/2 and let σ be a derangement of the colors. Remove the slabs
```
a_i=s, b_{σ(i)}=s   (one slab for each color i).
```
These are genuinely disjoint Boolean removals. Each inventory has at most one coordinate of size s. In a removed slab, the two named colors are different; their respective row-plus-column totals are at most s+(K−s)=K, and any other color has total at most 2(K−s)=K−1. Thus every removed cell was allowed in the strict crown. No integer weighting or double-removal is involved.

Write E,O for the numbers of even and odd cycles of σ, and D=mK(K+1)/2−K². The rational rank after the removals is exactly **mK−E**. The complete nonunit Smith factors are:
```
O=0:  D−m/2.
O=1:  2D−m.
O≥2:  O−2 copies of 2, followed by 2(2D−m).
```
The total number of nonzero factors is the rational rank above; every other nonzero factor is a unit. In this range the displayed large factors are positive. Thus **even cycles cost rank, while odd cycles determine how the torsion is distributed**. For example at K=9,m=4 a four-cycle leaves rank 35 and factor 97; two transpositions leave rank 34 with the same factor 97. At K=9,m=5 a five-cycle leaves rank 45 and factor 283; a 3-cycle plus a transposition leaves rank 44, still with factor 283.

## Integral reduction

Apply the [small integral slab reduction](https://github.com/eliottcassidy2000/math/blob/3655ed876a1ab8e8e287a556e3c4b49b4ed95cef/research/heraclitus-gilbreath-crown-inventory-slab-edits-small-smith-reduction.md). Each weight is −1, and K−s+1=s. The small matrix says
```
z_i + z_{σ(i)} + λ = 0,
Σ_i z_i + D λ = 0.
```
Use unit pivots along each cycle. Along a cycle of length ℓ the variables alternate z,−z−λ. An even cycle leaves one wholly free z and contributes −ℓλ/2 to the final sum. An odd cycle imposes 2z+λ=0 and contributes z−(ℓ−1)λ/2. Thus after elimination the only nonzero block is
```
[ 2I_O     1 ]
[ 1^T      B ],   B=D−(m−O)/2,
```
with E additional zero directions. The pivots used in the cycle eliminations are units.

For O=0 the block is [B]. For O=1 there is a unit pivot and determinant 2B−1=2D−m. For O≥2 eliminate λ using the first odd-cycle row, and change variables from the other z's to their differences from z_1. Each difference satisfies 2u_j=0, and the last equation becomes Σu_j+(O−2B)z_1=0. Eliminate one u with coefficient one. The remaining diagonal has O−2 entries 2 and one entry 2(2B−O)=2(2D−m). No localization or averaging occurs. The rank offset in the slab reduction plus the E zero directions yields mK−E. This is a finite Boolean overlap law and does not assert that a prime-gap seam realizes the edited relation.
