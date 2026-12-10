# Erdős #7: a remaining six-extra chart forces specific 125, 625 and 343 labels

December 10, 2026. Refine [the one-row mod-35 placement](erdos7_double_early_six_smooth_obstruction_erdos_20261210.md), retaining its conditional late-prime bound \(<0.434\) unchanged. Same hypotheses: depth-two ternary leaf, six extra labels, with two extras each at 5 and 7. The three mod-35 labels have been put in the short 5-row, leaving a long four-cell row and a short one-cell row in the original \(2\times4\) grid. There is one **double column**, containing the short row's retained cell. A mixed primary is called *active* if it hits the remaining five cells **after** the pure 5- and 7-power rules are deleted.

**New necessary alternatives.**
- At least one of the mod-175 and mod-245 primaries is active. If the mod-49 primary is in a column with only one retained cell, **both** must be active.
- If the mod-49 primary is in a one-cell column, or if the mod-245 primary is inactive, the mod-125 primary must hit the long row and be disjoint from the mod-25 primary.
- If the mod-175 primary is inactive, the mod-49 primary lies in the double column; both mod-125 and mod-625 must hit the long row, and all three pure mod-25, mod-125 and mod-625 classes must be pairwise disjoint. The mod-343 primary must hit the retained grid and be disjoint from mod-49. Moreover the mod-245 primary must hit the **short row in the double column** and avoid the mod-49 class.

These are refinements in the remaining conditional branch, not exclusions of the whole branch or bounds on the unrestricted covering problem.

## An exact slack identity

All masses below are absolute Haar masses in the two early prime coordinates unless normalized explicitly. Let \(X\le1/20\) be the total union mass of pure deeper 5-rules across the two retained 5-rows, and \(x\) the part in the short row. Let \(Y\le1/42\) be the analogous total pure-7 mass across four columns and \(y\) the portion in the double column. Put
\[
  \delta_5=1/20-X,\qquad \delta_7=1/42-Y,\qquad v=1/42-y .
\]
Since pure removals act on separate coordinates, the five-cell survivor after pure rules is exactly
\[
    (1/5-X+x)(4/7-Y)+(1/5-x)(1/7-y).
\]
The reference grid has mass \(J=8/35\); the residual mixed reciprocal sum is \(M=1/24-1/35\). Let \(\Delta=M-\mu(\text{union of these mixed rules inside the pure survivor})\ge0\). Expanding the preceding formula shows that the total smooth survivor is exactly \(J(13/32)\) plus
\[
   \frac37x+(1/5-x)v+(23/42+\delta_7)\delta_5
                         +(3/20+x)\delta_7+\Delta .
\]
A putative cover must therefore satisfy
\[
   \frac37x+(1/5-x)v+(23/42+\delta_7)\delta_5
                         +(3/20+x)\delta_7+\Delta
         < \frac{111}{17500}.
\tag{*}
\]
Indeed \(J(0.434-13/32)=111/17500\). All summands in (*) are nonnegative; the pure-7 summands together are at least \((7/20)\delta_7\) since \(v\ge\delta_7\).

## Apply the budget before summing label positions

If the 175 or 245 primary is inactive, then \(\Delta\) is at least its reciprocal; these penalties add when both are inactive. Their sum exceeds the budget. If mod 49 is in a one-cell column, \(v\ge1/49\). The \(x,v\) terms then contribute at least \(1/245+(20/49)x\), so either inactivity penalty alone would exceed the remaining budget. This proves the first claim.

If mod 49 is in a one-cell column or mod 245 is inactive, the budget left after the corresponding \(1/245\) charge is \(111/17500-1/245\). A mod-125 class hitting the short row would give \(x\ge1/125\); both \((20/49)/125\) and \((3/7)/125\) exceed that remainder, covering the two cases. A mod-125 class that misses both rows or lies inside mod 25 instead forces \(\delta_5\ge1/125\). The penalty \((23/42)/125\) again exceeds the remainder. Two classes at nested powers of a single prime are either disjoint or one contains the other, so this proves the second claim without a distributional assumption about the deeper tail.

If mod 175 is inactive, only \(111/17500-1/175=11/17500\) remains. Both \((3/7)/625\) and \((23/42)/625\) exceed it. A mod-625 class in the short row, outside the grid, or inside either preceding pure class is therefore impossible; the same argument with 125 yields its placement and disjointness. A mod-343 class outside the grid or inside mod 49 costs \((7/20)/343\) by the pure-7 combined bound; this too is too large. Finally mod 245 must be active. If it used the long row, its mod-5 condition has no second 5-adic digit. It necessarily intersects the pure mod-25 class in Haar mass \(1/(25\cdot49)\), lost from its nominal \(1/245\) capacity independently of all other smooth rules. Thus \(\Delta\ge1/175+1/(25\cdot49)\), again beyond the budget. It has to use the short row, whose only cell lies in the double column, and its mod-49 digit must avoid the pure mod-49 class in order to be active.

The exact inequalities above were also evaluated by an independent rational numerator/denominator replay; the late-prime estimate is inherited from the referenced proof, not reoptimized here.

Archive draws: [the triple-overlap moment LP](https://github.com/eliottcassidy2000/math/commit/0e7d63f068f1c9c2394bd98805f53398f369523c) suggests charging a genuinely missing inclusion before collapsing to aggregate mass; [the Legendre three-set correction](https://github.com/eliottcassidy2000/math/commit/e364336364cfc90a3ab27608d6811bd32dcc4693) suggests expanding a surviving cross-cell product before discarding overlap; [the fold-edge identity](https://github.com/eliottcassidy2000/math/commit/7ea8c4a6f87870a6077fbc68c52669aff8cb35a4) suggests isolating the low-dimensional exact identity rather than perturbing the harder tail estimate.
