# Equality at the all-order periodic Helly threshold (pass 128)

Directory 000067: operational technology excluded; independent strengthening of [all-order threshold](https://github.com/eliottcassidy2000/math/commit/df5d22de27de17824fe08906a19dfb304c975e8a). For k>=3 pairwise coprime odd orders d_i>=3, any alphabet, length n divisible by their product, let H=sum(d_i−1)/2. We classify EVERY word lying within H of all individual periodic codes but outside the common code's H-ball.

**Classification.** After independently relabeling the common symbol in each full product block as zero, the entire nonzero support occupies one block and one coordinate line in each direction. These k named lines form a connected union through actual nonzero intersections. Each line contains exactly (d_i+1)/2 nonzero sites, and all nonzero sites carry one common nonzero symbol. The total support is H+1. Conversely every such connected line configuration is a first-threshold witness. The star is just one shape; arbitrary connected axis trees are allowed.

## Equality in the ledger
Repeat the proof of pass127 at t=H (instead of H−1). The largest-axis projection still has b<=k−1 exceptional s-lines; the second largest has u positive majority r-lines. The initial budget is now at most

    sum_{i<=k−2}(d_i−1)/2 +1 − F,
    F=[(b−1)(s−2)+(u−1)(r−2)]/2 − beta.

Since beta<=(b−1)(u−1), r>=2k−1, and b<=k−1, F is strictly positive if b>1 or u>1. The ledger is integer, and after remaining axes it must be >=1. Therefore b=u=1, F=0, and EACH inequality in the ledger is equality.

Consequences: all additions are used by the final selected union, whose component count is one. For every chosen line except the largest two, the number of nonzero sites is exactly (d_i+1)/2; otherwise consuming extra additions would strictly lower the final ledger. The two initial lines also achieve equality in their saving/repair inequalities. With delta=wt(W)−H>0, the s-line contains (s+delta)/2 nonzero sites, the r-line (r+delta)/2, and all nonzero sites of either line are of a single color (otherwise majority savings or the B-distance inequality is strict).

## Connected distinct directions force the exact first layer

A connected family containing exactly one coordinate line in each direction has the following rigidity property: every other parallel line intersects its union in at most one distinct site. If two sites of the union differed only in one coordinate, a simple selected-line path between them uses each direction at most once. All movement in other directions must be zero by independence of coordinates. Hence both sites belong to the selected line in that direction, contradiction to an external parallel line. The same argument shows a cycle of intersections at different points is impossible; any cycle of selected-line intersections must collapse to one point.

Since k>=3, there is a selected line other than s and r. It has exactly (d+1)/2 nonzero sites, hence saving 1 over zero, and no other parallel line can have positive saving. But its chart must save at least delta. Thus delta=1. Now s and r likewise have exactly their half-plus-one occupancy. All selected lines are monochromatic on their nonzero sites: the half-plus-one condition and strict positive majority implies this for every fresh line. Connectivity through nonzero intersections then relates their colors. The resulting support lies in a single product block and has H+1 sites. Other blocks are common monochromatic.

Conversely, let one line in each axis have half-plus-one marked sites and let the actual black intersection graph connect all lines. A spanning tree has k−1 links; any further pairwise intersection lies at a common point already represented in the tree (otherwise a distinct-direction cycle moves in a forbidden independent coordinate). Therefore union counts H+1 nonzero sites exactly. Each completed selected line is in its own period code, and changing its word to the observation costs H. Nearest full-block constant costs H+1 (product >2(H+1)). This proves both directions.

For k=2, the connected-cross description still holds at equality but delta may be a larger odd integer, as the midpoint census showed; the third independent axis is exactly what forces delta=1.

## Three atlas roots
- [Berggren affine contacts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-affine-contact-ternary-orientation-joint-law.md): contacts retain branch orientation instead of a quotient count.
- [Cyclic two-break boundary chords](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-two-breaks-interval-boundary-chords.md): exact boundary hits, not unmarked crossing counts.
- [Convex pinwheel seams and factor pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-pinwheel-seams-and-factor-pairs.md): fixed physical shape plus a separate arithmetic lifting test.

The earlier all-order proof absorbed cycle rank; equality removes the cycle correction entirely, leaving a connected axis tree with named intersection marks. This is the analogue of Shannon's minimum-cut fourth-moment signature: connected components determine the first excess, not just a total number of edges. No claim about arithmetic conjectures.
