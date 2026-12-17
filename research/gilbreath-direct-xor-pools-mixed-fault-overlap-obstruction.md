# Five direct reports still need thirteen cells under mixed faults

The [eleven-site XOR pools](https://github.com/eliottcassidy2000/math/blob/3d78fe663b2fbe9238f92aebb5f097c613373bb2/research/gilbreath-eleven-site-budget-disjoint-xor-pools.md) use disjoint supports for one fault. Here allow **one wrong physical cell and one independently wrong report simultaneously**, and allow supports to overlap. Each clean direct report must equal the target bit h, up to a known invert. On the eleven-site menu, at least five reports are necessary, and **five reports still require thirteen distinct physical cells**. This does not concern arbitrary encoded reports whose healthy values vary within a class.

Let c_j be the membership vector of cell j across r pools. Augment the columns by 0 for no physical error. After removing any known inverts, healthy class words differ by all ones. The noisy sets are disjoint iff wt(c_i XOR c_j)≤r−3 for every pair of augmented columns: after one physical error on each side, the class-word distance is r−wt(c_i XOR c_j), and radius-one balls for the report errors are disjoint exactly when this distance is at least three.

For r≤2 even a lone report error is fatal. For r=3 all columns would vanish; for r=4 the nonzero columns could only be copies of a single unit vector. In either case not every report can read the nonconstant target. For r=5 every column has weight at most two. The weight-two supports form a pairwise intersecting family of edges on the five report indices; every singleton belongs to every edge. If there are no edges, the pools are already disjoint. Otherwise an intersecting family of edges is a star or triangle. To see this, two edges meeting at a vertex plus an edge avoiding that vertex force the three sides of one triangle and no other edges. All five report indices have to occur, so the only possible edge family is a star with all four leaves, and any singleton must be its center. The four leaf reports have disjoint supports. In the center, their XOR contributes 4h=0, so the center-only cells by themselves report h. Thus the very same physical cells can implement five disjoint reports.

The earlier replay shows that on the menu no individual cell reports h and only two two-cell pools can. Five disjoint pools therefore cost at least 2+2+3+3+3=13. One optimal bank, using (depth, zero-based address), is

```
{(5,1),(6,3),(7,0)}
{(5,3),(6,0),(7,2)}
{(5,4),(8,0)}
{(5,0),(8,1)}
{(5,2),(7,1),(9,0)}
```

For independent replay, at depth d and address i form the support {i+k: k is a submask of d}; XOR within each of the five pools gives exactly {0,4,5,9}. All thirteen addresses are distinct, so at most two reports flip in the mixed model. This is a structurally sharp simplex-incidence obstruction for repeated reports of one bit: the triangle alternative for weight-two columns cannot span five nonconstant report slots. It does not lift the depth-six collision or bound prime gaps.
