# The exact zero-defect Gewirtz chart transport group

Use the [matrix dictionary](https://github.com/eliottcassidy2000/math/blob/111c70f981b427e287174e1d8962099b91170017/research/moore57-gewirtz-singleton-charts-are-two-by-two-matrices.md), with eight sites carrying the reads Mw and u^T M for four named projective directions per shore. Define a transport to be a permutation of sites, with an arbitrary independent affine bijection of the nine slot addresses at each site, that maps the chart code onto itself. These are exactly the actions

`M ↦ AMB+C` or `M ↦ AM^T B+C`,

where A,B are invertible over F3 and C is arbitrary. The site action determines the two PGL elements and whether shores swap; its kernel is exactly M↦±M+C. Thus there are 162 lifts of each shore-respecting site permutation (including those swapping shores), and the full transport group has order 186624. This is the code transport group, not a subgroup claim about a hypothetical graph's automorphisms.

Proof. Subtract the image of the zero chart to remove offsets. In any such transport, two sites on one shore give a bijection to the 81 assignments, whereas two opposite sites have only 27 assignments. This intrinsic distinction forces either preservation or exchange of the shores. Transpose to reduce to preservation. Since PGL2(F3) permutes its four projective lines as the full S4 (faithful action and order 24), choose A and B so their induced two-sided action has precisely the desired two site permutations. Divide that action out, so every site is now fixed.

In particular the two column sites for directions e1 and e2 apply independently invertible linear maps L1,L2 to the two columns v1,v2. The site e1+e2 forces L1(v1)+L2(v2) to depend only on v1+v2, hence L1=L2=L by substituting v2=0 and then v1=0. Thus the transport is left multiplication by L. To fix all row sites, every covector line must be an eigenline of L, which makes L scalar. Restoring C, two PGL actions and transpose proves the assertion. Independent affine slot maps are forced by the resulting chart map since each site projection is surjective. The order is 81·48²·2/2 = 186624.

Consequence for a candidate pair of physical reads: once its two direction permutations and the images of two distinct full charts are known, there is at most one affine transport, because the remaining sign is determined by one nonzero chart difference. The result applies only after checking that the proposed physical comparison respects affine slot coordinates. It does not assume actual Moore rows supply these hypotheses.
