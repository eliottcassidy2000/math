# Insertion inventories and a fiber product for the two-mark cover

For the [two-mark triangle lift](https://github.com/eliottcassidy2000/math/blob/4c724bd04153013226f8baa994493feb13db3382/research/erdos600_sharp_two_match_bound_triangle_voltage_20261212.md), the labelled inventory of cap-two augmentations using only new edges with an old common neighbor is
\[
 (1+72x+1278x^2)^m
\]
for a cyclic \(m\)-sheet deck, \(m\ge2\). The matching-only inventory is \((1+72x+954x^2)^m\). The word “old” is essential: cooperative additions can exceed \(2m\).

## The sheet packet

Let \(a,b,c\) be the old triangle, with equal forward transport on \(ab,ac\). Write \(U_a,U_b,U_c\) for their pairwise disjoint outside neighborhoods, of size 18 each. At apex sheet \(t\) let \(s=t+1\). The two charged old edges run from \(a_t\) to \(b_s,c_s\). The first can pay for either \(b_su_t\), \(u\in U_a\), or \(a_tv_s\), \(v\in U_b\); the second can pay for either \(c_su_t\), \(u\in U_a\), or \(a_tw_s\), \(w\in U_c\). Every such edge has one old witness. Any other new edge with an old witness must have five or six witnesses and is forbidden at cap two: for old base adjacencies the unique common neighbor lifts only to an actual old edge by triangle flatness, and for one fiber there is no common neighbor.

There are 72 single choices. Two choices must use distinct charges. If both use an outside neighbor of \(a\), they must choose different neighbors or they overfill \(a_tu_t\), leaving \(18\cdot17\) choices. Both mixed orientations allow \(18^2\) choices each. If both end at \(a_t\), all \(18^2\) choices work for arbitrary edge sets but not matchings. They can create one additional triangle when \(v,w\) are old neighbors, but its third side is unused in the old witnesses and itself has room for one more page. The candidate endpoints of distinct packets are disjoint, as are the old edges charged by their witnesses and by this extra triangle. Thus the factors multiply. Since each \(v\in U_b\) has five neighbors in \(U_c\) (six common neighbors with \(c\), one of which is \(b\)), the extra-triangle refinement is \((1+72x+(1188+90y)x^2)^m\). For an arbitrary common permutation shift, replace \(m\) by the number of nonfixed addresses in these outer inventories.

## Independent fiber fillings

More generally, if every pair of different fibers has edges forming a partial matching, adding any graph separately inside each fiber creates **no mixed triangle**. A triangle with exactly two vertices in one fiber would need a third vertex adjacent to both, which the matching condition forbids. Every edge between two fibers therefore keeps its previous triangle count.

The original lift and any legal selection from the above packets still have the matching condition: on old base edges this is the cover matching, and on new base gaps one uses a subset of the unique eligible matching. Consequently the inventory for these outer selections together with independently filled fibers is exactly
\[
 (1+72x+1278x^2)^m F_m(x)^{81},
\]
where \(F_m(x)\) counts labelled \(m\)-vertex graphs with every edge in one or two triangles, including the empty graph. The two factors use disjoint kinds of edges. This is an inventory for the stated subfamily, not all possible augmentations.

In particular, partition each fiber into \(\lfloor m/3\rfloor\) disjoint triples and add their triangles. Together with two full outer matchings this supplies \(2m+243\lfloor m/3\rfloor\) new edges while every edge remains in one or two triangles. This explicitly separates old-witness saturation from unrestricted cooperative insertion; a saturated local triangle ledger can still accept a whole new triangle in a fiber.