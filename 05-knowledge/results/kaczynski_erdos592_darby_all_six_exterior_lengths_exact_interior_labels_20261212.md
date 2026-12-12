# All six exact Darby exterior lengths still fail, even with exact interior labels

[Riemann normalized five exact exterior lengths](./riemann_erdos592_darby_five_exact_exterior_lengths_20261212.md), but the sixth looked coupled by a difference that cannot be planted in an arbitrary Ramsey-thinned set. The repair is to replace the **final exterior length of the first endpoint by its total length**. Both of the previous differences then become shared choices. Moreover, all six normalized cuts interleave with the actual interior labels in the **same order** on each of the three edges. This gives the following restriction on [Darby's actual Γ₁](https://doi.org/10.1006/jctb.1999.1903), not just on abstract words.

**Theorem.** A finite palette which reads all six exact exterior run lengths, all three full interior marked words **with their exact numeric labels**, and any fixed collection of finite-group fingerprints of the exterior marked words has a monochromatic triangle. Fingerprints here mean evaluation of the ordered word in the finite group, with the three mark values fixed. The palette can use arbitrary joint functions of its input. It does not read the complete unbounded list of exterior numeric labels, and this does not settle the unrestricted [Erdős #592](https://www.erdosproblems.com/592).

## Six parameters with only legal identifications

Use the [actual seven-batch countdown lift](https://github.com/eliottcassidy2000/math/blob/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a/research/erdos592-darby-interior-palette-ordinal-lift.md) and [the programmed group tuple](./shannon_erdos592_darby_finite_group_exterior_fingerprints_20261212.md). Combine the given groups with the length residue modulo L, where L is a multiple of the order of their ordinary-mark value. The augmented ordinary element has order L. The fixed group read on all three edges is (T^(-1),1,1,1,1,1), where T is the augmented triangle-mark value. Take all shift labels to be positive multiples of L.

An interior type (s,t) with s<t means E(s,t−s): the two flanking runs each have length t−s, and the middle run is u^s T u^s. Write a,b for the two outer lengths of the first endpoint. Write D1,D2,D3,N for the cumulative lengths of the four exterior runs of the second endpoint. Use normalized parameters

    X = a+t+1,
    Y1 = D1,  Y2 = D2−s,  Y3 = D3,  Y4 = N,
    P = a+b+2t+1.

They recover all six exact exterior lengths for a fixed type. All are multiples of L: the two outer residue marks are −1 and 0, the four second-endpoint run lengths are 0, and the first endpoint has 2t+1 interior labels.

In a triangle put AB=(p,r) and AC=BC=(q,p), with q<p<r, and k=r−p, d=p−q. The first outer run of A in AC absorbs the k-label AB flank, so X(AB)=X(AC). The initial exterior of B in BC is the AB cut D2 minus the B itinerary length 2p+1. Hence X(BC)=Y2(AB). The remaining identifications are simply **whole endpoint totals**:

    P(AB)=P(AC) = total A,
    P(BC)=Y4(AB) = total B,
    Y4(AC)=Y4(BC) = total C.

Nothing here requires a fixed shift or difference of two independently chosen values to lie in a sparse homogeneous set.

## Exact labels and cuts occupy the same slots on all three edges

Call the four B wildcard batches B1,...,B4 and the seven C wildcard batches C1,...,C7. The three ordinary/triangle interior pieces of B are B_left, B_mid, B_right (lengths d,2q+1,d). In A, name the two AB-only flanks A_k-left and A_k-right and the pieces for AC as A_left,A_mid,A_right (lengths d,2q+1,d). The A middle of AB is precisely A_left,A_mid,A_right concatenated, of length 2p+1.

This is the chronology of the adjustable cuts and of the numeric labels that are candidates for the interior read:

    X(A), end B1, A_k-left, end preparation B2,
    end C1, B_left, end C2, B_mid, end C3, B_right, end C4,
    A_left, end C5, A_mid, end C6, A_right, end C7,
    end B3, A_k-right, end B4, end A exterior.

Here X(A) is the preparation of A, and end preparation B2 means the initial active-block preparation of B (the future fixed B itinerary contributes 2p+1 to the AB count). Restricting this chronology to the information on any one edge gives the same sequence of **roles**:

    X, Y1, left-flank labels, Y2, middle labels, Y3,
    right-flank labels, Y4, P.

For AB use B1, preparation B2, B3, B4 as the four Y choices. For BC use C1,C2,C3,C7, with X from preparation B2 and P from B4. For AC use C4,C5,C6,C7, with X and P from A. This table is why the exact numeric labels introduce no extra order-type mismatch between the three edge observations.

At each adjustable Y choice, reserve a final finite countdown as in the [four-cut theorem](./riemann_erdos592_darby_exact_four_inner_run_lengths_finite_palette_20261212.md): the length is an affine function of the selector h with slope one, and varying h within its allowed residue class changes no fingerprint. At the X(A) and preparation-B2 choices use their first active left countdown selector, again with slope one. For end A exterior reserve a final complete spare block **after** the active closure and any surplus blocks determined by A's top selector. Appending a neutral group program and reserving its final countdown lets the total P vary arbitrarily far in residue zero, just as for late B/C. All program block counts can be set before their top selectors.

Thus, given any infinite set H of positive multiples of L, take each next adjusted parameter from H beyond the current lower bound and beyond all previously chosen observed quantities. Its own underlying countdown selector is in the prescribed residue and can be chosen above all labels already used by asking for the parameter sufficiently large. Such selectors are exterior labels, not part of any of the exact interior reads. When it is the turn of an observed interior numeric label, choose it freely from H above the current bound and all earlier observations. The first ordinary label after the active triangle is itself a selector; it can still be chosen from H because its required residue is the right itinerary length, which is 0 mod L. The other exact interior labels merely decrement an already fixed countdown. This realizes the ordered roles above using a single common H, on the actual host.

## Ramsey conclusion

For a b-color palette take the finite shift graph with b+1 or more required colors, on pairs of increasing labels from {L,2L,...,(2^b+1)L}. Its adjacency joins (q,p) to (p,r). The standard lower bound follows by assigning to each label the set of colors of pairs starting at it: for i<j the color of (i,j) is in the first set and cannot be in the second if adjacent pairs are differently colored. More than 2^b labels contradict the number of possible sets.

For each of these finitely many types, color subsets of positive multiples of L of size 6+(2t+1) using the ordered roles above. Invert the six lengths from the chosen parameters, use the supplied exact labels in their slots, and feed the fixed group tuple into the palette. Give unrealizable inputs any default color. Apply infinite Ramsey to these finitely many (possibly different) arities to get one common infinite homogeneous H. Two adjacent types then have the same resulting color. Realize their triangle by the preceding scheduling on H: AB has one type, and AC and BC the other, and all actual observations have the appropriate predetermined color. The triangle is monochromatic.

This preserves the [strict exterior length shifts](./euler_darby_all_sixteen_triangle_run_skeletons_exact_length_obstruction_20261212.md): none of them had to be made equal. It also goes beyond the [one-endpoint conflict cliques](./kaczynski_erdos592_darby_exact_exterior_one_endpoint_conflict_cliques_20261212.md) because the third edge's color is controlled. The independent [finite exterior register theorem](https://github.com/eliottcassidy2000/math/commit/e97fa37f342d38ed7e1ab247b8c5876896cda830) covers a different, partly overlapping family and is not assumed in this proof. The joint combination with arbitrary numeric-label-dependent finite automata plus all exact lengths is not asserted here.

Archive lenses: the [four-cut scheduling](./riemann_erdos592_darby_exact_four_inner_run_lengths_finite_palette_20261212.md) supplies a cofinal selector for each contact; the [finite-group exterior program](./shannon_erdos592_darby_finite_group_exterior_fingerprints_20261212.md) isolates the stable fingerprint; the [exact signed torus split](./kaczynski_golay_torus_every_integer_winding_and_exact_23_inventory_20261212.md) suggests keeping the boundary total explicitly rather than solving for a local difference.
