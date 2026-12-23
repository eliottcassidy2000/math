# Exact metric between extremal blocked projective pencil masks

Follow-up to [all-dimensional general-degree blocking and equality](https://github.com/eliottcassidy2000/math/commit/287c3e4cec031eb3e7ae45697939199ecd70ecce), and Cauchy's [quadratic equality result](https://github.com/eliottcassidy2000/math/commit/3550417366ce17b6ffc88792fea19678751efc11). We now count maximal masks and retain their full pairwise physical intersection law.

Work in PG(r,q), r>=2, with target O fixed at the height-axis point. A hyperplane avoiding O is t=h(u), h in the dual vector space of F_q^r. A maximal pencil mask is specified by d>=2 distinct linear forms H lying on one affine line in that dual space, d<q. Write
 L=(q^r-1)/(q-1), L'=(q^(r-1)-1)/(q-1), L''=(q^(r-2)-1)/(q-1), L'''=(q^(r-3)-1)/(q-1) when r>=3.
Its size M=dL-(d-1)L'=d q^(r-1)+L'.

There are exactly L q^(r-1) C(q,d) such masks. Choose the projective direction of a dual affine line, then one of q^(r-1) lines of that direction, and d of its q points. The mask uniquely determines its component hyperplanes: a hyperplane of one description contained in the union of d different hyperplanes would be covered by d proper hyperplane intersections; dL'<L since d<q, impossible. When the earlier field hypotheses hold, these masks are exactly all equality masks for the short-recovery blocking theorem.

## Intersection law

The two marked dual affine lines fully determine the possible cases, plus whether their meeting point is selected. Put B=d^2 q^(r-2)+L''.

1. Same affine line: if c common selected forms, intersection cardinality I=L'+c q^(r-1).
2. Distinct parallel lines: I=B.
3. Distinct intersecting lines: let a,b be 0/1 indicating whether each chosen subset contains their common form. Then I=B+ab q^(r-1)-(d-1)(a+b)q^(r-2).
4. Skew lines (r>=3): I=B-(d-1)^2 q^(r-3).

Proof. For two selected forms h,k, equality h(u)=k(u) holds on L' directions if unequal, L if equal. Outside the deficient direction hyperplanes U1,U2 (kernels of the two line directions) all d heights on each shore are distinct. Count each selected pair's equality once, then correct overcounting on the exceptional directions.

Same line case follows directly: on U1 the one collapsed height agrees, off it c common values. For distinct parallel lines U1=U2, their height offset is nonzero on most directions of U1, with equality exactly on L'' directions. Every selected form pair agrees on q^(r-2) directions outside U1, which gives B.

For nonparallel lines let W=U1 cap U2, its direction count L''. Write base-form difference beta and the independent pencil directions alpha,gamma. On U1\U2, all first-pencil heights collapse and the second remains distinct. If the affine lines intersect (beta in span(alpha,gamma)), the shared height occurs on q^(r-2) directions iff the second selection contains the meeting form, otherwise zero. Symmetrically the other exceptional shore contributes a q^(r-2). On W the collapsed heights agree on all L'' directions. The d^2 equality-pair count is d^2 L'+ab(L-L'), since the only potentially shared form is the meeting point. Subtract (d-1) times the actual collapsed-shore intersections and (d^2-1)L'' on W to obtain case 3.

If the affine lines are skew, beta is independent of alpha,gamma. On U1\U2 every second-pencil form has a distinct equality locus of size q^(r-3), so actual collapsed-height intersection is d q^(r-3), and likewise for U2\U1. On W the collapsed heights agree on L''' directions. Subtract these overcounting terms from d^2 L' to obtain case 4.

## Sharp nearest-neighbor transition (large enough q)

The Hamming distance between retained masks is 2(M-I), equally the distance between their erasure complements. Under q>=(3d^2-d)/2 (or d=2,q>=3 by the independent quadratic theorem):
- d=2: the nearest distinct masks use different intersecting dual lines with the shared form selected in both. Minimum distance is 2(q-1)q^(r-2). It is SMALLER than switching one component on the same pencil (2q^(r-1)).
- d>=3: the nearest distinct masks lie on the SAME pencil with d-1 identical selected components. Minimum distance is 2q^(r-1). Distinct intersecting lines with the common form selected give distance 2(d-1)(q-d+1)q^(r-2), strictly larger under the specified field-size hypothesis. Parallel/skew cases and unselected intersections give no smaller distance by the displayed law.

Thus the first degree where the nearest move preserves the entire pencil rather than merely one component is d=3. This is an exact metric seam on all maximal retained masks, not just a common cardinality.

## Finite replay

Enumerated every d-element subset of each affine dual line, then direct physical point masks. All 151,755 unordered pairs across (q,r,d)=(3,2,2),(5,2,2),(5,2,3),(3,3,2) matched the formula.
- (3,2,2): 36 masks, minimum distance 4.
- (5,2,2): 300 masks, minimum distance 8.
- (5,2,3): 300 pencil masks, minimum distance 10 (the pencil metric applies unconditionally; full equality classification for d=3,q=5 is not asserted here).
- (3,3,2): 351 masks, minimum distance 12.
For (3,2,2) the distance histogram is 4:216,6:198,8:216. For (5,2,2) it is 8:6000,10:900,14:19500,16:18000,20:450. These are exact integer mask enumerations, not only mean-value comparisons.

Three archive joins: [Petersen matching seam](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90), [projective-star distance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/weil_marked_affine_line_projective_star_distance_20261211.md), [marked bridge transport](https://github.com/eliottcassidy2000/math/commit/2e76aff5a0ecd50d5badd42b61f811fcad57711c). The pencil slope, affine offset and selected intersection mark together price the actual comparison of two global solutions. No arithmetic or cryptographic conclusion is claimed.
