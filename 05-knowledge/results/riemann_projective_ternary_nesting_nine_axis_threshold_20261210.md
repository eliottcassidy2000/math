# Nine is the first nesting failure with distinct ternary projective outputs

December 10, 2026. The [ternary quotient-cost formula](absolute_ternary_detector_generalized_hamming_frontier_20261210.md) uses generalized Hamming weights of the kernel of the readout. For arbitrary active outputs, the [six-axis extremizer](https://github.com/eliottcassidy2000/math/commit/86a348fac41b56707aabe4022c5567b3f6f695a0) shows that separately optimal quotients need not form a flag. If every output is nonzero and no two are proportional, nine axes are necessary and sufficient for that phenomenon. This is a finite square-zero detector result only.

## Example

Take the ternary kernel

    C = {(z,z,z,x,x,y,y,x+y,x−y) : x,y,z∈F₃}.

Its first block is a repetition line of weight 3. Its second is a plane on six coordinates whose nonzero words have weight at least 4: each nonzero (x,y) kills one of the four projective coordinate forms, with multiplicity at most two. The first block is therefore the unique lightest line, and the second block is the unique lightest plane. Indeed any other plane projects nontrivially onto the repetition block and has a nonzero intersection with the second block, hence needs at least 3+4=7 coordinates. The support ladder is (0,3,6,9). A flag optimizing the line must pay at least 7 for its plane; a flag optimizing the plane must pay at least 4 for its line. Both alternatives are attained.

Take any full-rank parity check H with kernel C. A zero column or a proportional pair in H would give a word of weight 1 or 2, respectively. Thus its nine output directions are genuinely distinct. The readout has rank six, so the independent detector costs in increasing killed dimension are (15,18,21,24).

## Why eight axes never suffice

Let n≤8, k=rank H and C=ker H. The minimum nonzero word weight is at least three. Dimensions zero through two are automatic: an optimal line can always be extended to the full code when there is no intermediate dimension. In the remaining cases n≥5. Distinct projective columns imply k≥3 since the ternary projective line has only four points.

**Three-dimensional kernel.** Discard zero coordinate functionals of C temporarily, leaving effective length N≤8. Its nonzero coordinate functionals give a multiset of points in the projective plane of C*. Let m be the maximum point multiplicity and w the maximum line mass. Optimal killed lines and planes correspond to heaviest lines and heaviest points, respectively. They nest if and only if some heaviest point is on some heaviest line. Suppose no such incidence exists. Then m≥2 (otherwise any point on a heaviest line has maximum mass), w≤N−3 by the minimum distance, and w≤4(m−1) because none of the four points on a heaviest line has mass m. The four projective lines through a heaviest point partition the remaining mass, and each contains at most w−1 in all; hence N−m≤4(w−1−m). There is at least one occupied point off the heaviest point, so w≥m+2. Since w≤5, only m=2 or 3 remains. If m=2 then w=4, forcing N≥7 but N≤6. If m=3 then w=5, forcing N≥8 but N≤7. Both are contradictions.

**Check rank three.** The columns of H are a subset of PG(2,3). If the largest line contains m≥3 selected columns, start by taking prefixes of that line (the first positive nullity is 1 at size 3). This gives optimal supports for nullities 1 through m−2. Extend by adding columns off the line: all later minima have rank three and their size at nullity j is j+3. If no line has three columns, all positive-nullity supports already have rank three, and any spanning ordering gives an optimal flag. Here nullity means |S|−rank H_S, the dimension of the subcode supported on S.

**Check rank four with kernel dimension at least four.** The only remaining case is n=8 and dim C=4. Use the fact that any five selected columns in a projective plane over F₃ contain a collinear triple. Otherwise through each of the five points all four lines would be secants, so no line would meet the set in exactly one point. The four lines through an outside point would then partition its five points into even parts.

* If there are four collinear columns, a triple and then all four give optimal supports for dimensions 1 and 2. If a plane contains six or more columns, it contains the four-point line: it shares at least two selected points with that line by the eight-column budget. Extend within that plane to six points, the optimum for dimension 3. Otherwise extend to seven points, which is optimal.
* If there are no four collinear columns but some plane contains five or more, use a triple on a largest such plane and then five points of it. These realize dimensions 1 and 2 optimally; extend to six points on the plane if possible, otherwise to seven points.
* If no plane contains five columns, the optima for dimensions 2 and 3 are six and seven points. Extend any optimal support for dimension 1 to those sizes. Dimension 1 uses three points if there is a collinear triple, four if there is only a dependent coplanar quadruple, and five otherwise.

In the last case analysis, no smaller sets can achieve the stated nullities: ranks 1, 2, and 3 require respectively a repeated column, a projective line, and a projective plane to support more points than the rank. A minimum support for nullity at least j has nullity exactly j, since deleting one column drops nullity by at most one. Thus the shortened codes on the nested supports really do give a flag of the claimed dimensions. As a separate finite check, putting H in the form [I₄|P] and testing all binomial(36,4)=58,905 selections of its other projective columns also yields no failure in the eight-axis rank-four case.
