# The uncapped repeated-pair optimum at distance 4k−2

In the [trusted empty/singleton repeated-pair model](https://github.com/eliottcassidy2000/math/blob/61338b2705edad08e07bb3b86e1e2d4c46a72887/research/weil-gilbreath-repeated-trusted-pair-reports-four-cycle-steps.md), let N=binom(n,2), n≥4. To withstand 4k−3 erasures (distance 4k−2), the exact minimum number of pair reports, with no upper or lower multiplicity cap, is

    kN−n          if k≥2 and 3 divides n,
    kN−n+1        otherwise.

This supplies the distance family between the [4k−1 result](https://github.com/eliottcassidy2000/abstract-structures/blob/d6a35be0861e7638ee76ec3fc2f16d17b9bfc377/abstract-concepts/gilbreath-two-name-repeated-pair-reports-sharp-two-distance-families.md) and [the capped three-edge-path analysis](https://github.com/eliottcassidy2000/math/blob/41c7bf324b3d14c33c00b1571538d3f742d44284/research/heraclitus-gilbreath-repeated-pair-panels-four-cycle-budgets.md). The uncapped proof permits both negative savings (extra reports) and edges saving multiple copies.

## Integral four-cycle lemma

Let s(xy) be integer edge savings on K_n relative to k repetitions, satisfying sum of s along each four-cycle ≤2. Then the total S is ≤n, with equality possible exactly when the positive edges tile the vertices by triangles, each triangle edge having saving 1 and all other edges saving 0.

Prove simultaneously by induction. At n=4 summing the three square bounds gives S≤3. For n≥5 suppose S≥n. Write d_x=Σ_(y≠x)s(xy). If d_x≤1, deleting x leaves at least n−1 saving, so by induction S=n, d_x=1 and the other n−1 vertices tile by positive triangles. For distinct a,b in one of those triangles, use the square x,a,c,b,x, where c is its third vertex. The two internal savings are 1 each, so s(xa)+s(xb)≤0. Summing over the three pairs gives nonpositive net saving from x into each triangle, contradicting d_x=1.

Therefore every d_x≥2. For an edge xy with s(xy)≥2, sum the (n−2)(n−3) square inequalities over ordered paths y,a,b,x. This gives

    (n²−7n+14)s(xy)+(n−5)(d_x+d_y)+2S ≤ 2(n−2)(n−3),

but the left side is at least 2n²−8n+8, exceeding the right side by 2n−4. So all positive savings equal 1. Their simple graph is C₄-free. If nonadjacent vertices x,z have distance two, they have a unique common positive neighbor y. Every other positive neighbor w of z gives the square x,y,z,w,x, forcing s(wx)≤−1. Thus d_x≤deg₊(x)−deg₊(z)+1, and symmetrically d_z≤deg₊(z)−deg₊(x)+1. This contradicts d_x,d_z≥2. Consequently each positive component is a clique of size ≤3, and d_x≥2 forces all to be triangles with no negative savings. This proves the lemma and its equality description.

## Attaining the bound and the low-multiplicity exception

Every square supports an invisible difference behind the trusted vertex sums, so the lemma applies. If 3 divides n, put k−1 reports on disjoint triangles tiling all vertices and k elsewhere. Every four-edge kernel support is a square with at most two triangle edges. An invisible support with ≥5 edges must use at least one non-triangle edge, since the incidence matrix on disjoint odd triangles is column-independent. Its report weight is at least 5(k−1)+1≥4k−2 for k≥2.

Otherwise put k−1 on a spanning star and k elsewhere. A star with one extra edge has independent unsigned incidence columns (its sole cycle is odd); any nonzero kernel support uses at least two nonstar edges and hence costs at least 4(k−1)+2. This also works at k=1. When k=1 and the savings equal n, the lemma forces disjoint all-unread triangles. Since n≥4 there are at least two triangles, and erasing one edge connecting two of them creates a connected graph with seven edges on six vertices, so the incidence columns are dependent. Thus equality saving n is impossible at k=1.

The [quartic edit bands](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b8) motivate closing a marked length-three path; the [matched-cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates the weighted-degree deletion rather than a fractional square average. The small exception demonstrates why the local square test alone is insufficient: two distant odd cycles become jointly dependent after a bridge is erased. This is a synthetic pair-report theorem, not a prime-run bound.
