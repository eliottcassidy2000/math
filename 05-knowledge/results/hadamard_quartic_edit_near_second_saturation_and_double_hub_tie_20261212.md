# The quartic edit profile through the second star, with a double-hub tie

Let h=floor((n−1)/2), and let s=h+t be the minimum support size of a tournament comparison up to switching and global reversal. For **h≥400 and 1≤t≤h−1**, the exact minimum four-cycle sign distance is
```
s(n−3)(n−s−1) + 2(n−1)t(h−2).
```
This extends [the actual-hub argument](https://github.com/eliottcassidy2000/math/commit/5f162d3d0682a6eb0487022ec9e0a64fed0ba23c) beyond the half-band. The [old saturated-star equality cases](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f) persist, with exactly one new type: **at t=h−3 the graph K_{2,h−2} with an extra edge joining the two hubs also attains equality**, even though both hubs have only h−1 edges. Isolated vertices are implicit.

## A small-degree estimate via fractional edge assignment

In any m-edge graph of maximum degree D, the disjoint edge-pair count U obeys
```
U ≥ m(m+1−D)/2 − m sqrt(m/2).
```
Assign each edge fractionally to its endpoints, with capacity sqrt(m/2) at each vertex. Such an assignment exists by max-flow: any set of k edges has at least sqrt(2k) distinct endpoints, with enough total capacity since k≤m. Consequently Σ_(uv) min(d_u,d_v)≤sqrt(m/2) Σ_v d_v. Adding Σ_(uv) max(d_u,d_v)≤mD gives the required degree-square bound, then the exact disjoint-pair identity gives the displayed estimate.

## Large-degree analysis: switch to a second hub only when it can help

Write B=s(n−3)(n−s−1). If the maximum degree D≤2h/3, the fractional estimate gives U>th. Indeed, for y=t/h the quadratic margin after subtracting th is (h²/2)(1/3−2y/3+y²)≥h²/9, and the square-root loss is ≤2h sqrt(h)<h²/9 for h≥400. The original sparse ledger excludes such a support, since (n−5)th≥(n−1)t(h−2).

Suppose 2h/3<D<h. Put x=h−D<h/3, q=h−t≥1, r=s−D=h−q+x. By the exact hub ledger at actual degree D, the normalized contribution (w₄−B)/(2(n−1)) is at least r(D−2)+(1−2/h) U_H, with nonnegative further placement terms. Here H is the graph remaining after removing the hub. The margin of the first term alone over t(h−2) is x(q−x−2). Thus only u=x−q+2≥0 needs consideration; then r≥h−2 and the remaining required payment is xu.

Let E be the maximum degree in H.
- If E≤h/2, its fractional estimate gives U_H≥r((r+1−E)/2−sqrt(r/2)). Using h−2≤r≤4h/3, h≥400, and sqrt(2h/3)≤h/20, this is greater than 0.19h². Even after multiplication by 1−2/h this beats xu≤x(x+1)<h²/9+h/3.
- If E≥h/2, the star-outside count gives U_H≥(r−E)(E−2). This is concave in E. Its value at E=h/2, even after the same multiplier, beats xu by the preceding numerical bounds.
- For x≥2 evaluate the other endpoint E=D. There r−D=x+u−2≥u and (1−2/h)(D−2)>x. So the margin is strict when u>0. When u=0 it is strict if x>2. In the only residual endpoint x=2,u=0 we have r=D. If E=D then H is precisely a star of D edges and cannot fit inside the D hub leaves (it uses D+1 vertices). A crossing or outside placement has strictly positive cost because D<h. All interior concavity values are already strict.

It remains to inspect x=1, which under u≥0 allows only q=1,2,3.
- q=1: r=h and E≤D=h−1. The E=D endpoint of the concave bound gives U_H≥h−3, strictly more than required payment 2 even with its multiplier.
- q=2: r=D=h−1. If E≤D−1, the endpoint E=D−1 gives at least h−4, more than payment 1. If E=D the residual is a D-edge star, and its center must be outside the hub leaves; otherwise its original degree is h. Every residual edge then crosses or lies outside. Its placement term in the unnormalized ledger is at least 8 per edge, which after division by 2(n−1) is strictly more than payment 1.
- q=3: r=h−2 and payment is zero. Equality requires U_H=0 and no crossing or outside edges. Thus a star of h−2 edges occupies exactly the h−1 hub leaves. Its center and the first hub yield K_{2,h−2} plus the hub edge, which has zero remaining penalty and indeed attains equality.

The saturated D=h branch and feasible extremizers follow from the original ledger. For their minimality, singleton switches cannot help by the degree bound, and every other nontrivial cut and every complement of a cut has at least 2s possible edges (s≤2h−1≤n−2). The same applies to the new double-hub type. This proves the formula and the full equality classification across the band. At t=h the usual inside-star witness no longer fits, so the next threshold is a different problem.
