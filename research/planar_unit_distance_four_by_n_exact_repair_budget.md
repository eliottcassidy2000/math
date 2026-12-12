# Exact planar unit-distance repair budget for K(4,n)

Continuing [Shannon's K5/K3,3 comparison](https://github.com/eliottcassidy2000/math/commit/f631a1c1d807197d717cc5314ffdf3d0aea282a5), place the two labeled parts of K(4,n) at distinct planar points and count only cross-part unit distances. For n≥4, the exact maximum is n plus
```
max { min(n,12), 2+min(n−1,9), 4+min(n−2,6), 8, 3+min(n−1,6) }.
```
In particular **K(4,6) keeps at most 14 of its 24 edges**, although the abstract pair-codegree bound permits 15. It has exactly **44,640** labeled maximum-edge masks.

## A geometric constraint not visible in pair codegrees

Let A be the four left vertices. For each pair in A there are at most two common unit neighbors in the plane. For each triple in A there is at most one common unit neighbor (its circumcenter if its radius is one). Call such centers eligible if they differ from all four points in A, since the parts must be disjoint.

Suppose there is no eligible degree-four center but there are three distinct eligible degree-three centers. Their triples necessarily share a vertex; translate it to the origin. Let the three centers be unit vectors u,v,w. Each other vertex of A is a nonzero intersection of two of their unit circles through the origin. Those other intersections are u+v, u+w, v+w. Now u+v+w is at unit distance from all three sums. It cannot be any of those three points, and if it is the origin the original centers would already have a forbidden coincidence: u+v=−w itself is allowed but the origin lies in A, so this possibility needs separate handling below.

If u+v+w=0, the fourth center is **not eligible**, but it is still a unit neighbor of the three nonzero points of A. It consumes one of the two common-neighbor slots for each of their three pairs; the other slots already belong to one of u,v,w. The three pairs involving the origin each already have two of u,v,w. Thus there are no additional eligible degree-two centers in this exceptional case. It offers at most three triple centers and therefore gives at most n+6 edges. If u+v+w≠0, it is eligible, distinct from u,v,w (otherwise two would be opposite and their sum would repeat the origin), and all four triples occur. Every pair then uses its two slots on triple centers, so again there are no eligible degree-two centers. In particular, three triple centers can never coexist with a degree-two center when no degree-four center is present.

## Counting extras over degree one

An eligible degree-two center contributes one extra edge above the baseline n, a triple contributes two, and a quadruple contributes three. Distinct centers with degree zero do not improve a maximum: one can replace such a right vertex by a new point on a left unit circle away from the finitely many other contacts.

* With t=0,1,2 eligible triple centers and no quadruple, at most 12−3t degree-two centers are available. This gives the first three terms in the formula.
* The case with four triple centers gives the fourth term, and the exceptional three-center case above is dominated by it for n≥4.
* An eligible quadruple center rules out all other triple centers and uses one common-neighbor slot per pair. At most six doubles remain. This gives the fifth term.

Each term is attained. Choose all four left points in a tiny cluster for the first, second, third, and fifth terms. Generic choices give no triple centers. For one triple prescribe three points on one unit circle and choose the fourth generically nearby. For two triples, take a close pair of points and the two unit centers through them; put the remaining left points respectively on these two circles, near one point of the close pair. Avoid the finitely many intersections with any other candidate unit circles. For a quadruple put the cluster on a single unit circle. In all four cases all left pair distances are strictly less than two. Thus each pair has two distinct intersections; none is a left point (the cluster diameter is <1), and all those not consumed by triples or the quadruple are distinct doubles. Take as many appropriate centers as the formula calls for and fill unused slots with new single neighbors. For four triples, take A={0,u+v,u+w,v+w} with three distinct close unit vectors u,v,w; take the four cube centers {u,v,w,u+v+w}. They are eight distinct points for generic choices. The three-vector subset-sum cube has twelve cross edges, and singleton fillers add the remaining n−4.

## Six right vertices: exact masks and the failure of a local test

At n=6, the only winning patterns are:
* one quadruple plus five distinct pair centers: 6 choices for the quadruple slot, 6 omissions of a pair, and 5! bijections, giving 4,320;
* four triples plus two singles: 6·5·4·3 assignments of the distinct triple types and 4² singleton neighbors, giving 5,760;
* two triples plus four doubles: choose the two triple types in 6 ways and assign the two types to ordered right slots in 6·5 ways. Of the six pair types, their common pair is exhausted, four have one slot each and one pair has two. Choose four distinct types in 5 ways and assign them in 4! ways, or repeat the doubled pair and choose two of the four others in 6 ways with 4!/2 assignments. This gives 34,560.

Their sum is 44,640. In contrast the abstract incidence mask consisting of right neighborhoods 012,013,023,12,13,23 has 15 edges and every pair-codegree at most two. The geometric three-center rule excludes it. Thus the loss is not detected just by the separate codegree caps. The statement concerns finite cross-distance repair, not chromatic number of the whole plane.
