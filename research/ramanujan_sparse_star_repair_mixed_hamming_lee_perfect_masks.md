# Sparse two-star repair: perfect Hamming–Lee masks attain the exact bound

The sparse two-star final-batch problem considers a bipartite support graph G: an edge is a possible bad endpoint pair after the lie is spent. Querying a leaf asks whether it is the appropriate endpoint. Assume here all active support vertices are leaves that can be queried; isolated centers need no consideration. The [forest/cycle result](https://github.com/eliottcassidy2000/math/commit/22647eb791cfe7ced9c65eeed42554268f2b360c) and the [conflict-graph criterion](https://github.com/eliottcassidy2000/math/blob/c448d19d2e99123ebb6f202e69e807844a8aed83/research/sparse-two-star-mixing-repair-small-budget-vertex-cover.md) give the exact condition: unqueried vertices U share no common neighbor in G and induce at most one support edge. Indeed two unqueried candidates with one queried endpoint would collide precisely at a common neighbor; the only remaining collision is the all-negative rectangle, where at most one edge may remain. By the [point-test elimination](https://github.com/eliottcassidy2000/math/blob/745762728fa0042e06c6625f4b78ce4962a78fa3/research/ramanujan_forest_repair_point_tests_never_help_any_feedback_budget.md) optional old-edge rereads do not change the optimum.

## Closed neighborhoods give a packing bound with one allowed overlap

If U has no support edge, its closed radius-one neighborhoods are pairwise disjoint: these are precisely distance-at-least-three codes. If U has one edge uv, only the balls at u,v can overlap, and in a bipartite graph their intersection is exactly {u,v}. In a k-regular bipartite graph of n active vertices, writing w=|U| therefore gives (k+1)w≤n+2. With left and right sizes w_L,w_R, the stronger necessary inequality is

    (k+1)w + (k−1)|w_L−w_R| ≤ n+2,

because each color receives w_L+k w_R or k w_L+w_R neighborhood sites, minus one if the exceptional edge is used. In particular the absolute difference is at least w mod2. When k≥2 and a perfect radius-one code exists, n/(k+1) is integral, and even the allowed overlap cannot increase it: 2<k+1. Thus the minimum bank is exactly kn/(k+1).

As an optimizer the count to maximize can equivalently be written as the larger of α(G²) and, over support edges uv, 2+α(G² restricted to vertices of G at distance at least three from both u and v). Here G² is the original graph square: deleting intermediate vertices *before* squaring would erase actual row/column collisions.

## One construction interpolating Hamming and Lee

The archive's [Gaussian Lee ball](../05-knowledge/results/triple_15_112_113_20261201/LEE.md) uses explicit quotient lattices; the [Golomb–Welch primary construction](https://doi.org/10.1137/0118025) uses a radius-one syndrome. Their type of construction gives a sparse-mask bank, provided the candidate graph really is bipartite. Its syndrome group can include both Hamming and Lee generators at once.

Choose H=F₂^r × Z/m with m odd. Let h=2^r−1 be the number of nonzero elements of order two, and d=(2^r m−2^r)/2 the number of unordered inverse pairs of the remaining elements. Use the candidate graph Q_h □ C_(ℓ₁) □ ... □ C_(ℓ_d), where all cycle lengths are multiples of 2m and at least four. The degree is k=h+2d=|H|−1. Assign one order-two element to each cube direction and one representative of an inverse pair to each positive cycle direction (the negative direction is assigned its inverse). The corresponding homomorphism from the Cartesian coordinate group to H is well defined. At each vertex, staying put and taking all signed one-step neighbors realizes every distinct syndrome increment in H exactly once. Consequently the zero layer is a perfect radius-one code and gives an exact parallel repair bank at cost n(1−1/|H|), when |H|≥3.

Pure Hamming lengths h=2^r−1 use m=1; pure Lee tori use r=0 with m=2d+1. A genuinely mixed example is Q₁ □ C₆ □ C₆: use syndrome (z+y mod2, x+y mod3) on (z,x,y). Its twelve centers have disjoint radius-one stars covering all 72 vertices, so exactly 60 reads are required. Direct replay checked every vertex belongs to exactly one of those stars. This use of 60 is a decision-bank count, not the order, exponent or Euler characteristic of the modular level-five bridge.

## Projective and affine incidences give the opposite behavior

For the point–hyperplane mask in projective dimension at least two, two points share a hyperplane and two hyperplanes share a point. Thus at most one vertex can be omitted from each side, and any pair of opposite colors is allowed. Exactly n−2 reads are needed. This uses the same named incidences as the point–hyperplane multiplication test, but the read is a leaf query, not a transported product.

For the affine point–hyperplane mask in dimension at least two, at most one point may be omitted, while two omitted hyperplanes must be parallel. A full parallel class has q hyperplanes and any omitted point lies on exactly one of them. Thus exactly n−q−1 reads are needed. This identifies a genuine projective-to-affine budget change rather than inferring it from their distinct incidence sizes.

All of these are spent-lie support-mask computations. They do not test whether a prior syndrome can be obtained, or whether actual prime data must contain an error or height mismatch.
