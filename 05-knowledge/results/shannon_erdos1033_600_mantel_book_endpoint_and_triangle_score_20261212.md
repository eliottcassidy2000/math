# Erdős #1033 and #600 measure different extrema even in the same triangle-supported graph

2026-12-12. [#1033](https://www.erdosproblems.com/1033) maximizes the degree sum on a triangle in graphs above Mantel's threshold. [#600](https://www.erdosproblems.com/600) bounds the maximum number of triangles sharing an edge (book size), with the additional requirement that every edge lies in a triangle. Here is a sharp endpoint comparison between the objectives, not a claim about the two fixed-r increments in #600.

**Endpoint theorem.** Among triangle-supported graphs on n vertices strictly above n²/4 edges, the least possible normalized maximum book tends to 1/6. Any sequence strictly above Mantel with book size (1/6+o(1))n, even without the triangle-support assumption, necessarily has maximum triangle degree sum (3/2+o(1))n. In contrast, the posted #1033 butterfly family attains triangle degree sum (1.463877…+o(1))n and has maximum book (0.42728…+o(1))n. Its positive-weight realization is also triangle-supported. Thus the near-smallest-book endpoint cannot carry the near-smallest degree score.

## Exact relation and the endpoint lower bound

Put b_e=|N(u)∩N(v)| for e=uv, B=max b_e, T=#triangles, and D(S)=Σ_(v∈S)d(v) for a triangle S. Let a_j(S) count outside vertices adjacent to exactly j corners of S. The [local identity independently used by Riemann](https://github.com/eliottcassidy2000/math/commit/016d7e66daf4a2d84ca5c80c13518a2d282e8a63) is
```
D(S) = n + Σ_(e⊂S) b_e − a_0(S) − a_3(S) ≤ n+3B.
```
Summing gives a whole-graph bridge:
```
Σ_e b_e² − Σ_S D(S) + nT = 4·#K4 + #induced(K3 plus isolated vertex).
```
Each edge contributes b_e times in the triangle sum, each K4 contributes its four triangle choices, and a triangle plus isolated vertex contributes once. So the defect from equating the two objectives is an explicit four-vertex statistic.

For m>n²/4 the Edwards–Khadžiivanov–Nikiforov bound gives B≥n/6. The [Bollobás–Nikiforov book inequality](https://arxiv.org/html/2605.02652v1#S2) also gives
```
B (Σ_v d(v)² − nm) ≤ (6B−n)T.
```
For B=(1/6+o(1))n, the right side divided by B is o(n³). On the left after dividing by B,
```
Σ_v d(v)² − nm = Σ_v(d(v)−2m/n)² + m(4m/n−n).
```
Both terms are nonnegative. Hence almost all degrees are n/2+o(n), uniformly outside a set of o(n) exceptional vertices. There are Ω(n³) triangles, by [Mubayi's theorem](https://homepages.math.uic.edu/~mubayi/papers/booksnew.pdf) fixing any cap βn with 1/6<β<1/4. Triangles meeting the exceptional set number only o(n³), so some triangle has all three degrees n/2+o(n). This proves the lower bound on the maximum degree sum. The upper bound follows from D(S)≤n+3B.

## An explicit triangular construction at the book endpoint

Use three independent upper parts of size p and three lower parts of size q. Join all pairs of distinct parts within each layer, and join each upper part to its corresponding lower part. Add one helper for each of the three matched pairs, adjacent to *all* vertices in those two parts and to no other vertex. There are no edges among the helpers. Each edge inside a layer is in a layer triangle; each edge across the matching is in exactly one triangle, through its helper. Every helper edge lies in a triangle via the opposite part. Thus this is a six-part prism with a three-vertex repair that ensures #600's triangle-support condition; the bare prism does not meet it.

For p≥q≥1 the exact counts are
```
n₀=3(p+q+1),   m=3(p²+q²+pq+p+q),   B=p,
D_max=6p+3q+3.
```
Same-layer edges have the third part as their pages. Helper edges have the opposite matched part as their pages. Vertices in the upper parts have degree 2p+q+1, those below have 2q+p+1, and helpers have p+q. The largest score occurs in the upper layer. For p=t+k, q=t−k, the excess above n₀²/4 is 3k²−3t−9/4. Given large n, take t=floor((n−3)/6), k=ceil(sqrt(6t+6)), and pad n₀=6t+3 by at most five isolates. The excess is larger than (n²−n₀²)/4, so m>n²/4 still holds. This gives B/n→1/6 and D_max/n→3/2 while every edge is covered.

## Read the posted #1033 butterfly in the same coordinates

The [optimized butterfly](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-1033-triangle-degree-sums/extremizers.md) has independent classes A,P,X and a bipartite last class W split into two independent halves. Its complete interclass edges are AP, AW, PX, its partial edges are AX and the cut inside W. With the source masses a,p,x,w, let m₀ denote the missing-A-neighbor mass at each X point. At its unperturbed limiting values, the normalized page counts are:
```
AP: x(1−m₀/a);    AX: p;    PX: a−m₀;
AW: c;            internal W-cut edge: a.
```
There are no other types. All are positive, and at the optimized parameters the largest is a≈0.42728. These computations apply to the stated biregular finite realizations up to the vanishing mass/rational approximation perturbation. They do not depend on correlations between the two partial cuts, since those cuts lie in disjoint parts. The cited package claims maximum degree sum asymptotic to y≈1.463877 times n; the book profile above is a separate direct read from its construction, not a new verification of the computer-assisted #1033 lower bound.

The endpoint comparison is about the regime r proportional to n. #600 asks about e(n,r+1)−e(n,r) and e(n,r+1)/e(n,r) for fixed r, at subquadratic density. Neither question follows from this comparison.
