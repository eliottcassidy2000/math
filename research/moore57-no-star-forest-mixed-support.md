# No balanced Moore-57 marking has a star forest of mixed matchings

2026-12-16. Conditional on a hypothetical Moore(57,2) graph with an arbitrary balanced 28|28 branch marking. Combine the [two-carry gate](https://github.com/eliottcassidy2000/math/blob/4e9fe245e817e5e810066aab472bf02dec2ceedb/research/moore57-balanced-matchings-two-carry-parity-gate.md) with the [small-star Gram calculation](https://github.com/eliottcassidy2000/math/blob/c2e73812bb507ea7e15faadbc14a67eca8dd4000/research/moore57-four-branch-mixed-path-parity-veto.md). The mixed-support graph cannot be a disjoint union of stars, allowing isolated vertices and isolated edges. This does not rule out arbitrary mixed supports or the Moore graph.

Let A be the 57×57 rational compression of the leaf adjacency to the marked sign lines, and G=56I−A−A² its leakage Gram matrix. A has zero diagonal. In a star component with center and k leaves, the route between two leaves through the center is the only nonclean term in their marked two-step comparison; all other 55 terms contribute an odd integer. Thus that route correlation is ±1. After choosing leaf signs, their transported vectors coincide at the center. The k incident correlations therefore have the same magnitude, and the nonzero leakage eigenvalue is `k gamma` with multiplicity exactly two, where gamma is 1 minus the squared correlation. Indeed the k leaf leakage columns coincide on one line at the center, while the center column has squared norm k gamma and lives in the orthogonal sum of the leaves. The statement also holds for a one-edge star. Different stars use disjoint branch coordinates.

Work with S=2A+I. Then S²=225I−4G and tr S=57. On ker G the eigenvalues of S are ±15. On a rational G-eigenspace where 225−4G is not a rational square, the two conjugate roots occur equally often, so that full eigenspace contributes zero trace. This remains true if different stars share the same positive G-eigenvalue; the full rational eigenspace is counted once.

## At least two components

Any two different components are joined in the far graph; it is connected here, even if one component is a large star. The two-carry theorem therefore gives correlations of magnitude a/7 with a in {1,3,5}. On the positive leakage eigenspace of a k-star the candidate rational magnitude is sqrt(11025−4k(49−a²))/7. The only squares for 1<=k<=56 are
```
(a,k,numerator root) = (1,18,87), (3,50,55), (5,36,87).
```
For replay, loop a over 1,3,5 and k over 1..56, and compare floor(sqrt(11025−4*k*(49−a*a))) squared with the integer under the radical. All radicands are positive here.

Since each star contributes two dimensions to its G-eigenvalue, write j87,j55 for the signed half-multiplicity differences for the two exceptional magnitudes. Then, for an integer k0 recording the kernel signs,
```
399 = 105 k0 + 174 j87 + 110 j55.
```
Reduction mod five forces j87≡1 mod5. There are at most three 87-stars (each uses at least 19 vertices), so j87=1. A 55-star uses 51 vertices and cannot coexist with any 87-star. Thus j55=0, and the remaining equality 225=105 k0 is impossible.

## A spanning star

This is the only star-forest case where the far graph may be disconnected. Take k=56 and write the correlation as a/14 with integer 0<=a<=13. Then 225−4 k gamma=(49+56a²)/49. The only square numerator in this range is 49 at a=0. If none is rational, multiplying the trace by seven would require 399=105k0. In the exceptional case it requires 399=105k0+14j with j∈{−1,0,1}; none works mod 105. This eliminates the last case.

Thus every balanced mark would need a mixed component that is not a star: it has a cycle or a tree containing a four-vertex path (the component cannot be just that path by the earlier veto). The proof has the same local-to-joint architecture as the octavic pair tests: locally allowed stars (including large exceptional rational modes) cannot always share one marked trace. No independent conjecture about their frequencies or eigenvalues was used.
