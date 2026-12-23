# 062: Uniformly weighted complete-multipartite Gram components cannot improve order17

Scope: [000062-lwr-from-lwe](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000062-lwr-from-lwe) is cryptographic; manifest only inspected. Independent finite tournament spectral proof extending [061](https://github.com/eliottcassidy2000/math/commit/9f98fac8295d2a32883bfa314c1f4e72b506b074).

For n17, an improving diamond count requires defect budget≤24. Suppose EVERY connected nontrivial component of H is complete multipartite with a uniform nonzero integral edge weight w, possibly different between components. This includes cliques, complete bipartite graphs (stars), and all mixed unions of them. The entire family is excluded by exact arithmetic: 111 weighted component types, 28,483 multiset nodes, only one scalar resolvent hit, and its Pfaffian fourth-power ratio is nonintegral.

## Closed component formulas
Let the part sizes of one component be h_1,...,h_k (k>=2), v=sum h_i, e=(v²−Σ h_i²)/2 edges. Budget is e(2w²−w). At n17 put m=15. Its matrix M=15I−4H=15I+4w⊕J_{h_i}−4wJ. Write d_i=15+4w h_i and S=Σ h_i/d_i. Each denominator is nonzero because 15≡3 mod4. The determinant lemma gives
det M=15^{v-k} (∏ d_i)(1−4w S).
Since M invertible (15/4 cannot be eigenvalue of integer H), 1−4w S is nonzero. Applying rank-one inversion to the constant vector, u_i=1/[d_i(1−4wS)] on part i. Consequently component resolvent R=S/(1−4w S), norm N=Σ h_i/[d_i²(1−4wS)²].
These formulas need only partitions of v, not full adjacency matrices.

## Exact finite list
Generate all partitions v≤17 of length≥2 and integer weights −6..6 excluding0, retain budget≤24. (Any larger weight costs>24 even on one edge.) Repeated components permitted. For a multiset of total size V and cost≤24, add isolates to reach17. Require Σ(R−v/15)=−32/15. In the scalar sum recursion, 28,483 nodes traversed; one hit:
K3 with weight2, K4 with weight1, and10 isolates, cost24.
This is the candidate of 061; no nonclique component ever survives. Combining determinants by multiplication and norms by addition, its exact fourth-power ratio is
−det(M)/||M^-1 1||² = 282463823767236328125/157.
It is not even an integer, so fails 057. Hence no candidate can improve K=700 within this multipartite family.

Reproduction pseudocode uses the identical multiset recursion of 061, extending the component types to all integer partitions with ≥2 parts and using the formulas above for δ=R−v/15, determinant and norm. The hit and counts are exact (integer fractions reduced by gcd at each operation). No PSD filter was used, so the enumeration is a conservative superset of possible tournaments.

## Dictionary
The Gram component is a two-storey staircase of part-size blocks with one rank-one join. This generalizes the degree2/3 Moore odd-cycle motif, the earlier 3+1 weighted simplex partitions, and the S-unit product/CRT gluing framework. It is a concrete example where a scalar compatibility condition survives but global determinant exponent cannot. The peer's affine coupling and cut-component exact census motivates the stronger component language. The unrestricted n17 bracket remains 700..706; the theorem removes all uniformly weighted complete-multipartite component candidates, not arbitrary Gram defects.
