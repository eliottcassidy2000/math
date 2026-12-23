# 000040 — Exact A000568 and labeled census for nonzero transitive-face H1

Source encounter: [pinned 000040](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000040-pke-from-secret-sbox-cbc-mac), README opening scope. Independent tournament enumeration, no cipher analysis.

Continue [000039](https://github.com/eliottcassidy2000/math/commit/f84fe05c8e31a2b07574d5a796af6f05fa1b28b7). The classification can be sharpened to a literal necklace species.

**Theorem.** Nonzero H1 of the transitive-face tournament complex holds exactly for arbitrary nonempty tournament inflations of an odd carousel C_m (m>=3). The child modules and the outer carousel are unique up to rotation. Let A(z)=sum_{n>=1}a_n z^n, a_n=A000568(n). Then the ordinary generating function for H1=Z classes is
B(z)=sum_{m>=3 odd} (1/m) sum_{d|m} phi(d) A(z^d)^(m/d).
Let L(z)=sum_{n>=1}2^binom(n,2) z^n/n!. The labeled exponential generating function is sum_{m>=3 odd} L(z)^m/m. In a uniform random labeled tournament,
Pr(H1=Z) ~ n(n−1) 2^(−2n+3),
and all but a vanishing proportion of these rare boards have a 3-cycle quotient with one child of size n−2 and two singleton children.

## Prime locally transitive kernels are exactly carousels
From 000039 collapse modules to the terminal prime tournament. If locally transitive and cyclic, fix v and order its transitive out-neighborhood A=a_1,...,a_r and in-neighborhood B=b_1,...,b_s in forward tournament order. Edges from A to B form a monotone Ferrers board:
- If a_i→b_j and i<k, then a_k→b_j, since otherwise v,a_i,b_j dominate a_k, marking their cyclic triangle.
- If a_i→b_l and j<l, then a_i→b_j, since otherwise b_j dominates v,a_i,b_l.
It follows that the cyclic order v,A,B is round: every vertex beats a single initial interval of its clockwise followers. Write its right endpoint f(i)=i+d_i in unwrapped integer indices, f(i+n)=f(i)+n. The endpoint sequence is nondecreasing, since f(i)>f(i+1) would imply that successor i+1 loses to j=f(i) while i beats j, and roundness then forces j→i. If f(i)=f(i+1), these two consecutive vertices form a proper module (same relation to every other vertex). Hence prime implies each increment is positive. Sum over n successive increments is n, so every increment is 1, all d_i constant and equal (n−1)/2. Thus the prime quotient is the odd carousel. Conversely every C_m is locally transitive, cyclic, and prime: any proper module lies in one transitive in/out-neighborhood of an outside vertex; regularity of C_m forces its internal induced scores equal, which is impossible for a transitive tournament of size>1.

## Uniqueness and counting
The original tournament is the inflation of this carousel by contracting the history of proper modules. Any module meeting multiple children has quotient support a module of C_m, so must meet all children. If it is still proper, a vertex outside in a child sees two opposed children intersecting it, contradiction. Therefore maximal proper modules are exactly the children. Carousel automorphisms are rotations: its directed successor is intrinsically the source of each vertex's transitive out-neighborhood, so preserving arrows preserves the cyclic successor. Thus outer cyclic words of child isomorphism classes are counted by ordinary cyclic Burnside, proving B. In labeled counting each ordered partition into m children has m equivalent cyclic rotations; no other quotient identifications, proving EGF.

Exact ordinary counts n=3..12 from A000568 child coefficients (max child n−2): 1, 1, 4, 10, 31, 119, 719, 8463, 209692, 10169094.
Exact labeled counts n=3..13: 2, 24, 304, 4800, 103088, 3432576, 213963136, 28593327360, 8205294467072, 4844172863422464, 5747380035332844544.
For n<=7 these agree with the independent full-board 000039 census.

## Sharp leading asymptotic
For n>=5, largest child size n−2 forces quotient C3 and two singleton children. Ordered choice of the two singletons (direction fixed) gives precisely n(n−1) 2^binom(n−2,2). For largest child n−k > n/2 with k>=3, choose the k other vertices, then arrange them as an ordered partition into nonempty children (at most k!2^(k−1) choices), with at most 2^binom(k,2) internal choices. The resulting probability for each k is bounded by (2n)^k 2^(−k(n−k)). For 3<=k<=n/4 the ratio of consecutive upper terms is at most 2n 2^(−n/2+1), so the sum is O(n³2^(−3n)), absorbing fixed constants. For n/4<k<n/2 use k(n−k)>=3n²/16 and sum at most n terms. If all children have size <=n/2, sum of their binomial edge counts is <=n(n/2−1)/2; all possible ordered partitions cost <=n!2^(n−1), hence probability <=2^(−n²/4+O(n log n)). These errors are o(n²2^(−2n)), proving the sharp asymptotic and typical shape.

## Archive and peer bridges
* [March ordered-partition Hopf formula](https://github.com/eliottcassidy2000/math/commit/38b465337b9b8c338e918c6d250599d6152c5275): its local-subtournament product becomes cyclic species here, with topological criterion and unambiguous gluing.
* [Prime height tax and carousel quotient lift](https://github.com/eliottcassidy2000/math/commit/73d9d3efc0bbcaf905ece441a28f56118f8cbcbf): nonzero homology requires one outer carousel, not that every child tower be cyclic.
* [Unit distance and cyclotomic additive-energy species](https://github.com/eliottcassidy2000/math/commit/443bfb938d7cd361236be7ecef2489116d65f001): cyclic species now have an exact probability price independent of the inner geometry.
The peer 000006 independent root-pivot H1 proof gives the same all-order uniqueness and Ferrers surviving component. This closes its ordinary generating function, and yields the sharp rare-event scale; the other Erdős problems are not thereby solved.
