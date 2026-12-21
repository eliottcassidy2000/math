# Moore branch transport, Petersen–Hoffman–Singleton–57, and the exceptional six-name Dynkin chart
2026-12-21. Exact conditional statements for any diameter-two Moore graph; no claim of resolving existence.

## The marked cover
Root at o, label its k neighbors i, and let B_i be their k-1 other neighbors. The girth-five and unique-common-neighbor properties imply that B_i is independent and, for i != j, edges B_i--B_j form a perfect matching M_ij. Indeed x in B_i is at distance two from j, and its unique common neighbor with j belongs to B_j. Thus the graph outside the closed root-star is a (k-1)-sheet cover of K_k. Orienting its edges gives permutation-valued tournament arcs, with M_ji=M_ij^{-1}. Gauge all edges out of one branch to identity. The remaining C(k-1,2) edge permutations are the based triangular holonomies. Every triangle and 4-cycle has fixed-point-free return. In particular for each pair i,j, identity and the k-2 triangular returns through c != i,j are sharply transitive: two different returns cannot take the same input to the same output, since that would make a 4-cycle. These are the rows of a literal Latin square of order k-1. All C(k,2) matching blocks remain linked, not independent Latin squares.

The cover is connected for k>=3: a component has k*s vertices for some positive s, because each matching transports a component bijectively to the next branch. It has degree k-1 and girth at least 5, hence at least 1+(k-1)^2 vertices by the radius-two ball. Therefore s>=k-1. The holonomy group H <= S_(k-1) is transitive. Deck transformations are exactly C_{S_(k-1)}(H), by transport along the normalized edges. They are exactly the pointwise stabilizer of the closed root-star in the original graph. A nonidentity deck transformation fixes no exterior vertex.

## A spectral cutoff, not just a picture
The nontrivial eigenvalues of the Moore adjacency matrix are r and -(r+1), k=r^2+r+1. For a nonidentity deck transformation P, tr P=k+1 and tr AP=0 (all moved points are sent within their independent branch). Write a,b for traces on the nontrivial rational eigenspaces. These are integers since the restrictions have finite order and rational characteristic polynomials. Then a+b=k and r*a-(r+1)*b=-k, so a=r*k/(2r+1).
At Petersen (k,r)=(3,1) this is 1; at Hoffman–Singleton (7,2) it is 14/5; at hypothetical (57,7) it is 399/15. Thus the latter two covers have trivial deck group, and their transitive holonomy is nonregular and has trivial permutation centralizer. Petersen's two-sheet cover has H=C2 and deck C2. C5 has one sheet and identity holonomy.

This locates the exact failure of a group-valued translation geometry: if every transport is translation on a group of order k-1, its regular right action is a deck group. Impossible at 7 and 57, not just for abelian groups. This is a local cover argument and does not exclude general Moore graphs. The familiar trace congruence for automorphisms is discussed in Mačaj–Širáň, [Search for properties of the missing Moore graph](https://www.sciencedirect.com/science/article/pii/S0024379509003735).

## Hoffman–Singleton: the actual exceptional six-name chart
Use 25 vertices P(i,j), 25 Q(m,b) over F5, edges P(i,j)--P(i,j±1), Q(m,b)--Q(m,b±2), P(i,j)--Q(m,b) iff b=j+i*m. Root P(0,0), ordered neighbors P(0,1),P(0,4),Q(0,0),...,Q(4,0). In each branch order vertices by the lexicographic (type,index,coordinate) convention. Take base branch 0. The 15 normalized triangular returns are the following permutations of 0,...,5 (i,j lexicographic with 1<=i<j<=6):
```
105432 230154 354021 421503 543210
453201 240513 534120 321054
521430 345012 104523
103254 435102 250431
```
They are all 15 fixed-point-free involutions, i.e. the perfect matchings of K6. Their images on the six 1-factorizations (pentads) of K6 are the 15 transpositions. To replay: enumerate matchings recursively by pairing the least unused vertex with each other unused vertex; lexicographic indices 0..14. The six pentads in order are
```
0,4,8,10,12
0,5,7,9,13
1,3,7,11,12
1,5,6,10,14
2,3,8,9,14
2,4,6,11,13
```
Applying the first five returns to these pentads gives respectively (4 5),(2 4),(0 4),(1 4),(3 4). These form a star on six names, generate S6, and successively generate S2,S3,S4,S5,S6. Thus the action is surjective and hence an isomorphism (the original permutation group is contained in S6). It swaps transpositions and triple transpositions, so is the exceptional outer automorphism. In the pentad chart the star can be converted to adjacent transpositions by conjugating consecutive star edges, yielding the A5 Dynkin chain. The order ladder 2,6,24,120,720 is not a census of the 50 vertices: it describes the transport group on one six-element fiber. Aut(C2)=1, whereas Aut(S6) adds the exceptional outer involution and is complete (it is Aut(A6), with characteristic simple socle). These are automorphism towers of the transport groups, not necessarily automorphism towers of the full Moore graph.

## Why the same six-name reading cannot work at degree 57
If k=57, there are 56 branches' sheet labels, 55 nonidentity returns in each sharply transitive Latin row, and C(56,2)=1540 based triangular slots. An S56 chart transporting fixed-point-free involutions into transpositions cannot exist: conjugacy class sizes are 55!! and C(56,2), unequal. For even n, equality of (n-1)!! with C(n,2) holds exactly n=2,6, by dividing out n-1 and comparing (n-3)!! with n/2. Nor can the pentad construction provide exactly 56 new labels: every perfect matching extends to a 1-factorization (take a standard round-robin factorization and relabel); each factorization uses n-1 matchings. Hence there are at least (n-3)!! factorizations, already 15>8 at n=8 and >=53!! at 56. At 6 there are exactly six as listed. This is an explicit obstruction to lifting the Petersen/HS group-translation or exceptional-Dynkin chart, not an obstruction to arbitrary permutation-valued Moore covers.

## Three cross-atlas transfers
* [Mixed dual tensor legs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/mixed-dual-tensor-register-normalizer.md) distinguish abstract automorphism from transportable marked action. Here the deck centralizer is the precise residual ambiguity after all loops are read; any admissible base permutation must normalize the transport representation with its edge labels, not merely the group type.
* [Y555 gauge versus chord](https://github.com/eliottcassidy2000/math/blob/a3ba4157de135e72878977d99f8900081465bbe6/research/y555-triflection-toda-transfer-and-ramified-root-quotient.md): choosing a spanning tree removes all tree gauges; the noncommuting triangular returns are the surviving chord register. Coherence of brackets is distinct from satisfying a fixed-point-free square.
* [Two tilings, one matrix](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3): each permutation block is a binary matrix, transpose is its inverse, and ordered products compute transport. The Moore condition is exactly the disjointness constraint on two path dictionaries, not arbitrary bits. Latin rows are one-point versions of the tensor contraction, while the full loop matrices preserve compatibility across rows.
* [Space/Coxeter source candidate](https://hexagonmath.org/pdf/2612.02866v1), linked in the Slack channel Dec 19, is *The Bimonster Really Lives on Allcock's 13-Ball* and Fig.1, §§1.2, 4.1.1, 5.2 and 11.2 use cubic-threefold geometry, mirror strata, Y332/Y433 Coxeter diagrams, and retained normal lattices. The source does not use the word Dynkin in the searchable PDF, so it is a strong candidate for the remembered paper rather than a confirmed exact identification. The concrete parallel is that in HS the lower-dimensional permutation flag, not the entire solid, realizes the small diagram; at 57 additional marked transport must survive.
