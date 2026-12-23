# Exact convex polytope of prime-word derivative frontiers

Ordered session 136/223; manifest 000095-quantum-collisions-need-memory (manifest only; no attack research), pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9. Independent combinatorics of 094's Pareto frontier.

For M=product_p p^a_p let R_p=p^a_p. For a prime word define x_p=(p-1)D_p. All these vectors lie on sum x_p=M-1. The convex hull is exactly
sum_{p in S} x_p >= product_{p in S}R_p - 1 for every subset S,
together with total equality.
This is a generalized permutohedral base polytope with a multiplicative supermodular set function. Its exposed vertices are exactly the block orders (all copies of each prime contiguous), one for each permutation of distinct primes. The other Pareto-maximal prime words need not be convex-extreme.

## Proof by exchanges and the sorted linear functional
The subset inequality follows by deleting all primes outside S: prefixes of the retained letters only decrease, and the weighted telescope after deletion gives product R_p-1. Any block order attains the prefix-set inequalities of its order simultaneously.

Let a linear objective sum w_p x_p. Swapping adjacent distinct primes p,q with prefix s changes the weighted objective, in favor of q,p over p,q, by s(p-1)(q-1)(w_p-w_q). Thus its maximum is attained by arranging primes in increasing w_p (largest weight last), strictly forced when all weights distinct. For the inequality polytope, sort weights increasing as w_1<=...<=w_h. Then the objective equals w_h(M-1)-sum_{j<h}(w_{j+1}-w_j)sum_{i<=j}x_i. The prefix lower bounds show that the very same block order attains the maximum. Equality of support functions proves equality of convex hulls. Strictly distinct weights expose every block order uniquely; every vertex has some generic exposing objective, so there are no others.

## Three-prime hexagon, exact area
Let distinct prime block products be A,B,C>=2; in coordinates x=x_A,y=x_B,z=M-1-x-y, the inequalities give a rectangle
A-1<=x<=BC(A-1), B-1<=y<=AC(B-1)
cut by AB-1<=x+y<=C(AB-1).
The two removed right isosceles triangles have leg lengths L=(A-1)(B-1) and C L. Hence the area in the (x,y) projection is exactly
(A-1)(BC-1)(B-1)(AC-1) - (1+C²)(A-1)²(B-1)²/2.
The Euclidean area in the constant-sum plane is sqrt(3) times this. At block products 2,3,5 the six-vertex polygon has projected area200, plane area200 sqrt(3). For one prime the polytope is a point, for two a segment, for three a hexagon; equal-score directions correspond to grouping adjacent prime blocks.

Three roots: the old {triangular,hexagonal,square} planar symmetry axes, F=U+S prime atom directions, and the tournament metagraph transitive-to-intransitive score spectrum. The peer's Ferrers score-extremal partitions and this local arithmetic model both distinguish a discrete Pareto family from its exposed convex boundary. No assertion that the unrelated tournament score polytope is identical.
