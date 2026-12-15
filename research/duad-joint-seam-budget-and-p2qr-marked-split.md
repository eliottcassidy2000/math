# The joint Petersen seam budget and the arithmetic 7+3 split

The [nine-clock seam law](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) is a one-cut law for a uniform spanning tree of the duad graph KG(6,2). Jointly the six seams have a rigid budget, and at the bottom of that budget the actual non-squarefree marks from p²qr distinguish two distributions with identical 7+3 counts.

## Joint seams: full law for the number of connected deletions

Use KG(n,2), n≥6, where vertices are two-subsets of the n symbols and adjacency means disjointness. In a spanning tree let a seam mean the induced forest on the vertices avoiding one named symbol. At most n−5 seams can be connected. For any specified s≤n−5 distinct seams, put t=n−s and let τ_t count the spanning trees of KG(t,2). The exact number of trees for which all those specified seams are connected is
```
N(n,s)=τ_t · binom(t−1,2)^(ts) · binom(t,2)^binom(s,2).
```
Thus if Z counts connected seams, its complete probability generating function is
```
E[z^Z] = sum_{s=0}^{n−5} binom(n,s) (N(n,s)/τ_n) (z−1)^s.
```
For n=6, at most one Petersen deletion is connected, and the probability that exactly one is connected is 6(2/3)^4(2/5)^5.

**Proof.** A connected induced set is a subtree of the selected tree, and finite intersecting subtrees are Helly: root the tree, choose the subtree whose closest-to-root point is deepest, and use a pairwise common vertex to see that this point lies in every other subtree. Their nonempty full intersection is connected. The sets avoiding any two selected symbols have common duads for n≥6. If the unselected core has size at most one, the joint intersection is empty; sizes three and four give disconnected KG(3,2) or KG(4,2); at size two, omitting one specified seam gives the impossible size-three intersection. Thus t≥5. Conversely choose a core tree on its t symbols and root it there. Connectedness of each specified deletion is exactly that the set of selected symbols in a duad can only shrink when following its parent edge toward the root. Indeed a root-to-vertex path must avoid every selected symbol absent at the endpoint for the corresponding deletions to induce connected trees.

A duad with one selected and one unselected symbol must attach directly to a core duad disjoint from it, with binom(t−1,2) choices. One with two selected symbols can attach to any core duad, with binom(t,2) choices. Disjointness rules out retaining even one selected symbol at a parent edge. These independent choices always yield a tree and exhaust the class. The formula for moments follows by counting s-subsets of the connected seams. If desired, the adjacency eigenvalues for KG(t,2) follow from the constant, symbol, and remaining spaces used in the original one-seam proof: d=binom(t−2,2), −(t−3), and 1, with multiplicities 1,t−1,t(t−3)/2. Hence τ_t=(d+t−3)^(t−1)(d−1)^(t(t−3)/2)/binom(t,2), and τ_5=2000, τ_6=7,688,671,875.

### All subset sizes

The same argument works in KG(n,r), r≥2, n≥2r+1. There can be at most s=n−2r−1 connected deletions: if t=n−s<r the Helly intersection is empty; if r<t≤2r the common graph has no edges for t<2r or is just a complementary matching at t=2r; if t=r, drop a constraint to get the disconnected core KG(r+1,r). Pairwise nonempty intersections still hold. For any specified s≤n−2r−1 the exact count is
```
τ(KG(t,r)) · product_{j=1}^{min(r,s)}
   binom(t−r+j,r)^[binom(s,j)binom(t,r−j)] .
```
The product counts each marked r-set's direct attachment to a disjoint core r-set, exactly as for duads. It is a literal product of marked strata rather than a count based on how many marks occur in total. The corresponding moments again give the full law of the number of connected deletions by the binomial expansion. Thus the upper endpoint is attained at every r and n in this range.

## Extra joint fences at six symbols

Write c_a for the number of components in the Petersen deletion at a. Each tree edge survives exactly two deletions, since it uses four symbols. Thus sum c_a=6·10−2·14=32 deterministically. By exchangeability and the original one-cut variance 94/45, Cov(c_a,c_b)=−94/225 for a≠b.

The two Petersen restrictions at a,b meet in six duads, inducing three complementary matching edges. If j of these are selected, the two forests use 20−c_a−c_b−j distinct edges on only 14 vertices (all except ab). Thus c_a+c_b≥7−j≥4. Equality forces all three matching edges, no extra edge within those 14 vertices outside the two restrictions, and ab a leaf. Contract the matching. On each private shore the incidence to the three contracted terminals is K_{3,4}; each private duad attaches exactly once to each terminal before contraction. Each shore component must contain a terminal. The counts by terminal partition are 81 for three singletons (four independent leaf choices with three destinations), 432 when all connect (the tree count of K_{3,4}), and 108 for a specified linked pair and isolated terminal (choose the single linking private vertex in four ways, then each of the other three is a leaf with three choices). For two linked pairs they must differ. Restoring ab supplies six choices. Consequently the exact counts out of τ_6 are 209952 for (c_a,c_b)=(1,3) or (3,1), and 419904 for (2,2).

Three different c_a,c_b,c_c cannot all be two. For each of the three pairs equality forces its matching edges, giving nine edges in three disjoint stars. Write d,e,f for the three remaining symbols: the centers are de,df,ef; the leaves at ef, for example, are ad,bd,cd. The remaining three vertices ab,ac,bc are leaves and must attach to centers: attaching one to a star leaf would give an edge between the two opposite private shores of one of the other pairs, forbidden by equality there. Between stars, two centers intersect; two leaves with the same selected symbol intersect, and leaves with distinct selected symbols would again cross forbidden opposite shores. A center and a leaf can be disjoint only within the same star. Thus no edge can join the stars. In particular exactly two deletions can have two components, never three, and the probability that exactly two do is 15·419904/τ_6. A connected deletion cannot coexist with a two-component deletion by the pair bound.

## p²qr: equal 7+3 counts, different correction laws

The [archived divisor-to-duad bijection](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/trijection_reset_20261020/arithmetic.md) makes F=U+S a marked set split, not a union of overlapping raw tags. The seven squarefree proper divisors and the three mapped copies of prime divisors form the ten duads of five letters: the squareful marks p²,p²q,p²r are exactly three edges of the infinity star in K5. They form an independent triple in Petersen. Conditional on one named Petersen seam being connected, its internal tree is uniform by the core factorization, so the exact crossing law for this 3|7 split is
```
3 + Bern(2/5) + Bin(2,(5+sqrt(10))/10) + Bin(2,(5−sqrt(10))/10).
```
Here and below the nonconstant summands are independent. Now relabel the same three squareful positions with the three edges of a K5 triangle. They still form an independent Petersen triple; the split sizes and the nine eligible crossing edges agree. But the law becomes
```
4 + Bin(2,1/10) + Bern(1/5) + Bin(2,1/2).
```
Both means are 27/5. Only the archived marks permit three crossing switches. Indeed the seven-duad complement of the star triple induces a tree, whereas the seven-duad complement of the triangle triple induces a 6-cycle and an isolated vertex. This difference is invisible even to the size, edge count and average cost of the split. Up to relabeling, a pairwise-intersecting triple of two-subsets has exactly those two types: once 01 and 02 are chosen, the third either contains 0 or equals 12.

**Replay for the laws.** Number the duads of {0,…,4} lexicographically: the star is {01,02,03}, the triangle {01,02,12}. With A the Petersen adjacency and D the oriented incidences of the nine crossing edges, the transfer-current matrix is Dᵀ(4I+A)D/10: on constant-orthogonal vectors the two eigenvalues of 4I+A are 5 and 2, inverse to the respective Laplacian eigenvalues after division by 10. The generating determinant det(I+(z−1)K) by the weighted matrix-tree theorem gives independent Bernoulli parameters equal to K's eigenvalues. The characteristic factors for 10K are, respectively,
```
x(x−4)(x−10)^3(x^2−10x+15)^2;
(x−1)^2(x−2)(x−5)^2(x−10)^4.
```
Direct replay: set g(i,j)=4 if i=j, 1 if the duads are disjoint, else 0. For oriented crossing edges i→j, k→l take the entry g(i,k)−g(i,l)−g(j,k)+g(j,l). The edge lists are
```
star:     07 08 09 15 16 19 24 26 28
triangle: 07 08 09 15 16 19 42 43 49
```
Expansion gives coefficients (descending) 1,−54,1230,−15320,113025,−499650,1274500,−1695000,900000,0 and 1,−54,1230,−15352,114225,−517050,1397000,−2130000,1650000,−500000, respectively.

The role of F=U+S is to select the genuine geometry. It supplies neither the transfer spectrum from marginal counts alone nor a divisor involution realized by a graph symmetry. Other atlas routes: [three-way Sierpiński overlap](https://github.com/eliottcassidy2000/math/blob/331c8c5d66ab292730e7bff2502496bb90bceda6/research/rule90-triple-overlap-triangular-resonance.md) likewise separates pair and joint data; [two-point versus shared-cutoff resonance](https://github.com/eliottcassidy2000/math/blob/bb1fdc4e80104d8ea97f58fda84f31274d55280f/research/berggren-odd-odd-regulator-resonance-local-height-overlap.md) keeps a joint phase rather than multiplying marginals; [odd-adic orthogonality](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/research/odd-adic-exact-orthogonal-repair-all-jordan-depths.md) is a separate marked gluing test.
