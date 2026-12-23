# Cut-polynomial twins with different tree counts (directory 138)

[Source overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000138-permuted-codes-conjecture-false/README.md), only the general idea of an invariant of a finite linear space under coordinate permutations. This note concerns ordinary graph invariants and does not analyze a watermark, concealment mechanism or cryptographic test.

For a connected undirected simple graph, let W_G(y)=Σ_{S⊂V, v₀∉S}y^|δS|, the ordinary cut-size polynomial with one label anchored. It is independent of the anchor, since complementary cuts are identical and each pair contributes once. Let τ(G) be the spanning-tree count.

## Exact six-vertex obstruction

On vertices 0,…,5 use the edge lists
 A: 01,03,05,12,15,23,24,34;
 B: 03,04,05,12,15,23,24,34.
Both have degree multiset (2,2,3,3,3,3), eight edges, and are 2-connected. Yet
 W_A=W_B=1+3y²+8y³+7y⁴+8y⁵+5y⁶,
 τ(A)=30, τ(B)=32.

The polynomial can be checked in 32 terms by excluding vertex 5. The rows below count subsets of the five eligible vertices by cardinality k and cut size j=0,...,8 (zero entries retained).
```
k   A                         B
0   1 0 0 0 0 0 0 0 0       1 0 0 0 0 0 0 0 0
1   0 0 1 4 0 0 0 0 0       0 0 1 4 0 0 0 0 0
2   0 0 0 2 4 2 2 0 0       0 0 0 1 5 3 1 0 0
3   0 0 1 0 2 4 3 0 0       0 0 0 2 2 2 4 0 0
4   0 0 0 2 1 2 0 0 0       0 0 1 1 0 3 0 0 0
5   0 0 1 0 0 0 0 0 0       0 0 1 0 0 0 0 0 0
```
Summing columns gives the stated polynomial. A is two triangles (0,1,5) and (2,3,4), with two disjoint connectors 03 and 12. Exactly one connector gives 2·3²=18 spanning trees. Both connectors require one triangle to be a tree and the other a two-component forest separating its connector ends, giving 2·3·2=12 more. B is a diamond on 0,2,3,4 with a length-three path between its degree-two tips 0 and 2. The diamond has eight spanning trees (K4 minus one edge), and eight spanning two-component forests separating the tips, by the unit effective resistance between tips and the two-forest theorem (or direct enumeration). A spanning tree of B either removes one of the path's three edges, leaving a diamond tree, or keeps the path and takes a separating forest. Thus 3·8+8=32.

In particular the corresponding cycle matroids cannot be isomorphic because they have different base counts. Their ordinary binary cycle-size polynomials also coincide: for cuts and even subgraphs the elementary character expansion gives
 Σ_{F even}z^|F|=2^{−(n−1)}(1+z)^m W_G((1−z)/(1+z)).
This is simply summing products of vertex signs, which kills each edge subset having an odd-degree vertex.

## Minimality census

There is no such pair of connected simple graphs on ≤5 vertices, even without requiring the same degree sequence. Exhaust all masks on binom(n,2) named edges for each n. Retain only those for which the cut polynomial's constant term is one (connectedness); get τ by the determinant of the grounded Laplacian using exact fraction-free elimination. Group by the full coefficient vector and compare counts. The numbers of connected labelled graphs for n=2,3,4,5,6 are 1,4,38,728,26704; numbers of distinct cut polynomials 1,2,5,16,68. There are zero inconsistent groups at n≤5. At n=6 even after requiring identical degree multisets, the smallest edge count with inconsistent tree counts is eight, witnessed above. For reproducibility the enumeration logic is:

```
for n in 2..6:
  E = sorted list of all unordered vertex pairs
  cuts = [edge bitmask crossing S for each S excluding vertex n-1]
  for g in 0..2^len(E)-1:
    w = histogram(popcount(g & z) for z in cuts)
    if w[0] != 1: continue
    L = Laplacian of g
    tau = BareissDet(L with final row and column deleted)
    compare tau with first seen value for w
    separately group by (w, sorted diagonal(L))
```
All determinants here fit exact integer arithmetic; both witnesses' tree counts also have the direct proof above. The first pass counts labelled graphs, not isomorphism classes.

## Infinite family with degree sequence and no bridges preserved

Subdivide each edge into a path of length t≥1. Define E_t(y)=((1+y)^t+(1−y)^t)/2 and O_t(y)=((1+y)^t−(1−y)^t)/2. For prescribed endpoint signs the internal path sign choices produce all edge flip patterns of even or odd parity exactly once. Therefore
 W_sub(G,t)(y)=E_t(y)^m W_G(O_t(y)/E_t(y)).
This is a polynomial identity, interpreted after clearing the denominator. Meanwhile τ(sub(G,t))=t^{m−n+1}τ(G): the fully retained paths form a spanning tree of G; for each other path precisely one edge is removed in t choices. Consequently for our two graphs on 8t−2 vertices the cut polynomial and degree multiset still coincide while tree counts are 30t³ and 32t³. The ratio 15/16 persists, and subdivision preserves 2-connectivity.

The same construction applied to arbitrary t yields genuine infinite connected counterexamples to recovering spanning-tree count solely from either ordinary cut or cycle weight polynomial, even with degrees and absence of articulation points known.

## Three historical roots and a peer join

* [Eta powers, Type II and matroid support gates](https://github.com/eliottcassidy2000/math/blob/9a4706ca017d6a714bb756ddd2f0a72221071ce4/07-reflections/eta-powers-type-II-and-matroid-support-gates.md): the scalar enumerator is weaker than support geometry. This gives a smallest graphic witness with a concrete basis-count difference, rather than relying on abstract realization language.
* [Punctured Witt two-block support enumerator](https://github.com/eliottcassidy2000/math/blob/9a4706ca017d6a714bb756ddd2f0a72221071ce4/research/witt-two-block-punctured-dual-weight-enumerator-circle-spectrum.md): every subspace-support dimension can matter. Ordinary size histogram here misses the number of maximal independent edge sets; named support data or a stronger rank polynomial recovers it.
* [Fermat order-bridge ladder spanning-tree law](https://github.com/eliottcassidy2000/math/blob/9a4706ca017d6a714bb756ddd2f0a72221071ce4/research/fermat-minimal-order-bridge-ladder-spanning-tree-law.md): a terminal resistance compresses a repair graph for its tree count. The diamond computation uses exactly this resistance principle and shows the count can differ even with an equal scalar cut histogram.
* [Peer mod-6 Fourier harmonic for named degree-parity arc masks](https://github.com/eliottcassidy2000/math/commit/b35c4876874053a24f3cf5e7ea27f87850d869f4): parity constraints and a scalar weight statistic can retain different information. The pair above is a purely graphic all-weight equality with different bases; it is not an assertion about their particular tournament law.

