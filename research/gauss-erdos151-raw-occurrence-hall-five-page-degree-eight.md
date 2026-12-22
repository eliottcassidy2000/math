# Raw-occurrence charging: a five-page extension of the degree-seven theorem

This strengthens the [strict Hall argument](https://github.com/eliottcassidy2000/math/commit/fbac5272a30ddfdc51dd6bd0c45afd80ae88e0c7) by charging the full signed boundary multiset instead of its normalized arity. Call an edge light if it occurs in at most two triangles, and its number of triangle occurrences its page count.

**Theorem.** A finite simple graph has an edge two-coloring with no monochromatic triangle under the following conditions:

1. Every edge has at most five pages.
2. Every triangle containing a four-page edge has at least one light edge.
3. No triangle contains two four-page edges.
4. Every triangle containing a five-page edge has two light edges.

Consequently it satisfies Erdős #151. K4-freeness is not required. Condition 2 is weaker than requiring both other edges of every four-page edge to be light.

**Proof.** Contract light-dual components as in the preceding note; only trees with no private edge leave signed NAE clauses on heavy edge variables. A tree of t triangles has exactly L=t+2 raw boundary occurrences. Discard tautological clauses, and for all others retain both the raw list and the distinct variable set. Spend 1/L per raw occurrence, including repeated names. A three-page variable has L>=3 in all its occurrences. A four-page variable cannot occur in a singleton component by condition 2, so L>=4. A five-page variable is at an internal degree-two triangle of the tree, by condition 4, so t>=3 and L>=5.

Each variable thus receives at most one unit of charge in total, and every clause spends exactly one. Hall follows for the *distinct* variable sets even when the list repeats a name.

Consider equality in Hall for any nonempty clause subfamily. Every variable involved must use all its page occurrences in that subfamily and have L equal to its page count in every occurrence. In particular any tight clause is single-type: every raw occurrence has page count L. A tight four-clause comes from two triangles with two four-page edges each, violating condition 3. A tight five-clause comes from a three-vertex tree with two leaves; each leaf has two five-page edges, violating condition 4. All tight clauses must therefore be literal three-page triangles, with every variable appearing in three such triangles. Every such family is isolated from outside clauses (no charge remains for another occurrence).

Remove the union of tight families; they are isolated literal triangle components, each edge participating three times. These admit the coloring from [Hadamard's December 12 specified-three-page theorem](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88). The remaining clause families have strict Hall and the escaping dependency forest works for arbitrary signs. Expand the light duals and recolor all edges in zero triangles red, producing a spanning triangle-free selector for every ambient maximal clique, since each maximal clique of size at least three contains a triangle. QED.

## Degree eight

Peel bipartite links as before. A residual K4-free graph of maximum degree eight has only triangle-free nonbipartite links on at most eight vertices. Its shortest odd cycle is an induced C5 or C7. In C7 plus one extra, all link degrees are at most three. In C5 plus at most three extras, link degrees are at most five. A five-degree link vertex necessarily belongs to the C5, sees all three extras, and has only neighbors of degree <=2 (the extras are independent and have at most two cycle neighbors). Thus every triangle through a five-page edge has two light edges. Further, no two link vertices of degree four are adjacent: two consecutive cycle vertices would each require two disjoint extra-neighbor sets among at most three extras; a degree-four extra needs two cycle neighbors and both other extras, so its cycle neighbors have degree at most three and its extra neighbors cannot have degree four (triangle-free). The case of an adjacent degree-four pair both outside the cycle is ruled out because both would need to see the remaining extra, creating a triangle. Therefore a four-page edge cannot coexist with another four-page edge in a triangle.

The only remaining condition for the five-page theorem is that every triangle containing a four-page edge has some light partner. Any violation must have page profile exactly (4,3,3). Thus:

**Corollary.** A K4-free graph of maximum degree eight whose peeled nonbipartite-link core has no triangle of page profile (4,3,3) satisfies #151, via a full nonmonochromatic edge coloring.

The new target is exactly the (4,3,3) triangles; no other local page profile needs a new proof mechanism. This is a genuine theorem for unbounded order, not a maximum-degree-eight theorem without the stated hypothesis.
