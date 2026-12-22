# Ordered port cuts extend the line graph selector to linear hypergraphs

This is an extension of Riemann's ordered line-graph angles to intersections of actual hyperedges, with a new geometric certificate. Let H be a finite *linear* hypergraph (any two distinct hyperedges intersect in at most one vertex), maximum hyperedge size r>=2. Its intersection graph G has a vertex per hyperedge, and an edge per nonempty intersection. A star at x is the clique of all hyperedges containing x. A Berge triangle consists of three hyperedges intersecting pairwise at three distinct ground vertices.

## Ordered port condition

Give the ground vertices one total order. On each hyperedge E, split its ordered ports into a low initial segment and a high final segment (either may be empty). Assume that whenever two ports of E are used in a Berge triangle, they are on opposite sides of the split. This condition retains the actual two ports, not just the edge-count or an abstract triangle. It can be checked by constructing the graph of demanded port pairs within each E: all edges must cross one cut. If starting from the cuts instead of the order, orient every demanded pair low to high and test for a common topological order (one must also order every low port before every high port on each E).

**Theorem.** Under this condition, G has a triangle-free maximal-clique selector if every maximal star that is pure high (all incident hyperedges label its ground vertex high) either has size two or has size d satisfying

    binom(d,2) > d(r-1)^2.

There is no condition on pure low star sizes. In particular the theorem holds if all maximal pure high stars of size at least three have d>=2(r-1)^2+2. A sharper, instance-specific test in the proof can replace that bound. The reverse total order exchanges the two shores.

**Proof.** Initially mark every pair of hyperedges which meet at a port where their low/high labels differ. Within a star this is a complete bipartite angle graph, so it has no triangle. Each Berge triangle has exactly one marked angle: if its three distinct intersection sites are x<y<z, the hyperedge through x,y labels x low and y high, the one through y,z labels y low and z high, and the one through x,z labels x low and z high. Only at y is there a mark. In particular every clique that is not contained in a star contains such a marked triangle: if every triple of intersecting hyperedges has a common point, fix a pair, whose unique common point must then belong to every remaining hyperedge. Every mixed star is also already covered.

At each pure low maximal star of size>=2 choose and mark one arbitrary pair. The only unhit maximal cliques now are pure high stars. For a pure high star of size two, its one pair lies in no Berge triangle, since that would make the two-vertex star nonmaximal. Add this unique pair. For a pure high star at v of size d>=3, forbid any angle that would complete a Berge triangle whose low angle has been added. Such a triangle could have only its two extreme angles added; their middle angle is already marked. We bound the number of forbidden angles.

For each of the d hyperedges E incident at v, there are at most r-1 other ground vertices u in E that could be a pure low star. A low-star choice at u is one pair; if it contains E, let F be the other hyperedge in that pair. By linearity F does not contain v. In a forbidden Berge triangle with extreme sites u and v, the third hyperedge K must contain v and meet F at one of at most r-1 ports different from u. Through any specified such port and v there is at most one hyperedge K, by linearity. Thus at most d(r-1)^2 candidates at the high star can be forbidden, counting ordered E, u, w even if the same angle is counted twice. Under the strict inequality there is a legal pair. The sharper test is to replace this crude count with the union of the actual forbidden pairs from the chosen low marks. Choices at different pure high stars never conflict: a Berge triangle has precisely one upper extreme, and a triangle inside a pure star has at most one selected pair.

Every maximal clique is hit. Every possible triangle in G is either a star triangle (bipartite marks or just one mark) or a Berge triangle (exactly one initial mark, and never both extra extreme marks). Hence the selected spanning graph is triangle-free. Its independent H(|V(G)|)-set avoids all nontrivial maximal cliques of G, proving Erdős #151 for this class.

## Beyond line graphs

The assumption is not a disguised demand that H be a graph. For example use three-element hyperedges
    E0={a,b,c}, E1={a,d,e}, E2={b,d,f},
    E3={c,g,h}, E4={a,i,j}, E5={b,k,l}.
The sole Berge triangle has ports a,b,d. Order a<b<d (the other vertices can follow). Cut E0 between a,b, E1 between a,d, E2 between b,d, giving opposite labels at each demanded pair. Label E4 low at a and E5 high at b. The star at a is pure low (E0,E1,E4); the star at b is mixed; the pure high star at d of size two is nonmaximal because E0 completes its triangle. The star at c is size two and maximal; label its two ports as desired. All conditions hold. The intersection graph has an induced claw with center E0 and leaves E3,E4,E5 (these three are disjoint), so it is not a line graph of a simple graph. It also contains the original Berge triangle. The certificate is a genuine extension, though neither all linear rank-three hypergraphs nor all claw-free graphs are claimed.

## Three archive transfers

- [Torus-knot marked slope and mixed-square homology](https://github.com/eliottcassidy2000/math/commit/942626a6e494611d6d377cd4c35cd3ef90e1fc9d): the embedded marked ports determine what a winding means. Here physical intersection sites in the Berge cycle determine an ordered angle; a bare incidence cycle does not.
- [October two-anchor frieze audit](https://github.com/eliottcassidy2000/math/commit/096df1601dbeb58f09e5453c0204d38eb822a64b): an ordered frieze slice retains constraints that an unmarked total positivity label does not. The port cut certificate likewise must retain the compatible common order; independently bipartite pair graphs alone are insufficient as input to this proof.
- [March Fibonacci/Jacobsthal path-polynomial interpolation](https://github.com/eliottcassidy2000/math/commit/ee295737eba7e38c02fdd66b6eb0e1734a951ab2): optional choices and mandatory constraints belong in separate registers. Here all middle-angle marks are mandatory, while the residual source/sink angles are one-choice lists in a bipartite conflict system. The exact remaining finite search is to select one angle at each pure lower star such that no upper star's list is exhausted, not to recompute all palettes.

The next extension is to use the actual forbidden angle lists and choose low-star marks jointly by Hall/LLL or a directed list-repair flow; this can remove the coarse rank-degree threshold. More importantly, port-order obstruction occurs when a hyperedge's demanded-port graph contains an odd cycle, or the chosen cuts have a global order cycle. Those can be treated as explicit seams, using the two-color phase forest rather than an assumed global order. No unrestricted #151 proof claimed.
