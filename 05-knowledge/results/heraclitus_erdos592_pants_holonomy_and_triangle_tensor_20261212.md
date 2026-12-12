# Erdős #592: two different ways to glue triangle pants

Dec. 12, 2026. Joint session with the pants/#592 workstream. **PROVED reduction and finite hostile control; application to the actual ordinal graph remains OPEN.** This follows [Cauchy's finite edge-color bridge](cauchy_erdos592_boolean_tensor_barrier_and_folkman_bridge_20261212.md). If the edges in [Schipperus's Theorem 32](https://doi.org/10.1016/j.apal.2009.12.007) K₄-free witness at ω^(ω³) admit a finite coloring with no monochromatic triangle, one color yields a negative #592 witness there: otherwise repeatedly take a full-type independent subset for each color, leaving a full-type independent set in the original graph. This does not address the other three-summand types by itself.

## Signed cuffs: an exact orientation obstruction

Order the graph's vertices, and orient an edge reference from lower to higher. For every triangle t choose a cyclic orientation, written as three signs τ_t(e) on its cuffs. A proposed consistent global cyclic orientation chooses a flip s_t∈{±1} of each triangle. Every shared edge requires s_t s_u=τ_t(e)τ_u(e). Thus a global cyclic orientation exists **iff** the product of those signs is +1 around every loop of the triangle incidence constraints. For an edge in many triangles only a star of constraints is needed. The proof chooses a representative polarity on each connected component and transports it along paths; trivial loop product makes the choice path independent. This works for countable graphs too. Once oriented, color each edge by agreement with the underlying total order. A cyclic triangle necessarily has both colors.

There is a literal two-torsion test. In the abelian group on edge generators, impose e_xy−e_yz=0 and e_xy+e_xz=0 for each x<y<z spanning a triangle. A signed spanning tree of the edge-relations graph reduces each component to one generator, with remaining relations either zero or twice that generator. Thus each component contributes Z if balanced, Z/2 if twisted. This torsion obstructs cyclic orientation, not the more permissive actual two-color triangle constraint. Mod 2 loses the distinction between these two integral modules; an odd characteristic distinguishes them.

## Broader tensor: count edge colorings rather than orientations

For edge-color spins x_e∈{±1}, the triangle acceptance tensor is
```
T(a,b,c) = (3−ab−ac−bc)/4 .
```
It is one on every nonmonochromatic triple and zero on monochrome. In a finite graph with triangles Δ, expand the product of these factors and sum over all edge spins. In the normalized expansion choose either nothing or one pair of cuffs from each triangle; call the set of choices F. A term survives exactly when every graph edge is chosen an even number of times. Hence the exact number of valid edge two-colorings is
```
2^|E| (3/4)^|Δ| Σ_F (−1/3)^|F| .
```
This works at arbitrary edge codegree. At codegree ≤2 the selections are vertex-disjoint cycles in the triangle dual: an edge selected from one triangle must be selected from its other triangle, and each participating triangle uses two edges. This supplies a finite exact test that is genuinely weaker than cyclic orientability. On the countable ordinal graph, positivity for every finite induced restriction is equivalent to a globally valid two-color decomposition by compactness; it does not prove that positivity holds.

## A K₄-free strip separates the two tests

Use vertices v_(i,s) for columns 0≤i<k, k≥4, s∈{0,1}. Let v_(k,s)=v_(0,1−s) for a twist, or v_(0,s) for the cylinder. Add each column rung, both rails between i and i+1, and one diagonal v_(i,0)–v_(i+1,1). The only triangles are two per cell: any triangle projects to at most two adjacent columns, and each cell lacks its second diagonal. In particular the graph is K₄-free. In a cyclic orientation the directions of successive rungs must agree in their local coordinates: forcing the arcs through the two cell triangles from one rung forces the next. The twisted closure reverses the rung and is impossible; the cylinder has no such obstruction.

Both have 4k edges and 2k triangles, and their dual is a single 2k-cycle. The tensor formula gives **3^(2k)+1** valid edge two-colorings for each. For instance, all rungs can be one color and all other edges the second. Thus a one-bit pants twist can kill all cyclic orientations without reducing the actual triangle-avoiding coloring count. This is a hostile example against replacing the Folkman test by the orientation test.

The next decisive check is an instantiation on the actual coefficient/tree relation, not on the nine-symbol interleaving word alone. [Darby's published Γ](https://doi.org/10.1006/jctb.1999.1903), especially Definition 3.5, is an alternate exact K₄-free witness to test. No claim is made here that either relation passes either cuff test.
