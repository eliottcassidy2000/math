# Disjoint tensor charts have exactly additive minimum fill cost

A triangle in the pure-tensor flag set varies a single coordinate through the three nonzero F_2^2 factors. Work with binary chains, so a boundary is a symmetric difference of flags and a fill is a set of triangles. Different fill counts below refer to triangle sets, not orderings.

Let I_1,...,I_t be pairwise disjoint sets of tensor axes. For each i choose a chart that varies only on I_i; its fixed factors on the other axes may depend on i. Let C_i be any fillable boundary in that chart, with minimum fill cost a_i computed in the chart. Then for B=C_1 XOR ... XOR C_t:

1. The minimum fill cost of B in the **entire pure-tensor block** is precisely sum_i a_i.
2. Every minimum fill is a union of minimum fills in the individual literal charts. In particular the number of minimum fills is the product of the individual numbers.

## The exact retraction

For a fixed i, choose a linear functional on every factor outside I_i taking the chart's fixed vector to 1. Contract those factors, and on chains send a flag either to its surviving pure tensor on I_i or to zero. This is a morphism for triangle boundaries in the following concrete sense:

* A triangle varying in I_i projects either to the corresponding triangle or to zero.
* One varying outside I_i projects to zero as a chain. If the remaining contractions do not kill it, exactly two of the three symbols at the varying coordinate survive; their images are the same flag and cancel.

The boundary C_i is unchanged. A different C_j lies in disjoint active axes, so every surviving flag from C_j projects to a single pure flag at I_i. Their number is even because the contraction is linear and the vector sum of C_j is zero. Thus it projects to the zero **chain**, not just to some zero-XOR relation. The projected boundary of B is exactly C_i. Consequently any fill must allocate at least a_i triangles with varying axis in I_i. The pools of triangles charged in this way are disjoint. The sum lower bound follows, and the union of individual fills attains it.

For equality, every triangle whose axis is in I_i must survive **every** choice of the outside functionals preserving the fixed vectors of chart i. If any outside factor of the triangle differs from the fixed vector, choose the functional killing that alternative vector and reading the chart's vector as 1. This loses one of the already minimal a_i triangles, impossible. Hence every triangle is in its literal chart. The product count now follows by disjointness of triangle axes.

## Implications for gluing

Take t disjoint active triples supporting chordless hexagons with one common marked flag. Their XOR boundary has size 5t if t is even, 5t+1 otherwise. Its minimum cost inside the tensor is **6t**, with exactly **3^t** minimum fills using the [three local minimum fills](https://github.com/eliottcassidy2000/math/commit/181cc7beee08fa9448f768d4d16fe467338d9b7a). Thus the surcharge above one triangle per boundary flag grows without bound, although each separate six-flag boundary attains that bound.

In contrast, when two active triples share an axis, the [same punctured-hexagon construction](https://github.com/eliottcassidy2000/math/commit/a3def4fb92c70888985c2ae63264ad187fb39603) has a unique ten-triangle fill. The charge in the proof is no longer disjoint: the common-axis triangle can serve both charts and cancel. Since that fill saturates the one-per-boundary bound, [outside-row isolation](https://github.com/eliottcassidy2000/math/commit/89a694bc9cb9b9ca66851aabbe67179b12a1726a) gives the same uniqueness in the full comparison board at the tensor horizon. The additivity lower bound for disjoint charts is asserted only inside the pure-tensor block, where these contractions are defined for all flags.
