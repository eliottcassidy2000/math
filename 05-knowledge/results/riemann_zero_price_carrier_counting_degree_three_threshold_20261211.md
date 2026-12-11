# Zero-price external connectivity makes exact carrier counts hard at degree three

The degree-four *internal* counting results leave a distinct external issue when prices can be zero. There is a sharp boundary for counting full minimum carriers with such prices: at physical host degree at most two they can be counted directly, but at degree three exact counting is #P-hard even with no nontrivial proper blocks. This is not a hardness result for finding an optimum. It is compatible with the [polynomial internal count at degree four without heavy sides](https://github.com/eliottcassidy2000/math/commit/f1fc863feba66cf8664981ec5de46133e628025d).

## Degree three: carry arbitrary reliability through a port path

Start from a connected graph G for all-terminal reliability, equivalently for counting its connected spanning edge subsets. This is a #P-hard exact counting problem by [Provan–Ball](https://doi.org/10.1137/0212053). The fixed uniform-count formulation also follows from their reliability formulation by the subdivision/interpolation identity below, applied to all edges to recover the reliability coefficients if needed.

Replace each vertex v of degree d by a path of d ports, one for each old incident edge, and use the corresponding endpoint ports for every old edge. Call the resulting graph G'. Its maximum degree is at most three. There are two variants.

* **With two pair flags.** Force the port-path edges by alternating two pair colors along each path (each color is a matching). Give these forced edges price one and every old connecting edge price zero. The final block asks for connectivity. Every feasible carrier has exactly the same cost, and contracting the forced paths gives a literal bijection between minimum carriers and connected spanning subgraphs of G. No triangle is needed, and the optimum cost is known by inspection.
* **With no proper flags.** Leave all prices zero. For every integer t≥1, replace only the port-path edges by paths of length t. The host still has degree at most three and the sole constraint is global connectivity. A connected spanning subgraph of the new host must either include all t edges of each substituted path, or omit exactly one: two omitted edges would leave an isolated internal segment. Both cases, respectively, correspond to selecting or not selecting the corresponding port-path edge in G'. In the omission case there are exactly t choices of which edge to drop, and all internal vertices are joined to one endpoint. Thus the number returned by the degree-three oracle is the polynomial
  ```
  F(t)=∑_(B connected spanning in G') t^(number of port-path edges omitted from B).
  ```
  Its value at t=0 counts exactly the connected B containing all port-path edges, which is the desired count for G after contraction. Interpolate using 1 through one plus the number of port-path edges. All graphs and integer arithmetic have polynomial size. This gives the hardness without any proper blocks, under polynomial-time counting reductions.

With no proper flags and zero prices the counting function is in #P (just verify connectivity of a proposed edge subset); the forced-pair subclass above also has an immediate witness check because its optimum is known. In contrast the optimization in the all-zero case is trivial: any spanning tree is optimal. The reduction distinguishes exact counting from approximation of reliability and makes no claim of approximation hardness.

## Degree two: all candidates fit in one list

A connected finite simple host of maximum degree at most two is a path or a cycle (with the singleton case immediate). On a path every edge is forced by global connectivity. On a cycle any connected spanning subgraph is the full cycle or the cycle with a single edge removed. Enumerate these at most n+1 candidates, check every proper block, and count those of minimum cost. This works for arbitrary nonnegative binary prices and any number of flags.

For a direct example, split K₄ at its vertices into four three-port paths. Enumerating all edge subsets of the resulting degree-three graph gives
```
F(t) = 38 + 112 t + 105 t² + 30 t³.
```
Its constant term 38 is the connected spanning subgraph count of K₄; the additional terms are exactly the configurations that permit omitted separator edges before forcing contraction. This illustrates why a simple local port subdivision can preserve optimization without preserving the number of globally optimal zero-price completions.
