# Weight-two lifts are exactly edge coloring

The [all-marked two-coordinate coloring criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b472f8b2f59965d74adeb0c25b99c0b4d35454e9/sources/split-witt-two-coordinate-all-marked-coloring.md) contains an exact complexity boundary even with no projected distance-one edges, no doubles, and no forced contacts.

Given a finite simple graph G, take one base bit for each vertex and the word e_u+e_v for each edge uv. Two distinct words have distance two iff their edges share a vertex, otherwise distance four. Appending k bits yields an all-marked lift precisely when edges with a shared endpoint receive distinct suffixes. In particular
```
minimum suffix length = ceil(log₂ χ′(G)),
number of named k-bit lifts = proper edge colorings with the fixed 2^k-color palette.
```
Thus for every fixed k≥2, deciding liftability is NP-complete on weight-two supports alone: take 2^k-regular input graphs in the theorem of [Leven and Galil](https://www.sciencedirect.com/science/article/pii/0196677483900329). The displayed map is polynomial, and the suffix table can be verified directly in polynomial time. The same reduction fits tournament edit cubes by padding with unused arc coordinates after choosing a fixed labelled base tournament.

For bipartite G, the answer is exactly ceil(log₂ Δ(G)) by bipartite edge coloring. For a simple graph of maximum degree not a power of two, the same formula holds by Vizing's Δ+1 bound. At Δ=2^k the extra bit is a real global question, despite every coordinate star fitting individually. Hence for weight-two supports the nontrivial one-bit jumps sit at powers of two; k=1 is just the path/even-cycle edge-color test.

## The 3→5 comparison without numerological substitution

The support from K₃,₃ has edge chromatic number three and needs two suffix bits. The support from K₅ has local degree four but chromatic index five: four matchings on its five vertices cover at most eight edges, not ten, and the usual round robin gives five. So its minimal suffix has three bits. Both supports use at most six base coordinates, so both fit the six-arc edit cube of a four-vertex tournament. This is a literal encoding of edge incidence and the odd-order matching obstruction, not an assertion about the Moore graph or about tournament arc orientation.

The equivalence is on explicit finite supports. It proves ordinary NP-completeness, not polynomial-hierarchy noncollapse or a statement about arithmetic gluing.
