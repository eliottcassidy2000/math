# Euclidean constructions for rational planar cubic crossover ratios

This extends [Hadamard's all-real frontier replay](https://github.com/eliottcassidy2000/math/blob/5d15814df583042557c55ebac83321a69d2654b9/research/hadamard-planar-cubic-ten-site-arbitrary-real-ratio-classification.md). The model is a fixed finite subcubic planar DAG with alternating boundary pairs and three feasible weighted flows: heavy only, light only, both. It is not a realizability statement for tournament arc scores.

## Correction

The earlier version claimed that a two-assignment bilinear invariant changes sign when the two boundary lanes reverse. Hadamard noticed that both the scalar determinant and the mask wedge change sign, so their product does not. The argument gives no irrational exclusion. At fixed budget the prior finite point-or-interval result still stands.

## Construction and Euclidean bound

The equal-mass crossover needs four sites; its successive mask words are (5,6), (4,1,6), (4,7), (4,2,5), (6,5). For U/V=a/b in positive integers, the blunt construction splits the banks into a and b unit lanes, makes ab adjacent switches, and remerges. Budget 4ab+2(a+b−2).

A smaller construction uses Euclidean division. For a=qb+r with r>0, split the heavy lane into q lanes of mass b and one of mass r, using q cubic sites. Pass the other lane through the q equal lanes with four-site swaps and through the residue with the recursively constructed smaller box. Recombine with q sites. For r=0 there is no residue box and splitting/recombination cost 2(q−1). Thus the budget is at most 6 times the sum of all Euclidean quotients minus 2. The first integer ratio a=2,b=1 gives ten sites, agreeing with the exact census. Every positive rational ratio is therefore attainable; irrational attainability remains open here. This bound does not identify every later optimal rung.

## Structural archive bridges

The BSD signed-triangle construction keeps a mixed alternating term invisible on pairwise compressions. The two-lattice comparison finger (J−1)(I−1) motivates comparing two lifts together rather than evaluating one scalar assignment at a time. The empty signed CRT wall at 21 motivates transporting a compatibility witness across all seams rather than checking each local wall independently. These are leads for a future obstruction, not an irrational exclusion.
