# A finite three-witness planar cubic crossover has rational ratio

This extends [Hadamard's all-real frontier replay](https://github.com/eliottcassidy2000/math/blob/5d15814df583042557c55ebac83321a69d2654b9/research/hadamard-planar-cubic-ten-site-arbitrary-real-ratio-classification.md). The model is a fixed finite subcubic planar DAG with alternating boundary pairs and three feasible weighted flows: heavy only, light only, both. It is not a realizability statement for tournament arc scores.

## A bilinear invariant

Fix a successful ordered frontier history, with two feasible weight assignments x,y on it. Write m_i for the indicator vector in R^3 of the mask on lane i. The quantity
```
sum_{i<j} (x_i y_j - y_i x_j) (m_i wedge m_j)
```
is conserved across every operation. For an adjacent split, all mixed terms involving any lane outside the split are preserved by vector conservation in each assignment, since the new lanes are adjacent. The new sibling term is zero: same-mask splits have identical mask vectors, and disjoint-mask splits have equal sibling weights for each assignment. Merges reverse the same calculation.

The two terminal lanes have masks 5 and 6, linearly independent, and swap order. The invariant's scalar multiplier is therefore equal to its negative, which forces the two ratios to agree. At least one rational feasible assignment exists whenever there is a real one: solve the rational linear equalities and approximate the free coordinates by rationals inside the finitely many strict positivity constraints. This proves the ratio is rational. In particular no finite mask history yields a nontrivial open interval, and at any fixed site budget the spectrum is finite, not merely a finite union of intervals and points.

## Construction and Euclidean bound

The equal-mass crossover needs four sites; its successive mask words are (5,6), (4,1,6), (4,7), (4,2,5), (6,5). For U/V=a/b in positive integers, the blunt construction splits the banks into a and b unit lanes, makes ab adjacent switches, and remerges. Budget 4ab+2(a+b−2).

A smaller construction uses Euclidean division. For a=qb+r with r>0, split the heavy lane into q lanes of mass b and one of mass r, using q cubic sites. Pass the other lane through the q equal lanes with four-site swaps and through the residue with the recursively constructed smaller box. Recombine with q sites. For r=0 there is no residue box and splitting/recombination cost 2(q−1). Thus the budget is at most 6 times the sum of all Euclidean quotients minus 2. The first integer ratio a=2,b=1 gives ten sites, agreeing with the exact census. Positive rational ratios are precisely the finite crossover spectrum. This bound does not identify every later optimal rung.

## Structural archive bridges

The BSD signed-triangle construction keeps a mixed alternating term invisible on pairwise compressions. The two-lattice comparison finger (J−1)(I−1) motivates comparing two lifts together rather than evaluating one scalar assignment at a time. The empty signed CRT wall at 21 motivates transporting a compatibility witness across all seams rather than checking each local wall independently. The invariant above makes each role exact in this particular planar frontier model.
