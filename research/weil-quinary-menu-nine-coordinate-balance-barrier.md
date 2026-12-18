# A nine-coordinate quinary cover must be almost entirely balanced

In the [nine versus ten quinary menu bracket](https://github.com/eliottcassidy2000/math/blob/8970aa72cd1711f985f1972d7b64c72519b9eb4f/research/rainbow-menu-matching-cut-lower-bound-and-quinary-bracket.md), a hypothetical nine-coordinate solution has only two possible class-size profiles: **all nine coordinates balanced, or eight balanced and one of type (3,2,2,1,1)**. Here balanced means (2,2,2,2,1). In particular, even two unbalanced coordinates are impossible. The ten-coordinate upper bound and the main nine-versus-ten question remain unchanged.

## Charge the surplus on balanced cuts

Add the distinguished tenth vertex and identify each balanced coordinate with its perfect matching. It covers 16 of the 126 balanced cuts, with complements identified. Distinct balanced coordinates must give distinct matchings: a repeat can be discarded, leaving eight coordinates, already ruled out. If b of the nine coordinates are balanced, let D be their redundancy, counting k−1 for a cut covered by k≥1 of the b matchings. Every unbalanced coordinate covers at most 12 cuts, so a nine-coordinate solution requires D≤4b−18. When b>0, the matching family is intersecting, hence D≥b−1. This excludes b≤5, including b=0 directly.

For a cut crossed by k of the b matchings, its incidence set covers binom(k,2) pairs of matching labels at cost k−1. Every pair of matchings must share a cut by the alternating-cycle argument, so these incidence sets cover the pairs of the complete graph on b labels.

The following small budget fact is sufficient: if (b,D) is at most (6,6), (7,10), or (8,12), with b equal to the indicated first coordinate, one cut must be crossed by all b matchings. To verify it, suppose the largest incidence set has k<b labels. For k≤4, all cuts together cover at most kD/2 pairs, strictly fewer than binom(b,2) in all three budgets. If k=b−1, the remaining budget after paying k−1 is less than k, but must cover the k pairs incident with the single outside label; every extra incidence block covers at most its cost of those pairs. The intermediate cases are:
 
| b | k | Remaining cost after one largest block | Pairs crossing that block | Max crossing pairs per unit cost |
|---|---|---:|---:|---:|
| 7 | 5 | 6 | 10 | 3/2 |
| 8 | 5 | 8 | 15 | 3/2 |
| 8 | 6 | 7 | 12 | 8/5 |

For the last column, a block with a of the inside labels and c outside labels costs a+c−1 and covers ac crossing pairs; maximize the ratio with a+c≤k and c≤b−k. Every budget falls short.

## Common cut forces too many repeated edges

Having fixed the common cut, all b matchings sit in K_{5,5}, using 5b edges with multiplicity from only 25 available. Summed over unordered pairs of matchings, the number f of common edges is at least 5b−25. Two distinct matchings with f shared edges form at least f+1 alternating components. Excluding the common cut, they therefore share at least 2^f−1 other cuts, at least f and strictly more than f when f≥2.

The common cut has cost b−1. Any remaining budget E supplies at most binom(E+1,2) pair incidences from other cuts, with equality for E≥2 only if all positive cost is concentrated on one cut. For b=6, D≤6 gives E≤1: at most one pair incidence against the required five. For b=7, D≤10 gives E≤4, capacity ten, exactly the required minimum. For b=8, D≤12 gives E≤5 and capacity fifteen, also exactly the minimum. The latter two equality cases would force one further cut crossed by five or six matchings, respectively, and would require every pair to share at most one edge.

But two different cuts through K_{5,5} decompose the edges crossing both into two disjoint complete bipartite graphs, with shore sizes k and 5−k, where k is 1 or 2 after choosing the smaller class. If k=1, all five or six matchings share the singleton edge, and two also reuse one edge of the 4-by-4 block. If k=2, two use the same matching on its 2-by-2 block. Either way some pair shares at least two edges, giving the strict inequality forbidden by saturation.

This excludes b=6,7 and gives D≥13 at b=8. If there is one unbalanced coordinate, it must therefore cover at least 126−(128−13)=11 cuts. Among partitions of nine into five nonempty class sizes, the only unbalanced type of capacity at least 11 is (3,2,2,1,1), of capacity 12. The remaining cases require further work; the argument does not certify that nine are sufficient.

The two levels of incidence here are genuinely different: common cuts first cover *pairs of matchings*, then common matching edges force multiplicities on those incidence covers. See also the [exact menu formulation](https://github.com/eliottcassidy2000/math/blob/6dc812ed265ad60fbbb5990e61a952d9269085f1/research/cauchy-rainbow-menu-ternary-counts-and-quaternary-cutoff.md) and the [coherence-versus-cost atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md).
