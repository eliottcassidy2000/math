# The projective spread extreme has no order-three symmetry

Assume a maximal-valence 400-coclique in the [conditional degree-57 Moore model](https://github.com/eliottcassidy2000/math/blob/8a4ad89cc34e7e4d8ae347c89171eacaccabcced/research/moore57-maximum-coclique-equality-graph-local-design.md). Its setwise stabilizer acts faithfully on the points and line labels of PG(3,7), hence in PGL₄(7). No element of order three is possible.

A lift T of such an element satisfies T³=λI. If λ is not a cube, x³−λ has no root in F₇ and is irreducible of degree three. A vector space admitting T would have dimension divisible by three, impossible in dimension four. So rescale to T³=I. The three cube roots of unity are distinct and lie in F₇; the only nonscalar multiplicity patterns are (3,1), (2,2), and (2,1,1).

| Eigenspace dimensions | Fixed projective points | Fixed projective lines | Total |
| --- | ---: | ---: | ---: |
| 3,1 | 58 | 114 | 172 |
| 2,2 | 16 | 66 | 82 |
| 2,1,1 | 10 | 18 | 28 |

An invariant 2-space lies in one eigenspace or is the sum of one direction from each of two eigenspaces. In all three cases take a fixed point in an eigenspace of dimension at least two. It is incident with both a fixed line in that eigenspace and a mixed invariant line. The former contains eight fixed points. Thus the fixed subgraph is not a star. It inherits triangle-freeness and square-freeness, and closes under the unique common neighbors of nonadjacent fixed vertices. As in the [order-seven argument](https://github.com/eliottcassidy2000/math/blob/1561e20a8ef37fc371a22f1777b67169c4549cc3/research/euler-moore-projective-three-space-seven-symmetry.md), it must therefore be regular, with size d²+1. Neither 172 nor 28 has that form; 82 would give degree nine, excluded by the irrational eigenvalues and unequal required trace. By Cauchy's theorem the setwise stabilizer has order prime to three.

For comparison the remaining odd primes can only be 5, 7, 19, by the order of PGL₄(7). An element of order five lifts with fifth power one because five is coprime to six. The nontrivial factors of x⁵−1 over F₇ have degree four, so such an element is irreducible and fixes no point or line. An element of order 19 similarly lifts with nineteenth power one; its nontrivial factors have degree three, so its module is a three-dimensional irreducible plus a trivial line. It fixes exactly one point and no line. These are necessary fixed-set inventories, not existence claims. The 7 case leaves only the single size-four unipotent block, fixing one incident edge as proved separately.
