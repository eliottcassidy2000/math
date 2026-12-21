# Three closest-coclique switches leave at most 268 common points

Conditional on the degree-57 Moore graph and maximum 400-point cocliques, form their comparison graph by joining cocliques at intersection 343. If A,B,C,D form a simple three-edge path, then **|A∩D|≤268**. In particular any hexagon has opposite-overlap sum at most **804**. This is a necessary condition, not an exclusion of hexagons.

## Eliminate the first two modular values by mass

Use the [295 law and square exclusion](https://github.com/eliottcassidy2000/math/blob/8d2cfdc6ca7301d593f39f68e95f7681d17b6b5f/research/cauchy-moore-coclique-plane-intersections-295.md) and the [mod-15 bipartition](https://github.com/eliottcassidy2000/math/blob/51a8530654f7b69e5f2c621207a3d738a07280bc/research/lagrange-moore-closest-coclique-graph-bipartite-mod15.md). Write a=|A∩D|=448−15t. Because endpoints of a simple three-edge path cannot be adjacent (no squares), a≤328 and t≥8. The alternating integral vector z=1_A−1_B+1_C−1_D belongs to the −8 eigenspace. Its norm satisfies
```
||z||² = 4·400 − 2(3·343+a) + 4·295 = 722−2a = 30t−174.
```
It is nonzero, since dotting it with 1_A gives 352−a>0. Positive mass is at most half the squared norm. The [mass lower bound 57](https://github.com/eliottcassidy2000/math/blob/3aeba680e5ab23799d9f0658c5407f059270a520/research/hadamard-moore-endpoint-minimum-integral-mass.md) excludes t=8,9, whose half norms are 33,48.

## Eliminate the next two values by a forced incidence rectangle

Suppose t=10 or 11. Then positive mass is at most 63 or 78 respectively. Every coordinate of z is 0, ±1 or ±2. If some coordinate has absolute value two, the same girth bound used in the mass theorem gives S≥2+8·2·(8−2)=98 (apply the inequality to that sign at a maximum absolute coefficient). So z has only unit nonzero coordinates.

The [mass-57 third-coclique profile](https://github.com/eliottcassidy2000/math/blob/f63e06f8e2ef0de0c038c98c6e30ae63c888f98f/research/moore57-343-residue-third-coclique-affine-subplane.md) applied to edges AB and CD gives
```
|A∩B∩D| = |A∩C∩D| = 343−7t,
|A∩B∩C| = |B∩C∩D| = 294.
```
Because +2 is forbidden, A∩C is covered by B∪D. Given |A∩C|=295, the fourfold intersection is 342−7t. Hence the group belonging to exactly ABC has 7t−48 vertices, and inclusion-exclusion gives 8t−48 vertices belonging to D alone.

Each ABC-only vertex has coefficient +1 and is forbidden to neighbor any vertex in A,B or C. Of all negative-coefficient vertices, only D-only vertices remain available to it. Its eigenvector equation forces at least eight such neighbors, even if it has extra positive neighbors. In the resulting bipartite incidence graph no pair of D-only vertices can have two common ABC-only neighbors, by the ambient girth. Therefore
```
(7t−48) binom(8,2) ≤ binom(8t−48,2).
```
At t=10 this would read 616≤496, and at t=11 it would read 812≤780. Both fail. Thus t≥12 and a≤268.

This sharpens the [previous 855-or-912 hexagon alternative](https://github.com/eliottcassidy2000/math/blob/0ddc56c6729552de9d15eabfe24af82cbb9dfe84/research/hardy-moore-closest-cocliques-hexagon-diagonal-gap.md): the mod-15 law already kills the 304-on-each-diagonal branch, and the new incidence count caps individual diagonals at 268 rather than only bounding their sum. At t=12 the incidence inequality becomes 1008≤1128, so this argument does not rule out that case. The use of a whole membership group rather than a single endpoint is analogous to [the closest-coclique omission test](https://github.com/eliottcassidy2000/math/blob/254ec5e149e4153d3c8a9f5e039a71a15cf93aa0/research/weil-moore-closest-coclique-graph-no-four-cycles.md) and the [far equality grid's pair uniqueness](https://github.com/eliottcassidy2000/math/blob/b7e06b7ad32ce253f01b6e2b7550817cffe40576/research/weil-moore-two-hoffman-singleton-shores-spectral-grid.md).
