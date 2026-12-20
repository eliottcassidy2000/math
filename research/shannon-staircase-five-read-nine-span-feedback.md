# A nine-span adaptive bank with five staircase reads

This uses the same local bulk limit and normalization (W|λ|/m) as [the exact four-read optimum](https://github.com/eliottcassidy2000/math/blob/da39ea09e0dfb2392b11cb43fd9ec83e49c64fd4/research/gilbreath-staircase-four-mixed-adaptive-exact-optimum.md). Using [Euler’s signed squared-minor rule](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md), a different five-read tree achieves
[
  3/8+(96731/44100)C+(128/81)C^2 = 1.5235350568\ldots, \qquad C=4/\pi^2.
]
This is a certified lower bound on the five-read optimum, not an unrestricted upper bound.

Read even sites −2 and 0. The following tree assumes sign + at −2. If that sign is −, flip all subsequent signs *for branching only*. A leaf node [j] means read j and stop. Children are in (negative, positive) order.
```
[0,
  [-1, [1,[-5],[2]], [-4,[-3],[-5]]],
  [ 4, [2,[1],[3]],  [-4,[-3],[-5]]]]
```
The actual sites are in [−5,4]. Unlike simply extending the four-read optimum by one query, the opening pair is adjacent on the active lattice (separation two), and disagreement sends the next query to the intervening inactive column.

## Exact certification

At each of the 16 leaves with first sign fixed positive, write the score as S+HC/D²+KC²/D⁴, with D=315. S is the sum of active signs. For each AAI triple, subtract its sign product times the square of the difference of the two integers D/(a−j) from H. In the 3A2I case, K is the product of the five signs times the square of the determinant with first column 1 and entries D/(a−j) in the two remaining columns. In all other cases K=0. Each denominator divides D. With σ the sign of the score, the sums over the 16 leaves of σ(S,H,K) are (12,6964632,497871360000). All signs are certified by the interval 0.40528<C<0.40529; evaluate each term at its appropriate endpoint according to its coefficient sign. Divide the result by 32: 16 for the uniform leaf average conditional on the first sign, and 2 for TV. Simultaneous reversal negates all score terms and does not change the result.

## Connections and scope

* [Marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the determinant retains exactly the mixed piece that a bank of triples does not measure.
* [Paley ramp and directed triangles](https://github.com/eliottcassidy2000/math/blob/e1caa1bf03892712c9d63d01cd43794c12156d7e/research/shannon-gilbreath-paley-ramp-third-moment-reads-directed-triangles.md) gives a related moment analogue: a third scalar moment reads directed triangle data not represented by variance alone.
* [Nested Ferrers marks](https://github.com/eliottcassidy2000/math/blob/b5a24992cb7701c148bca1ae6a65ac26ac161b4b/research/shannon-gilbreath-full-permutation-fence-tree-young-marks.md) give a different form of conditional observation: the fine read depends on which named seam remains unresolved.

The finite tree can be evaluated without any strip approximation once the local first-order coefficients are known. It does not settle the general five-read optimum, consecutive-prime adjacency, or Gilbreath’s conjecture.
