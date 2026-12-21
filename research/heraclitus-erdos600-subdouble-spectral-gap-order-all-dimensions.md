# The subdouble retirement gaps are strictly ordered in every dimension

For the equal-size #600 retirement boards, write U_j for the union of the two marked j-cubes and X_(j+1) for the XOR board at active dimension j+1. Compare U_j □ K₂ with X_(j+1). The spectral gap of the padded union is **strictly larger for every j≥1**. This proves one exact eigenvalue comparison, not the full sorted comparison and not the unrestricted Erdős problem.

[Gauss's shore reduction](https://github.com/eliottcassidy2000/math/blob/e9d412065946f3b83b15e395b1fc97f9f6008be6/research/gauss-erdos600-retirement-full-laplacian-blocks.md) gives an odd radial operator on a punctured j-cube with singleton killing rate 3 for the union, versus rate 2 on a punctured (j+1)-cube for XOR. The [gap reduction and constant trials](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/gauss-erdos600-retirement-gluing-spectral-gap.md) identify these ground states as the gaps for j≥2 and give the XOR upper bound
```
B_j = 2(j+1)/(2^(j+1)−1).
```

Here only the **radial** gap of the unkilled punctured j-cube is needed. It is at least 2, by the [common radial identity](https://github.com/eliottcassidy2000/math/blob/1f85547dcb256f1fe21f323f17d9030d47582c87/research/heraclitus-erdos600-subdouble-common-radial-mode-and-exact-ordering-through-24.md): its polynomial is x R_(j−1)(x−2), where R_(j−1) is the characteristic polynomial of the full cube radial block restricted off the origin, without reducing its diagonal. The latter restricted Laplacian is positive definite (its only candidate constant kernel vector would have to vanish at the origin). No such bound on the full punctured cube is being assumed.

Use the radial space weighted by binomial level sizes. Let c be the unit constant there, let e be the unit singleton-level vector, and put α=|⟨c,e⟩|²=j/(2^j−1). Then the killed operator dominates
```
2(I−cc*)+3ee*.
```
On the span of c and e this comparator has trace 5 and determinant 6α, and its orthogonal complement has eigenvalue 2. For j≥2 its bottom is at most 2 (the lower root is at most 2) and is strictly greater than 6α/5, by dividing the determinant by the upper root, which is strictly smaller than the trace. For j≥5 the latter lower bound exceeds B_j: after cross multiplication the difference in numerators is (2j−10)2^j+4j+10>0. For j=2,3,4 substitute B_j into x²−5x+6α. The positive values are respectively 22/49, 298/1575, and 438/4805, and B_j<5/2, so B_j is below the lower root. (These comparisons are only rational arithmetic.)

Padding by K₂ takes the minimum with 2 and cannot erase the strict advantage since B_j<2. At j=1 the padded union is K₃ □ K₂ with gap 2, and the XOR is C₆ with gap 1. This gives the same all-dimensional direction as the [spanning-tree comparison](https://github.com/eliottcassidy2000/math/blob/5c45897fff5aeefa82126ff198c74b16c56012d5/research/heraclitus-erdos600-equal-size-retirement-tree-ratio-all-dimensions.md) by a different mechanism: a rank-one boundary comparison rather than a determinant ratio.
