# The ternary dihedral rung: use block coefficients, not just block size

The [prime-power cross-ratio lemma](https://github.com/eliottcassidy2000/math/blob/640f2139e67c4896bd189f4681834b2f3f717341/research/euler-bsd-dihedral-pencils-prime-power-cross-ratio.md) also excludes rational cross-ratios of four distinct roots of order **3^a**. When the full coordinate group is D_(2·3^a), at most three bad directions can arise from reflection pencils. If the elliptic group-law trace is nonzero, this covers every bad pencil, and four directions suffice. This statement concerns a fixed marked point and does not provide its arithmetic sector estimate.

## Close the two-block possibility at three

For a primitive M=3^a root, the cleared cross-ratio relation is a rational polynomial P of degree <M with coefficient sum zero and at most six terms. The same complementary-pair argument as before shows that at most one collision of pair-sum indices occurs and P is not zero. Divisibility by the cyclotomic polynomial forces its nonzero coefficients into disjoint blocks of three equal entries with stride M/3.

A single active block has nonzero total coefficient, which is impossible. Two active blocks must use all six terms, so no pair-sum collision occurred; their constants must be opposites, because the total is zero. Thus all six coefficient magnitudes are equal. But before any collisions the coefficients have magnitudes |1|, |λ|, |1−λ|, twice apiece, for rational λ≠0,1. They cannot all be one. This rules out two blocks and closes the ternary case. For a=1 there are not even four distinct roots to test.

The faithful-coordinate argument still supplies a primitive-order Fourier component for a prime-power rotation. The affine pencil directions and reflection phases are related by the same projective-linear comparison, so four distinct reflection pencils are ruled out.

## Use the group-law trace for the extra degree-three lane

When 3 divides the field degree, the pencil extension can also have relative degree three. Intersecting the nonvertical line with the cubic identifies its whole fibre, and the chord law forces its relative sum to vanish. Summing Galois cosets then forces the absolute trace to vanish, as in [the cubic pencil trace test](https://github.com/eliottcassidy2000/math/blob/27c001779f97f3fb6eafd53ff981000114a4c763/research/euler-bsd-cyclic-cubic-unique-exceptional-pencil.md). So with nonzero absolute trace only reflection pencils remain.

Even without the trace assumption, a full dihedral group of order 2·3^a has a unique subgroup of order three, inside its cyclic rotation subgroup. A degree-three bad pencil must have this subgroup as its fixing group. Two distinct directions fixed by it would force it to fix both coordinates, impossible. Thus there is **at most one additional** bad direction, and five arbitrary rational directions suffice in the full ternary dihedral field without imposing a trace condition. This is an upper bound, not an assertion that four bad directions occur.

The calculation explains a literal ternary versus fivefold distinction: at p≥5, block size alone gives the contradiction; at p=3, it is the named equality and opposing signs of the two block values that do the work.
