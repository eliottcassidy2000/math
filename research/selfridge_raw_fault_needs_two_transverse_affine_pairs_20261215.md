# A single transverse affine pair is not enough for nine raw fault bits

Continue [the pairwise-period barrier](https://github.com/eliottcassidy2000/math/blob/bcc898d4b2b417821935bf88aba001b4e454f93a/research/selfridge_raw_fault_nine_bits_pairwise_period_barrier_20261215.md) and [the triple-common-period barrier](https://github.com/eliottcassidy2000/math/blob/eba03ca59d9c0235f38b1426f5bed83e499fcb3e/research/selfridge_fermat_raw_fault_three_period_obstruction_20261215.md). If four affine four-dimensional column sets in F_2^9 support a valid raw-fault bank, **at least two of their six unordered pairs must have direction spaces intersecting trivially**. More generally, five periodic pairs and one remaining pair of overlap at most 23 cannot work, even for nonlinear column sets.

## The counting obstruction

All edge syndromes are distinct within a block: a collision either repeats a row/column potential or creates a second collision on the opposite rectangle, forcing a cycle in the omitted forest. Across blocks only forest edges may share a syndrome. There are 96 forest incidences, occupying f<=32 syndromes (the 480 data syndromes are unique). Let n_j count the forest syndromes of multiplicity j, and let P be the total six-pair overlap count. Since sum j n_j=96,
    P=192-3f+n_1+n_4 >=96+n_4,
    n_4=n_2+2n_1+(96-3f) >= n_2.
If a pair has a shared nonzero period, its overlaps occur in whole column pairs in either block. Each column participates in at most one overlap with that block: two rows on the same column pair would force a rectangle. In particular each periodic pair has overlap at most 16.

Suppose only pair AB may be nonperiodic and has overlap at most 23. Write the total of the other five pair overlaps as 80−Delta (Delta>=0). Then n_4 <= P-96 <= 7−Delta. The remaining two blocks C,D are periodic with all three other blocks. Sum the pairwise overlap incidences attributed to C and D, counting CD twice. Call this Q. The CD overlap is at least 16−Delta, so Q>=96−2Delta.

In either C or D, each column contributes at most three towards Q (at most one overlap with each other block). A column contributing an odd number must contain a forest incidence of multiplicity two or four: a multiplicity-three incidence contributes two overlaps, and multiplicity one contributes zero. Consequently Q<=64+2(n_2+n_4)<=64+4n_4: start at two per column and count odd columns using the incidences of the two exceptional multiplicities. Combining gives n_4>=8−Delta/2, in conflict with n_4<=7−Delta.

## The affine transverse pair has overlap at most 23

Let its distinct directions U,V have zero intersection, so U+V is a hyperplane. Translate the two fixed affine column origins into the row representatives. Each row coset in the first block intersects each in the second in exactly one element if their representatives have the same class mod U+V, otherwise zero. With a and b of the nine rows on one side of that hyperplane, the pair overlap is t=ab+(9−a)(9−b). Forest capacity forces t<=24. But t=24 would mean (2a−9)(2b−9)=−33, impossible: an odd factor pair for 33 needs 11 or 33, beyond the available absolute value 9. Thus t<=23, and the previous argument excludes a unique transverse pair. If every pair is periodic one may designate any pair AB, already bounded by 16.

Transfer pointers: [Catalan cycle-space costs](https://github.com/eliottcassidy2000/abstract-structures/commit/9a2e10550fb2b815132bebc5f9362a838264085f), [joint CRT witness capacity](https://github.com/eliottcassidy2000/abstract-structures/commit/0df9d47764157517cee89cdda43310f907087506), and [Kummer shared origins](https://github.com/eliottcassidy2000/abstract-structures/commit/a3c69324caf10fb0518c6fc343486a34e334f6b8) motivate respectively the rectangle restriction, the private label count, and testing on the quotient by the sum of the two column directions. This does not decide nine bits for two or more transverse pairs or arbitrary nonlinear sets.
