# Adjacent Moore pencils cannot both hide the same half-cut

This couples the two traditionally separate row pencils. In the [single-pair half-erasure model](https://github.com/eliottcassidy2000/math/blob/aeda1ee58722e7bb875c594968696687903298f9/research/moore57-edge-grid-two-row-contrast-distance.md), a balanced binary word can become invisible after erasing 27 exterior rows when the direct row matching has all even cycles. Such local examples cannot both glue on adjacent pairs with the same word and surviving rows.

Use the edge-rooted degree-57 grid. Fix a balanced 28/28 binary word on the 56 common column labels, three distinct named rows i,j,l, and **the same** set R of 27 observed rows disjoint from all three. For a pair of named rows let D_ij be the number of nonzero scalar reads in R when putting opposite copies of the word on the pair. Then
`D_ij+D_il+D_jl >= 84,`
and
`D_ij+D_jl >= 42`
for any shared middle row j. In particular two adjacent contrasts cannot both disappear. Neither assertion assumes a block system or any symmetry. The bound is not claimed sharp across full completions.

For a direct matching P_ij let F_ij count positions sending a column to one of the **same** word color: this is the defect of a perfect color swap. For the two-step matching i→l→j let F_(ij;l) denote the corresponding swap defect. The row pencil consisting of the direct matching and all 54 two-step matchings covers each ordered off-diagonal column pair exactly once. Thus across those 55 permutations there are 2*28*28=1568 crossings. The 28 permutations outside R (the direct one and the 27 unobserved exterior ones) have total capacity 28*56=1568. It follows exactly that D_ij is the sum of their swap defects, and in particular D_ij>=F_ij+F_(ij;l).

At every column, the three colors along the two-step route i→l→j cannot be pairwise different. Summing the three possible equal-color events gives
`F_il+F_jl+F_(ij;l)>=56`.
Adding the three versions gives 2 sum F_direct + sum F_two-step >=168, hence sum D>=84. On each observed row the three transported copies of the word satisfy the Hamming triangle inequality. Summing over R gives D_il<=D_ij+D_jl, yielding the second bound.

The common observable rows and common column word are essential. Different words or different erased-row sets need a separate gluing condition. This is a multiple-pencil obstruction, not a degree-57 nonexistence proof.
