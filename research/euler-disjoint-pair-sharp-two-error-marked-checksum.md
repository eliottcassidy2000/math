# Sharp two-error checksum for the even cycle read

For n≡3 mod 4, n≥7, the [disjoint-pair read](https://github.com/eliottcassidy2000/abstract-structures/blob/2926eb7b396c1168d01a9c81e907c4b4437df7ec/research/shannon-disjoint-pair-read-sharp-erasure-matroid.md) has output code C of even-size Eulerian edge sets of K_n. With up to two ordinary edge reports wrong and reliable auxiliary bits, the exact auxiliary budget is ceil(log₂ n). This is sharp even for nonlinear checks.

## Construction

Give vertices distinct names in F_(2^m), m=ceil(log₂ n). Send the checksum Σxy over edges {x,y} as m reliable bits. The received boundary and edge parity equal those of the error; subtracting the received checksum gives the error checksum.

* An odd error is one edge, determined by its boundary.
* An even error with two boundary vertices a,c is a–b–c. Its checksum b(a+c) uniquely identifies b.
* With four boundary vertices the error is one of three pairings. For instance ab+cd and ac+bd differ by (a+d)(b+c)≠0. Relabeling gives every other comparison.
* An even error with no boundary is empty.

## Lower bound

Fix endpoints a,c and let E_b be the length-two path through b. For any fixed b₀ the n−2 words E_b+E_b₀ lie in C and can all be received as E_b₀ by adding error E_b. They need distinct auxiliary messages. Since n≡3 mod 4 and n≥7 there is no power of two in [n−2,n), so ceil(log₂(n−2))=ceil(log₂ n).

Thus seven labels need three bits, and 27 need five. This is not a bound with corruptible auxiliary bits. The three competing pairings on four named vertices are the complementary-edge seams in the [Petersen parity-cube model](https://github.com/eliottcassidy2000/math/blob/03da623a9d5f638fcf1dd2486cdb1cc8196876ba/research/hadamard-tournament-phase-quotient-cube-petersen-factorization.md): the checksum records the partner, not just the four names.
