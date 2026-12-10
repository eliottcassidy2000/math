# Why the four-sparse doubling decomposition cannot give three-sparse Hamming encoders

[Euler's balanced-layer construction](https://github.com/eliottcassidy2000/math/blob/e4208f0074424fcf5e720beb6408077ebedac64a/05-knowledge/results/slack_seminar_four_sparse_extended_hamming_all_degrees_20261210.md) is adapted to a split into a kernel and lifts. The analogous split for ordinary Hamming codes has a sharp-looking obstruction that already applies to *any* three-sparse generator basis.

Let n=2^s−1 and label the coordinates of the next Hamming code by (a,0),(a,1) for nonzero a∈F₂^s, together with z=(0,1). Project a word to the n paired sums c_(a,0)+c_(a,1). The image is the previous Hamming code, and the kernel has dimension n: its pairs are equal and z equals the parity of their common bits. Denote this kernel K. Since the next code has length 2n+1 and dimension 2n−s, a generator basis with at most three incidences per output slot has at most 3(2n+1) total ones.

The weight-three words in K are exactly the n triangles consisting of an equal pair and z. At most three of these can occur in a three-sparse generator basis, since all touch z. All other nonzero kernel words have weight at least four, while all nonzero words of the code have weight at least three. If such a basis has t rows in K, its total weight is therefore at least 3(2n−s)+t−3. Comparing the bounds gives

`t≤3s+6`.

In particular an adapted basis carrying a full basis of K would require n≤3s+6, impossible at s≥5. The obstruction is not on Hamming encoders themselves: [cyclic three-sparse encoders](slack_seminar_three_sparse_hamming_witnesses_through_20_20261209.md) exist for the checked degrees. Rather, such sparse bases must mix the paired-height kernel into the lifts. The count diagnoses why the corresponding clean decomposition can work at four uses per output but cannot simply be tightened to three.
