# Rule 150 can hide every moving-word clock through nearly logarithmic width

[Every nonzero finite Rule 150 seed has an aperiodic moving language at some width](https://github.com/eliottcassidy2000/math/blob/0bcb89eec7945c3687d1d690c0b5eb958d620e7a/research/gauss-rule150-every-finite-seed-eventually-aperiodic-in-word-width.md). But there is no universal constant width that sees it. For every large diameter D, most uniformly random binary seeds with occupied endpoints have **every word of width**

    ℓ = floor(log₂(D+1)) − ceil(log₂ floor(log₂(D+1))) − 5

**on every row**, already within the first D+1 sites measured from the left moving edge. Their width-ℓ language is constant, not just periodic. Hence the worst first aperiodic width grows at least as log₂ D−log₂ log₂ D−O(1).

## Why an infinite collection of rows only costs B tests

Use F=1+X+X² after translating the left edge, and set N=D+1. Choose B as the least dyadic integer ≥N. Frobenius gives F^B≡1 modulo X^N. Therefore the leftmost N-bit prefix of P F^t depends only on t modulo B. For each residue its map P↦P F^t modulo X^N is a bijection on N-bit vectors: multiplication is unitriangular because F has constant term one. With an unrestricted uniform seed, the prefix at any fixed time residue is a uniform independent-bit word. Imposing both occupied endpoints afterward costs a factor at most four in the failure probability. Different time residues need not be independent.

## Handling highly overlapping words

For any fixed width-ℓ target word, consider a uniform binary block of length L=2^ℓ+ℓ−1. The count Z of its occurrences across the 2^ℓ starts has expectation 1. For two starts at distance j<ℓ, the probability both match is at most 2^(−ℓ−j): either they are incompatible or they prescribe ℓ+j bits. Disjoint starts are independent. Hence E Z²≤1+1+2Σ_(j≥1)2^(−j)=4, and Cauchy–Schwarz gives P(Z>0)≥1/4, uniformly even for the constant words. Divide the N-bit prefix into floor(N/L) independent blocks. For any time residue and any word, failure has probability at most (3/4)^floor(N/L). Union over both choices and condition the endpoints; the failure probability is bounded by

    4 B 2^ℓ (3/4)^floor(N/L).

Put m=floor(log₂ N). With the displayed ℓ, for m large enough that ℓ≥1, B≤2^(m+1), L≤2^(ℓ+1), and floor(N/L)≥16m. Thus the last bound is at most 2^(2m+3)(3/4)^(16m), which tends to zero. Since every shorter word is a prefix of a width-ℓ word, all widths up to ℓ are shielded simultaneously. There is also a simple ceiling for this stronger *all words in every row* property: already at row zero at most N+ℓ−1 starting positions can see a nonzero word. Therefore 2^ℓ≤N+ℓ. The leading logarithmic coefficient for constant-full language shielding is sharp; the larger problem of the worst first aperiodic width, allowing non-full or nonconstant periodic languages, remains open.

Three archive lenses: [Hadamard's exact singleton exposure inventory](https://github.com/eliottcassidy2000/math/blob/74d07afafacb43651e707faea0642b7a1afeb521/research/hadamard-rule90-exact-impulse-survivor-count-at-every-update.md) suggested counting what a moving window can see; [the common Rule 150 replay horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/14e427d9cf842fb598baf9584f15da2234181d89/abstract-concepts/gauss-rule150-common-window-linear-replay-horizon.md) suggested reducing infinitely many time conditions to common finite addresses; [the de Bruijn noisy-probe count](https://github.com/eliottcassidy2000/math/blob/7834b2403a865875578cc5e84c01de4b35b19655/research/wolfram-arbitrary-alphabet-shortest-probe-count.md) supplied the separate idea of covering every local word. This is pure finite-seed language combinatorics, not an assertion about Rule 30, secret states, or cryptographic hardness.
