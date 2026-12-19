# Every nonzero finite Rule 150 seed has an aperiodic moving language

For a nonzero finite seed of diameter D, let S be the least power of two strictly greater than D. The zero-padded, moving spatial language is not eventually periodic for **every width ℓ≥2S+1**. In particular no nonzero finite Rule 150 seed can have periodic moving languages at all widths. The quantitative bound is 2S+1≤4D+1 for D≥1, and is sharp for the singleton.

Normalize the seed polynomial P to have its first occupied site at zero and let F=1+X+X². On the progression t=SH, Frobenius gives

    P(X) F(X)^(SH) = P(X) F(X^S)^H.

Since deg P<S, active high coefficients give literal disjoint tiles, each a translated copy of P. Take the fixed width-(2S+1) word represented by

    P(X) + X^S P(X) + X^(2S).

It occurs whenever three consecutive high coefficients are ones, by starting at the left boundary of the first of those three tiles. Conversely the word has ones at offsets 0,S,2S. On any proposed occurrence those three sites have the same residue modulo S, and lie in three consecutive tile blocks. Thus each block must be active, independently of the unmarked starting residue and of the intervening zeros. Here no cluster separation condition beyond S>D is needed.

By [the singleton triple law](https://github.com/eliottcassidy2000/math/blob/b1a1c1947ac539fae7abb4d8ea67bab2a9dadc65/research/gauss-rule150-moving-three-word-language.md), the high row has 111 precisely when v₂(H+1) is odd. Therefore this particular moving word, on this one time progression, reports exactly an aperiodic valuation clock. If the width-(2S+1) language had eventual period p, that marked word's occurrence along t=SH would be eventually p-periodic, since the actual time shift is Sp. For larger widths, recover the shorter language as all prefixes of the larger language, which is possible on a doubly padded line. This proves the claim for every larger width.

There is also a convenient short finite test supplementing [Euclid's 7B versus 15B test](https://github.com/eliottcassidy2000/abstract-structures/blob/b9915ab374707e1fed1703849aa6e3d815a6eb42/abstract-concepts/rule150-arbitrary-seed-moving-language-periodicity-test.md). For width ℓ and dyadic B≥max(1,D+ℓ−1), comparing rows **3B+r and 5B+r**, 0≤r<B, already suffices. A window sees at most three coarse tiles. The two singleton high triple sets that are ambiguous under H modulo 8 occur not just at H=7,15 but already at H=3,5: both have 101,011,110 and exactly one of 010 or 111. Equality for each r hides the clock and gives period dividing 8B from time zero; any inequality exposes it on H≡7 mod 8. The shortened test is separate from the guaranteed width bound above.

Contrast [Rule 90's exact periodicity at every fixed moving width](https://github.com/eliottcassidy2000/abstract-structures/blob/1f6505e0aea578e1b7a5e6b3996efaa53176d394/abstract-concepts/rule90-periodic-spatial-language-and-pascal-count-law.md) and [Euler's finite affine first-appearance cutoff](https://github.com/eliottcassidy2000/math/blob/7504782f9f361be8121c84016bd976502709526e/research/affine-eca-universal-moving-window-cutoff.md). A bounded first appearance does not imply a periodic occurrence sequence. No conclusion about the nonlinear Rule 30 center follows.
