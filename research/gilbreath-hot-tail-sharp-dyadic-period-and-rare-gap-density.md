# Sharp least period and rare-gap count for permanent two-gap hot tails

Use the [inverse Pascal prescription](https://github.com/eliottcassidy2000/math/blob/e2851d4d35e58ee3d681d6718bf2c8f5da725254/research/gilbreath-depth123-two-shore-template-and-prescribed-hot-duration.md), but fix only the **last cold apex**: a prefix of length k has apex zero, and all later apices have the same height b≥2. Earlier apices are unrestricted. Take positive ordinary gaps A or A+2b, and set M=k−1≥1.

The least period of the eventual gap-choice word is forced to be P=2^(1+floor(log₂ M)). The fewest rare gaps in a period is exactly P/2^popcount(M). At k=123 that is **four rare gaps per 128**. The minimum occurs, for instance, by taking the larger gap precisely when the address contains every set bit of 122, apart from a possible adjustment at address zero. Neither this word nor its variants are claimed to be actual consecutive-prime tapes.

## Pascal inversion is Boolean polynomial evaluation

Write x_n for the binary gap choice at position n and let s_n be its Pascal transform over F₂. For n≥1 the half-gap apex at prefix length n+1 is b s_n. The Pascal transform inverts itself. Thus s_M=0, s_n=1 for n>M. Put t_j=1+s_j. The Pascal transform of the all-one sequence equals one at address zero and zero elsewhere. Therefore at all positive addresses the gap choice is the Boolean polynomial

    f(z) = Σ_(0≤j≤M) t_j ∏_(i set in j) z_i,

where z is the vector of low binary address bits. Every polynomial with coefficient one at numerical mask M and zero above M arises this way. It depends on the top bit of M: the sum of terms containing that bit has a nonzero coefficient at the remaining mask of M, so is not identically zero. Its period divides P and cannot divide P/2. A periodic word with periods P and q also has their greatest common divisor as a period, hence its least period is P. Ignoring the possible initial adjustment does not change any eventual period.

## Exact minimum support and its multiplicity

Split off the top variable x_h as f=x_h g+u. The largest numerical mask of g is M−2^h, and u is an arbitrary function on the h lower bits. The two halves have combined weight at least wt(g): at each point where g=1 exactly one half is one. Equality holds iff u vanishes off the support of g. Recurse on g, doubling the weight for each unused higher variable, to obtain the minimum 2^(h+1−popcount(M)). A single monomial attains it. Complementing a word changes only its constant coefficient, so the same minimum is sharp for the rarer of the two gap values.

This also counts the minimum-one polynomials. For each top-bit split there are 2^wt(g) choices of u precisely on the live coordinates of a minimizing g. Thus the number is 2^E, with

    E = Σ_(h set in M) 2^(h−popcount(M mod 2^h)).

At M=122 there are 2^18 minimizing words with exactly four larger gaps per period. The opposite choices give the corresponding minimum-zero words. The result concerns the full address order, not only the number of gaps of each type. An exhaustive truth-table check over all 1,048,574 polynomials with top masks 1 through 19 also gives the stated minimum.

## Why indefinitely extending one fixed scale is impossible

The eventual period has total ordinary length S. Its offsets form P translated arithmetic shores of common step S. If a fixed-shore prefix contains p consecutive occurrences for a prime p not dividing S, it covers all residue classes modulo p. Thus it is not even an admissible prime tuple; at any positive prime realization one member of that shore would have to equal p itself. In particular a template intended to realize arbitrarily long admissible hot runs must change its scale: with Q full periods, S must be divisible by every prime ≤Q. The conditional construction may scale afresh for each run length, and is unaffected. This does not rule out arbitrarily long genuine hot runs with changing gaps or prove anything about the wall anchored at 2.
