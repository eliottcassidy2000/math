# A full binary family is exactly flat, nonaffine, and all-wheel admissible

The [flat-seam automaton](https://github.com/eliottcassidy2000/math/blob/0db9f1064d3b67fa5daa7c9f08d867b0f2bbadb8/research/gilbreath-flat-sixth-seams-two-state-interval-automaton.md) shows that flatness alone does not force a sparse-edit affine tape. The obstruction persists **even with every prime wheel imposed simultaneously**. A single height scale allows arbitrary independent swaps of neighboring blocks, keeps the complete real sixth row constant, and makes every finite prefix an admissible prime tuple.

Use mask 113 in every block and normalized low height U_j=1+2j. The high height is U_j+1. For each i independently either retain the two heights U_(2i),U_(2i+1) in order or exchange them. Internal seams of a swapped pair have drift −2, and external seams have drift 2 or 4; an unswapped internal seam has drift 2. These drifts are accepted by the real flatness test for mask 113. For a self-contained replay take mask bits little-endian, concatenate two copies with the second shifted by each of −2,2,4, and apply six successive absolute differences. Each of the ten outputs is 1. A length-seven window meets at most one seam, so this proves full real flatness, with no condition on the binary swap word. Multiplication by Δ scales the flat row to Δ.

Swapping a pair preserves its total sum, so cumulative error resets after each pair. The unscaled offsets at phase r in block j, for 0≤r<8, are
```
8j²+(4+2r)j+r+H_r+e,
H_r = sum of the first r bits of mask 113,
e=0 normally, 2r in the first block of a swap, 16−2r in its second block.
```
In particular there are only finitely many quadratic address polynomials for the *whole binary family*. Normalize their discriminants by dividing by 4, a square at odd primes. After multiplying every gap by an even Δ and adding the prime start A, the normalized discriminants away from 2Δ are a common translate `−8A/Δ` of the following twelve integers:
```
−124, −119, −104, −87, −68, −55, −40, −23, −8, −7, −4, 4.
```
These are obtained by taking `(r+2)²−8(r+H_r+e)` over the listed choices. No distinction about block parity is needed for the sufficient screen: require all twelve to be nonsquares after the same translate.

For an explicit, deliberately conservative scale take Δ to be the product of all primes at most 500,000,000. At primes dividing Δ, every offset is zero and any nonzero start residue works. At a larger prime the twelve shifts are distinct, and the usual [Weil character-product bound used in the all-wheel construction](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md) applies. Expand `sum_x product_s(1−χ(x+s))`. Nonempty subsets of size k contribute error at most (k−1)√p by the quadratic-character bound; the coefficient sum is 20481. At the at most twelve zeros the product is at most 2^11. Thus `p−20481√p−24576>0` guarantees a common nonzero-nonsquare translate. This chooses the same start residue for *every* swap word at that prime. In fact only the finitely many primes with no common translate need divide Δ; the large primorial avoids having to enumerate them.

Now swap every pair. The block totals are `Δ(12+16j+16(−1)^j)`. An affine comparison of slope 16Δ agrees on at most one parity, and a different slope agrees at at most one index per parity. Hence fitting a common affine progression requires at least half the blocks to be changed, up to rounding, even though real flatness and all-wheel admissibility both hold. Arbitrary swap words supply more than this periodic counterexample.

**Conditional prime consequence.** For each fixed finite prefix, Dickson's conjecture would realize that exact gap word as consecutive primes infinitely often. For every missing integer address in the finite span, choose a fresh distinct prime larger than the span and force the corresponding translate to be composite by CRT. These primes do not kill any prescribed endpoint. At all other primes the endpoint tuple remains admissible, so Dickson applies to the resulting linear forms. This is conditional per finite prefix and does not produce one infinite prime tape. In particular there is no contradiction to Gilbreath and no claim about a leading-wall failure. It rules out deriving sparse-affine structure from real flatness plus wheel admissibility, and conditionally from those flat consecutive-prime prefixes alone.
