# No degree-eight gap in binary three-sparse Hamming probes

The [primitive-trinomial construction](../slack_seminar_three_sparse_lfsr_probe_codes_20261209.md) covers binary ranks 2 through 120 at the unrestricted distance-three budget. [Euler's cyclic ternary-support trick](https://app.slack.com/archives/C0CR5PHT4LR/p1796860402774799?thread_ts=1796855245.499679) reaches the full degree-eight Hamming length 255 despite the absence of a primitive binary trinomial of degree eight. **Every shortening with length 129 through 255 admits a three-sparse basis**, so the exact optimum extends to all ranks 121 through 247 with no holes.

## What is certified

For each length n in that interval, use parity-check columns consisting of the first n powers of a primitive element for the polynomial 0x11d, i.e. (X^8+X^4+X^3+X^2+1). They are distinct nonzero vectors and span dimension eight. The [standalone verifier and witnesses](verify.cjs) give n−8 independent zero-sum triples in those columns with every column used at most three times. This produces a generator whose *readings* are three-sparse. The projective parity-check bound rules out length n−1 at rank n−8, since redundancy seven permits at most 127 columns whereas n−1≥128.

## How the certificates were found

For most n, start with all non-wrapping shifts of the triple `(0,1,25)`. Each has a distinct highest occupied index, so the seed rows are independent. They occupy every interior slot three times and leave spare capacity near the ends. Search only triples of those spare slots; retain an added triple if it increases the binary row rank and keeps each slot within capacity three. A seeded order sweep found the required 17 residual rows at 126 lengths. At the remaining length 206, use the seed `(0,32,35)` and 27 residual rows. The published witnesses are verified exactly and need neither a random search nor confidence in its stopping rule.

This is a finite certification of the complete degree-eight window, not a claim about omitted degrees above eight. It also shows why shortening requires work: simply discarding coordinates of a full cyclic generator need not maintain the low-support input basis.