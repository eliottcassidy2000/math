# Third fresh Collatz raw-square join excluded through 84 inverses on the fixed ascent

For the genuine (32,32) pair and every rung k≥7, a third fresh raw-square join from a smaller positive source is excluded through **84 inverse steps** at every landing on the initial repeated-110 ascent. **The original pair survives.** The new case is landing 4, length 84; the [whole-ascent certificate through 83](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md) supplies all shorter cases, and separate certificates already cover [landing 5](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) and [all later blocks](https://github.com/eliottcassidy2000/math/blob/785cae276a445de7bd798f9751038a98e9ed9a19/research/collatz-third-join-exclusion-76-away-from-landing-four.md#later-blocks-extended-through-86) through 86. No table-seam restriction is imposed. This is a bounded inverse-length result about the named pair, not Collatz convergence or a cap on the starting integers.

## Width-84 ledger

The exact radix frontier splits into **2,188 disjoint prefixes**. At landing 4, 628,107 distinct tapes pass the initial height, ternary, dyadic and small-prime checks. Of these, 626,778 are rejected before the last linked bank and **1,329** require the full common-exponent test. The bank through 30,000 rejects every row: no survivor and no higher-prime patch, in contrast to width 83. The largest numeric terminal veto is 13,121, used twice. The exact chunk counts are:

| Chunk | Initial passes | Full linked test | Open |
| ---: | ---: | ---: | ---: |
| 0 | 78,701 | 181 | 0 |
| 1 | 78,612 | 177 | 0 |
| 2 | 78,411 | 155 | 0 |
| 3 | 78,478 | 150 | 0 |
| 4 | 78,754 | 185 | 0 |
| 5 | 78,558 | 188 | 0 |
| 6 | 78,419 | 160 | 0 |
| 7 | 78,174 | 133 | 0 |

The independent coefficient replay reconstructed every ordered tape, its early ternary congruence and its slope inequality. Counts by odd-step count h = 54,…,64 are 371107 / 152312 / 51166 / 37958 / 11391 / 2694 / 1195 / 236 / 43 / 4 / 1. The eight JSON chunks sum back to precisely 628,107 classifications.

    e61b4cfc489074bc9ddd77f244780277a152127d8d100d1363442453c1015aaf  words
    e5eba6c0e7338e45446ba05e9937a8c1d21ec6aa4c09544a2cb695a4747ac953  sharded-84.tsv
    aa994bc8a52c784a9681c42164f0762103d560729d171737465b0bd0b6a1a244  parallel-veto84.json

## Reproduction

Start from the width-83 replay, preserving the 493 individual prefix TSVs and its words file in `../inverse83`. The [frontier refinement](https://github.com/eliottcassidy2000/math/blob/3feca445a7f8a3d69e402ddcfe48890804e9e988/research/collatz-width84-certificate/frontier84.py) extends each previous prefix by 8, 6, 4 or 0 levels as determined by the old shard size. The previous counts only choose the split depth; both binary children are generated at each split and a child is removed only by the same exact necessary ternary condition. Therefore this restriction loses no candidate. Check completeness by comparing the exact roster of output shards with the generated prefix file, not just by counting files.

Change the C++ width-83 array extent **[84] to [85]** and run its exhaustive prefix scanner with both width bounds set to 84, on each generated word. All signed bounds from the width-82 replay still apply (proved there through width 92). Concatenate in the lexicographic order of `words`, then run the [independent coefficient validation](https://github.com/eliottcassidy2000/math/blob/3feca445a7f8a3d69e402ddcfe48890804e9e988/research/collatz-width84-certificate/verifyWords84.py). Split the TSV into eight contiguous byte-balanced line chunks using GNU `split -n l/8 --numeric-suffixes=0`. Feed those chunks into the same `vetoReport.cjs` as width 83; the unchanged [common-exponent arithmetic](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) is important: integrality, dyadic and ternary phases must be compatible with one exponent, not separately satisfiable. The scanner process was resumed only after its last complete ordered row; resumed overlaps, when present, were compared before merging. The [actual aggregate JSON](https://github.com/eliottcassidy2000/math/blob/3feca445a7f8a3d69e402ddcfe48890804e9e988/research/collatz-width84-certificate/parallel-veto84.json) uses recursive key sorting, compact separators and no final newline.
