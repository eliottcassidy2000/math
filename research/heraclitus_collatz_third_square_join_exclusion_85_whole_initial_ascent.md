# Fixed Collatz ascent: no third fresh raw-square join through 85 inverse steps

**Result.** For the fixed genuine (32,32) pair, every rung k≥7 and every landing on its initial repeated-110 ascent, no third fresh raw-square inverse source of length at most **85** can give a smaller positive source. The original pair still survives. The only new case is **landing 4, exact width 85**. The [whole-ascent proof through 84](https://github.com/eliottcassidy2000/math/blob/ae4227277fa7582e6ea14ce6de24b3dcdb4bf306/research/heraclitus_collatz_third_square_join_exclusion_84_whole_initial_ascent.md) covers the shorter widths. The previous [landing 5](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) and [later landing](https://github.com/eliottcassidy2000/math/blob/785cae276a445de7bd798f9751038a98e9ed9a19/research/collatz-third-join-exclusion-76-away-from-landing-four.md#later-blocks-extended-through-86) proofs already run through 86. No constraint on a modular-table seam is added. This is a bounded inverse-length theorem about the named pair and family, not a bound on all Collatz starts or a descent proof.

## Exact ledger for landing 4

The depth-adaptive frontier contains 2,271 disjoint prefixes. The roster of complete shards agrees exactly with the sorted generated prefix file. 2,811,319 distinct tapes passed the scanner’s height, ternary, dyadic and early shared-prime gates. Of these, 4,630 needed the full linked test. Every one was rejected by the existing bank through 30,000; the highest numeric final veto was 17,443, used four times. There are zero remaining tapes.

| Chunk | Initial passes | Full linked test | Unresolved |
|---:|---:|---:|---:|
| 0 | 352,036 | 541 | 0 |
| 1 | 351,749 | 606 | 0 |
| 2 | 351,089 | 558 | 0 |
| 3 | 351,161 | 575 | 0 |
| 4 | 352,149 | 548 | 0 |
| 5 | 351,617 | 541 | 0 |
| 6 | 351,239 | 628 | 0 |
| 7 | 350,279 | 633 | 0 |

The independent native coefficient replay read every strictly ordered tape, recomputed the affine coefficient, checked the early ternary equalities and rechecked the exact slope inequality. Counts by odd-step count h=55,…,64 are:
```
2000216 / 415383 / 313044 / 47232 / 27120 / 7370 / 810 / 96 / 46 / 2
```
The original full linked sieve and the separately run cached-orbit sieve give **byte-identical aggregate JSON**. The cache only changes how the necessary prime orbit tests are evaluated; it does not select new representatives or reinterpret separate phase witnesses as one common exponent.

```
d8856fdd934a040fbbe8a37584cbd76df1d3bdbe4fc558ea1e8a0237a18d10fb  words
26c88d67b0bca7ce14154c5f1a3d5451084cffe46e8bdee90c4b5f0ae41d6fea  sharded-85.tsv
1406a2eb79be448819503b2fb11f58c55a0749accc28501ea3294d5c73b29bfc  parallel-veto85.json
```

## Reproduction

Use [the width-85 replay files](./collatz-width85-certificate/) and keep the individual width-84 shards and words in `../inverse84`. Run `python3 frontier85.py`, then `python3 persistent85.py`, which resumes only after the last complete ordered row and checks any overlapping copies before merging. The old shard sizes select split depths 8, 6, 4 or 0 only. Each refinement retains both binary children except when the same necessary ternary condition kills one; selecting the split depth cannot change the coverage. The underlying arithmetic gates are the existing [shared residue bank](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) and width-84 replay. Compare the generated roster with the complete output roster and use the published verifier or `g++ -O3 -std=c++17 validate-native85.cpp -o validate-native85 && ./validate-native85 < sharded-85.tsv` for the independent arithmetic check.

Run `bash resume-linked85.sh` to make eight contiguous line chunks, run the linked sieve, merge classifications, and assert the exact full record count. To cross-check, run `node vetoReportFast.cjs` on the same chunks and merge in the same order. The two filters agreed on the entire census, and the native and Python replays supply separate coefficient checks.
