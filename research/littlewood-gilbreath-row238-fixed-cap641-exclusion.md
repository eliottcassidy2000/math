# Row 238: fixed cap 641 is impossible

The fixed-intercept integer fence needs a new prime at least **643**. Combining with the [cap-727 fixed witness](https://github.com/eliottcassidy2000/abstract-structures/blob/864bc764930f4f77da5da4fbe2d780cd26714d2e/abstract-concepts/gilbreath-row238-integral-fence-switches-683-and-727.md), the fixed bracket is **643–727**. Independently, our tree also excludes rephased cap **607**, agreeing with the [separate seventeen-certificate proof](https://github.com/eliottcassidy2000/math/blob/1a7310428a4772a5a75c9ba7fe521f8ad562e2d7/research/gilbreath-row238-rephased-integral-cap607-exclusion.md). Together with the [cap-677 witness](./hardy-gilbreath-row238-rephased-integer-fence-cap677.md), that gives **613–677 rephased**.

Use the [existing verifier](./littlewood-gilbreath-row238-nine-leaf-integral-cap-cuts.md) with [this expanded certificate JSON](https://github.com/eliottcassidy2000/math/blob/721f74b8cde378a81a06b7b0bf4442218f6afbe0/research/data/littlewood-gilbreath-row238-branch-cuts-607-641.json) instead. Its cases contain the same hole boards, legal residue rules, and exact integer weight encoding as the preceding tree. Each branch asks whether a single prime takes one named residue; each leaf has a separately verified shortfall. The certificate can be replayed independently from the search.

| Mode | Excluded cap | Leaves | Maximum depth | Smallest exact deficit |
| --- | ---: | ---: | ---: | ---: |
| Rephased | 607 | 15 | 5 | 4 |
| Fixed | 641 | 18 | 6 | 7 |

This does not affect the unrestricted paid-count objective or prove that the marked offsets are simultaneously prime. The certificates exclude an integral composite fence for these cutoffs, not every method of establishing actual-prime adjacency.
