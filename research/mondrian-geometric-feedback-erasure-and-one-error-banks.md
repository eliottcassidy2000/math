# Feedback improves the nearby Mondrian tile-read budgets

Use the fixed box/contact geometric target and full-side exact reports of the [two contracted cut graphs](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md), not the low-bit model. For every cap from the first live rival (3465) through 5986, if the sharp clean size is k, the sharp adaptive one-erasure size is **k+1**. In fact **every** optimal clean bank admits a one-tile replacement for every tile. At E=5986 this is 10 adaptive versus 12 fixed. With one arbitrary wrong report, the adaptive optimum there is **13–14**, versus 19 fixed. The adaptive wrong-report bound is exact at caps 3465 through 4199 (3 reads through 3959, then 5 through 4199).

## One erasure

Read an optimal clean bank and, if any tile erases, use a replacement outside the bank that makes its deletion a clean bank again. The erasure consumes one read, and placing it first forces at least k clean observations by the definition of k. Every optimal bank was checked for replacement at all 14 positive cut breakpoints (the cut family is constant between them). For example at cap 5986 use
```
bank         6  9 10 11 14 15 16 19 20
replacement  7  8 18 13 22 17 17 21 21
```

## One wrong report

Start with the 12-tile double cover T={6,7,9,10,13,14,15,16,18,20,21,23}. If no report differs from the published target, every rival would need two lies. If at least two differ, reject the target. If exactly tile j differs, a still feasible rival must differ from the target at exactly two tiles of T, including j; it has already spent its error at the other differing tile in T. Pick a minimal geometric cut contained in its discrepancy set. It must meet T at least twice, so it too uses exactly those same two tiles. Hence it suffices to hit the portions outside T of the minimal cuts meeting T twice and containing j. The following audit uses at most two additional distinct exact reads:
```
j      6  7  9    10   13    14    15    16    18    20    21    23
audit  8  8  8,12 8,12 11,17 11,22 17,19 17,19 12,22 19,24 17,24 17,19
```
Since both target and any rival have spent their errors, one audit disagreement rules out the target; all agreements certify it. For a lower bound, the clean transcript must query a double cover of size at least 12. A strategy using only 12 on all transcripts would end that clean path with a newly doubly hit cut. Change the last report to the value at that tile in a fixed one-unit rival realizing that cut. Earlier in the transcript that rival needs only one lie; the target also needs one lie, namely at the last query. Hence 12 adaptive reads cannot suffice. The same lower bound is double-cover size plus one at other caps.

## Replay adapter

In the linked two-cut replay, retain the exact labeled graphs, masks, and critical caps. Generate all clean banks at their minimum size by returning the full set `s` in the successful branch of `optimize`. For each such bank B and j∈B, test that some other clean minimum bank contains B without j. The counts of repairable banks in ascending positive breakpoint order are
```
3,12,6,4,18,80,164,574,1260,1162,3220,1840,7460,5818
```
These equal the clean bank counts. For the wrong-report table, check `optimize(D,2)[0]===12` and, for each j∈T and each d∈D with `pop(d&T)===2 && d&bit(j)`, assert `d & audit[j]` (encode audit sets as tile masks). At the first two live breakpoints the same search yields audits of size one after a minimum double cover.

The archive parallels are [adaptive signed-shell auditing](https://github.com/eliottcassidy2000/math/blob/b30f7dcbefb43de994a0430486882fd55abdb92e/research/krawtchouk-six-fixed-complement-pair-one-error-shell-reads.md#feedback-saves-exactly-one-read-five-adaptive-reads-are-sharp), [cyclic interval erasure jumps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/gilbreath-long-cyclic-interval-pure-erasure-threshold.md), and [geometric area-filtered rivals](https://github.com/eliottcassidy2000/math/blob/ede6a0d82c0d6831cf474df8e6e355b59254f1d1/research/mondrian-24-geometric-nearby-rival-spectra-and-tile-banks.md). The upper/lower gap of one for the top cap remains open in this note.
