# One erased interior mark: 20 fixed sites or 11 adaptive attempts

Use the [100-panel interior-composite-mark model](https://github.com/eliottcassidy2000/math/blob/3f525a72791960e6b2db6cd7d06f4011a81ccea8/research/fermat-gilbreath-hundred-panels-interior-composite-marks.md). A report includes the named strict interior-position mark and any requested subset of the site's actual positive odd-prime divisor receipts, but not its displayed absolute address. One announced whole-site erasure removes both kinds of information. No site may be retried. This is a finite offline-bank certificate, not an assertion about asymptotic prime adjacency.

**Results.** A fixed bank requires exactly 20 distinct sites. An adaptive bank requires exactly 11 attempts in the worst case; at that attempt count its sharp largest factor is 73, and its sharp worst-case number of attempted divisor receipts is nine, even if no cap on factor size is imposed. An attempted divisor receipt is charged even when the site fails. The fixed 18, adaptive 10 in the prime-site model are different results; the strict gap mark trades more physical sites for fewer divisor receipts.

## The exact overlap graph

Write A=435591, B=435705, C=435643, D=435689, E=435693. No single interior site certifies both overlapping panels. The full two-site replay gives exactly three certifying edges:
```
edge    minimum receipt count    minimum cap    witness at both
AB      4                        73             (17,73); (3,31)
CD      4                        47             (13,31,47); (19)
CE      5                        47             (13,31,47); (3,17)
```
Every certification of CE needs at least three receipts at C. To replay all assertions, in the pinned source insert `options:opts,` as the first property of `run`'s returned object. Group `run(G,O,true).options` by `xs`; minimize `cost` and `max` on each group and the first length of `f` on CE. This enumerates all subsets of actual factors, including larger ones, so conclusions do not assume a priori caps.

The eight isolated panels each have two disjoint single-site options. In order of terminal prime, omitting the overlap, the site pairs are
```
185547,185549       position only
360799,360801       position only
407373,407375       position only
790275,790281       each with factor 3
1053613,1053615     position only
1240267,1240269     position only
1301953,1301955     position only
1446705,1446711     each with factor 3
```
Replay: apply the pinned source's `accepts` predicate to the stated singleton bank for each listed pair; equivalently, for each rival c, at its indexed site i test `c[i+1]-c[i] <= x-S[i]`, or when factor 3 is given test whether some `v + S[i]-c[i]` for v in c is divisible by 3. Each listed site passes alone. For the two factor-required panels, the pinned exhaustive sweep finds no position-only singleton.

## Optimality with a lost site

Fixed: each isolated panel needs two sites. The overlap would need a triangle of certifying edges to use only three sites, because any one can be erased. The graph has no triangle. The disjoint edges AB and CD give four sites that suffice. Hence the optimum is 16+4=20.

Adaptive: erasing the first attempt leaves at least ten successful attempts, by the no-erasure site optimum. For an eleven-attempt strategy run each isolated panel on one of its two singletons, reading its spare iff erased. On the overlap, first request C with 13,31,47. If C is erased, use AB. Otherwise request D with 19. If D is erased, use E with 3,17; if it survives CD certifies both. At most one backup is used globally.

For the cap and divisor cost lower bounds, examine the first overlap attempt along a no-erasure transcript, whatever the interleaving with isolated panels. The isolated panels must still get eight successful reports after an overlap erasure, so the overlap has room for at most three attempts. Its first site must have two distinct certifying partners: erase the second overlap attempt on a branch where the first survives. Without two partners, either a successful second site or its post-erasure replacement does not finish within three overlap attempts. More explicitly, even if the no-erasure strategy were to spend three overlap attempts, erase the second or third to force both edges incident to the first (an adaptive third site after erasure may differ from the all-success third site; it is still a distinct partner). On the branch erasing the first site, an edge avoiding it is required. Only C has two partners, and AB is the only edge avoiding C. Thus the cap is at least 73. The first C attempt needs at least three requested receipts to make CE possible; the first-site erasure costs those three attempted receipts and the AB branch needs four more. The eight isolated panels must be certified in one successful attempt each on this branch (there is no other attempt budget), so the two factor-required ones contribute two. The lower bound is nine; the displayed protocol meets it. No factor counts are charged to a bare position mark.

This is an exact comparison of report carriers: the gap lower bound survives when more divisor bits are unavailable, but it is not a substitute for redundancy when the whole marked site is missing.
