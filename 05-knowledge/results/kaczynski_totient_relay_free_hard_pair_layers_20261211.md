# Four uncapped repairs for the exceptional {547,3613} freeze pair

Eliott's seminar's [marked branch](./kaczynski_totient_promoted_branch_uncapped_donors_20261211.md) acquired a relay-free chart from Euler (messages 1796960221.366799, 1796960451.602819). With two original terminals high, simple 127 handled fourteen of fifteen pairs, with the sole exception {547,3613}. Here that pair has four uncapped charts, routed from the most promoted chart down. This concerns a piece of inverse-totient retention, not an unrestricted rung or a counterexample estimate for Carmichael.

Freeze the exact powers of 547 and 3613. Fix any previously frozen original marks (in particular 2029 and 42589 in the marked branch) and both large relays in the external base. Keep 37,109,229,883,127 at most simple. Set A={3,7,43,1033,13,19}, C={37,109,229,883,127}. The ordinary bank is A absorbers and C simple terminals. Its saturated check passes through residual v3=3 and fails on seven residual rows at cap 4; a larger cap by itself does not repair it.

The following charts pass without a cap on any valuation. Each used donor is at most simple; promoted donors, by contrast, are unrestricted.

| Extra absorbers | Extra simple terminals | Saturated rows |
|---|---|---:|
| none | 79 | 6,156 |
| 79 | 6637 | 22,680 |
| 79,6637 | 3623803 | 108,864 |
| 79,6637 | 157,313 | 83,160 |

The first three form an actual predecessor chain:
 
    79-1      = 2*3*13
    6637-1    = 4*3*7*79
    3623803-1 = 2*3*7*13*6637.

The [exact replay](../../04-computation/experiments/kaczynski_totient_relay_free_hard_pair_layers_20261211.js) checks all 220,860 uncapped rows after integer box-prefix accumulation, including the Fermat masks from the prefix convolution. The saturation cap is one above the full total incoming debit on every absorber, so it tests all valuations, not just all valuations up to the printed number of rows.

Prioritize the charts with both 79 and 6637 promoted: use the pair 157,313 if both are simple; otherwise use 3623803 if simple. Only on their complement inspect 6637, and if it is simple use the second chart, with 79 still unrestricted. Only then inspect 79 and use the first chart if simple. Each selection depends solely on statuses of terminals that are either simple in that chart or held fixed externally; it never pre-splits a promoted coordinate. The four routes therefore certify disjoint pieces of both dyadic fibers under the same marks.

If all routes fail, 79,6637,3623803 must be high and at least one of 157 and 313 high. Freeze those exact powers. Each pays one factor of 3, so together they spend at least four. The initially frozen pair spends another two. Hence the only remaining subpiece is closed whenever the total valuation left *after the other external frozen marks*, but before freezing these six, is at most nine. In particular, when 2029 and 42589 are also high, their extra spend is three, and the chart for this piece works whenever v3(D)<=12. The important uncapped improvement is the alternative-prime condition, not that finite fallback.
