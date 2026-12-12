# All-partial order-87 banks attain the run-bound slope

At nine-site bursts and required distance three, consider the all-live profile in which all sixteen segments are partial. Use the two physical lanes of marks as a single cycle of length 32m; no address and its translate by 16m may both be marked. A valid all-partial bank costs 64m-2M for M marks.

The local conflict condition in this profile is especially simple: no opposite-parity marks can be at cyclic distance at most eight, and no two marks exactly eight apart can coexist. Indeed any pair of different parity belongs to an even–odd route pair, as do the opposite residues in a single route. Conversely no other pair can share an even–odd route pair in a window. All-partial legality is just the absence of those pair conflicts; there are no triple constraints in this profile.

## Packing upper bound

If both parities occur, split the marked cycle into maximal same-parity runs. For a run of k=4a+b marks with 1<=b<=4, its span is at least 16a+2(b-1): in any sixteen consecutive sites there are only eight sites of the run's parity, paired four ways by opposition at distance eight. The gap to the following run is at least nine. The total charged to the run is therefore at least 16a+2b+7 >= (15/4)k. A monochromatic cycle is even sparser by averaging the sixteen-site windows. Thus M<=128m/15 and the cost is at least 704m/15.

## Construction that reaches this slope on every column sequence

On the ordinary interval of first-lane addresses [0,16m), use the mark residues 0,2,4,6 mod 15. On the ordinary second lane use their translate by one in the *underlying* address, namely 1,3,5,7 mod 15. Disjoint residue sets forbid any antipodal collision irrespective of m. In each lane separately these are runs of four, with successive differences 2,2,2,9. The gap of nine separates opposite parity runs, and within each run the span is six. No forbidden pair occurs locally. Erase the first and last eight sites of each lane to make both physical seams safe. This removes only a constant number of marks and each segment actually contains vulnerable marks for sufficiently large m, since 16 is invertible modulo 15.

The minimum all-partial cost is consequently (704/15)m+O(1), with no assumption on m mod 15. The number 15 is the shortest per-run cost attaining equality in the local charging argument. Separate phase shifts in the two lanes make that period compatible with the antipodal constraint. In particular the all-partial profile is strictly worse in the slope than the one-degraded-segment template of slope 46. This does not determine the unrestricted mixed-profile slope.
