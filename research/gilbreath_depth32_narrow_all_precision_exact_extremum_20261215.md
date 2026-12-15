# Depth 32: exact all-precision carry minimizers for two, three or four starts

The [general mod-4 theorem](https://github.com/eliottcassidy2000/math/blob/6a79d9dc3620b5009950239853e67309ccfe3484/research/gilbreath_mod4_carry_bank_interval_isoperimetry_20261215.md) puts consecutive starts first at the lowest correction precision. The [wide-strip theorem](https://github.com/eliottcassidy2000/math/blob/a7992b113c3f315cc47b63b06acfe452fdfd92b3/research/gilbreath_wide_strip_all_precision_isoperimetry_20261215.md) handles arbitrary precision for at least half the depth, and asymptotically high precision for narrower widths. Here an exhaustive clipped-gap certificate gives the *exact* narrow extremum for every precision at depth 32 and widths 2, 3 and 4. The [arbitrary-width histogram](https://github.com/eliottcassidy2000/math/blob/0ed26c99ad473da83754d5afdf1b82760a12c461/research/heraclitus_gilbreath_arbitrary_width_carry_histogram_digit_dp_20261215.md) independently gives the three-start consecutive control.

Let K_t(u) be the offsets v in [0,u] with v₂(binomial(u,v))≤t. For modulus 2^s, the named correction-bit cost of A is Σ_{t=0}^{s−2}Σ_{u=0}^{31}|A+K_t(u)|, as in the [all-borrow theorem](https://github.com/eliottcassidy2000/math/blob/67f0cd6a4458e6e1bed5a1952b52b14e414992e9/research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md). Top-row reads are not included. This is a position-and-precision accounting result, not a distribution theorem about the corrections on actual primes.

## Finite reduction and result

1. Translate the first start to zero. Any consecutive gap g≥32 can be replaced by 32, translating the entire tail of the start list. Across that gap the translated offset supports from the left and right are disjoint on every row, since u≤31. They remain disjoint after clipping. Both side counts are unchanged separately, so every precision cost is unchanged, and clipping does not create an interval or a one-hole pattern. Thus the complete finite search has 32^(m−1) candidates for m starts.
2. The replay checks every gap word in {1,…,32}^(m−1). It forms each K_t(u) independently by the binary digit-sum valuation, then computes unions as integer bitsets.
3. For t≥4 all offsets are allowed. For sorted starts with gaps g_i, at row u the excess over the interval is Σ_i(min(g_i,u+1)−1), by taking the extra coverage contributed by each successive translate of [0,u]. Any noninterval therefore costs at least 31 more bits per subsequent layer. A start list with precisely one gap of length two and all others of length one realizes equality on each subsequent layer.

Columns below correspond to s=2,3,4,5,6 (moduli 4,8,16,32,64). **Gap** is the cost of the cheapest noninterval minus the interval minimum.

| Starts | Gap words checked | Interval cost | Exact gap |
|---:|---:|---|---|
| 2 | 32 | 365, 832, 1365, 1925, 2485 | 1, 17, 33, 49, 80 |
| 3 | 1024 | 447, 984, 1567, 2159, 2751 | 3, 29, 63, 113, 151 |
| 4 | 32768 | 516, 1110, 1734, 2358, 2982 | 6, 34, 55, 85, 116 |

For each row and s>6, the interval cost grows by (s−6) times the full address count 560, 592 or 624, respectively; the exact gap grows by 31(s−6), because the runners-up at s=6 each have only a single one-site hole. Thus intervals are uniquely optimal at **every** precision in these three narrow cases.

The runner-up topology changes. For width three, the stride-two triple (0,2,4) is the only runner through mod 32; from mod 64 onward the runners are (0,1,3) and its reflection. For width four, stride two is runner at mod 4 only; from mod 8 onward one hole near an end is best, with runners (0,1,2,4) and its reflection.

[Replay on Node.js](https://github.com/eliottcassidy2000/math/blob/f4a336b3b042bf4b72ca7a83011fee03d5557383/experiments/gilbreath_all_precision_four_start_exact_extremum.js). The clipping reduction works for arbitrary numbers of starts and depths, but this enumeration covers only the stated widths and depth. It does not settle the prime wall.
