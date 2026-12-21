# Cheaper raw parity banks at longer lookback: lanes 8, 16 and 32

Extend the [one-lane decimation replay](shannon-gilbreath-meet-closed-decimated-driver-banks.md) on the same 1,048,576 half-gaps through prime 16,290,089. Keep the supplied cap 77 and binary reset at row 146. For each width L, read the single whole-block lane, offsets L−1,2L−1,... behind a marked endpoint, and apply the high-index Pascal transform to those reads. Starting with the first complete block at index ceil(146/L), count block parities equal to one. Once 76 have occurred, the integer fold has enough odd binary drivers to reach {0,1}. This is a lower count of true ones because the blocks are disjoint.

An exact finite scan up to 330 lane bits at each endpoint gives:

```
L     first block    maximum bits    first maximum endpoint   last unverified   max lookback
8          19             246                 686212                1597              1968
16         10             233                 319434                3028              3728
32          5             226                 803590                6323              7232
```

The previous width-four bank used 261 reads and lookback 1044, covering endpoints from 840. The new width-32 bank saves 35 named raw parity reads at each endpoint in the worst-case budget, at the cost of a much longer lookback and a later first universally covered endpoint. The earlier short banks cover that initial range. A scan that stops at the first success is sound because each intermediate high-index Pascal output depends only on the lane bits already read, not later raw values.

Replay: replace the widths [2,4] in the linked source algorithm by [8,16,32] and its scan stop 400 by 330. For each residue lane evolve its actual tape by in-place XOR differences, updating hit counts only for complete blocks after reset. Neither one-lane inference nor this replay invents new magnitudes, but neither proves the supplied reset or uniformly positive driver counts on longer prime prefixes. This result is a finite read/lookback tradeoff, not a claim these widths optimize all possible lane subsets.
