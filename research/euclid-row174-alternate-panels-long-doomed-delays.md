# Every long-wait layer clears row 174 on the three replacement panels

The [optimal original eight-prime panel](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) has a complete zero-lookahead proof through 8,388,608 half-gaps. The [three replacements](https://github.com/eliottcassidy2000/math/blob/4395027959571dbb2a5ce293f6e65ea9a12efdc3/research/euler-row174-eight-prime-ceiling-four-possible-panels.md) share six prime tests and replace either the 13 slot, the 7 slot, or both. Here I replayed **every prefix layer where a doomed endpoint can survive for 16 or more additional bands**, for each replacement separately. At all the selected prefixes, the right-ending row-174 cell is binary at zero lookahead even with all open paths retained.

| 13 slot | 7 slot | Maximum elimination delay | Layers replayed |
|---:|---:|---:|---:|
| 13 | 2003 | 31 | 2482 |
| 17 | 7 | 21 | 140 |
| 17 | 2003 | 35 | 3798 |

This extends the [regional zero-lookahead checks](https://github.com/eliottcassidy2000/math/blob/6399ef4edb7641f299156f41f8eb3b542117e96e/research/gauss-row174-four-optimal-panels-two-seams-zero-delay.md) to all high-delay layers, not merely the extrema or the two seams. It does **not** certify the replacements globally. If their final-prefix binary rows are proved independently, the result then gives a common **15-band** bound on sufficient lookahead. It does not make 15 a lower bound: a bad online state could still be absent altogether, as for the original panel.

## Replay procedure

1. Generate the original bands once with `fixture(8388608)` in [Shannon's final-prefix source](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md).
2. For each panel, run the [backward lifespan algorithm](https://github.com/eliottcassidy2000/abstract-structures/blob/b6e32568931664f66aa459cd9ab5e7f68ba6138d/abstract-concepts/gilbreath-row174-exact-wheel-latency.md) on the endpoint masks `m,mn`. In the backward loop, record `t` in list `H[w]` when the maximum doomed delay `w>=16`. The final forward mask is singleton; all three panels force the final endpoint separately. See [Littlewood's independent delay census](https://github.com/eliottcassidy2000/math/blob/39e5acd42fade06559d4f623373dfa4811d7cbb6/research/littlewood-row174-four-optimal-panel-endpoint-latencies.md).
3. Restart `onlineTail(Q,t,t-1,174)` for every recorded t; share the fixture across runs and replace its repeated singleton scan by `while(m[T]!==1)T--; return [T,mn[T]]`. Require `provisional===174` at each restart. This reconstructs the left collar from the previous reachable singleton, retains all open histories through the tested prefix, and reads no future band.
4. The exact histograms (index zero below corresponds to delay 16) are:
```
13/2003: [799,526,361,242,176,121,92,54,38,26,16,14,10,5,1,1]
17/7: [60,38,21,11,6,4]
17/2003: [1143,803,560,382,277,187,125,85,67,52,36,27,17,12,9,7,4,3,1,1]
```

As separate fixed-prefix controls, I also used `fixedTail` with the same singleton lookup at three spans for every replacement: appends after 5,417,100 through 5,419,000; after 6,956,950 through 6,958,750; and after 8,387,600 through 8,388,608. All three upper endpoints were reachable singleton layers for each panel. The final-extendible replay on those spans had no bad cells or cylinders (819,192 exact cell requests per panel). This auxiliary check is not a claim of online validity at all the stops in those spans.
