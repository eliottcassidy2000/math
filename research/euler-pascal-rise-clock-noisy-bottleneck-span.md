# Locality costs one extra probe at the long rise clock

For the [12-coordinate parity fixture and distance-three requirement](https://github.com/eliottcassidy2000/math/blob/2ab29681c2a6723d45fd8b2b1cce6182d43a3da2/research/gilbreath-pascal-rise-clock-one-error-minimum-eight-probes.md), impose a maximum length on each contiguous interval, in addition to the total span. The sharp results are:

| Max interval length | Fewest probes | Smallest total span |
|---:|---:|---:|
| ≤2 | impossible | impossible |
| 3 | 9 | 18 |
| 4 | 8 | 18 (with nine probes); 19 with eight |

Among banks with maximum length 3 and total span 18 there are four: one with nine probes, two with ten, and one with eleven. With maximum length 4 there is exactly one eight-probe bank, the previously found span-19 bank. Thus the difference between the two optima is not that the longer bank saves an interval by adding very long checks: allowing just a fourth coordinate in one query does it.

**Bottleneck witness.** Removing the terminal toggle changes input parity only at coordinate 12. There are only two distinct intervals of length at most two incident to this terminal coordinate, so the marked tape and that bad tape cannot be separated at distance three even if every eligible interval is read. At max length 3 the three terminal suffixes of lengths 1,2,3 are forced. With max length 4 a bank must contain three out of four such intervals. Branch on the first three and use the [terminal-star triple-coverage search](https://github.com/eliottcassidy2000/math/blob/2ab29681c2a6723d45fd8b2b1cce6182d43a3da2/research/gilbreath-pascal-rise-clock-one-error-minimum-eight-probes.md), restricting E to w≤3 or w≤4 and replacing the three outer loop bounds 12 by S.length. The size-eight counts are 0 and 1 respectively. Fewer than eight are already ruled out without a length cap.

The nine-probe winner at length 3 is
```
[4,4] [9,9] [12,12] [1,2] [3,4] [11,12] [1,3] [2,4] [10,12].
```
It has span 18, [the unrestricted span minimum](https://github.com/eliottcassidy2000/math/blob/3c3b1facf09543a048ffeeb3dfadf0886fc51ebb/research/euler-pascal-rise-clock-distance-three-span-frontier.md). To count its span ties, use that note's capped triple(k,18) enumeration with E filtered to w≤3 and k=6,…,18; the sole nonzero counts occur at sizes 9,10,11 and are 1,2,1. These are fixed banks resisting one silent error or two announced erasures on a binary starting row, not raw-gap or infinite certificates.
