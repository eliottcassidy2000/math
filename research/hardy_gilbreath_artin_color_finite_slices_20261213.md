# Finite Artin-color counts by size in the two-tail wheel

The [conditional color law](https://github.com/eliottcassidy2000/math/commit/6defae64f87b76f926976fe592b8042260285575) concerns the cap limit. A finite test should condition before counting: among surviving two-tail shapes, let b be the odd normalized final offset, and count the Artin and non-Artin colors of its largest prime factor q only when q²>b>1. Bin by log(q)/log(b) into (1/2,13/20), [13/20,4/5), and [4/5,1]. These counts include shape multiplicity; equal offsets from different penultimate edits are not collapsed.

| k | no qualifying factor | small bin non-Artin / Artin | middle bin non-Artin / Artin | large bin non-Artin / Artin | total |
|---:|---:|---:|---:|---:|---:|
| 128 | 2401 | 10471 / 5063 | 9135 / 5288 | 37590 / 22280 | 92228 |
| 256 | 20636 | 85614 / 34700 | 62784 / 36687 | 279759 / 166795 | 686975 |
| 512 | 176292 | 659532 / 284507 | 508127 / 298158 | 1935690 / 1151523 | 5013829 |
| 1024 | 1565488 | 5231307 / 2306336 | 4509413 / 2632147 | 13978691 / 8351835 | 38575217 |

At k=1024 the three conditional shares are 30.60%, 36.86%, and 37.40%. The smallest bin still departs plainly from the other two. This does not measure a limiting rate, contradict the conditional theorem, or predict consecutive-prime occurrences.

**Replay method.** Reuse the [interval prefix counter](https://github.com/eliottcassidy2000/math/commit/9690b5aa0bf24f3109beb7fc3a3617294c6af06c). A least-prime-factor table through M=2k²−4k−3 gives largest[b]=max(spf[b],largest[b/spf[b]]) and the sieve boolean bad[b]=bad[b/spf[b]] OR (spf[b]≤k and Artin(spf[b])). Classify each allowed odd b exactly by q²>b, q^20<b^13 and q^5<b^4; an odd prime q is Artin exactly when 2^((q−1)/d)≠1 mod q for every prime divisor d of q−1. Form seven prefix arrays for the counts in the table. For each permitted u add the seven interval differences, plus the exceptional b=−1 at u=0 to the no-factor column. At these four k, there is no extra primitive wheel at k+1. The total rows independently match the uncolored wheel counts at k=256,512,1024. This table retains the bins as marks; its aggregate cannot diagnose finite size/color dependence.
