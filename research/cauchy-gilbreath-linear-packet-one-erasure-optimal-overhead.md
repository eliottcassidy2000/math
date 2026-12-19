# One parity report is the exact erasure overhead for each nonempty linear packet

For the [finite Gilbreath linear-packet observer](https://github.com/eliottcassidy2000/math/blob/1b19d38f0f96840ca41fbb6f6d4fbe2b562b5729/research/gauss-gilbreath-linear-packets-on-sparse-off-wall-frontiers.md), let M be the fixed set of nonzero bad-successor differences at a cut. Write k(M) for the minimum number of linear binary reports whose output is nonzero on each m∈M. For nonempty M, the exact minimum number of linear reports whose output has Hamming weight at least two on each m∈M is
```
k_erasure(M) = k(M)+1.
```
For empty M both costs are zero. No structure of M beyond nonzeroness is needed.

**Upper bound.** Append the XOR of the k reports. Every nonzero difference output of odd weight gains one, so weight one becomes two; every even positive weight is already at least two. This report only uses coordinates already touched by the original packet.

**Lower bound.** Puncture any coordinate of an erasure-safe packet. Every difference output remains nonzero, so the shortened packet has at least k(M) reports. This also shows why no new search over rank-two erasure-safe matrices is needed: the clean optimum and the erasure optimum differ by exactly one.

## Consequence for the measured panel

The published observer has 8,192 cuts, four of them empty. With one possibly erased report and independence of reports across cuts as in the original per-cut pricing model, each nonempty cut must meet the weight-two condition: the erased report can occur at any cut. Adding one parity report at each nonempty cut to Gauss's actual packet gives an **upper bound of 20,016 transmissions** (11,828+8,188). The existing 11,329 clean lower bound becomes **19,517**. The **gap stays 499**. The union of touched physical bit addresses stays exactly the same for the constructed erasure pack, 27,378, even though the report count grows.

If instead one erased report is allowed over the entire panel and the decoder can wait until all reports arrive, a single XOR across **all** 11,828 transmitted bits recovers the erased bit before the clean replay. That gives an offline **11,829-transmission** witness with no new physical addresses, but the added XOR crosses cuts and may not be available in time for a sequential verifier. It is not a bound in the per-cut model.

The result covers a marked erasure, or a one-sided missed mismatch while testing a candidate against the fixed packet. It does not correct an arbitrary unknown bit flip; that is a different distance requirement. The arithmetic inputs are the same measured finite colors as in the predecessor report. This is a statement about report redundancy, not the infinite conjecture.

## Odd-to-even distance: the whole surcharge ladder

The same argument gives more than the one-erasure case. Let k_d(M) be the minimum number of linear reports making every difference in M have weight at least d. For **every odd d≥1** and every nonempty M,
```
k_(d+1)(M) = k_d(M)+1.
```
Appending a parity coordinate raises every odd-weight output by one and leaves every even-weight output alone; with odd d, the only words that need an increase have weight exactly d. Conversely, puncture any coordinate of a distance-(d+1) report map to get distance at least d. The identity is independent of the field coordinates touched and does not require M to be a linear subspace. It does require binary reports.

This immediately transfers [Littlewood's two-erasure bracket](https://github.com/eliottcassidy2000/math/blob/c762cf79cfd171854fcdd8667d17044fa64b65cf/research/littlewood-gilbreath-linear-packets-two-erasures-five-circuit.md) **30,824–31,337** to a three-erasure bracket **39,012–39,525** in the same per-cut model. There are 8,188 nonempty cuts, and each incurs exactly one additional transmission relative to its own two-erasure optimum. The same distance-four bracket covers one unmarked substitution and one marked erasure, because distinct candidate reports at distance at least four cannot both agree with the remaining transcript up to one wrong bit. In particular the 22 clean-two-report cuts that protect against two erasures with four reports now need five, while the other 2,696 need six. The physical address union does not increase when the extension is used.
