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
