# One silent interval error at row 80: 25 adaptive attempts with rereads

The [24-cut row-80 circulant fixture](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md) yields a sharp new adaptive budget. For **one wrong interval answer and e announced erasures**, when intervals may be reread, exactly **25+e attempts** are necessary and sufficient to certify the actual row. This is a fixed-fixture result on the first 262,144 half-gaps with the full 47-wheel. The fixed distinct budget for one wrong without erasures is 36; the 15-attempt result for one announced erasure alone is a different fault model.

## Adaptive upper bound

Query the 24 cycle edges between the named cuts, obtaining one unerased response per edge (retry an announced erasure). Say that an answer is negative when it disagrees with its reference residue. Every bad tape has at least two truthful negatives, by cut connectivity and the two signs. If there are no reported negatives, accept; if there are at least two, reject. With exactly one negative, reread that edge once, retrying an erasure. Accept precisely if the reread is positive.

The reference has at most one negative and that uses its only error, so it accepts. A bad tape reaching the reread has exactly two truthful negatives, one of which is the reported negative: at least two truthful negatives cannot be turned into a single negative by one lie in any other way. The other negative was suppressed by the lie, so the reread must be truthful and negative. Budget 24+1+e.

## Lower bound even for exact subtotal answers

Use the same 24 bad witnesses, whose cut-displacement supports are pairwise disjoint. Each queried interval has only two endpoints, and distinguishes the reference from at most two witnesses. Suppose a strategy uses at most 24+e attempts; pad shorter branches with irrelevant queries if necessary. Erase the first e attempts, then give 23 honest reference answers. There have now been at most 46 distinguishing incidences; some witness differs from those 23 reference answers at most once. Give that witness's answer to the final query. The transcript is consistent with the reference using at most one lie (the last answer), and with the bad witness using at most one lie (one of the first 23). This is impossible for any correct decision rule. Exact sums cannot avoid the ambiguity.

The lower bound does not assume rereads. The upper bound uses at most one unerased reread, namely at the sole negative edge. Distinct intervals under one silent error may require more.
