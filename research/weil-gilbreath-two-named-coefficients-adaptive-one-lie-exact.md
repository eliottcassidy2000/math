# Two inverse-Pascal coefficients: the exact adaptive one-lie budget

The [shared fixed-bank calculation](https://github.com/eliottcassidy2000/math/blob/0d262a2ec808bdfb035eb9e2f36e1ab057c7580e/research/cauchy-gilbreath-two-inverse-pascal-coordinate-shared-fixed-budget.md) left an adaptive gap of one report at indices 127 and 128. The answer is **130**, with one wrong comparison and no erased reports. In fact the general one-lie problem for two visible target parities has a closed answer.

Give each site a type in F₂² according to whether it belongs to each target. Queries may compare arbitrary two sites within a lane, physical repeats fail independently, and words are arbitrary. Assume the two targets are jointly visible: the XOR of the types in each lane is zero. Pair equal nonzero types within every lane. An odd lane leaves exactly one of each nonzero type, giving one exceptional triple. Write P for the total number of same-type pairs and T for the number of exceptional triples. For nonconstant target and any e≥0 flagged erasures, the optimal adaptive cost for one lie is
```
2P + 3T + 1 + e        if P≥1;
3T + 2 + e             if P=0 (so T≥1).
```
The special case P=0 includes arbitrary auxiliary zero-type sites in each lane. This is a report-fault result; it is not robust to a fault before the parity tape is formed.

## Upper bound: spend the triple syndrome early

Read the three pair reports of each exceptional triple **first**, ignoring erasures. If their XOR is zero, all three are true: at most one wrong report is possible, and one wrong report would have flipped their XOR. If an inconsistency occurs, the one lie has already been spent. Read two now-clean comparisons to resolve that triple, use two comparisons for each later triple, then one per same-type pair. For the j-th triple being inconsistent, the un-erased cost is at most 3j+2+2(T−j)+P≤3T+2+P.

If all triple syndromes are clean, use the [one-coordinate adaptive repetition rule](https://github.com/eliottcassidy2000/abstract-structures/blob/04800ac01d822f92301bbbcbcbda9ab022711024/abstract-concepts/gilbreath-inverse-pascal-coordinate-fixed-adaptive-fault-budget.md) on the P same-type pair values. The rule recovers the individual values using at most 2P+1 un-erased reads, so it also recovers their vector sum, even if the pairs have different membership types. With P≥1 the previous inconsistent-triple bound is no larger than this total. With P=0, a clean finish uses 3T and an inconsistent one at most 3T+2. Adding e counts the possible erased reports.

## Lower bound and the triple-only obstruction

The physical degree lower bound on a truthful prefix yields 2P+3T+1+e. Start with e erasures, then answer honestly until one address before the depth limit. If there have been fewer than 2P+3T honest reports, some participating site has been touched at most once. Flipping that site changes the output vector; follow the alternate world's prediction for the last answer. The original world then explains at most one wrong report at the end, and the altered one explains at most one mismatch in the honest prefix. This is the degree-count specialization of the [graph-based prefix obstruction](./weil-gilbreath-inverse-pascal-graph-joins-and-hypercube-no-repeats.md).

If P=0, suppose a tree could succeed in 3T+1+e reports. Pad any short branch to this depth. On every truthful prefix of exactly 3T reports after the initial erasures, *every participating site must have been touched twice*, by the same adversary. There are 3T participating sites, so all touches in that prefix belong to them and no comparison used a zero-type auxiliary site. Each used lane contains precisely one triple, and inside a triple the only degree-two loopless multigraph on its three vertices is a triangle with the three pairs distinct. Follow any truthful branch to one report before this prefix ends. The next query closes the last triangle, since that is necessary on its honest answer. Now return the **wrong** value. The three reported comparisons in that lane are inconsistent; each of their three possible one-bit repairs defines a different two-bit output for that lane. All other lanes agree across these three worlds. Every world can explain the same transcript with exactly one wrong report, since the adaptive addresses are already fixed by that transcript. One remaining binary answer cannot distinguish the three outputs even if guaranteed truthful. This rules out the shorter depth.

## The 127/128 seam

In the single-lane 256-cell tape, supports for coefficients 127 and 128 are respectively {0,…,127} and {0,128}. There are P=63 same-type pairs and T=1 triple. The fixed optimum with one lie is 194, the adaptive optimum is 130, and with an additional erasure the adaptive optimum is 131. The result does not change the previously proved adjacent-only price (257 adaptive with one lie). It resolves the gap only for report errors after the Pascal transform, not any actual-prime estimate.

The [Petersen adaptive frontier](https://github.com/eliottcassidy2000/math/blob/147c514ee8d0f0a48a20049df19d3218122e7524/research/hardy-petersen-two-local-adaptive-mixed-fault-frontier.md) is a different ten-state problem, but similarly shows why leaving a small inconsistent subsystem until the end can create a branch not captured by global counting. Here the obstruction needs only the three one-bit repairs of the last triangle.
