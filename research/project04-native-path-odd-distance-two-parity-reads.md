# Two parity reads repair the odd native path distance

The [even-distance native bank](https://github.com/eliottcassidy2000/math/blob/bd0af861a0d1e6412259a69cd6256b8c7888c36c/research/project04-native-coded-newton-path-all-whole-read-faults.md) uses b copies of every vertex sum of a g-edge path. Alternating light and heavy vertex multiplicities fails at odd distance because the endpoints of an even run can both be light. Instead add a different sort of read: one sum over the odd-indexed edges and one sum over the even-indexed edges.

For h=2f+s+1=2b+1 with b≥1, this gives minimum possible *total* native rank hgd with at most b(g+1)+2 whole-read addresses. The two extra reads use exactly one additional native copy per factor. Their peak cost is ceil(g/2)d, versus 2d for the path-vertex reads. This is not an optimal peak or minimum inventory claim.

## Separation

Compare distinct assignments at a depth where their indicator vectors differ. The resulting edge vector has entries −1,0,1. Each nonzero run of changed edges contributes its two endpoint vertices to the support of the vertex-sum difference. If there are at least three nonzero vertex sums, their replicas distinguish at least 3b≥2b+1 read addresses. Otherwise there are exactly two nonzero vertex sums and just one changed run. Every internal vertex sum vanishes, so the edge signs alternate along that run. The nonempty edge-parity groups in the run are then each constant-sign. At least one of the two additional parity sums is nonzero. This gives the necessary 2b+1 differing addresses, regardless of other depths.

Every edge appears in its 2b endpoint addresses and one parity address. To attain an adversarial distance h in any named-copy construction, each name must appear in at least h addresses, by comparing inputs differing only in that name. Thus total rank hgd is optimal. Whole-read lies and erasures are handled by the ordinary distance criterion; a read reports an entire histogram and its differing value at one depth suffices. This is a local coded register, not a global arithmetic construction.
