# A sharp noisy certificate for a tight lane with many minority cells

Two different tasks are in play. [Euler's shifted tape](gilbreath-shifted-odd-reserve-multiple-wrong-comparisons.md) estimates the reserve left after errors in an already chosen adjacent bank. [Heraclitus's tight two-cell certificate](heraclitus-gilbreath-tight-two-cell-reserve-multiple-lies.md) chooses arbitrary named pair reads to certify a known tape. This note solves an all-size range of the latter problem and gives a linear-in-lanes implementation of the former.

## Exact tight certificate (repeated comparisons allowed)

A lane has exactly t≥2 minority cells and enough majority cells as specified below. To certify reserve at least t with e wrong reports allowed, set q=e+1. For e≥2 and t≤2e+3, the exact minimum with repetitions is
```
t + ceil((t+1)e/2).
```
It suffices to have q+t−1+[(t−1)(q−1) odd] majority cells. For example t=4 and e=2 give nine reports, instead of the twelve from three repeats of each independent opposite-sign pair. This is a certificate after the tape is known, not an adaptive discovery cost.

Let U be the true minority set. For any bad lane orient its minority label to match the true minority label (global complement preserves all reports). Its flip set is S∪F with S⊆U and F in the majority, |F|<|S|. A certificate must give every such cut ≥q edges in its query multigraph.

**Lower bound.** Write I for internal U reports, B for boundary reports, and M for internal majority reports. All singleton cuts imply 2I+B≥tq; the whole U cut implies B≥q. If B≥t−1, choose at most t−1 majority vertices meeting at least t−1 boundary reports (one per report if necessary). Flipping U together with those vertices gives a bad lane, so q≤B−(t−1)+M and 2(I+B+M)≥(t+1)q+t−1. If B<t−1, instead choose all incident majority vertices, at most B of them, cancelling the entire boundary. Then M≥q, and 2(I+B+M)≥tq+B+2M≥(t+3)q≥(t+1)q+t−1 because t≤2q+1. This proves the same bound in the second case.

**Upper bound.** Construct an internal multigraph H with maximum degree at most q, exactly floor((q−1)(t−1)/2) edges, and
```
2 e_H(S) ≤ (q−1)(|S|−1) for every nonempty S.
```
Give each minority vertex q−deg_H(v) private majority leaves, counting each physical leaf once. The cut of S alone has size q|S|−2e_H(S). Adding F to the flip set can remove at most |F| reports (each majority vertex has degree at most one), which leaves ≥q. The number of reads is tq−|E(H)|, attaining the bound.

For odd q use (q−1)/2 copies of a spanning path. For even q≥4 use (q−2)/2 copies of the path and one matching: on a path numbered 1,…,t pair i with i+floor(t/2)+1 for i=1,…,floor((t−1)/2). Any contiguous interval containing a matched edge includes an unmatched middle vertex. So on an interval S the matching contributes at most floor((|S|−1)/2). For noncontiguous S the path has at least two components and loses at least one edge per copy, absorbing the possible extra half of a matching edge. The maximal degree is at most q and the total number of private leaves is the stated sufficient majority size. For t=4,e=2 one simply uses a path of three internal reads and six private-leaf reads.

If the full tape is tight across multiple lanes and reads must be invariant within each lane, the exact budgets add: an adversary lowering a single lane is sufficient to break the total, and any bad total necessarily lowers at least one lane. The formula is not claimed for small e relative to t.

## Distinct comparisons in the same parameter range

For e≥2, e≥t−2, and q=e+1, the exact budget with **no repeated comparison** is
```
max( t+ceil((t+1)e/2), tq−binom(t,2) ).
```
It suffices to have tq−2I* private majority sites, where I* is the smaller of binom(t,2) and floor((q−1)(t−1)/2). The additional lower bound comes from the singleton cuts and I≤binom(t,2). Use the preceding private-leaf construction with |E(H)|=I*, but now choose H simple:
- For q≥t+1 take H=K_t. Then 2e_H(S)=|S|(|S|−1)≤(q−1)(|S|−1).
- For q=t remove a matching of floor(t/2) edges from K_t. The constraint is automatic on proper S; the full-set constraint follows from the number removed.
- For q=t−1 (so t≥4) remove a spanning path of t−1 edges from K_t. The constraint is automatic up through |S|=t−2. For |S|=t−1 at least t−3 path edges remain inside S, which is at least ceil((t−2)/2), the number that must be missing from the clique. The full-set constraint is equality.

So repetitions do not improve the cost for e=t−2,t−1,t in this range, and do improve it for e>t (except the trivial one-minority case, not in the theorem). At t=4,e=6, the optimum is 19 with repeated queries and 22 with distinct queries.

## Adjacent-bank robustness without max-plus convolution

Euler's optimization can process the lanes in order with a global error counter j, rather than tabulating each lane separately and performing a budget convolution. For a lane, keep D_j(σ), the maximum *signed sum accumulated across all completed lanes and the current lane*, with σ its current relative sign. A sign choice is free at the start of a lane; at each later site its sign can stay or change (paying one error). At the end of a lane replace the two states by their maximum at each j and start the next lane with both initial signs available. Starting signs are independent by lane, so the optimization sums the separate absolute values exactly. This gives O(q_cells·e) time and O(e) memory, no L·e² overhead. This still observes parity only, and the budget-optimization input remains the reported tape.

Archive parallels: [the balanced same-order clone cut](https://github.com/eliottcassidy2000/abstract-structures/commit/879153f9a9db607363b9fd5c8fa8b5e318ff2361), [cactus and unicycle transport](https://github.com/eliottcassidy2000/math/commit/9b864f1abaeb141ba9eca54e0c74d9d65cb2f95a), and [cubic singleton-star repair](https://github.com/eliottcassidy2000/math/commit/6f08768cdcab281273a49e0e6a4bd5611f303b9f). None of these parity certificates estimates integer driver heights or settles the prime-2 boundary.
