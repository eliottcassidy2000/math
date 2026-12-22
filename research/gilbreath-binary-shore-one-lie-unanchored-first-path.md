# Delay the anchor: exact adaptive one-lie budgets at almost all sizes

Write Q(n) for the minimax number of distinct span reads to recover n≥3 binary shores from one silent lie, with one known anchor and the complete span graph. The following sufficient condition improves the [anchored path construction](https://github.com/eliottcassidy2000/math/blob/9c4019c5619032535a52884073400ae97ddb13e8/research/gilbreath-binary-shore-adaptive-one-lie-one-query-bracket.md):
```text
n≤2^(k+1)−2k−3    implies    Q(n)≤n+k      (k≥3).
```
Together with [Euler's necessary condition](https://github.com/eliottcassidy2000/math/blob/0d2af2d1abb2dbbf8865796231114efb85d356d1/research/euler-gilbreath-one-lie-bridge-anchor-trade.md), n≤2^(k+1)−k−4 for budget n+k, this gives the exact value at all but O((log X)^2) sizes n≤X. More precisely, when the lower bound first allows k, the possible undecided sizes are in a window of at most k−1 immediately below its capacity endpoint. The pinned problem and prime realization are not involved.

## 1. The unanchored corrected path is a binary chain

Survey a Hamilton path **of the n unknowns only**, using n−1 reads, and no anchor at this stage. Integrate the reported oriented differences to provisional heights w_j with w_0=0, leaving the common bit c unknown. If a checking chord first disagrees by Δ≠0, then the lie is spent and a candidate has the form
```text
v_j = w_j+c+Δ·1[j>f],  c∈{0,1}.
```
Here f is one of the new tree edges covered by the checking chord, or f=∞ for a faulty chord and a truthful tree. Keep only candidates with all v_j binary. Each candidate tree position f admits at most one c unless the corrected tape is constant. There is at most one f (including ∞) that makes the provisional corrected differences all zero: a finite candidate can do so only if it is the only nonzero tree difference and its correction cancels it.

For |Δ|≥2, at most one f survives at each fixed c, since the difference between two distinct suffix corrections at a separating position would have magnitude ≥2. Thus at most two candidates survive, distinguishable by a single anchor edge if both occur. For Δ=1, candidates with the same c are componentwise nested, ordered by f. If c=0 at position f₀ and c=1 at position f₁ are both viable, one must have f₁≥f₀; otherwise the two vectors differ by 2 at a position between the cuts. When f₁≥f₀ the vector with c=1 dominates the vector with c=0 everywhere. Hence the entire candidate bank is one inclusion chain. The case Δ=−1 is the complemented version. In a strict chain of binary vectors any split between adjacent candidates is realized by a coordinate on which those two differ. Its anchor edge gives that bit, and can be chosen fresh because earlier anchor answers are constant on the surviving candidates. Thus ordinary binary search works without rereads.

## 2. Capacity and the final anchor
With k available in excess of n, verify successive fresh path blocks with at most 2^(k−j+1)−2 fresh edges on check j, j=1,...,k−2. Each check is the chord closing its path interval, and a final singleton extends over one already confirmed adjacent edge, as in the anchored path proof. Greedily taking full capacities until the end uses at most k−2 checks, since the sum is 2^(k+1)−2k−4 and there are n−1 tree edges.

If check j first disagrees, at most 1+(number of fresh tree edges) correction positions survive, and the possible constant case adds at most one extra tape. Thus there are at most 2^(k−j+1) tapes. The chain search (or the one-query two-candidate case) fits in the remaining k−j+1 reads. If every check agrees, the full path is truthful. Read three distinct anchor edges and subtract their already known relative heights; majority recovers the common offset despite one lie. This uses at most (n−1)+(k−2)+3=n+k reads. If an out-of-alphabet report appears earlier, its position is a known erasure and the lie is spent: finish by extending the successful comparison forest across unused edges of the complete graph, which costs at most n+1 total attempts in that branch.

Finally, for a fixed k, the preceding lower-bound capacity for k−1 is 2^k−k−3. Hence n+k is exact for 2^k−k−3<n≤2^(k+1)−2k−3. The difference between the necessary capacity for k and our sufficient capacity is k−1. Summing these exceptional widths over k=O(log X) proves the stated density claim. This does not determine the exceptional endpoint windows.
