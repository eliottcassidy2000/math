# The cap-three one-parity fiber: exact maximum, not just a growing example

Extend [Riemann's two-choice three-site block](https://github.com/eliottcassidy2000/math/blob/b8aa44fd4218ca84be87c47134dc15e0c86004f2/research/riemann-gilbreath-first-cooling-one-parity-exponential-fibers.md). Restrict old synthetic fronts to n entries in {2,3}, so every site is hot. Reveal the first-cooling location for **every positive odd** hypothetical append h, with “none” also observable. The largest fiber has asymptotic log₂ size (2/5)n+O(1), even after fixing the histogram. This is sharp on this alphabet, not a theorem about consecutive-prime inputs.

## Exactly what the reports reveal

Let Sᵢ be the old prefix sum through i, and Rᵢ the largest odd integer ≤Sᵢ+1. For every odd h≥3, the report is the first i with h≤Rᵢ. Up to that i the values are the linear values h−Sⱼ and, immediately before i, the value is at least 2 (also when i=0). With xᵢ in {2,3}, being at least 2 and at most xᵢ+1 suffices to cool. For h=1 the first entry 2 cools immediately, while 3 leaves 2 and cools at the next site if there is one. Each Rᵢ is at least 3 and is attained at i, by the last-input law. Thus the observations are exactly the first entry and the Rᵢ sequence.

Write bᵢ=Rᵢ−Sᵢ∈{0,1}, so b₀ is fixed by the first entry. For i≥1 each increment Dᵢ=Rᵢ−Rᵢ₋₁ is either 2 or 4. Since xᵢ=Dᵢ+bᵢ₋₁−bᵢ, a 2 increment allows 00,10,11 on the b bits; a 4 increment forces 01. Therefore a completed run of L twos before the next four, starting at bit 1, has exactly L choices (the position of the unique drop). Its length is L+1 sites including the reset; it contains exactly two heights of 3, regardless of choice. A terminal run of t twos starting at 1 contributes t+1 possibilities, or max(1,t) if the histogram is fixed and we maximize over that histogram. If the first entry is 3, then b₀=0 and no choices are created before the first reset. It never increases the maximum: choose first entry 2 and use the optimal bank on the available suffix.

## Exact recurrence and extremal packets

For m=n−1, the largest unrestricted fiber F(m) and largest fixed-histogram fiber G(m) satisfy
- F(0)=G(0)=1;
- F(m)=max(m+1, max_(1≤L<m) L F(m−L−1));
- G(m)=max(max(1,m), max_(1≤L<m) L G(m−L−1)).

Both have order 4^(m/5). For the upper bound, L⁵≤4^(L+1) for every integer L≥1 (check up to 4, then the ratio at L+1 grows by less than 4), and (t+1)/4^(t/5) is bounded. For the lower bound use runs of four twos followed by a reset, each of which gives four height packets: exactly one 3 in the first four slots and a final 3, with all other slots 2. Concatenate after a fixed initial height 2 and use any prescribed residual string of 2s. All these choices have the same histogram, and every completed packet ends on the same odd-input clock. Thus the maximal asymptotic lost information per site is 2/5 of a bit, compared with the earlier two-choice packet's 1/3.

Exhaustive replay over all 65,534 fronts through length 15 checks both recurrences. Table (n, F(n−1), G(n−1)): [[1,1,1],[2,2,1],[3,3,2],[4,4,3],[5,5,4],[6,6,5],[7,9,6],[8,12,9],[9,16,12],[10,20,16],[11,27,20],[12,36,27],[13,48,36],[14,64,48],[15,81,64]].
