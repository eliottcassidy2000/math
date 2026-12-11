# The first regular-clock defect shell is a Lucas number minus n

2026-12-11. Uses [Hadamard's exact circular stability ledger](hadamard_regular_tournament_certificate_exact_circular_stability_20261211.md) and the [Euler certificate minimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797001306008689). Counts every regular tournament with defect one in a *fixed marked order*, not the isomorphism classes whose own best order has defect one.

Fix odd n=2r+1 and the consecutive-step tournament C on the marked clock. For a regular T, let E be the number of backward arcs in the marked linear order minus r(r+1)/2. Then
```
#{T:E=1}=Lucas_n−n.
```
The exact contribution from an odd changed-cycle length k=2j+1≥3 is
```
(n/k) binom(r+j,2j),   j=1,...,r.
```
This supplies a complete generative rule: choose k, choose k nonnegative gap deficits summing to (n−k)/2, and periodically read the corresponding forward steps in C. Reverse that directed cycle. Quotient only by the k possible starting points.

## Why the gap list is sufficient

The edges differing between C and T, oriented as in C, are balanced at every vertex. Decompose this digraph into directed cycles. Each arc has clockwise step ℓ∈{1,...,r}, positive cost n−2ℓ, and the costs sum to nE by Hadamard's winding identity. On any directed closed walk the sum of steps is a multiple of n, so its own total cost is a positive multiple of n. At E=1 there can be just one cycle, and its length k is odd because all edge costs are odd and n is odd.

Writing each ℓ=r−a, its cost is 2a+1. A directed k-cycle of total cost n therefore has sum a=(n−k)/2. Conversely take any such list. Because k≥3, each a≤(n−k)/2≤r−1, so all ℓ are legal. Their sum is (k−1)n/2, so the walk closes. If it repeated a vertex before closing, it would split into two nonempty closed walks of positive cost divisible by n, impossible because the total is n. Thus every list produces a simple directed cycle. Distinct cycles yield distinct reversed edge sets. There are n choices of starting vertex, binom((n−k)/2+k−1,k−1) lists, and k marked starts per simple cycle. This proves the exact contribution without any rejection of repeated vertices.

Set s=(n−k)/2. The coefficient becomes n/(n−s) binom(n−s,s), the count of s disjoint dimers on a labeled n-cycle: count a cycle matching with one unmatched-or-dimer block marked, or distinguish whether the opening edge is occupied. Summing over s=0,...,r gives the Lucas number L_n, by the standard split into path matchings (equivalently L_n=F_(n−1)+F_(n+1)). The excluded k=1 term s=r contributes n. Direct first shell sizes at n=3,5,7,9,11 are 1,6,22,67,188.

At n=5 this decomposes into five triangle repairs and one full five-clock repair. This is a literal Fibonacci/Lucas count coming from the whole marked first-defect shell, not an identification with a conjectural Zeckendorf encoding of arbitrary score fibers.
