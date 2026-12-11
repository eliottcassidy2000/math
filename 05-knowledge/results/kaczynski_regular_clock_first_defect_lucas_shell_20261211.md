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

## Every repair has the same minimal extra height, and a golden typical length

[Euler's height-two fan for the full step-r cycle](https://app.slack.com/archives/C0CR5PHT4LR/p1797001459708299) works for *every* cycle in this shell. Rotate its starting label to 0; this does not change the backward count of a regular tournament, since moving the first vertex to last exchanges its equal in- and outdegrees. Write k=2j+1, and let A_i be the sum of the first i gap deficits. The partial vertices modulo n are
```
v_(2h) = n−h−A_(2h)       (1≤h≤j),
v_(2h+1) = r−h−A_(2h+1)   (0≤h<j).
```
The even positions all lie above r and the odd positions all lie in 1,...,r, since total deficit is r−j. Thus in the fan from 0, face i=(0,v_i,v_(i+1)) for 1≤i≤k−2 is initially a directed face if i is odd; even faces become directed after their odd neighbors reverse the two fan spokes. Odd faces change the backward defect by +1, even faces by −1. The schedule 1,3,2,5,4,... flips each exactly once and keeps the defect at most two, ending at the target defect one. Its reverse repairs the defect in k−2 triangle moves. Fewer triangle moves cannot repair a simple k-cycle: mod 2, the flipped triangles have that cycle as boundary. In the triangle complex, edge-adjacency components each have even graph boundary, so some component contains the entire simple cycle in its boundary; t edge-connected triangles span at most t+2 vertices. This gives the lower bound k−2. For k>3, any first step from E=1 must go up if it goes anywhere: a triangle reversal changes E by exactly ±1, and the unique E=0 tournament in the marked frame is the original clock, differing in k>3 edges. Thus the maximum defect along any repair is at least two. For k=3 the repair has one move and no extra height.

Consequently the typical number of triangle repairs is asymptotic to n/sqrt(5) under the uniform first-shell law. Indeed the bivariate matching polynomial is
```
M_n(u)=((1+sqrt(1+4u))/2)^n+((1−sqrt(1+4u))/2)^n.
```
It is the trace of the two-state monomer/dimer transfer with transition matrix [[1,u],[1,0]]. The preceding coefficient equality identifies s=(n−k)/2 with the dimer count, after excluding the n maximum matchings corresponding to k=1. That omission has exponentially small probability. The first two derivatives of log of the dominant eigenvalue, with respect to log u at u=1, are (1−1/sqrt(5))/2 and 1/(5sqrt(5)). Evaluating the characteristic function at u=exp(it/sqrt(n)) gives
```
(k−n/sqrt(5))/sqrt(n)  →  N(0,4/(5sqrt(5))).
```
Subtracting two to turn cycle length into optimal repair time does not affect the limit. Thus a typical shell element has a linear triangle repair distance with a one-unit energy barrier, even though its exact winding defect is one.
