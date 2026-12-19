# Fixed-support quota continuity, with a sharp alternating-chain example

The [source-limit counterexample](https://github.com/eliottcassidy2000/absolute-shtuka/blob/18238a88ef1c1bee3bcf6d22d488a688757b8d82/sources/heraclitus-project-zeros-canonical-height-transport-and-limit-gap.md) asks what extra condition restores stability of optimal transport entropy. A sufficient condition on the ordinary finite board is to fix the support of the positive entries, with their log weights converging. This yields a quantitative modulus even when the column quotas approach a boundary face, and the logarithmic singularity in that modulus is real.

Let a marked bipartite board have n rows of mass 1, fixed support, column quota vector t, and real log weights w on support. Write B(t,w) for the maximum of `sum X_ij w_ij + sum_i H(X_i)` over feasible X. Let Δ be the maximum row degree (take Δ≥2 by replacing it by max(2,Δ)). Let L be the greatest number of row vertices on a simple alternating path between column vertices. For two feasible quota vectors t,t' set δ=||t−t'||_1/2. For x=Lδ/n≤1/2,
```
|B(t,w) − B(t',w')|
 ≤ n ||w−w'||_∞ + 2 Lδ ||w'||_∞
   + n h₂(x) + Lδ log(Δ−1).
```
A bound with ||w||_∞ instead also holds, by changing weights at the other end. The condition x≤1/2 is only to simplify the monotone entropy bound; that is sufficient for continuity. A tighter linear term can use each row's log-weight range times the moved mass in that row. The constants depend on the visible support, not on its unknown arithmetic realization.

## Moving an optimal table between two quota faces

Start with any feasible X at t and any feasible Y at t'. Orient positive entries of Y−X from row to column and negative entries from column to row, with absolute difference as edge flow. Rows balance exactly. Column imbalances are t'−t. Delete cycle flows and decompose the remainder into simple source-to-sink paths. Their total weight is δ; each path has at most L row visits and changes equal mass in and out of each visited row. Apply just these path flows to X. Because each change is dominated by the corresponding original signed difference, entries stay nonnegative with the same allowed support. Column quotas become t'. The sum of row total-variation changes is at most Lδ (equivalently ||X'−X||_1≤2Lδ).

Apply the classical [Audenaert entropy bound](https://arxiv.org/abs/quant-ph/0610146) on each row: at total variation ζ, the entropy difference is at most h₂(ζ)+ζ log(Δ−1). Degree-one rows have no change. Sum, use concavity of h₂ and the movement bound, and bound the linear weight cost separately. Apply this to an optimizer in either direction. Strict concavity also implies uniqueness of the table and hence convergence of the maximizing tables by compactness when quotas and log weights converge on the fixed support. This does not prove that the support stays fixed in the original source scheme or that arbitrary primewise layers glue.

## A single forced chain shows sharpness

Take columns c_0,…,c_n, row i adjacent only to c_(i−1),c_i, and all entries of weight one (log weight zero). At old quotas (1,…,1,0) the unique table is deterministic. Change only the first quota to 1−δ and the last to δ, keeping internal quotas 1. The quota equations force **every** row to split (1−δ,δ). So the minimum movement is exactly nδ, and the optimized entropy rises by exactly n h₂(δ). Here L=n and Δ=2: both the path multiplier and the displayed entropy modulus are attained on the same marked board. A simple chain can carry a small quota change through every row, while a newly opened edge can produce the true discontinuity described by the source-limit example.
