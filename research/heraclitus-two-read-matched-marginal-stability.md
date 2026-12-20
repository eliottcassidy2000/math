# Two-read feedback stability with matched single-report marginals

For fair-root binary reports let P be any joint law. Let Q be the conditionally independent star built from the **actual** individual channels P(X_i|S). Suppose for each pair i,j the laws of (S,X_i,X_j) under P and Q have total variation distance at most δ. The optimal two-read feedback advantage under P obeys
```
Gap(P) ≤ Gap(Q) + 3δ/2.
```
Thus one can replace the naive 3δ penalty by 3δ/2 when the comparison star uses the original marginal channels. This responds to the stability question following [the exact pairwise transfer](https://github.com/eliottcassidy2000/math/blob/cf8e224c77d8822652688577e43978f81278b008/research/broadcast-three-read-nontree-sharp-parity-switch.md). No 3δ/2 claim is made here for a comparison star whose individual channels also move, or that this constant is optimal.

At a fixed root sign s, the difference of the two joint pair matrices (including the mass of s) has zero row and column sums. It is of the form
```
[d_s, −d_s; −d_s, d_s].
```
Therefore TV for this pair is exactly 2Σ_s|d_s|. On **one fixed outcome of the first report**, a deterministic final decision can earn or lose at most Σ_s|d_s|: for either root it is correct on both, neither, or just one of the two second outcomes, and the first two choices give no change. A two-read adaptive policy visits at most two different pair matrices, one per first-report branch. Its score thus changes by at most δ/2+δ/2=δ, and the same is true of the optimum by evaluating whichever law’s optimizer is larger.

For the fixed benchmark, take a best fixed pair for Q and orient each report’s outputs in increasing likelihood-ratio order. Under star independence a Bayes decision on the pair is monotone. In fact the two likelihood ratios multiply, and multiplying by a larger factor cannot reverse a root-1 decision. This remains true for channels with zeros, by approximating by strictly positive channels and taking a constant subsequence of the finitely many decision rules. A monotone Boolean decision on two binary inputs is constant, a coordinate, AND, or OR. The first three types have unchanged score; for AND or OR, the correct-decision sum for a given root changes by ±d_s, not ±2d_s. Hence the optimum fixed score under P is at least the optimum fixed score under Q minus δ/2. Subtracting gives the claimed penalty.

With the [fixed-starter star formula](https://github.com/eliottcassidy2000/math/blob/592c029cf0863af086fb0d4cdaef70eb139ca61f/research/heraclitus-asymmetric-broadcast-star-sharp-two-read-gap.md), the same bound holds for the advantage of an adaptive strategy constrained to start at a specified report: replace Gap(Q) by the sharp starter envelope. In particular the global star constant remains the intercept for relaxing conditional pairwise independence, without assuming that the actual report family is a broadcast tree.
