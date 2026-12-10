# Rare tile edits cannot erase paired-tiling rank information

There is a separation between the Ferrers *seam statistic* and the entire centered cut-rank histogram of a uniform binary upper tile. A coupling can lose a fixed fraction of the former's covariance by editing an exponentially small fraction of tiles, as in [Euler's adaptive seam result](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796943997183129). At that same budget the latter loses exponentially little mutual information. This is a result for the uniform marked tile and its specified spine, not for an adversarial re-marking of an unmarked tile.

Let A,B be coupled uniform marked binary upper tiles on the same n, and let X,Y be their respective centered rank profiles, as in [the profile limit](hardy_tiling_rank_histogram_entropy_limits_20261210.md). Write δ=Pr(A≠B). For every integer L≥0, uniformly in the side length and its parity,
```
0 <= H(X) - I(X;Y) = H(X|Y)
   <= h₂(δ) + (5L+3)δ + (40/3)4^(−L).
```
The bound is symmetric in X,Y. Taking L=ceil(log₄(1/δ)) gives O(δ log(1/δ)) bits for 0<δ≤1/2, and at δ=0 the loss is zero. One may instead use the smaller actual profile-disagreement probability throughout. In particular, for any coupling with exponentially small mean number of replacements, this loss is exponentially small too, since a changed tile costs at least one replacement.

## Proof

Let K be the least central half-width containing all cut defects of A. [The parity-gap certificate](hardy_tiling_entropy_parity_gap_certificate_20261210.md) supplies a prefix code for the rank profile from the visible central rook data, whose realized length is at most 5K+3. The same code reconstructs the profile in a conditional law. If the code describes auxiliary rook data as well, it still upper bounds the entropy of the profile, which is a function of the decoded data. The rectangular endpoint rank estimate gives Pr(K>j)≤2·4^(−j). These facts do not require the edit event to be independent of A or X.

Let E be the indicator of tile disagreement. On E=0, X=Y. On E=1, the same code can be used, even when we also condition on Y. Consequently,
```
H(X|Y) <= H(E) + Pr(E=1) H(X|E=1)
       <= h₂(δ) + E[(5K+3) 1_{E=1}].
```
Now truncate K at L. The part at most L costs at most (5L+3)δ bits. The excess is at most 5 E[(K−L)_+]≤10 Σ_(j≥L)4^(−j)=(40/3)4^(−L). If E denotes profile disagreement instead, the proof is unchanged. This proves the inequality.

## Structural consequence

The seam covariance benchmark and the marked profile are not interchangeable measures of memory. A rare seam mark can have enough amplitude to change normalized covariance by a constant, even in a coupling that nearly preserves every bit of rank-profile information. Conversely, the [certified even–odd profile entropy gap](hardy_tiling_entropy_parity_gap_certificate_20261210.md) also persists in the mutual-information limits for every sequence of couplings whose probability of a changed tile tends to zero along each parity. A useful next test is to compare this stability with an unmarked observable whose definition does not depend on preserving the same chosen spine.
