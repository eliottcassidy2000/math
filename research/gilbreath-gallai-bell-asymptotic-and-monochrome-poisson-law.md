# Many triangular shores: Bell normalization and a Poisson monochrome count

[Shannon's exact Gallai census](https://github.com/eliottcassidy2000/math/blob/e5a4aca8aabcde140625f57578e1dfe63c04680e/research/shannon-contingency-fence-gallai-color-census.md) gives the palette polynomial for q triangle shores and r pair shores with a common cross color. Write N=2q+r+1, let B_N be the Bell number, and define x by x log x=N. Uniformly over nonnegative q,r as N→∞, the total number of unlabeled color partitions is
```
(1+o(1)) 3^q B_N exp(−2q/(3x)).
```
If M counts monochromatic triangle shores in a uniformly chosen partition of this kind, then
```
d_TV(Law(M), Poisson(q/(3x))) → 0.
```
For pure triangle shores the monochrome mean parameter is asymptotic to (log x)/6. The local choice is not exactly independent when the palette is forgotten; a single auxiliary color count explains the asymptotic Poisson law.

## Keep the named palette until the last step

Mark a monochrome shore by u. Its palette polynomial is 3t(t−1)+ut: a nonmonochrome triangle chooses its odd edge in three ways and two distinct colors, whereas a monochrome one chooses one color. The marked polynomial is therefore
`P_u(t)=t^(r+1)(3t(t−1)+ut)^q`.
For every fixed number k of blocks, `exp(−1) sum_(t≥0) (t)_k/t!=1`; consequently `exp(−1) sum P_u(t)/t!` counts unlabeled partitions by M. This removes global color renaming rather than imposing separate palettes on the shores, as in the [named allocation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

Let the unweighted auxiliary integer T have probability proportional to t^N/t! for t≥1. The partition count equals `3^q B_N E (1−2/(3T))^q`. Under the *tilted* law reweighted by that last factor, M given T is binomial with q trials and success probability 1/(3T−2), directly from P_u/P_1.

## Concentration and normalization

The ratio of successive unweighted masses has logarithm `N log(1+1/t)−log(t+1)`, a decreasing function of t. At t=x this is O(log x/x), and on [x/2,2x] its derivative is bounded above by −cN/x² for an absolute c>0. The discrete mode is therefore x+O(1). At distance at least xN^(−1/4) from the mode within that interval the mass relative to the mode is at most exp(−c'√N), by summing the log ratios. The two tails beyond the interval sum geometric series by the same ratio monotonicity. Hence `|T/x−1|≤2N^(−1/4)` except with probability exp(−Ω(√N)).

On that central event,
```
q log(1−2/(3T)) = −2q/(3x) + O(qN^(−1/4)/x + q/x²)
                 = −2q/(3x) + o(1).
```
The main exponential is at least x^(−1/3), since q≤N/2; thus the exponentially small tails remain negligible after normalization and tilting. This proves the count.

For the same central T, with p=1/(3T−2), one has qp²=o(1) and `|qp−q/(3x)|=o(1)`. Couple each Bernoulli(p) with an independent Poisson(p) at cost O(p²) in TV, then couple Poisson laws of different means by adding an independent Poisson of the difference. Conditional distance is o(1) uniformly on the central event; the tilted tails also vanish. This proves the stated joint use of the Bell normalization and local monochrome statistic.

A structural check: setting q=0 gives the exact Bell count B_(r+1), with no monochrome triangle. At q growing and r=0, counting all putatively independent two-color triangles as a bare `3^q B_N` misses a vanishing factor asymptotic to x^(−1/3). This is an abstract color census, not a spanning-tree count or a consecutive-prime result.
