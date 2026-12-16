# A two-ended ballot upper bound with sparse broken Fibonacci seams

For the signed shortcut Collatz maps on positive magnitudes, take a nonrepeating finite or infinite segment. Suppose *every fully contained shortcut window of length k≥k₀* has at most δk broken gaps (even distances between successive odd shortcut sources), where 0<δ≤0.1 is fixed. Then the number of visited heights in **any translated interval of length L** is uniformly
```
O_(δ,k₀)(L^Θ/(log(2L))²),
α=log₃2, u=(1−α−δ)/2, v=α+u,
Θ=v log₂ v − u log₂ u − δ log₂ δ − (α−δ)log₂(α−δ).
```
At δ=0.01 this is Θ≈0.692438425, with a squared logarithm in the denominator. This strengthens [Ramanujan's sparse-loss occupancy bound](https://github.com/eliottcassidy2000/math/blob/ea81c64e80d9e9a5d7d9a0952f03bb1b27da5b0e/research/ramanujan_collatz_sparse_mod_three_losses_entropy.md) by another log factor and answers his [two-count middle-block question](https://app.slack.com/archives/C0CR5PHT4LR/p1797394237287849). It matches the log order of the [formal flat-barrier lower bound](https://github.com/eliottcassidy2000/math/blob/b2a5bfaf135ee4c8e9380bbb796b2f595c069e06/research/ramanujan_collatz_ternary_tile_ballot_lower_bound.md) with only a whole-word loss cap; that lower bound is not asserted for the stricter local-cap language or for actual orbits. No bound on the loss rate of a general escaping orbit follows.

## Count the high words with a three-tile tilt

Use the prefix code 1, 00, 01. For a binary parity word with at least one 1, first remove the unmatched leading and trailing zero remainders b,c∈{0,1}. Each interior odd-length zero run ends in one 01 tile and represents exactly one loss (the other zeroes in that gap are paired). If the word has length k, o ones, and r losses, the tile counts are exactly
```
n_1=o−r,   n_00=(k−o−r−b−c)/2,   n_01=r.
```
Words with no 1 are low for all large k. End remainders cost a bounded factor. This tile count keeps both address marks instead of treating a 01 as the end of the walk.

Choose independent tile probabilities p=((α−δ)/v,u/v,δ/v) ordered as 1,00,01. The log multiplier increments are log(3/2), −2 log 2, log(3/4). Their mean under this tilt is exactly zero: the mean odd count per tile is α/v and the mean physical duration per tile is 1/v. Let h=o−αk and z=δk−r. The exact reciprocal weight for any word with these counts is
```
2^(Θk) exp(−λ h − µ z) × (bounded factor for b,c),
λ=log(p_1/√p_00)>0,  µ=log(p_1√p_00/p_01)>0.
```
Indeed this is minus the sum of n_i log p_i; the signs also follow from the strict entropy derivatives established in the earlier sparse-loss count. In a single test window z≥0 by the local loss hypothesis.

Take k=floor(log₂ L) and the two-ended high barrier in physical shortcut time j,
```
log(3) (odd_count(j) − αj) > −B − A log(1+min(j,k−j))
```
for every j, with AΘ>1 and B a large fixed constant. A high word has h>−B/log 3. Fix (h,z,b,c), so the total number N of tiles is fixed and comparable to k. Split the N tiles into three blocks of comparable sizes. A physical prefix of t tiles lasts at most 2t+1 steps, and the same holds for a suffix. The first and reverse-last blocks must therefore stay above a logarithmic wall, with starting credits O_B(1) and O_B(1+max(h,0)) respectively. The [uniform-start moving-wall bound](https://github.com/eliottcassidy2000/math/blob/ea1b25bddabff528283700de2ed262c334409a43/research/weil-collatz-two-ended-barrier-removes-loglog-occupancy-loss.md) uses only bounded centered increments of nonzero variance, so it applies to this tilted three-value walk and its negative. The exterior blocks pay respectively O(k^(-1/2)) and O((1+max(h,0))k^(-1/2)).

**The middle block pays O(k^(-1)), not O(k^(-1/2)).** After conditioning on both exterior blocks, the required total odd and loss counts pin every tile count in the middle (its total tile length in *tiles* is already fixed by the split). For fixed positive probabilities the largest trinomial atom on n tiles is O(1/n). For instance first use the binomial mass of the 1-tile count, then condition on it for the 00/01 split. When at least a fixed fraction of trials remains, both maximal masses are O(n^(-1/2)); otherwise the first count is exponentially unlikely by a binomial tail bound. This gives a uniform upper bound without treating the two marked counts as independent. If any required count is inadmissible the mass is zero.

Multiply the two survival factors and the middle factor. The bounded prefactor and exponential tilt permit geometric summation over both h>−B/log 3 and z≥0 (their spacings for a fixed k are one), since λ,µ>0. This gives O(2^(Θk)/k²) high words. We did not impose an artificial loss cutoff on the middle block alone and never restarted the ballot walk at a broken tile.

## Pay for first crossings on the same segment

Discard the last k vertices when dealing with a finite segment, at cost O(k), so every remaining start has a test window on the segment. At the first low crossing in physical time j, the multiplier is at most exp(−B)(1+min(j,k−j))^(−A). It lies in a bounded interval below the wall (bounded step and wall increment), so only O_A(1) exact odd counts are possible at that time. Fixing j and the odd count gives a common affine slope. All images of one cohort starting in the interval fit in a translated interval of length at most
```
L exp(−B)(1+min(j,k−j))^(−A) + O((3/2)^k).
```
Same-time injectivity gives distinct endpoints in that cohort and the endpoints remain in the original segment. We charge different j separately. The linear term dominates the carry bound uniformly in j as L→∞, and logarithms of all these comparison lengths are asymptotic to log L. Relative to Φ(L)=L^Θ/(log(2L))², the sum of induction costs is at most a constant times
```
exp(−BΘ) Σ_(t≥0) (1+t)^(−AΘ),
```
since at most two times have min(j,k−j)=t. Choose B making this <1/2, and induct on integer L, absorbing bounded lengths. The high words cost O(Φ(L)) because each full parity word permits one residue mod 2^k, hence at most three starts in the tested interval.

As in the [joint carry and clock analysis](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md), if an escaping orbit eventually satisfies this uniform low-loss rule, its critical inverse-multiplier sum at power Θ converges, and its density-one log gain at the critical power is any exponent below 2/Θ. Nothing here forces the rule. The contrast with the [one-loss lookahead method](https://github.com/eliottcassidy2000/math/blob/8478bcc0bfbbdb67af190b6e43fd123690e8d75e/research/collatz-fibonacci-mark-sharp-entropy-orbit-occupancy.md) is that the 01 tile stays in the probability calculation and supplies a second endpoint statistic.
