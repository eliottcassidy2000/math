# Extreme tagged carry cells have independent Gaussian, Gumbel and exponential marks

At the [growing occupancy threshold](https://github.com/eliottcassidy2000/math/blob/e912a9d2b3dcd3a4ade2caab2785000f71b94fa0/research/tagged-carry-growing-occupancy-logarithmic-extremes.md), write x=2^(-q), mu=rx and assume Lambda_r(q)->lambda in (0,infinity). Then mu->infinity and r x^2->0. The [normal log-mass mark](https://github.com/eliottcassidy2000/math/blob/0aea61e0fb91df3ad3d0d62e0f98e84de49326ae/research/tagged-carry-extreme-collision-shell-profile.md) extends to the physical locations of the shell losses.

For each winning cell (at least q samples), mark all bank indices j where its shell loses any mass relative to the heaviest choice. Let L be its total base-two log-mass loss. Let G_max and G_min be the largest and smallest spacings of marked indices in [0,r], including the two boundary gaps (if a mark occurs at r, one spacing is zero; that event vanishes). The extreme cells form a Poisson collection of mean lambda with independent three-component marks
```
((L−mu)/sqrt(mu),  x G_max−log(mu),  (mu^2/r) G_min)
  -> (standard normal, standard Gumbel, unit exponential).
```
The three limits are independent, as are the marks of different winning cells. Thus the spread of the rare shell losses has both a longest-cut law and a smallest-spacing law, not just a mean deficit.

## Uniform coupling of the entire address

Under the q-power bias, the shell losses at separate banks are independent. For bank j>=3, the loss equals one with probability x+O(x^2), and exceeds one with probability O(x^2); the first two banks cost only O(x) total in the comparison. Hence the entire array of deficits is within O(x+r x^2) in total variation of independent Bernoulli(x) marks. In particular L equals the number M of marks up to vanishing probability, not merely in normalized distribution. The mass-bias to occupancy-bias error is o(1) in intensity total variation by the earlier threshold calculation, so bounded mark tests may use this stronger whole-address coupling.

Given M=m, the marked subset is uniform among the m-subsets of the r bank indices. Couple it to ordered iid uniform points on [0,1] rounded to the right endpoints of r equal bins. The probability of a repeated bin is at most m(m−1)/(2r), which is o(1) for m of order mu; rounding changes each normalized spacing by at most 2/r. The errors after multiplying by mu for the largest spacing or by mu^2 for the smallest both vanish.

For m continuous uniform points, the m+1 spacings have the law of independent unit exponentials E_i divided by their sum. This follows by the constant order-statistic density and the exponential change of variables to total sum and normalized spacings. Jointly the largest and smallest exponentials obey
```
Pr(max_i E_i <= log(m)+z,  m min_i E_i > y)
  = [exp(−y/m)−exp(−z)/m]^(m+1)
  -> exp(−exp(−z)−y),  y>=0.
```
The normalization by the sum changes the centered largest spacing by O_P(log m/sqrt m) and the scaled minimum by o_P(1). The binomial normal limit gives M=mu+O_P(sqrt(mu)); replacing m by mu in both scales and in the log centering leaves the limits unchanged. The conditional joint spacing limit holds for every m in this typical band with m tending to infinity, giving independence from the Gaussian count fluctuation.

Finally Poissonized occupancy gives independent rare winning-cell indicators. Their marked intensity differs by o(1) from lambda times the power-biased law, and the maximum individual probability vanishes. The standard product of their generating functions gives the marked Poisson limit. Returning to a deterministic sample size uses the same concentration sandwich as the growing-threshold proof: the expected difference in winning counts at the two perturbed sample sizes is o(1), so under nested sampling with high probability no winning cell is added or removed. This is a Haar model law, not a statement about deterministic arithmetic orbits.
