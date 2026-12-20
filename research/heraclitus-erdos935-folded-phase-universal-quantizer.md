# One threshold experiment for all folded #935 phases

The [pair-specific distance bit](https://github.com/eliottcassidy2000/math/blob/fb9727a96c3dc60636d24c0dfab503ec7680fcfb/research/heraclitus-erdos935-folded-shell-phase-one-bit-test.md) does not give a single bit for an unknown scale phase. Here the whole experiment reduces to a one-dimensional threshold problem. Any m specified distinct phases need exactly m positive-probability labels for a lossless common statistic. For a continuum of phases, m interval labels followed by uniform reconstruction have exact optimal worst-case TV error
```
(λ^(1/(2m))−1)/(λ^(1/(2m))+1).
```
This is an optimum in the named class of interval quantizers and uniform conditional decoders; no optimality over arbitrary stochastic decoders is asserted.

## Exact reduction

Let y denote the probability integral transform, under phase 0, of x={log_b(1/z)} where z is relative distance. The radial likelihood relative to phase 0 is proportional to λ^{1[x≥1−u]}, where u is the logarithmic scale phase. The conditional law of z given y is therefore independent of u, and under phase 0 the variable y is uniform on [0,1]. Every phase is represented by
```
f_t(y) = (1+(λ−1)·1[y≥t]) / Z(t),   Z(t)=λ−(λ−1)t.
```
Indeed phase-0 density of x is b^(−x) log(b)/(1−1/b), as the integer powers from all shells form a convergent factor Σ(λ/b)^j. Thus t=(1−b^{u−1})/(1−1/b), covering the full thresholds modulo equality of the endpoint laws. This gives a common reconstruction of the original relative-distance experiment, not just a pair-dependent analogy.

For m distinct thresholds, make the m circular bins cut by them (the two end pieces form one bin when neither endpoint is a threshold). On each bin the full likelihood vector has a constant direction. Across the m bins its directions are distinct: as thresholds are crossed the collection of high components is a strictly growing proper initial segment, until all components are high, which has the same direction as all low. Thus the conditional distribution inside each bin is independent of the hypothesis. Conversely, if a statistic preserves the complete likelihood experiment, its outputs cannot mix two different likelihood directions. For example, using the uniform prior on the m hypotheses, the vector of posterior probabilities is already the conditional mean after quantization; any lossless recovery would have to preserve its squared norm in expectation, and equality in conditional Jensen forces the vector itself to be measurable from the label. All m directions occur with positive probability. For the continuum no finite statistic is lossless, since arbitrarily many distinct phases can be selected.

## Optimal uniform-decoder quantization

Partition [0,1] into m intervals and, after observing an interval, reconstruct y by drawing uniformly in it. For a threshold t only its containing interval [a,b] changes the density. The mass-averaged step differs in total variation by
```
(λ−1)(t−a)(b−t) / [(b−a)Z(t)].
```
The same error holds for reconstructing the original radial law via the phase-0 conditional kernel, because the reconstructed radial law projects back to the reconstructed y. Let A=Z(a), B=Z(b) and s=Z(t). The error becomes (A−s)(s−B)/[(A−B)s], maximized at s=√(AB) with value (√(A/B)−1)/(√(A/B)+1). The product of interval endpoint ratios is exactly Z(0)/Z(1)=λ. The largest ratio is at least λ^(1/m), and equality is attained by placing boundaries at Z(t_j)=λ^(1−j/m). That proves the claimed sharp guarantee in this decoder class. For the binary Fibonacci value λ=(1+√5)/2, the error is 0.11973 with one bin, 0.06008 with two, 0.03007 with four, and 0.01504 with eight.

This concerns the folded distance model, not the pointwise powerful-part inequality of [Erdős #935](https://www.erdosproblems.com/935).
