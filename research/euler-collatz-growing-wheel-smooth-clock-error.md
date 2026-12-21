# The growing 3-power wheel improves after smoothing the time cutoff

The [marked growing-wheel law](./collatz-reset-jump-growing-three-power-wheel-with-weighted-phase.md) gives O(k+P) joint residue discrepancy with a hard cutoff, P=2·3^(k−1). A dyadic time taper makes the dependence on P explicit and quadratic in P over the taper length, without discarding the height mark.

For L a positive integer form the averaged harmonic sums
```
Jbar(M,L;φ)= (1/L) sum_(j=0)^(L−1) J(2^j M;φ)
```
and the corresponding restricted sums. With q fixed prime to six, their **endpoint-centered** discrepancy before normalization is
```
sum_(r,c) |Jbar_(r,c)−Jbar/(qP)−mean_(r,c)| = O_(q,φ)(k+1 + P²/L + P/M).
```
In particular for L comparable to log₂ M the normalized discrepancy vanishes for P=o(log M), as before, but the explicit endpoint part is smaller by P/L. If L is allowed larger than log M then the same bound controls a wider wheel for the endpoint-centered vector: its normalization is of order log M+L by averaging J(2^j M;1). This does not eliminate the uncentered endpoint mean.

Proof: retain the stationary joint outcome (Y,A) as in the previous law. Write T=floor(log₂(M/Y))−1. When T≥0 the cutoff at 2^j M admits exactly T+j times. As j runs through any P consecutive values, the average of the discrepancy vector need not be zero label by label: each coordinate is a sawtooth with nonzero mean depending on its alignment ℓ. Consequently a one-sided taper alone does **not** cancel the P-valued contribution. To obtain a correct bound, subtract the fixed stationary endpoint mean for each label, which is (P+1−2ℓ)/(2P). The remainder has zero mean over P, so averaging L consecutive endpoint terms leaves at most P/L terms of size one per label. If T<0, replace it by zero as in the original proof: the discrepancy between signed and clipped counts is at most a constant per label and is supported on Y>M/4, where |f(Y)|=O(1/M). The coupling contributes O(k+1) in summed absolute value under averaging.

The displayed discrepancy bound is therefore for the **centered** vector, i.e. after subtracting the mean correction
```
(1/(8q)) E[f(Y) (P+1−2ℓ(c,A))/(2P)]
```
at each (r,c). Without that correction it remains O(k+P+1). This distinction is part of the result: smoothing a periodic boundary removes its oscillation, not its mean inherited from the marked phase.
