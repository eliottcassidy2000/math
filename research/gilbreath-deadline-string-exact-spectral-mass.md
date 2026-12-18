# Exact spectral mass of the capacity-optimal deadline string

For the [capacity-optimal continuum string](https://github.com/eliottcassidy2000/math/blob/c5e639af32770880489c2a6ade8961ae117432d5/research/gilbreath-capacity-optimal-deadline-spectrum-endpoint-masses.md), the sum of all nonconstant squared canonical correlations is
```
Σ_(j≥1) 1/(1+ω_j²) = L/2 + (1/4−1/(2e))(1−exp(−2L)).
```
No root solving is needed. The normalized input and output laws are π=[(e−1)δ_0+dx+δ_L]/(e+L) and Q=[eδ_0+dy]/(e+L), and the conditional output at x has atom exp(−x) at zero and density exp(y−x) on 0<y<x. The sum of squared singular values of conditional expectation is its squared Hilbert–Schmidt norm, namely ∫π(dx)∫(dP_x/dQ)² dQ. The inner integral is (e+L)[1/2+(1/e−1/2)exp(−2x)]. Integrating over the two endpoint atoms and the interior gives 1 plus the displayed formula; the 1 is exactly the constant mode. Equivalently the formula is the chi-square divergence of the full joint law from the product of its marginals.

As a consequence at most floor([L/2+(1/4−1/(2e))(1−exp(−2L))]/s) nonconstant modes can have squared correlation at least s>0, uniformly as the finite deadline grid becomes dense. The sum grows as L/2 plus a bounded contribution from the marked ends. This is a whole-spectrum identity for the synthetic deadline channel, not an estimate on prime-gap heights.
