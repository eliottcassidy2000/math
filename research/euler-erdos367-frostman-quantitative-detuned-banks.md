# Quantitative detuning for the atomless Pell phase bank

The [atomless phase result](./riemann-pell-atomless-banks-without-fourier-decay.md) lets a K-arm equal grid choose K between M/2 and M. If the phase probability measure λ satisfies a Frostman bound λ(I)≤A |I|^s on every circular arc, 0<s<1, this selection gives the quantitative bound O_s(sqrt(A) M^(-2-s/2)). In fact its residual has this bound in quadratic mean over every integer K in [M/2,M], so all but a fraction δ of those grids attain O_s(sqrt(A/δ) M^(-2-s/2)). This remains true for measures without pointwise Fourier decay.

Let η be the law of x−y for independent λ samples, and ∥·∥ distance to the nearest integer. Integrating the Frostman bound over y gives η(I)≤A |I|^s. For integer j≥1, the set ∥jv∥≤u, with 0<u≤1/2, is the union of j arcs of length 2u/j. It has η-mass at most 2^s A j^(1−s) u^s. The finite geometric sum over K in [M/2,M], divided by its number of terms, has absolute value at most C min(1,1/(M∥jv∥)). Therefore
```
average_K |λ̂(j K)|²  ≤ C_s A j^(1−s) M^(−s).
```
Indeed integrate over the inner region ∥jv∥≤1/M and then over doubled annuli: relative factors 2^((s−1)r) are summable. The same argument first replaces the right side by its minimum with 1 if desired.

Let E_K be the sup-phase residual for the uniform K-bank under the Pell transfer P. From |P̂(k)|≤C/k² and the grid Fourier identity,
```
E_K ≤ C' M^(−2) Σ_(j≥1) j^(−2) |λ̂(jK)|.
```
Minkowski on the finite K-average, followed by the preceding bound, gives
```
(average_K E_K²)^(1/2)
  ≤ C_s sqrt(A) M^(−2−s/2) Σ_(j≥1) j^(−(3+s)/2).
```
The sum converges. Markov's inequality gives the grid fraction claim. The proof applies to any transfer with the same quadratic upper Fourier envelope; the output norm is still the *worst* phase, not an average over observation phase.

For the middle-thirds Cantor law s=log_3 2: an interval of length between 3^(-n-1) and 3^(-n) intersects at most two level-n construction intervals aside from endpoints, giving a uniform Frostman constant. Thus almost every selectable grid size at scale M beats the resonant 3^n grid by a power of M (for example the exceptional fraction tends to zero if the threshold is M^epsilon times the bound). This is a quantitative calibration for the limiting phase model, not a rate for the h-dependent atomic tube weights or a statement resolving Erdős #367.
