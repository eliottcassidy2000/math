# Full-rate Collatz drift: all horizons and quantiles, not just records

The [bounded/growing-strip discussion](https://github.com/eliottcassidy2000/math/commit/31d22086f81fa009b77e9a516ededcf80cc199f4) constrains actual positive integer seeds that have no contracting coefficient prefix. The crude additive-carry bound can lose a full unit in the exponent. The [September full-rate identity](https://github.com/eliottcassidy2000/math/commit/a849352e9de7330db0e0a7a224ff40b137e1c9f4) removes this loss. Combined with the [full-prefix ballot bound](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md), it gives an all-horizon quantile bound with the logarithmic correction. This also applies to every distinct finite orbit segment, whether or not it crosses its initial height.

Let x_i=T^i(n), p_i=3^{S_i}/2^i (odd count S_i), and A_i=x_i/p_i. Write H=H₂(log₃2), κ=log₃(α/(1−α)) with α=log₃2, and B=κ/H−3/2. For any finite distinct orbit segment, its height count is uniformly O(F(X)) with F(X)=X^H(log X)^B log log X, for sufficiently large X. Dyadically splitting visits with x_i≥Y gives, uniformly for Y large,
```
Σ_(i:x_i≥Y) 1/x_i = O( Y^(H−1) (log Y)^B log log Y ).
```
Indeed the j-th band contributes at most F(2^(j+1)Y)/(2^jY), and H<1 makes the geometric series dominate the slower logarithmic factors. Starts and segment lengths do not enter the constant. In particular Σ_i 1/x_i has one absolute bound, by counting the finitely many small vertices separately. The same bounds apply to infinite nonperiodic positive orbits by exhausting them with finite prefixes.

At an odd step A_(i+1)/A_i=1+1/(3x_i), and at an even step this ratio is 1. Thus throughout a distinct segment
```
n ≤ A_i ≤ C n
```
with one absolute C. If the orbit is infinite and nonperiodic, A_i increases to a finite A∞. With Y_i=min_{j≥i} x_j, which tends to infinity, the relative carry tail obeys
```
0 ≤ log(A∞/A_i) = O( Y_i^(H−1) (log Y_i)^B log log Y_i ).
```
This makes the full-rate comparison effective as a function of the future minimum, not as a function of the seed alone.

Now take any t+1 distinct vertices from a finite segment beginning at n. Their j-th smallest height, for all sufficiently large j, is at least a fixed positive constant times
```
Ψ(j)=j^(1/H) (log j)^(-B/H) (log log j)^(-1/H).
```
This is just the inversion of the count F: F(c Ψ(j))/j tends to a constant times c^H, so choose c small. Any set of j marked indices therefore contains one i with
```
p_i ≥ c' Ψ(j)/n.
```
Taking the j smallest coefficients among all t+1 vertices gives the same lower bound on the j-th coefficient. In particular a positive coefficient survivor, which cannot repeat, has a record log multiplier by every large t of at least
```
(1/H) log₂ t − (B/H) log₂ log t − (1/H) log₂ log log t − log₂ n − O(1).
```
The new leading coefficient is 1/H=1.0526808586…, not 1/H−1. The preceding note's argument allowed A_i=O(n+i), while the summable reciprocal visits give the uniform constant factor. For each fixed fraction η∈(0,1), at least (1−η)t+O(1) coefficients through time t are ≥c_η Ψ(t)/n. Neither the large-quantile statement nor the carry tail provides a lower bound for *every* late time, and neither excludes a divergent orbit or a rival cycle.
