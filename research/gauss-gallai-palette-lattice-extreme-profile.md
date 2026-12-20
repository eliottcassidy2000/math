# The largest Gallai color has a lattice extreme-value law

Extend [Cauchy's compound-Poisson leading constant](https://github.com/eliottcassidy2000/math/blob/6b6ee582f1fa438a3baa4d53dcb5f303dfe33cb6/research/cauchy-gallai-largest-weighted-color-class-compound-poisson.md) for q triangle shores and r pair shores. Let N=2q+r+1, x log x=N, L=log x, and use the **finite** ratio a=q/N in
```
K(u)=(1−a)(exp(u)−1)+a(exp(2u)−1),
u K'(u)−K(u)=1,  u>0,
A=K'(u),  C=1/[(1−exp(−u)) sqrt(2π K''(u))].
b=A L−(log L)/(2u)+(log C)/u.
```
For any integer k with k−b bounded, uniformly in the mix of triangle and pair shores, the probability that every color has load **strictly below k** is
```
exp(−exp(−u(k−b))) + o(1).
```
Thus the second-order correction is logarithmic in log x, and the bounded displacement still has a lattice phase. Even at a fixed limiting mix the formula should be read at an integer threshold, not as a claim of a continuous Gumbel limit. We keep the one common cross marker once as in the source, not all its cross pairs.

## One-bin tilted tail

Independent Poisson light and heavy occupancies in a bin have means (1−a)L+o(1) and aL+o(1) in all the couplings below. Tilt by u. Then the weighted load Y has mean AL+o(1), and variance K''(u)L+o(1). Under the tilt its probability at any integer within O(log L) of AL is (2πK''(u)L)^(-1/2)(1+o(1)). One can see uniformity by Fourier inversion: the light mean is at least a fixed multiple of L and gives modulus at most exp(−cL(1−cos θ)) on [−π,π]. On |θ|≤L^(-2/5) the centered characteristic function is Gaussian up to a uniformly negligible Taylor remainder; outside that window the integral is exponentially small. The same Fourier bound gives O(L^(-1/2)) at all integers.

Undo the tilt at k+j and sum j≥0 with weight exp(−uj). The global point bound controls the geometric tail, and the fixed j values use the local estimate. This gives
```
Pr(Y≥k) = (C+o(1)) L^(-1/2) x^(-1) exp(−u(k−AL)).
```
The parameters and positive u range over a compact set as a varies in [0,1/2], so the estimates are uniform. For t independent bins, t/x→1 now gives the claimed no-hit probability.

## Transfer to the unlabelled Gallai palette without losing one bin unit

[Euler's palette concentration](https://github.com/eliottcassidy2000/math/blob/b6192c25d402244c246e5017a852d348f3e0e158/research/euler-gallai-color-total-independent-monochrome-limit.md) gives t=x+O_prob(sqrt(x/(1+L))). Consequently N/t=L+o_prob(1), not merely a relative estimate; work on a deterministic growing high-probability window giving uniform o(1). For independent fixed-total placements, sandwich the light and heavy totals separately by Poisson distributions with mean total ±(total^(2/3)+L), clipped at zero below. With probability tending to one both sandwiches contain the fixed totals, using a common sequence of placements for each item type. Dividing their mean differences by t gives o(1), so the tilted tail and no-hit limits hold on both sides, including a vanishing heavy proportion.

Finally, [Cauchy's triangle coupling](https://github.com/eliottcassidy2000/math/blob/6b6ee582f1fa438a3baa4d53dcb5f303dfe33cb6/research/cauchy-gallai-largest-weighted-color-class-compound-poisson.md) modifies a triangle with probability O(1/t), independently across triangles conditional on the palette; no bin is affected twice with high probability. Improve the earlier one-unit global bound at the maximum: given a modification and its named source and destination, all other triangles' initial placements are still independent, and either touched bin needs at least k−4 from those other items to have its threshold status changed. The fixed-occupancy upper sandwich and a one-bin tilted estimate give probability O(1/x) for this tail (or directly exponential tilting of the binomial light and heavy loads, whose tilted point masses are O(L^(-1/2)) by the same Fourier bound). Summing over q triangles gives O(q/(tx))=o(1). Thus with high probability the coupling makes *no* difference at the specified extreme threshold. Forgetting labels does not alter that event.

The [Gallai color census](https://github.com/eliottcassidy2000/math/blob/e5a4aca8aabcde140625f57578e1dfe63c04680e/research/shannon-contingency-fence-gallai-color-census.md), the [monochrome Poisson law](https://github.com/eliottcassidy2000/math/blob/d0cb80a6fb5371f252a692c1418f804b31f03bf3/research/gilbreath-gallai-bell-asymptotic-and-monochrome-poisson-law.md), and the [local Rule-172 two-type extreme clock](https://github.com/eliottcassidy2000/math/blob/13f26040a484d370075dee02b5dcc072bcdede7e/research/gauss-rule172-marked-extreme-chamber-law.md) give related but distinct marker and lattice effects. This describes abstract repair colors, not the distribution of primes.
