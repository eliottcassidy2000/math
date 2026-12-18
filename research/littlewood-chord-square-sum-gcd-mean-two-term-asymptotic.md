# Same limiting gcd law, different logarithmic mean: the exact coefficients

The [common law](./heraclitus-chord-square-sum-gcd-limit-law.md) and the [growing-mean bound](./erdos-chord-square-sum-gcd-total-variation-and-growing-mean.md) give identical limiting histograms and mean gcd of order log²R for the full square-sum octant and its rounded chord cap. The leading coefficient is indeed identical, but the **next** coefficient distinguishes the two boards.

Let W(t) be the normalized length of the y-slice at x+y=k² with t=k/√R, and define
```
C = ∫ W(t) dt,      μ_W = (∫ W(t) log t dt)/C,
B(s) = ∏_p (1−p^(−s))(1+(1−2/p)p^(−s)).
```
All logs are natural. Then in either domain the exact two-term formula is
```
mean gcd = [B(1)/8] log²R
         + [B(1)(3γ+μ_W)+B'(1)]/2 · log R + O(1).
```
Here B(1)=∏_p (1−1/p)²(1+2/p), numerically about 0.28674746, and the common leading coefficient is about 0.03584343. The cap mean exceeds the full-octant mean by about **0.04658959 log R + O(1)**, where the exact coefficient is B(1)(μ_cap−μ_oct)/2 and is strictly positive. These constants describe unconditional square-sum edges, not the gcd-one Collatz marks or a Gauss-circle discrepancy improvement.

## Keep the exact root coordinate before weighting by the gcd

Write X=√R and A(R) for the edge count. At fixed k on the board, use gcd=Σ_(d|gcd) φ(d). The condition d|gcd is d|y and L(d)|k, as in the source limit law. The contribution summed over all slices is
```
Σ_edges gcd = R Σ_k W(k/X) F(k) + O(R^(3/2)),
F(k) = Σ_(L(d)|k) φ(d)/d.
```
To see why the error is only bounded in the final mean, count multiples of d in each slice with O(1) rounding error; rounding the chord endpoint moves it by O(1) as before. With d=b h², b squarefree, L=bh≤cX, the weighted rounding error is O(X·Σ φ(d)/L)≤O(X·Σ_(bh≤cX) h)=O(X³). This is the step that would lose the logarithmic correction if one instead summed the uniform trapezoid error separately for each d.

At a prime power k=p^e, the d powers 1 through 2e each contribute 1−1/p. Thus F(p^e)=1+2e(1−1/p), and its Dirichlet series is ζ(s)^3 B(s); B is absolutely convergent as a Dirichlet series at every σ>1/2. The needed summatory formula is
```
Σ_(k≤T) F(k) = T[(B(1)/2)log²T + ((3γ−1)B(1)+B'(1))log T + O(1)].
```
For a self-contained proof of its coefficients, use D₂(t)=t log t+(2γ−1)t+O(√t), obtained by the two-variable hyperbola method. In the three-variable divisor sum, at least one coordinate is ≤y=T^(1/3); inclusion-exclusion gives 3Σ_(a≤y)D₂(T/a)−3Σ_(a,b≤y)floor(T/(ab))+floor(y)^3. The harmonic sums then give D₃(T)=T[(log²T)/2+(3γ−1)log T+O(1)]. Convolve with B's Dirichlet coefficients. Absolute convergence at e.g. σ=3/4 justifies replacing the truncated coefficient sums at 1, including log-weighted sums, by their infinite values with an O(T) remainder in the displayed formula.

Partial summation against W(t) differentiates the main summatory polynomial, giving density B(1)log²(Xt)/2+(3γB(1)+B'(1))log(Xt)+O(1). The O(T) summatory error contributes O(X) in the weighted sum because ∫t|dW|<∞. The log moments are finite (near zero the octant slice is t²/2, and the cap is zero). Divide by A(R)=CR^(3/2)+O(R) and use log X=(log R)/2 to get the formula.

## Why the difference has a positive sign

For 1≤t<2^(1/4), division of the two explicit slice widths gives
```
W_cap(t)/W_oct(t)
 = 1 − (1/(√2−1)) sqrt((√2−t²)/(√2+t²)).
```
The ratio is zero on t<1 and strictly increases from zero to one on the remaining range. Consequently its covariance with log t under the octant slice measure is strictly positive; this is exactly μ_cap>μ_oct after normalizing. In effect the two harmonic directions fix the common log² coefficient, while the chord's preferential retention of larger square totals shifts the logarithmic correction.
