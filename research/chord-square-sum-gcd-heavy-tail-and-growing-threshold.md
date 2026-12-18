# Square-sum chord gcds have a logarithmic heavy tail

The [chord square-sum gcd law](./heraclitus-chord-square-sum-gcd-limit-law.md) gives the same limiting distribution on a uniformly sampled edge of the octant and the chord cap. Here is its high-gcd tail and the range in which the limiting law approximates a finite board. This is the gcd of the two endpoints *of a square-sum edge*, not the gcd of the two coordinates defining the chord.

Put K = (1/ζ(2)) ∏_p (1−2/(p(p+1))). If G has the limiting gcd law, then
```
P(G ≥ T) = (K/2) log(T)/T + O(1/T).
E[G · 1_(G≤T)] = (K/4) log²(T) + O(log T).
```
Thus the mean of the limiting gcd is infinite. The coefficients are about 0.14337 and 0.07168 respectively. The same finite-board tail approximation holds with an additional absolute O_ε(R^(−1/2+ε)) error, uniformly in T at radius R. In particular it gives the leading tail for T→∞ and T≤R^(1/2−δ) for any fixed δ>0.

## Why both the squarefree and square parts matter

Write G=a b² uniquely with a squarefree. The limiting mass in the source is
```
P(G=a b²) = ζ(2)^(-1) w(a)/(a² b³),
w(a) = μ²(a) ∏_(p|a) p/(p+1).
```
Let h=w*μ. On prime powers its values are h(p)=−1/(p+1), h(p²)=−p/(p+1), and zero at higher powers. Therefore ∑ |h(n)|/n^(3/4) converges. As w=1*h, a divisor sum and the floor error yield
```
sum_(a≤x) w(a) = κ x + O(x^(3/4)),
κ = ∏_p (1−1/p)(1+1/(p+1)).
```
For example the floor error and the tail of x∑h(d)/d are each at most a constant times x^(3/4) using that same convergent absolute series. Partial summation gives ∑_(a≥y) w(a)/a²=κ/y+O(y^(−5/4)) uniformly for y≥1 (rounding changes at most O(y^−2)). Substituting y=T/b² for b≤√T gives κ/(Tb) after the b^−3 factor. The sum over b supplies the extra (1/2) log T. The summed errors are O(T^−5/4∑_(b≤√T)b^−1/2)=O(1/T); b>√T gives O(1/T) directly. Integrate the tail, subtracting the contribution at the upper cutoff, for the truncated first moment.

## Transfer to growing finite-board thresholds

Let A_d(R) count edges with d dividing the gcd, and let C be the domain's slice constant. Use the uniform error in the source for A_d(R)−C R^(3/2)/(dL(d)). For L(d)≤X=c√R, those absolute errors sum to O(R). There d≤L(d)²=O(R), so even weighting the errors by τ(d) costs only O_ε(R^(1+ε)) by the divisor bound. For L(d)>X there are no edges. The source's unweighted main-term tail ∑_(L>X) 1/(dL)=O(1/X) also gives a τ(d)-weighted tail O_ε(X^(−1+2ε)), by splitting into dyadic ranges and using d≤L². This again costs O_ε(R^(1+ε)) after multiplying by R^(3/2), with ε chosen small.

Möbius inversion from divisible counts to exact gcd counts uses a given modulus d at most τ(d) times. Hence the *sum* over all gcds of the absolute count errors is O_ε(R^(1+ε)). Normalize by the full edge count to get total variation O_ε(R^(−1/2+ε)). This applies to any gcd event, in particular all the varying tail cutoffs above. It does not determine the unrestricted finite-board mean, whose far tail can contribute even when the total-variation error is small.

The distinction matters for signed Collatz marks: these unusually large gcds are not just infrequent in that sample; they are absent there altogether because 2^e y=3x±1 forces gcd(x,y)=1. Neither this absence nor the edge-tail estimate determines a Hamilton path or a circle discrepancy.
