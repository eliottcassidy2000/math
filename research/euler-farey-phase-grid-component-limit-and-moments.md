# The Farey grid has a limiting component law with infinite mean

Take a uniformly random phase pair from the m(m+1) entries of the [exact totient histogram](paley-farey-phase-grid-totient-theorem-and-all-component-histogram.md). Let C_m be the number of return components. Its limiting law is
```
Pr(C=1) = 3/π²,
Pr(C=c) = (3/π²)(1/c² + 1/(c−1)²)   for c≥2.
```
The mass sums to one because 2ζ(2)·3/π²=1. The tail is asymptotic to 6/(π²c), so weak convergence hides diverging moments. More precisely,
```
E[C_m] = (log m + 2γ − 1/2 − ζ'(2)/ζ(2))/ζ(2) + 1/2 + o(1).
Var(C_m) = [2ζ(2)/(3ζ(3))] m + O(log²(2m)).
```
These are uniform phase statistics, not binomial-weighted prime-torus path statistics.

## Proof

The law follows from the exact histogram and Φ(x)∼x²/(2ζ(2)), the latter obtained by summing φ=id*μ. For precision at the tails or moments, use sums
```
S = Σ_{k≤m} φ(k) floor(m/k) = m(m+1)/2,
A = Σ_{k≤m} φ(k) Σ_{j≤m/k} j,
B = Σ_{k≤m} φ(k) Σ_{j≤m/k} j².
```
The identity for S follows by summing Σ_{k|n}φ(k)=n. From the two terms of the exact histogram, the first raw moment numerator is 2A+S and the second is 2B+2A+S. In both cases the c=1 term cancels the absent first term in the c≥2 sum.

For A, convolution gives id*φ=μ*(id*id), and (id*id)(n)=n·d(n) with d(n) the divisor count. The elementary hyperbola identity Σ_{n≤y}d(n)=y log y+(2γ−1)y+O(√y) and partial summation give
```
Σ_{n≤y} n d(n) = (y²/2)(log y+2γ−1/2)+O(y^(3/2)).
```
Convolving and summing the error absolutely costs O(m^(3/2)), since Σ_{k≥1}k^(−3/2) converges. The two infinite coefficient sums are Σ μ(k)/k²=1/ζ(2) and Σ μ(k)log(k)/k²=ζ'(2)/ζ(2)², by absolute convergence and differentiation. Extending their cutoffs from m to infinity costs O(m log(2m)) in A. This gives the stated mean constant.

For B, the inner sum is (m/k)³/3+O((m/k)²). The error summed against φ(k) is O(m² log(2m)), using φ(k)≤k. The leading coefficient Σ_{k≥1}φ(k)/k³ is ζ(2)/ζ(3), with tail O(1/m). Dividing by m(m+1) and subtracting the mean square gives the variance. Thus a positive limiting fraction of phases is connected, while high-component returns, though rare, dominate the mean growth and the much larger variance.
