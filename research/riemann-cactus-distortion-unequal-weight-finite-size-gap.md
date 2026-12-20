# An unequal-weight finite-size bound for cactus price distortion

In [Kaczynski's centered weighted-row proof](https://github.com/eliottcassidy2000/math/blob/a6aef310cf6a7f7e38a59b208e5d298523341ea1/research/project11-cactus-global-distortion-exact-logarithmic-mean.md), suppose at most m distinct edges are named cheapest on a cycle. One can retain a uniform part of the diagonal correction even when the class weights are unequal.

With the notation of that proof, Cauchy–Schwarz gives Σu_j²≥t²/m at each partial mass t=Σu_j. Thus the centered row's integrated upper quantile is bounded by t−(1+1/m)t²/2. This is the integrated upper quantile of Uniform[−1/m,1]. The supporting-line test therefore gives
```
Σ_j ν_j K^(D_ij) ≤ (K − K^(−1/m)) / ((1+1/m) log K).
```
Undo the log center with exactly the tilted column law in Kaczynski's proof. The same bound holds for the common/separate cost; it is 1 by continuity at K=1. The controlling cost ratio on a cactus is a weighted average of the cycle ratios, so this applies with a uniform cap m on named cheapest edges per active cycle.

For fixed K>1 the bound is L(K)−(L(K)−1)/m+O_K(m⁻²), with L(K)=(K−1)/log K. The rotating lower example has deficit (K−1)/(2m)+O_K(m⁻²). Thus finite unequal weights cannot reach the infinite-size supremum faster than order 1/m. The coefficient and the sharp finite optimum are not asserted here.
