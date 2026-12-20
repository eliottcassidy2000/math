# Gaussian total colors decouple from monochrome triangle shores

In the [Gallai Bell model](https://github.com/eliottcassidy2000/math/blob/d0cb80a6fb5371f252a692c1418f804b31f03bf3/research/gilbreath-gallai-bell-asymptotic-and-monochrome-poisson-law.md), let C count actually used colors and M count monochrome triangle shores. Write N=2q+r+1, x log x=N, σ²=x/(1+log x). Then (C−x)/σ converges to a standard Gaussian, and for every bounded continuous f, uniformly over sets E of integers,
```
E[f((C−x)/σ) 1_(M∈E)] = E[f(Z)]·Pois_(q/(3x))(E) + o(1).
```
This separates the total color fluctuations from the monochrome count even when the latter's mean grows.

**Exact spare colors.** Under the auxiliary labeled palette measure, a fixed unlabelled partition with C blocks has (t)_C labelings and receives weight (t)_C/t!. At t=C+j this is 1/j!. Thus T=C+J exactly, where J is Poisson(1) independent of the entire partition, including M. It is not assumed that every auxiliary palette color is used.

**Palette limit.** Before tilting, the mass of T is proportional to t^N/t!. Stirling at t=x+σu gives a log weight relative to its value at x of −u²/2+o(1) uniformly for bounded u. The third derivative of the main log weight is O(log(x)/x²) on [x/2,2x], and the linear contribution of the prefactor is O(σ/x). The decreasing log-ratio bound of the linked source dominates the tails in this interval by Gaussian tails after scaling, with exponentially small tails beyond the interval. Hence (T−x)/σ converges to the standard Gaussian.

**Joint limit.** The Gallai tilt changes the palette law by o(1) in total variation: on the source's central window it is a common factor times 1+o(1), with negligible normalized tails. On that same window the conditional binomial law of M is uniformly o(1) in total variation from the stated Poisson law. Integrate against bounded f and then use the exact identity T=C+J with J/σ→0 in probability. Tightness and uniform continuity on compact intervals justify replacing T by C uniformly over E. This is an abstract color census, not a prime adjacency result.