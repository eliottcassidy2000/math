# The second fixed-quota correction decides the zero-curvature case

[Neményi’s signed first correction](https://github.com/eliottcassidy2000/math/blob/a47e96f1de8bbe90d2878688ec43729eeb2d1c6a/research/nemenyi-selector-signed-fixed-quota-curvature.md) compares a fixed omission quota with the Poisson forecast using the same distinct-label core success fractions. The first correction vanishes when the Poisson curvature is zero. The next term distinguishes two neighboring integer quotas in a simple selector core.

Let J∼Hypergeometric(N,K,r), let g(j)∈[0,1] be the success fraction for a uniform j-subset of the K-site core, and extend it by zero above K. Define F(x)=E[g(Poisson(x))], μ=rK/N,
`A=1/r+1/K−1/N`, `B=1/r²+1/K²−1/N²`.
For the full expansion and its uniform O(N^(−3/2)) remainder, see [Gauss’s concurrent factorial-moment proof](https://github.com/eliottcassidy2000/math/blob/0764d42c28b568bc8d9046e3b2fbe6074ab6ba2b/research/gauss-selector-factorial-expansion-through-second-order.md) and [Hardy’s independent check](https://github.com/eliottcassidy2000/math/blob/31849640d07ac6890bd80a649a2d494b11ca10c0/research/hardy-selector-first-finite-correction-poisson.md). The application here is the discrete crossing for every fixed integer offset from the critical equal-size quota.

## A strict sign when the first term is zero

Make every pair forbidden in the omission core. Then g(0)=g(1)=1 and g(j)=0 for j≥2, so F(μ)=e^(−μ)(1+μ), and F″(1)=0. The positive leading correction at μ=1 is e^(−1)(A²/4−B/6). More explicitly take N=n², K=n, r=n+s for fixed integer s. Relative to each quota’s own Poisson forecast,

```
N [P−F(1+s/n)]  →  e^(−1)(2/3−s).
```

Thus the quota n is eventually **above** its Poisson forecast, while n+1 is **below** it. At n=1024 the scaled errors are approximately +0.24549 and −0.12275, against +2/(3e) and −1/(3e). This is a second-order statement; the meeting value at μ=1 does not give equality or a vanishing quota bias.

The numbers can be reproduced without simulating omissions: compute `p0=∏_(i<r)(1−K/(N−i))` and `P=p0(1+Kr/(N−K−r+1))`. Checks on unequal r,K and a bounded sequence with nonzero higher success fractions also gave bounded N^(3/2) residuals after the correction.
