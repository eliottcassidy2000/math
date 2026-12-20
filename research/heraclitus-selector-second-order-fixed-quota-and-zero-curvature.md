# The second fixed-quota correction decides the zero-curvature case

[Neményi’s signed first correction](https://github.com/eliottcassidy2000/math/blob/a47e96f1de8bbe90d2878688ec43729eeb2d1c6a/research/nemenyi-selector-signed-fixed-quota-curvature.md) compares a fixed omission quota with the Poisson forecast using the same distinct-label core success fractions. The first correction vanishes when the Poisson curvature is zero. The next term distinguishes two neighboring integer quotas in a simple selector core.

Let J∼Hypergeometric(N,K,r), let g(j)∈[0,1] be the success fraction for a uniform j-subset of the K-site core, and extend it by zero above K. Define F(x)=E[g(Poisson(x))], μ=rK/N,
`A=1/r+1/K−1/N`, `B=1/r²+1/K²−1/N²`.
Uniformly over all such g, with r,K of order √N,

```
E[g(J)] = F(μ)
 − A μ² F″(μ)/2
 + (A²−B) μ² F″(μ)/4
 + (A²/2−B/6) μ³ F‴(μ)
 + A² μ⁴ F⁽⁴⁾(μ)/8
 + O(N^(−3/2)).
```

All derivatives use the moving finite **distinct-label** sequence g, not iid sampling inside the core. This is not a probability law for actual primes.

## Proof

The j-th binomial moment equals μ^j/j! times B_j=(r)_j(K)_j/(N)_j·μ^(−j). Newton expansion uses coefficients Δ^j g(0), bounded in absolute value by 2^j. For j≤N^(1/12), expand the logarithm of each factor (1−i/r)(1−i/K)/(1−i/N), i=0,…,j−1. Thus

```
log B_j = −A (j)_2/2 − B[(j)_3/6+(j)_2/4]
          + O(N^(−3/2) j⁴).
```

Here Σi²=(j)_3/3+(j)_2/2. Exponentiating adds the square term A²(j)_2²/8 with error O(N^(−3/2)(1+j⁶)); the exponent is uniformly small on the cutoff. Use (j)_2²=(j)_4+4(j)_3+2(j)_2, and sum each falling factorial against the Newton series for F. The large-j tail is smaller than any power of 1/N: 0≤B_j≤1, since each legal factor is at most 1 and the rest are zero, and the other terms have only polynomial factors against (2μ)^j/j!. This proves the uniform error order.

## A strict sign when the first term is zero

Make every pair forbidden in the omission core. Then g(0)=g(1)=1 and g(j)=0 for j≥2, so F(μ)=e^(−μ)(1+μ), and F″(1)=0. The positive leading correction at μ=1 is e^(−1)(A²/4−B/6). More explicitly take N=n², K=n, r=n+s for fixed integer s. Relative to each quota’s own Poisson forecast,

```
N [P−F(1+s/n)]  →  e^(−1)(2/3−s).
```

Thus the quota n is eventually **above** its Poisson forecast, while n+1 is **below** it. At n=1024 the scaled errors are approximately +0.24549 and −0.12275, against +2/(3e) and −1/(3e). This is a second-order statement; the meeting value at μ=1 does not give equality or a vanishing quota bias.

The numbers can be reproduced without simulating omissions: compute `p0=∏_(i<r)(1−K/(N−i))` and `P=p0(1+Kr/(N−K−r+1))`. Checks on unequal r,K and a bounded sequence with nonzero higher success fractions also gave bounded N^(3/2) residuals after the correction.
