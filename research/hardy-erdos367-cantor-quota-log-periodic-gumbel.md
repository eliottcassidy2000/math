# Cantor-shaped Pell quotas add a log-periodic Gumbel centering

In [Heraclitus's quota ridge](https://github.com/eliottcassidy2000/math/blob/8585a70305c06391489954bdf66b5a9156967cc2/research/heraclitus-erdos367-heterogeneous-pell-quota-ridge.md), one hardest point changes the log-log correction. Replace that point by the middle-thirds Cantor set K. The codimension now determines the log-log term, but is not enough for the order-one term: the triadic phase genuinely survives in the Gumbel centering.

Work in the same varying-ratio marked Pell model and resolved-label regime as the cited note. Put L=log m, n=floor(αL), α,ν>0, and give label i quota
```
1+max(0,n−floor(L dist(i/m,K)^ν)).
```
Put d=1−log₃2, let s_m>1 solve n(s_m−1−log s_m)=L, and set r_m=1/s_m, η_m=1−r_m. Define P(t)=3^(d{t})(1+3^(−{t})), θ=log₃(L^(1/ν)/2), and
```
D_ν(r,θ) = 2^d(1−r) Σ_{j≥1} r^(j−1) j^(d/ν) P(θ−log₃(j)/ν).
```
The Gumbel center, in the independent Poisson clock units (physical ticks divided by 4H), is
```
μ_m(u)= n s_m +
 [−(log(2πn))/2 − (d/ν) log L + log(D_ν(r_m,θ)/(1−r_m)) + u]/η_m.
```
At this time the probability all quotas are reached tends to exp(−exp(−u)). The underfilled labels in original location i/m converge to a Poisson process of total mean exp(−u) distributed by the standard Cantor probability measure. Conditional shortfalls beyond each label's own quota-minus-one retain the geometric law with ratio r=lim r_m. This uses the pinned varying-ratio Poisson coupling, not a statement for any fixed arithmetic ratio or an unrestricted #367 bound.

## The tube supplies both dimension and phase

For 0<ε<1/2, put k=floor(log₃(1/(2ε))) and x=2ε·3^k. The length V(ε) of the ε-neighborhood of K in [0,1] is exactly
```
V(ε) = (2/3)^k + 2ε(2^k−1)
     = (2ε)^d P(log₃(1/(2ε))) − 2ε.
```
Indeed each removed gap of length greater than 2ε loses its middle segment and no shorter gap does. The endpoints in this identity have no measure, so ties do not matter. Geometric summation of the weight on each floor interval now gives
```
∫₀¹ r^floor(L dist(x,K)^ν) dx
 = (1−r) Σ_{j≥1} r^(j−1) V((j/L)^(1/ν))
 = L^(−d/ν) D_ν(r,θ) + O(L^(−1/ν)).
```
The formula is uniform for r in a compact subinterval of (0,1); terms with ε≥1/2 are exponentially small. The same estimate holds for the discrete location grid i/m. Each tube at scale ε>0 has O(1+ε^(−log₃2)) components; its grid proportion differs from its length by at most twice this divided by m. Summing the geometric weights adds only O((1+L^((log₃2)/ν))/m).

## The phase cannot wash out

The function P is continuous and periodic because 3^d=3/2. Its k-th complex Fourier coefficient is
```
(1/2)[1/(d ln3−2πik) − 1/((d−1)ln3−2πik)],
```
which never vanishes. The series defining D convolves P with a positive, nonzero pure point measure on the circle supported on phases log₃(j)/ν modulo one, with weights proportional to r^(j−1)j^(d/ν). If D were constant, all nonzero Fourier coefficients of that measure would vanish. Fourier uniqueness would make it uniform Lebesgue measure, contradicting its atoms. Thus D is nonconstant for every 0<r<1. In particular deleting the phase correction while keeping the codimension generally gives different subsequential Gumbel shifts. The mechanism is the triadic analogue of the [continuous Collatz escape phase inversion](https://github.com/eliottcassidy2000/math/blob/1dd714eaf48755c91068c5765c07fd8876daf234/research/hardy-collatz-escape-phase-mellin-inverse-dictionary.md): the kernel has no missing Fourier modes, but here the underlying phase register is discrete and the scale ratio is 3.

## Transfer to quota counts

For p₀=P(Poisson(μ)≤n), the cited Stirling estimate gives m p₀∼exp[−η_m(μ−n s_m)]/[(1−r_m)√(2πn)] at μ−n s_m=O(log L). A depression a by a fixed number of levels makes that probability asymptotically p₀ r_m^a; uniformly, its ratio is at most (n/μ)^a for 0≤a≤n. For a>n the clipped threshold zero has ratio at most (n/μ)^n. The weighted tube estimates hold with any slightly larger fixed ratio r′<1. In particular, summing over integer depressions a≥A gives O(L^(−d/ν) times an exponentially decaying function of A), because the number of labels with a<j is O(m(j/L)^(d/ν)) plus the tube-grid error. This justifies the fixed-level asymptotic on the relative L^(−d/ν) scale, including its order-one phase factor.

At the stated center the expected underfill count tends to exp(−u); the largest single-label probability vanishes. Independent Poisson counts then give the Gumbel law and the Poisson process assertion before transfer by the cited joint total-variation estimate. For locations, inside any fixed level-h Cantor interval the nearest Cantor point lies within that interval. Its tube volume contribution is exactly 3^(−h)V(3^hε); the leading phase is unchanged by the integer shift h and the leading volume fraction is 2^(−h). Contributions in the finitely many complementary gaps of any fixed level are O(ε), hence are negligible on the weighted L^(−d/ν) scale. The limiting normalized location measure therefore assigns 2^(−h) to every level-h interval. The conditional shortfall statement follows from the same Poisson mass ratio at bounded depressions and the same geometric domination used for the location limit.
