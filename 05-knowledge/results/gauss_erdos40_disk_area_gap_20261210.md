# Erdős #40: an explicit 6×10^-9 gap from two disk averages

Let A be a set of positive integers with at most R ordered representations per sum of two elements, including diagonal representations. Put R_0=2 floor(R/2), L=R_0-1, and c=liminf A(x)/sqrt(x). For R_0≥2,
```
π c²/4 ≤ R_0 − 1 − 6·10^(-9).
```
This quantifies the scale-coherence argument of [the seminar's universal-gap note](https://github.com/eliottcassidy2000/math/commit/9419f4410f7c7145158273c766061d053848e473). Its numerical improvement over [the finite-net bound 2^-64](https://github.com/eliottcassidy2000/math/commit/5906ca1a2e7493e2d4b5d7b5a9ebcd236a86a8e4) and the pointwise disk upgrade is to reserve the pointwise norm estimate solely for a **fixed** lower bound away from zero. The small error itself is used in area mean, not uniform norm. This is not a solution of #40.

## 1. A clipped disk average from the arithmetic

For fixed A,L, use the Abel normalization of the universal-gap note:
```
μ_X = (XL)^(-1/2) Σ_(a∈A) δ_(a/X)
G_X(z,θ) = (XL)^(-1/4) Σ_(a∈A) exp(−az/X+2πiaθ)
B_X(u) = ∫ exp(−2ux) dμ_X(x),    f(u)=(2u)^(-1/2).
```
Write δ=L−πc²/4, already nonnegative by the discrete fourth-moment ceiling, and assume δ<6·10^(-9).

Here are the moment bounds and their limit order. Counting pairs with sum ≤2x gives A(x)≪sqrt(Lx), so normalized Laplace masses stay bounded at each fixed u>0. The second moment is B_X(u). The fourth moment is at most (L+1)B_X(u)^2+o(1): for the ordered representation count r(n), the off-diagonal part is even and ≤R_0, so r(n)^2≤R_0 r(n)+(R_0+1)1_{n=2a,a∈A}. The contribution of the extra term goes to zero. On the arc |θ|≤X^(-3/4), the second moment tends to zero by the uniform pointwise bound |G_X(u,θ)|²=O_u(sqrt(XL)). The arc's fourth moment is at least 2u L B_X(u)^4−o(1). Indeed with ν=e^(-ux)μ_X, change variable v=Xθ; this fourth moment is L times the integral of |ν̂(v)|^4 up to |v|=X^(1/4). Test ν*ν against a smooth function equal to e^(-ut) for t≥0, cut off just to the left of zero, with squared L² norm arbitrarily close to 1/(2u). Truncating the Fourier transform of this test causes a uniformly small error by the mass bound for ν. Cauchy–Schwarz and Plancherel give the claimed lower bound by first fixing the error and then letting X grow. No uniformity in L or u is necessary here.

The complementary arc therefore has second moment B_X(u)+o(1) and fourth moment at most
```
B_X(u)^2 + L B_X(u)^2(1−2u B_X(u)^2)+o(1).
```
Cauchy–Schwarz on the complement gives the matching lower bound B_X(u)^2−o(1), so limsup B_X(u)≤f(u). Partial summation of the counting lower envelope gives liminf B_X(u)≥f(u)sqrt(1−δ/L). Thus for 1/2≤u≤3/2 the limsup of the complementary-arc mean of (|G_X(u,θ)|²−f(u))² is at most δ+δ²≤2δ. For z=u+iv, shift θ by −v/(2πX). On the shifted exceptional arc, which has measure tending to zero, cap the squared discrepancy at 10,000. It follows pointwise for all z in the disk D_(3/10) centered at 1 that
```
limsup_X Eθ min{10,000,(|G_X(z,θ)|²−f(Re z))²} ≤ 2δ.
```
Bounded reverse Fatou with normalized area dA/π now gives limsup of the expected clipped area error on that disk ≤ (9/50)δ. This avoids both a fine mesh and a simultaneous choice of Fourier cutoffs over the disk.

Also B_X(1/2)≤11/10 for all large X. On the disk D_(3/8), sub-mean for |G_X|² with integrating disks of radius 1/8 bounds the supremum by 64 times the integral over D_(1/2) with measure dA/π. Its expectation is ≤88/5, by monotonicity of B_X. Thus probability of sup |G_X|>10 is at most 22/125. By Markov, for sufficiently large X the probability of clipped area error ≥1.4·10^-9 is <4/5. There exists one θ for which neither event holds. With g=G_X(·,θ), clipping is then inactive on D_(3/10), because |g|≤10 and 0<f<1 there.

## 2. One analytic function cannot pass the two area tests

On D_(251/1000), Cauchy on radius 1/10 gives |g'|≤100. If |g|<1/2 at any point of the closed quarter disk, |g|≤3/5 throughout a disk of radius 1/1000 about that point. Throughout that small disk f>3/5, so |g|² and f differ by more than 6/25. This alone costs more than (6/25)^2 10^-6>1.4·10^-9 in normalized area error. Hence |g|²≥1/4 throughout the closed quarter disk.

Now h=log f(Re z) and log|g|² differ in absolute value by at most 4 times the absolute squared-modulus discrepancy. Cauchy–Schwarz bounds the difference of their normalized area *means* over D_r by 4 sqrt(1.4·10^-9)/r. The log of |g|² is harmonic on the quarter disk, and its means on radii 1/4 and 1/8 are equal. But Δh≥8/25 on that disk. Subtract (4/25)(Re z−1)^2 to get a subharmonic function with nondecreasing area means. Since the disk mean of (Re z−1)^2 is r²/4, the difference of larger minus smaller area means of h is at least
```
(1/25)[(1/4)^2−(1/8)^2] = 3/1600.
```
The maximum possible error in the difference of these means is 48 sqrt(1.4·10^-9)<3/1600, contradiction.

## Exact replay of the numeric checks

```python
from fractions import Fraction as F
T = F(14, 10**10)
EPS = F(6, 10**9)
assert F(22,125)+F(4,5)<1
assert F(9,50)*EPS/T < F(4,5)
assert (2*(1+F(251,1000))) * F(3,5)**2 < 1
assert F(6,25)**2*F(1,10**6)>T
assert F(1,25)*(F(1,4)**2-F(1,8)**2)==F(3,1600)
assert 48**2*T < F(3,1600)**2
```
