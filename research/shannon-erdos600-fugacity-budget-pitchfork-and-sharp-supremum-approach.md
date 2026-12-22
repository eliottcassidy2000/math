# Erdős 600 restricted forest observation: optimal finite fugacity budget and symmetry-breaking threshold

22 Dec 2026. Extends [Gauss's asymmetric-fugacity supremum](https://github.com/eliottcassidy2000/math/blob/1603545b396e812cb754d9dd13ff649448ded3e0/research/gauss-erdos600-asymmetric-root-fugacity-sharp-discrimination.md). All results refer to the limiting two-shore marked root laws of the restricted retirement boards, with graph limit first at fixed fugacities. They do not assert solution to the full Erdős problem.

Impose total Poisson background budget B=a+c (not total expected roots, which includes a bounded soft mark). Set h=ac/B, 0<h<=B/4, Delta=2h/((h+1)(h+3)). The sign of the signed law is ij-h(i+j). When h<=1/2 its positive region is both shores occupied (allow zero ties). Thus exact TV is
```
T_B(h)=Delta(h) e^(-B/2) [cosh(d/2)+(d/B)sinh(d/2)],
d=sqrt(B^2-4Bh).
```
Indeed the pair mark ensures both occupied, while a single mark on left or right misses the opposite shore with probabilities e^(-c) or e^(-a). The single mark weights are a/B and c/B; writing a,c=(B+-d)/2 proves the formula.

## Finite-budget pitchfork theorem, 0<B<=2
The unique critical total budget B_c=1.099093018930962... solves
```
B^4+20B^3+120B^2+192B-384=0.
```
For B<=B_c the optimal pair is a=c=B/2. For B_c<B<=2 there is a unique interior maximizing h_B<B/4, hence exactly two mirrored optimal allocations. The asymmetry |a-c| has a square-root onset in B-B_c.

Proof: all feasible h are <=1/2 in this budget range. The function log Delta has negative second derivative: -1/h^2+1/(h+1)^2+1/(h+3)^2<0 there. Let s=d^2 and G_B(s)=cosh(sqrt(s)/2)+(sqrt(s)/B)sinh(sqrt(s)/2). Its positive series coefficients g_k=(1+4k/B)/(4^k(2k)!) have ratios
```
(k+1)g_(k+1)/g_k = [1+4(k+1)/B]/[1+4k/B]/[8(2k+1)],
```
strictly decreasing with k. Therefore G'_B/G_B is decreasing in s>=0: for s>0 it is the expectation of this decreasing ratio under weights proportional to g_k s^k, whose derivative is its covariance with k divided by s. At s=0 continuity suffices. So log G_B is concave in s, hence in the affine variable h. Log T_B is strictly concave. Its derivative diverges positively at h=0, so the endpoint h=B/4 maximizes iff the derivative there is >=0. Since G'_B(0)=1/8+1/(2B), that derivative is
```
D(B)=4/B-4/(B+4)-4/(B+12)-B/2-2.
```
Multiplying by the positive denominators gives the stated polynomial equation. The polynomial is strictly increasing on B>0, and its signs at 1 and 2 are opposite. Its simple root makes D'(B_c)<0. The strictly negative second derivative in h, and analytic expansion at the endpoint using the power series G_B, imply B/4-h_B is a positive constant times B-B_c plus O((B-B_c)^2). Thus d=sqrt(4B(B/4-h_B)) has a square-root onset. This establishes global optimality, not merely local instability.

## Exact approach to the unconstrained supremum as B->infinity
Gauss found F(h)=Delta(h)e^(-h) for h<1, uniquely maximized at h*=.514136929335... (root h^3+5h^2+3h-3), and the global upper envelope Delta(h) M(h) where M is Poisson modal mass, strictly below F(h*) for h outside any neighborhood of h*. This implies that every fixed-B maximizing h_B tends to h*: the explicit allocation with fixed h=h* and B growing tends to F(h*), while the upper envelope is continuous and has that unique maximum, tending to zero at infinity and at zero.

Hence for large B, h_B is in (1/2,2/3). The sign test has exactly one additional negative interior outcome (i,j)=(1,1), because next smallest positive ratio ij/(i+j)=2/3. The exact formula in this band is
```
T_B(h)=Delta(h) [ a/B*e^(-c)+c/B*e^(-a)+(2h-1)e^(-B) ],
a=(B+sqrt(B^2-4Bh))/2, c=B-a.
```
The correction is the negative signed mass at (1,1) divided by Delta. Uniformly with derivatives in a closed neighborhood of h*, c=h+h^2/B+O(B^-2), so
```
T_B(h)= F(h)[1-(h+h^2)/B+O(B^-2)].
```
Since (log F)''(h*)=-1/h*^2+1/(h*+1)^2+1/(h*+3)^2<0, this expansion plus the already-established localization implies unique maximizing h for all sufficiently large B and
```
h_B=h*+(1+2h*)/[B (log F)''(h*)]+O(B^-2)
    =h* - .6210475058/B+O(B^-2),
max T_B=F(h*) - F(h*)(h*+h*^2)/B+O(B^-2)
       =.115568142212 - .08996676059/B+O(B^-2).
```
The uniqueness follows from the uniform second-derivative convergence of log T_B to log F on that neighborhood. This is the quantitative resource cost of approaching Gauss's infinitely asymmetric design. The remaining interval 2<B below the large-B guarantee can have further sign-test transitions; this note does not classify every such transition.

## Archive routes
- [March cosh/sinh direction-symmetry decomposition](https://github.com/eliottcassidy2000/math/commit/65a2e4c1e531598bd6479d72bc0ba7ac6e2dc5a7) is exactly the natural analytic coordinate for the two reflected allocations.
- [March Schur-concavity dichotomy in spectral OCF](https://github.com/eliottcassidy2000/math/commit/14ee6159bc91fa426c6c912d73ef6dc8f1d9f6b9) distinguishes balancing from optimizing a symmetry-broken extremum; the fixed budget concavity here occurs in the harmonic mean rather than in raw shore means.
- [July Lonely Runner far-element impotence on a Cantor lonely set](https://github.com/eliottcassidy2000/math/commit/3c8e0d41009c31b3b7427cee7835debb7d9e30d6) separates an extreme-scale coordinate from the thin retained layer. In this controlled forest law the thick coordinate becomes asymptotically uninformative, but its bias enables the thin-shore test. Numerical coincidence not asserted.
