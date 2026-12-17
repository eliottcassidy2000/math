# Explicit fourth coefficient of the optimal scalar Artin mesh

Use the notation of the [third-order expansion](https://github.com/eliottcassidy2000/math/blob/c47d39a43e9f366162b5552307e271705d2979a4/research/artin-scalar-adaptive-mesh-sharp-endpoint-and-variance-cost.md): for positive nonincreasing C^6 envelope f let s be the square-root-mass coordinate, S its total span, g=dx/ds, a=(log g)', m=mean(a), and h=S/R. Write brackets for endpoint differences. The optimal cost through degree three is as before. Its **fourth coefficient**, multiplying h^4 with remainder O(h^5), is
```
S m^3 - (5m/4) integral a^2 + (1/2) integral a^3
      + [a^2/6 - m a/2]_0^S .
```
This is for the scalar proxy at fixed outer parameters, not the arithmetic source's uniform grid.

## Why first retuning suffices

Write Q(s,l) for the cost of a single cell of mass length l starting at s. Taylor expansion gives
```
Q=l^2+a l^3+b l^4+c l^5+O(l^6),
b=a'/3+7a^2/12, c=a''/12+5a a'/12+a^3/4 .
```
Use the smooth trial mesh s_i=t_i+h w(t_i), with t_i=ih, w(0)=0, w'=m-a, and hence w(S)=0. Lengths are h+h^2(m-a(t_i))+O(h^3). As in [the parallel mesh solver](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4201f4dbec5ef2392d8268cae82c1bce92607d24/research/artin-adaptive-bin-envelope-third-order-optimal-mesh.md), the Hessian in the length coordinates on max l_i≤Ch is 2I+O(h): diagonal correction O(h), off-diagonal O(h^2) since Q_sl=O(h^2), Q_ss=O(h^3) and the shared suffix has O(1/h) terms. The true optimum lies within this mesh bound by the third-order proof. On the smooth trial mesh the j-th gradient component is 2l_j+3a(s_j)l_j^2+sum_(i>j) a'(s_i)l_i^3+O(h^3), which equals 2h+h^2(2m+a(S))+O(h^3) using a suffix Riemann sum. The projected gradient norm is O(h^(5/2)), so strong convexity gives trial cost within O(h^5) of optimal.

## Evaluation

With v=m-a, expand the trial cell as h^2+h^3 A+h^4 B+h^5 C+O(h^6):
```
A=2v+a
B=v^2+v'+3av+w a'+b
C=v''/3+vv'+3av^2+3av'/2+3vw a'+w^2 a''/2+4bv+w b'+c .
```
The fourth coefficient of the sum by left-endpoint Euler–Maclaurin is integral C - [B]/2 + [A']/12. Insert b and c and integrate by parts, using w=0 at the endpoints and 2 integral w v a'=integral v^3. The boundary contribution is [a^2/6-m a/2]; the bulk integrand is a^3/4+3av^2+7a^2v/4+v^3 = m^3-5ma^2/4+a^3/2.

Checks: for constant a the exact finite cost is R((exp(a h)-1)/a)^2 (limit a=0 allowed), whose fourth coefficient is S a^3/4. For f(x)=exp(-2x), 0≤x≤1, the new coefficient is approximately 0.40776381; the exact smooth-trial cost after subtracting the first three terms and dividing by h^4 gives 0.42813339, 0.41809376, 0.41296238, 0.41037115 at R=32,64,128,256.
