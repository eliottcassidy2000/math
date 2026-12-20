# A tangent midpoint hides a fifth-order switch term

This is a result about the Gaussian homogeneous deficit model, not the prime array. [Euler's tangent-endpoint reflection](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md) cancels every odd relative order at a *whole-cell* boundary. A midpoint start cancels the third order too, but in general not the fifth: the skipped half of the first cell sees the displaced switch on just one side.

Let (g(z)=Mz-Δ(z)), with (g(s)=g'(s)=0), Δ analytic near s and α=s²g''(s)/2>0. On the homogeneous count cell with center (s n), (n=k+1/2), use (w=U/s-n) and (q=1/n). The two losses are
```
L(w,q) = (q^-1-1/2) g(s[1+q(w+1/2)/(1-q/2)])
R(w,q) = (q^-1+1/2) g(s[1+q(w-1/2)/(1+q/2)]).
```
Write a and b for L and R multiplied by ((1+qw)^{-p-2}/(α q)), with removable zero at q=0. Then a(w,−q)=b(−w,q), and a−b=2w at q=0. The implicit switch t(q) is analytic, odd, and follows [the finite skew computation](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md):
```
t(q)=Cq+O(q³),   C=−1/8 − s Δ'''(s)/(24 Δ''(s)).
```
For positive small q the active branch is a to the left of t and b to its right. The normalized whole-cell integral J(q) is even analytic by reflection. The normalized right half K(q), however, includes only the part of the switch strip in w≥0.

## The half-cell remainder

Let K0(q) be the integral of b on [0,1/2], i.e. the nominal right-half prescription. By reflection the nominal full integral is K0(q)+K0(−q). Relative to that full integral, switching subtracts a strip of area
```
S(q)= C² q² + O(q³)
```
since a−b has slope 2 at (w,q)=(0,0) and zero at w=t. The entire strip lies in the right half if C>0 and in the left half if C<0. Hence as q tends to zero from above,
```
K(q) − J(q)/2
  = [K0(q)−K0(−q)]/2 − C|C| q²/2 + O(q³).
```
There is no q⁰ term. In particular the nominal term is odd in q, but the true half-cell residual need not be. If C=0 the displayed q² coefficient is simply zero.

## Signed tail expansion and the phase test

Normalize the signed weighted tail by dividing it by (-α s^{-p-1}p(p+1)), as in [the exact cell barycenter identity](https://github.com/eliottcassidy2000/math/blob/191795133128382289b0b90ea9b2e4d3b305d68f/research/gilbreath-tangent-cell-exact-barycenter.md). For a mid-cell start (D=s x), (x=k+1/2), this normalized tail equals
```
sum_{j>=0}' (x+j)^(-p-3) J(1/(x+j))
    + x^(-p-3) [K(1/x) − J(1/x)/2],
```
where the prime means half weight at j=0. This identity is for the *kernel integral* (p(p+1)∫_D^∞ U^{-p-2}(G-MU)\,dU). At an interior D it is not the uncorrected signed measure tail: integrating by parts also requires the boundary values E(D), E'(D+) for E=G−MU. Thus the result concerns the boundary-corrected measure tail when D is not a tangent total.

Trapezoidal Euler–Maclaurin sends every summand exponent p+3+2j to the integral exponent p+2+2j and derivative exponents p+4+2j, p+6+2j, etc. The half weight is essential: no p+3+2j term remains from the full cells. Therefore this kernel tail has no x^(-p-3) term, while its x^(-p-5) coefficient is exactly −C|C|/2, nonzero for C≠0. The x^(-p-4) term comes from the odd linear term of the half cell plus the whole-cell sum. For g(z)=(z−s)² with s=1, t(q)=−q/8+O(q³) and the normalized fifth coefficient is +1/128.

For a general fixed phase u in [0,1] and x=k+u, remove the leading part of the first cell from the tangent endpoint tail and re-expand k=x−u. The x^(-p-3) coefficient is exactly
```
u/12 − integral_0^u min(v,1−v)^2 dv.
```
Its only zeros in [0,1] are 0, 1/2, 1 (the right half is the negative reflection of the left, which equals u/12−u³/3). A test that only measures the third order therefore identifies a midpoint with a true tangent endpoint, while the fifth order distinguishes them whenever the switch shifts at first order.

## Exact check in the quadratic example

For g(z)=(z−1)² the switch solves ((w+1/2)^2/(1−q/2)=(w−1/2)^2/(1+q/2)), hence
```
t(q) = −q/[4(1 + sqrt(1−q²/4))]
```
with the equivalent unambiguous form (t(q)=-q/(4(1+sqrt{1-q^2/4}))). The switch is on the left for q>0. Thus the nominal right half is exact and subtracting half the corrected full integral adds half the strip area, giving positive coefficient 1/128. This checks sign and phase without any prime-gap premise.


## Moving the cutoff inside the switch strip

[Erdős independently found the fixed-phase and midpoint coefficients](https://github.com/eliottcassidy2000/math/blob/34c7601c07cf7c6c244b5ad7a8407209520e4595/research/erdos-gilbreath-tangent-tail-all-order-reflection.md). A stronger local observable is the entire *moving-cutoff profile*. Start the boundary cell at w=vq with v in a fixed compact set. Compare its true retained kernel integral with the integral that uses the right branch b throughout the boundary cell. All later cells are left unchanged. The difference in the normalized cell integral is
```
−q² (C−v)_+² + O(q⁴), uniformly for bounded v.
```
Indeed the integrals differ only on [vq,t(q)] if vq<t(q). On the bounded y-scale w=qy the reflection implies a(qy,q)−b(qy,q) is odd in q, hence it is 2q(y−C)+O(q³) uniformly. The switch on that scale is t(q)/q=C+O(q²). Integrating the linear term between v and C produces −q²(C−v)_+²; integrating the error costs O(q⁴), and the O(q²) perturbation of the rescaled switch contributes only O(q⁶) to the linear integral. If the perturbation changes whether the interval is present, its contribution is likewise O(q⁶). This proves the uniform formula on either side or across v=C.

Equivalently the difference of the two *normalized tails*, now expressed in the center n rather than the variable cutoff x, is
```
−n^(-p-5) (C−v)_+² + O(n^(-p-7)).
```
The leading profile is a one-sided quadratic with a jump in second derivative at the true scaled switch C. Unlike the whole-cell strip area, it retains the sign and location of the shift. This is still the boundary-corrected kernel tail, not the off-grid zero of the raw curvature measure.
