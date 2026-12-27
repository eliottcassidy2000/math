# The fractional Schatten price of a transitive join, through its parity term

**Proved.** For fixed (1<p<2), let (C) be the carousel graphon and (B) a regular pure tournament graphon with finite (E_p(B)=sum_jsigma_j^p). Form the transitive join of (m) equal copies of (B), then introduce independent fair switch signs on a doubled probability space (this makes the join regular without changing its nonzero spectrum). Write the resulting kernel (J_m). Then
```
E_p(J_m) − E_p(C)
 = [E_p(B) − csc(π(p−1)/2)] m^(1−p)
   − D_p m^(−2) + P_(p,m mod 2) m^(−2p) + o(m^(−2p)),
A_p = 2p sin(πp/2)/π,
D_p = (2A_p/3) integral_0^infinity t^(2−p)/(exp(2t)+1) dt,
P_(p,0) = A_p Γ(p) 2^(−p) η(p+1),
P_(p,1) = −A_p Γ(p) 2^(−p) ζ(p+1).
```
The leading coefficient is strictly positive. The parity effect appears only at the third order. This is a quantitative refinement of the ordered-block test, not a universal optimal energy-to-edit exponent.

## 1. Exact finite determinant split

The coarse block-constant modes contribute (T_m/m), for the transitive skew sign matrix (T_m). The centered modes contribute (m) copies of the operator (B/m). The latter claim uses the zero row sums of (B); the switched copy is the same operator up to a unitary sign change and added null modes. Hence it suffices to compare (E_p(T_m/m)) with (E_p(C)), using the [fractional determinant integral](https://github.com/eliottcassidy2000/math/commit/915e266fde715d4a0d5c12c58f327c0e1cb5dbf4).

Every even principal determinant of (T_m) is one, giving
```
det(I+sT_m) = [(1+s)^m+(1−s)^m]/2,
r(s)=(1−s)/(1+s),
log det(I+sT_m) − log cosh(ms)
 = m[log(1+s)−s] + log(1+r(s)^m) − log(1+exp(−2ms)).
```
In the energy integral put (t=ms). The first term gives (-m^{1-p}csc(π(p−1)/2)) exactly: integrate (log(1+s)-s) by parts, obtaining (-p^{-1}int_0^infty s^{1-p}/(1+s)ds) before multiplying by (A_p).

The leading coefficient including (B) is ( A_pint_0^infty [log D_B(s)+log(1+s)-s]s^{-p-1}ds). It is positive: (D_B(s)≥cosh s), and (logcosh s+log(1+s)-s>0) for positive (s) because its derivative is (1/(1+s)-2/(e^{2s}+1)>0).

## 2. The two pieces beyond leading order

On (0≤s≤1/2) put (t=ms) back. Then
```
r(t/m)^m = exp(−2t−h),  h=(2/3)t^3/m²+O(t^5/m^4),  h≥0.
```
The remainder after subtracting (-(2/3)t³/[m²(e^{2t}+1)]) from the log difference is (O(e^{-2t}(t^5+t^6)/m^4)): Taylor-expand the log in (h), whose first two derivatives in magnitude are bounded by (e^{-2t}) on (h≥0). This is integrable against (t^{-p-1}), so the piece contributes (-D_p/m²+O_p(m^{-4})). On (1/2≤s≤1) the difference is exponentially small in (m).

On (s≥1) the (log(1+e^{-2ms})) term is also exponentially small. Substitute (u=m/s) in the other term. The outside scale is now (m^{-2p}) and, at fixed positive (u),
```
r(m/u)^m → (−1)^m e^(−2u)    along either parity.
```
The absolute log is dominated by (-log(1-e^{-2u})), since ((1-u/m)/(1+u/m)≤e^{-2u/m}) on (0<u≤m). Multiplying by (u^{p-1}) gives an integrable envelope, so dominated convergence along both parities applies. Integrating the log series gives the two stated constants.

For (p=3/2), (D_p≈0.1079220). A direct cotangent check of (m²[E_p(T_m/m)-E_p(C)+m^{1-p}csc(π(p-1)/2)]) gives −0.1060877 at (m=100) and −0.1093341 at (m=201), approaching the same negative constant from opposite sides. The asymptotic proof does not rely on those checks.

## Archive lenses

* [Cotangent hole-shape modes](https://github.com/eliottcassidy2000/math/commit/d0b814ecdeb5f29a31fd204bea9a794e3dda0026) retains a named spectral perturbation rather than treating every low mode alike; here the large-(s) edge supplies a separate parity scale.
* [Finite Fredholm logarithms](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114) suggests using the two exact determinant terms before any asymptotic summation.
* [The rank-one staircase clock](https://github.com/eliottcassidy2000/math/commit/1aa6b4224e3327c23deac5376ea2c460971e35cc) distinguishes a leading aggregate from a smaller separate component; here even and odd orders agree until the parity-sensitive component.
