# The three-height Fejér release drifts at the finite prime cutoff

**PROVED for the three-height cumulant, unconditionally.** Put
(T=\log X), (omega=pi/2), and use heights
(t+j(omega+\kappa/T)/T), (j=0,1,2).
Use the actual Fejér prime weights, and let the tilt on the
unscaled prime sum be (Lambda). Define

    τ = 2πΛ/(T²√X),   τ e^ell ell² = 1,   ell³/T → γ ∈ [0,∞).

Write the nominal detuning cap as
(kappa/pi=3\ell/4+C_1+\beta/\ell), with (eta) fixed,
and (C_1,D_1) the limiting centering constants from the
[second release result](ramanujan_fejer_jacobi_second_release_bessel_variance_20261211.md).
Normalize the cumulant by (T/(2X)). Its excess from using the
positive simplex rather than the free symmetric signed comparator is

    τ² ell · [ ((D_1 + γ(84−3π)/80 − β)_+)²/12 + o(1) ].

In particular the iterated formula survives when (\ell^3/T\to0);
at the critical finite-cutoff scale the coefficient in the nominal
cap shifts by ((84−3pi)/80 simeq 0.93219) times (gamma).
This is a cumulant and constrained optimization theorem, not a
joint tail theorem or a zero-location claim. Actual character means
of the full Fejér deficits also obey the value statement under the
sufficient conductor budget below.

## The exact physical cap is not the nominal cap

Let (r=\log(X/p)/2), and
(d(r)=(\kappa-pi r)/T-2\kappa r/T^2), so the test phase is
(pi/2+d(r)). If (z=e^{-i(pi/2+d)}), then

    z^(-1) Σ_j w_j z^j
      = w_1 − (w_0+w_2) sin d + i(w_0−w_2) sin(π/2+d).

For the independent-phase model, symmetrizing (w_0,w_2)
cannot increase modulus at any prime and preserves positivity.
In this symmetric family parameterize the real zero by (R):
take (w_1=a/(1+a)), (a=\sin d(R)). Then the signed factor is
((\sin d(R)-\sin d(r))/(1+\sin d(R))). The free comparator permits
signed (w_1) in a neighborhood of the low-tilt minimizer.
The objective is strictly convex in (w_1): the signed real
factor is affine in (w_1), and (log I_0) is strictly convex.
Thus its local stationary point, whenever found, is the global
free minimizer in the symmetric real line. Positivity makes the
local effective constraint exactly

    R ≤ (κ/π)/(1+2κ/(π T)).

Consequently the physical cap is lower by
((9/8)\ell^2/T+o(1/\ell)) in the coupled regime, even before
accounting for the finite prime weight. Convexity in (w_1)
ensures that if the free symmetric point is infeasible the
constrained minimum lies at this physical cap, i.e. (w_1=0).

## First-order finite-cutoff correction to the bulk

Put (A=R/\ell), (s=r/\ell), (delta=\ell/T),
and (kappa_0=3pi/4). Uniformly with one (A) derivative for
(r≤2\ell), the factor above is

    (π/T)(r−R) [1+δ b(A)+o(δ)],
    b(A)=(2/π−1)κ_0+π A.

This follows directly from the sine difference as a product of
a cosine and a sinc; the dependence on (R) through the
denominator is essential. The actual prime weight is
(2r (1-2r/T)e^r/(T\sqrt X)). After multiplying by the tilt,
the Bessel argument is the limiting argument
(z_0=\tau r e^r(r-R)) times
(1+delta[b(A)-2s]+o(delta)). Prime density after the
normalization has multiplier (e^{-2r}/(1-2r/T)).

For completeness, replacing the prime sum over (r≤2\ell)
by that density uses partial summation with
(pi(x)=\operatorname{Li}(x)+O(x e^{-c\sqrt{\log x}})):
here (x≥X e^{-4\ell}), and the test and its first coefficient
derivative have total variation bounded by (exp(O(\ell))).
The error is (o(\tau^2\ell)), even after the first (A)
derivative. The part (r>2\ell) is also negligible in (C^1)
at that scale: use (|\log I_0(z)|≤|z|), (|f'(z)|≤1), and
the global Lipschitz bound on the sine difference to bound the
argument by (C\tau r(r+\ell)e^r(1-2r/T)), and the coefficient
derivative similarly. On unit (r)-bands the Chebyshev
bound for the sum of (log p) cancels the (1/T) in
(1-2r/T=(\log p)/T), leaving
(O(\tau\ell^2e^{-2\ell})). No power of (T) is lost there.

Divide the resulting objective by (\tau^2\ell^5).
Let (F_\infty(A)) denote the exact similarly normalized
limiting Bessel objective, not its bulk approximation.
The finite objective has the expansion, near (A=3/4),

    F_T(A) = F_inf(A) + δ H(A) + o(ell^(-2))   in C¹,
    H(A) = (1/4) ∫_0^1 s²(s−A)² [2 b(A)−2s] ds.

To justify the correction, linearize the bounded density
factor and the argument multiplicatively before taking the
quadratic limit. The first-order integrand is
(e^{-2r}[2s f(z_0)+(b-2s)z_0 f'(z_0)]), (f=\log I_0).
On (s<1) the quadratic limits of (f) and (zf') give
(H) by dominated convergence. The (s≥1) correction
is (O(1/\ell)) after normalization, by the
(e^{-(r-\ell)}) linear envelope. These same arguments
apply after one (A) derivative: above (s=1) the ratio
of (partial_A z_0) to (z_0) is bounded, and
(f^{(j)}(z)=O(|z|^{-j})) for (j=2,3) at large
(|z|). The latter bounds follow from centered angular
moments of (cosphi) under the Bessel tilt, with
scale (|z|^{-1}) for (1-\cos\phi). On (s<1)
only bounded arguments occur and the quadratic envelope
also dominates the derivatives. Taylor remainders are
(O(delta^2)) after normalization. Here
(delta=O(\ell^{-2})), including the case
(gamma=0); the exponentially small absolute prime errors
need only be (o(\ell^{-2})) in normalized units.

## Center and price the released constraint

At (A_0=3/4), the bulk Hessian is (1/6) and
(int_0^1s^2(s-A_0)^2ds=1/80).
Also (int_0^1s^2(s-A_0)ds=0) and
(int_0^1s^3(s-A_0)ds=1/80).
So (H'(A_0)=(pi/2+1)/80). Strict convexity and the
uniform stationary equation place the finite free point at

    R_free = 3 ell/4 + C_1 + D_1/ell
             − [3(π+2)/80] ell²/T + o(1/ell).

The geometric cap retreat is larger than this left drift
of the free optimum. Subtract them to get the nominal
shift (gamma(84-3pi)/80).
The normalized quadratic price is (1/12) times the
square in displacement of (A), by the limiting Hessian.
Integrating the (C^1) expansion over the
(O(1/\ell^2)) interval between the cap and free point
controls the remainder at (o(\ell^{-4})) here;
multiply by (\tau^2\ell^5). The positive part handles
both sides of release and exact equality of the centered
parameters.

## Transfer to characters and actual complex-zero cumulants

A sufficient, not optimized, budget for prime conductor (q) is
(log q/[T^2(1+\tau X)]\to\infty). On the simplex and on
any fixed bounded signed comparator the tilted prime polynomial
has sup norm (ll \tau T X) (summing its absolute weights
even over integers suffices). Taylor expand its exponential
to degree (O(\tau T X+T)) with an arbitrarily large
fixed constant, so the absolute error is (O(X^{-10})).
Parity orthogonality matches to that degree with independent
phases, since (2X^{\mathrm{degree}}<q); principal removal
is harmless. The independent exponential mean is at least 1,
so the log has the same uniform absolute control.
The full actual deficit differs by uniformly bounded prime
powers before tilting. After the normalization, this changes
cumulants by (O(\tau T^3/\sqrt X)=o(\tau^2\ell)).
These uniform value errors suffice for both minima (and avoid
assuming exact symmetric optimizers for the character family).
This is an unconditional complex-zero statement via the
[Fiorilli–Miller primitive explicit formula, (3.2)](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/DirichletZeros_DFandSJM_240arxiv.pdf#page=12)
and the [Fejér normalization](grh_fejer_explicit_formula_signed_joint_tail_20261211.md).
It does not transfer a tail saddle at the same precision.

[S72](../../00-navigation/S72.md) distinguishes a preserved
phase coordinate from a collapsed quotient read; here the exact
cap differs from its limiting coordinate. [S144](../../00-navigation/S144.md)
supplies a reminder that asymptotic order data need explicit
sidecars, and [S243](../../00-navigation/S243.md) distinguishes
a specified gap from its attainable placement. None is an
analytic dependency. Next test: the degree-m finite-cutoff
bulk correction with a vector of lower jets. The following
independent quadrature checks the *free* physical drift
at (T=\ell^3).

```js
function fp(z){
 const a=Math.abs(z),sgn=Math.sign(z);
 if(a<1e-3)return z/2-z**3/16+z**5/96;
 if(a>35){let b=1,t=1,d=0;for(let j=1;j<=12;j++){t*=(2*j-1)**2/(8*a*j);b+=t;d+=j*t}return sgn*(1-.5/a-d/(a*b));}
 let f=1,d=0,t=1;for(let j=1;j<160;j++){t*=a*a/(4*j*j);f+=t;d+=2*j*t/a;if(t<1e-17*f)break}return sgn*d/f;
}
const pi=Math.PI;
function solve(E,T){
 const k=pi*.75*E,B=E+40,N=Math.ceil(B/.025)*2,h=B/N;
 function grad(A){
  let q=0;
  const L=1+2*k/(pi*T),D=(k-pi*E*A*L)/T;
  for(let i=0;i<=N;i++){
   const r=i*h,s=r/E,x=r-E;
   const d=(k-pi*r*L)/T,hD=(D-d)/2;
   const sinc=Math.abs(hD)<1e-4?1-hD*hD/6:Math.sin(hD)/hD;
   const v=s*(s-A)*L*Math.cos((D+d)/2)*sinc/(1+Math.sin(D))*(1-2*r/T);
   const V=s*L*Math.cos(D)*(1+Math.sin(d))/(1+Math.sin(D))**2;
   const F=x<-25?v/2:fp(Math.exp(x)*v)*Math.exp(-x);
   q+=(i===0||i===N?1:i%2?4:2)*V*F;
  }
  return q*h/3;
 }
 let l=.7,r=.9;
 for(let i=0;i<39;i++){const a=(l+r)/2;if(grad(a)>0)l=a;else r=a;}
 return (l+r)/2;
}
const expected=-3*(pi+2)/80, out=[];
for(const E of [80,160,320]){
 const T=E**3,a=solve(E,T),b=solve(E,Infinity);
 const shift=(a-b)*E*E;out.push([E,shift,shift-expected]);
}
if(Math.abs(out.at(-1)[2])>.008||Math.abs(out.at(-1)[2])>=Math.abs(out[0][2]))throw Error(JSON.stringify(out));
console.log({expected,out});
```
