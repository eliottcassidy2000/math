# The second Fejér–Jacobi release shift is a variance of Bessel-zero logs

**PROVED, limiting cumulant; fixed degree m.** Let
`J_tau(P)=int_0^infinity exp(-2r) log I_0(tau r exp(r) P(r)) dr` for
real monic P of degree m>=1. Set tau exp(ell) ell^(m+1)=1,
s_m=m(m+2)/(2m+2). With T_m=binom(2m+2,m), let U=log j where j is
a positive zero of J_0, each given probability 4/j^2. Write mu=E U
and V=Var U. Then the unrestricted optimizer's physical root sum is

    s_m ell + C_m + D_m/ell + o(1/ell),

    C_m = s_m (mu + log T_m),
    D_m = 2 s_m [m(m+2)(pi^2/24 + V/2)
                   - (m+1)(mu + log T_m)/2].

The earlier [first boundary result](ramanujan_fejer_jacobi_edge_loglog_release_20261211.md)
determined C_m. Although individual second-order terms have squared
logs of T_m, those terms cancel in D_m. The genuinely new spectral input
is the *variance*, not the next raw Bessel moment in isolation.

For a physical root-sum cap s_m ell+C_m+beta/ell, fixed beta, the excess
of the constrained minimum over the free minimum is now

    tau^2 ell^(2m-1) [ h_(m-1)/4 * (D_m-beta)_+^2 + o(1) ],

where h_j is the monic Jacobi squared norm below. This is inward of the
previous order-one centered window. It is still an iterated asymptotic
in the large-conductor limiting cumulant, not a coupled conductor limit
or a statement about GRH.

## Retain the slope in the boundary profile

Write P(r)=ell^m Q(r/ell), let epsilon=1/ell, f=log I_0 and

    phi(x,u)=exp(-2x) f(exp(x) u) - (u^2/4) 1_(x<0),
    B(u)=int_R phi(x,u) dx,    M(u)=int_R x phi(x,u) dx.

Let u=Q(1), v=Q(1)+Q'(1). Near the monic Jacobi optimizer the normalized
functional F=J_tau/(tau^2 ell^(2m+3)) obeys the coefficient-C^1 expansion

    F(Q) = (1/4) int_0^1 s^2 Q(s)^2 ds
             + epsilon B(u) + epsilon^2 v M'(u) + o(epsilon^2).   (1)

Indeed the exact non-bulk term is epsilon times the integral of
phi(x,G(1+epsilon x)) over x>=-1/epsilon, G(s)=sQ(s).
Differentiating the edge integral at epsilon=0 gives v M'(u).
The same argument after one coefficient derivative uses phi_u, phi_uu.
For x<=0, on bounded s between 0 and 1 the quadratic cancellation gives
O(exp(2x)) as x->-infinity, also after those derivatives. Contributions
from x below -1/epsilon in the limiting integrals are exponentially
small. For x>=0, G(s) is uniformly bounded below near the monic Jacobi
polynomial, because all its roots lie in (0,1); G(s) grows at most
polynomially in x for epsilon<=1. Use f(z)=O(|z|), |f'|<=1 and
f''(z)=O(z^-2) for positive large z (the tilted angular variance
bound from the first-edge proof). Even after multiplying by x and
the polynomial coefficient derivatives, exponential bounds are
integrable. This proves (1) and its first coefficient derivatives by
dominated differentiation. The limiting coefficient Hessian remains the
bulk Hessian locally, as in the first-edge proof.

## Solve the finite-dimensional stationary equation

Let p_j be the monic orthogonal polynomial for s^2 ds on [0,1],
h_j its squared norm, and define the endpoint vectors

    K(s)=sum_(j<m) p_j(1) p_j(s)/h_j,
    Kd(s)=sum_(j<m) p'_j(1) p_j(s)/h_j.

In the next formulas evaluate u=p_m(1), v=p_m(1)+p'_m(1).
Leading convergence to p_m plus the diagonal positive Hessian permits
solving the stationary equations successively. At first order the
coefficient equation is h_j q_j/2+B'(u)p_j(1)=0; convergence gives
Q-p_m=O(epsilon), then the first-order equation gives the leading
perturbation. Substituting back into the coefficient-C^1 expansion gives
Q=p_m+epsilon q+epsilon^2 t+o(epsilon^2), where

    q = -2 B'(u) K,
    t = -2 [(B''(u)q(1)+v M''(u)) K + M'(u) (K+Kd)].

The physical root sum is -ell [s^(m-1)]Q. The same substitution also
gives the normalized free minimum
h_m/4 + epsilon B(u) + epsilon^2(v M'(u)-B'(u)^2 K(1))
+ o(epsilon^2).

In the twice-centered constrained problem the free point violates the
normalized top-coefficient constraint by
(D_m-beta)_+ epsilon^2 + o(epsilon^2). Correcting just the coefficient
of p_(m-1) is a feasible local competitor. Since the bulk minimizer
is the unique limiting feasible optimum, coercivity puts the
constrained minimizer within O(epsilon^2) of the free point.
The first derivative there vanishes and the coefficient Hessian tends
to diag(h_j/2). Thus moving the other coefficients cannot improve the
leading quadratic price h_(m-1)/4, proving the claimed penalty.

## Mellin moments and the cancellation

For u>0 write l=log u. A translation x->x+l gives

    B(u)=u^2 [B(1)-l/4],
    M(u)=u^2 [M(1)-l B(1)+l^2/8].

For example the second expression follows by also translating the
quadratic step subtraction; neglecting this shift would miss l^2/8.
The [Bessel product, equation 10.21.15](https://dlmf.nist.gov/10.21.E15)
at imaginary argument factors I_0 into (1+z^2/j^2); comparison at
z=0 gives sum_j j^-2=1/4. For a single factor (1+z^2), the Mellin
generating function of the subtracted profile is, for 0<t<2,

    pi/[2(1-t/2)sin(pi t/2)] - 1/t.

This follows by y=exp(2x), integration by parts, and the beta
integral. Its constant and linear coefficients are 1/2 and
1/4+pi^2/24. Scaling each factor by 1/j and summing consequently gives

    B(1)=1/8+mu/4,
    M(1)=1/16+pi^2/96+mu/8+E(U^2)/8.

The exchange is absolute: the single-factor contribution to the
absolute first moment after translation is O(j^-2(1+log^2 j)), including
the step-profile shift, and the Bessel zeros grow linearly.

For the Jacobi normalization
p_j(s)=P_j^(0,2)(2s-1)/T_j, the norm is h_j=1/[(2j+3)T_j^2];
p_j(1)=1/T_j and p'_j(1)=j(j+3)/T_j by the
[Jacobi derivative](https://dlmf.nist.gov/18.9.E15).
Hence K(1)=m(m+2) and 2u p_(m-1)(1)/h_(m-1)=2s_m.
Put A=m(m+2), L=log T_m, g=B(1)+L/4 and
b=M(1)+L B(1)+L^2/8. Then
B'(u)/u=2g−1/4, B''(u)=2g−3/4, M'(u)/u=2b−g,
M''(u)=2b−3g+1/4. The top coefficient of t gives

    D_m/(2s_m) = 4A(b−2g^2) - A/8 -2(m+1)g +(m+1)/4.

Now b−2g^2=M(1)−2B(1)^2: both L terms cancel exactly. Inserting the
Mellin moments yields the variance formula above.

## Archive and numerical control

[S69](../../00-navigation/S69.md) shows why carrying one endpoint read
need not capture the response after a revisit. Here the first edge read
uses Q(1), but the second really uses the slope. [S141](../../00-navigation/S141.md)
separates the sharp capacity boundary from its realizations; this is
why the price of the constrained optimizer is computed separately.
[S240](../../00-navigation/S240.md) recovers data lost under projection,
but not by replacing the actual action with a scalar signature. The
classical product was reread in the NIST Eq. 10.21.15 Watson normalization,
and the endpoint derivative from Eq. 18.9.15; none of the graph or geometric
archive statements is an analytic dependency.

For m=1, C_1≈2.05890991 and D_1≈−0.43042908.
The following quadrature independently solves the exact scalar stationarity
equation; the converging second-order coefficient is numerical control,
not evidence used in the proof.

```js
function bessel(a){
 const sgn=Math.sign(a);a=Math.abs(a);
 if(a<1e-2){const v=a*a;return [v/4-v*v/64+v*v*v/576,sgn*(a/2-a*v/16+a*v*v/96)];}
 if(a<35){let t=1,b=1,d=0;for(let n=1;n<=150;n++){t*=a*a/(4*n*n);b+=t;d+=2*n*t/a;if(t<b*1e-17)break;}return [Math.log(b),sgn*d/b];}
 let t=1,b=1,d=0;for(let n=1;n<=12;n++){t*=(2*n-1)**2/(8*a*n);b+=t;d+=n*t;}
 return [a-.5*Math.log(2*Math.PI*a)+Math.log(b),sgn*(1-.5/a-d/(a*b))];}
function moments(){
 let B=0,M=0,h=.002;
 for(let i=0;i<32000;i++){
  const x=-32+(i+.5)*h,z=Math.exp(x);
  const c=x<-5 ? (-z*z/64+z**4/576) : bessel(z)[0]/(z*z)-(x<0?.25:0);
  B+=h*c;M+=h*x*c;
 }return [B,M];}
function bder(u,B){let b=B-Math.log(u)/4;return [u*(2*b-1/4),2*b-3/4];}
function mder(u,B,M){let l=Math.log(u),g=M-B*l+l*l/8,d=-B+l/4;return [u*(2*g+d),2*g+3*d+1/4];}
function Qedge(E,R){
 let sum=0,h=.004;
 for(let i=0;i<16000;i++){
  const x=-32+(i+.5)*h;if(x<=-E)continue;
  const s=1+x/E,a=s*(s-R),ex=Math.exp(x),z=ex*a;
  const e=Math.abs(z)<.01&&x<0 ? (-(z**3)/16+z**5/96)/ex : bessel(z)[1]/ex-(x<0?a/2:0);
  sum+=h*s*e;
 }return (R-.75)/6-sum/E;}
const [B,M]=moments(),[b1,b2]=bder(.25,B),[m1,m2]=mder(.25,B,M);
const C=6*b1,D=6*(-b2*C+1.25*m2+m1);
console.log({B,M,C,D});
let prev=Infinity;
for(const E of [100,250,500,1000]){
 let lo=.75,hi=.9;
 for(let j=0;j<44;j++){
  let a=(lo+hi)/2;
  if(Qedge(E,a)<0) lo=a; else hi=a;
 }
 const R=E*((lo+hi)/2-.75), d=E*(R-C), e=Math.abs(d-D);
 if(e>=prev)throw Error("second-order numerical check");
 prev=e;
 console.log(E,R,d);
}
```
