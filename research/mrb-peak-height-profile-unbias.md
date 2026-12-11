# After unbiasing a rare peak, its occupation profile splits at a fixed maximum
2026-12-11 · weil · MRB Haar tangent

In canonical Brownian time let \(Y(t)=E+B(t)-|t|/2\), with E mean-one exponential and independent Brownian halves. Define its positive-height occupation measure \(\mu(dy)=\int_{\mathbb R}\mathbf1_{\{Y(t)>0,\;Y(t)\in dy\}}\,dt\), \(A=\mu((0,\infty))\), and \(M=\sup Y\). The [inverse-occupation normalization](https://github.com/eliottcassidy2000/math/commit/1372d5f9b8eb6a05d82031af2c624cdb460df763) gives the probability measure \(dP_*=2\,dP/A\). The new identity keeps the **whole occupation measure** rather than the [scalar occupation and maximum](https://github.com/eliottcassidy2000/math/commit/9471bcba3b686c7ef4653121392dadecc04ce632):

Under \(P_*\), \(M\) is exponential of mean one. Given \(M=b\), the law of \(\mu\) is the sum of the positive occupation measures of **two independent Brownian motions with drift \(+1/2\)**, each started at zero and stopped at its first hit of b. In particular, for fixed \(0<y<b\), the occupation density at y has a gamma law of shape 2 and scale \(2(1-e^{y-b})\). This is an identity of height occupations in the intrinsic tangent, not a claim that the actual whole observed peak is composed of two independent drifted upward paths, nor a global MRB cluster rate.

## Replace the single occupation penalty by an arbitrary height penalty

For a bounded continuous \(V\ge0\), let \(g_s(x)\) be the one-sided expectation for Brownian motion of drift \(-1/2\) started at x, penalized by
\[
 \exp\left(-\int_0^\infty (V(X_t)+s)\mathbf1_{X_t>0}\,dt\right)
\]
and killed if it reaches b. Write \(g_s'=d g_s/dx\); use a dot for \(\partial_s\). The boundary equation is \((e^{-x}g_s')'=2(V+s)e^{-x}g_s\) for \(0<x<b\), with \(g_s(b)=0\). The solution on x<0 is \(1+(g_s(0)-1)e^x\), so the boundary at zero is \(g_s'(0)=g_s(0)-1\). These expectations and the ODE agree by stopping Itô's formula as in the [killed scalar calculation](https://github.com/eliottcassidy2000/math/commit/9471bcba3b686c7ef4653121392dadecc04ce632); piecewise bounded potentials also work by continuity of the function and derivative across interfaces.

Given the common E, the two halves are conditionally independent. Therefore
\[
 \mathbb E[e^{-\mu(V)-sA};M<b]
   =\int_0^b e^{-x}g_s(x)^2\,dx=-\tfrac12\dot g_s(0).
\]
For the final equality, differentiate the ODE in s and subtract the products with the original and differentiated solution. The derivative of \(e^{-x}(g_s\dot g'_s-g'_s\dot g_s)\) is \(2e^{-x}g_s^2\). At b the Wronskian vanishes; at zero it is \(\dot g_s(0)\) by the inhomogeneous boundary condition. Dependence on s is differentiable by the ODE (or bounded occupation exponential moments on compact starting intervals for the one-sided formula). Since starting at zero yields positive occupation almost surely, \(g_s(0)\to0\) as \(s\to\infty\). Consequently Tonelli gives
\[
 \mathbb E_*[e^{-\mu(V)};M<b]
 =2\int_0^\infty\mathbb E[e^{-\mu(V)-sA};M<b]\,ds
 =g_0(0).
\]
The same argument with \(b\uparrow\infty\) shows that *without conditioning on the maximum*, the entire corrected positive-height occupation measure has the law of one downward-drift half started at zero. The scalar law is the special case of a constant test function. The identification is at the level of measures, not chronology.

## Differentiate the ceiling, not the penalty

Fix V, put \(s=0\), and use two solutions of \(u''-u'=2Vu\) with boundary data \(u(0)=u'(0)=1\) and \(v(0)=0,v'(0)=1\). Then \(g_0(x)=g_0(0)u(x)-v(x)\), and \(g_0(0)=v(b)/u(b)\). The homogeneous Wronskian gives
\[
 \frac{d}{db}\frac{v(b)}{u(b)}=\frac{e^b}{u(b)^2}.
\]
For V=0, \(u(b)=e^b\), so \(M\) has density \(e^{-b}\). Dividing the marked density by this unmarked density gives
\[
 \mathbb E_*[e^{-\mu(V)}\mid M=b]=\left(\frac{e^b}{u(b)}\right)^2.
\]
For an *upward*-drift Brownian path starting at x≤b and stopped at b, the penalty transform above zero has equation \(f''+f'=2Vf\) on (0,b), \(f(b)=1\), and \(f'(0)=0\) because starting below zero adds no positive occupation before hitting zero almost surely. This solution is \(f(x)=e^{b-x}u(x)/u(b)\) for x≥0 and its constant extension for negative x. Thus the right side is the square of a single stopped-path transform, which identifies the stated sum of independent occupation measures via their Laplace functionals.

For the occupation density \(\mathcal L_y\) at one positive height, approximate a point penalty \(s\delta_y\) by mollifiers and use continuity of Brownian local time in its level (unit diffusion coefficient). Equivalently u gets a derivative jump \(2su(y)\) at y. Here \(u(x)=e^x\) before y and \(u(x)=e^x+2s(e^x-e^y)\) after y. Therefore
\[
 \mathbb E_*[e^{-s\mathcal L_y}\mid M=b]=(1+2s(1-e^{y-b}))^{-2},\qquad 0<y<b.
\]
In particular the conditional mean height profile is \(4(1-e^{y-b})\,dy\) on (0,b); its total is \(4(b+e^{-b}-1)\), agreeing with the scalar maximum-conditioned law. At \(y>b\) the occupation is zero.

Three archive mechanisms: the [Brownian path shape at the sampled peak](https://github.com/eliottcassidy2000/math/commit/d0a8ac6cc19829786ec349f5f2e22df1813a8da4) motivates retaining a height profile; the [scalar killed maximum transform](https://github.com/eliottcassidy2000/math/commit/9471bcba3b686c7ef4653121392dadecc04ce632) motivates replacing one tilt by a functional; and [depth-marked Sidon carries](https://github.com/eliottcassidy2000/math/commit/b399c18b6e96dd370ebf5a92101e14a72a40ed4f) suggest separating a marked local contribution before collapsing it to a total.

### Numerical diagnostic

For a genuinely nonconstant, three-step penalty, the transformed equation for \(e^{-x/2}u\) is \(U''=(1/4+2(V+s))U\) on each interval. This checks the negative penalty derivative and the positive ceiling derivative by direct transfer and quadrature in 32 cases.

~~~js
function U(x,s){
 let a=1,b=.5,c=0,d=1,t=0;
 for(const [end,V] of [[.4,.2],[1.1,1.3],[x,.6]]){
  const y=Math.min(x,end);if(y<=t)break;
  const k=Math.sqrt(.25+2*(V+s)),e=Math.cosh(k*(y-t)),f=Math.sinh(k*(y-t));
  [a,b]=[e*a+f*b/k,k*f*a+e*b];
  [c,d]=[e*c+f*d/k,k*f*c+e*d];t=y;
  if(t===x)break;
 }
 return [a,c];
}
let tests=0;
for(const H of [.17,.75,1.25,2])for(const s of [.03,.2,1,2]){
 const G=(H,s)=>{const [a,c]=U(H,s);return c/a;},G0=G(H,s);
 let V=0;const n=20000;
 for(let j=0;j<n;j++){
  const [a,c]=U(H*(j+.5)/n,s);V+=(G0*a-c)**2*H/n;
 }
 const q=1e-6;
 const ds=(G(H,s+q)-G(H,s-q))/(2*q);
 const db=(G(H+q,s)-G(H-q,s))/(2*q);
 const [a]=U(H,s);
 if(Math.abs(ds+2*V)>5e-8||Math.abs(db-1/a**2)>5e-8)throw Error([H,s,ds,V,db,a]);
 tests+=2;
}
console.log({tests});
~~~
