# The one-sided Rule 30 bridge has a resolved boundary layer

In the [unequal-slip two-batch bridge](https://github.com/eliottcassidy2000/math/commit/70ffaa2e48b89504c6250bab9349409b5b7ce1b0), keep total hidden-slip intensity $H>0$, let revealing intensity $r$ grow, and put $\epsilon=H/r$. Scale the weaker hidden direction by
\[
 h_-=\kappa H^2/r,\qquad h_+=H-h_-,\qquad \kappa\ge0 .
\]
Then the optimum of that stationary width-first model satisfies
\[
 \mathcal C=\frac13+\frac{\epsilon}3
   -\frac23\epsilon^2\left(\frac14+F(\kappa)\right)+O_\kappa(\epsilon^3),
 \qquad
 F(\kappa)=\frac12\int_0^\infty e^{-d-2a(d)}\bigl(a(d)+\tfrac12\bigr)\,dd,
 \quad a(d)=\sqrt{(d^2+2\kappa d)/2}.
\]
The error is uniform for $\kappa$ in compact sets. At $\kappa=0$ this means the continuous extension of the exact-read bridge formula; it does not assume a decoder may exploit a change in input support at identically zero error probability. This resolves the discontinuity between a strictly one-sided hidden error and two positive fixed hidden intensities. Compared with balanced slip, the very asymmetric source is easier at second order for $\kappa<\kappa_*$ and harder for $\kappa>\kappa_*$, where $F(\kappa_*)=1/8$ is unique and $\kappa_*\approx0.64$. Exactly at the crossover the second-order coefficients tie. This is an ordered small-noise/reveal limit, not a fixed-seed or finite-width prediction.

## The rare reverse branch, measured on the reveal timescale

Rescale the two ages so they are independent unit exponentials. Order them as $u\le v$ and put $d=v-u$; then $u$ and $d$ are independent, with rates two and one. The split-clock phase probabilities at age $x$ are
\[
 \begin{split}
 K_x(0)&=1-\epsilon x+\epsilon^2 x^2/2+O(\epsilon^3),\\
 K_x(+)&=\epsilon x-\epsilon^2(\kappa x+x^2)+O(\epsilon^3),\\
 K_x(-)&=\epsilon^2(\kappa x+x^2/2)+O(\epsilon^3).
 \end{split}
\]
Here a direct reverse slip and two forward slips now both cost order $\epsilon^2$. The displayed remainders can be bounded by $C\epsilon^3(1+x)^3e^{C\epsilon x}$ for bounded $\kappa$, by the Poisson series or the three-state matrix exponential, so their averages are $O(\epsilon^3)$.

Recall that the bridge gain term at endpoint $b$ is the positive part of $\max_i K_u(i)K_v(b-i)-K_{u+v}(b)/2$. At $b=0$ the best assignment is no slip on either side. At $b=+$ the best assignment through second order puts one slip on the longer side; the two possible terms differ, to that order, by $(v-u)\epsilon[1-\epsilon(\kappa+u+v)]$. The corresponding gain is also nonnegative to this order. The region where $\epsilon(\kappa+u+v)$ is not small has an exponentially small probability, and the max/positive-part maps are Lipschitz, justifying the integrated remainder even near ties.

At $b=-$, splitting the two forward slips across the two sides has excess $-\epsilon^2[(v-u)^2/4+\kappa(u+v)/2]$, so never provides positive gain at second order. The best remaining assignment puts either the reverse slip or both forward slips on the longer side. Its excess is $\epsilon^2 Z$, where
\[
 Z=(d^2+2\kappa d-2u^2)/4 .
\]
Adding the three endpoint gains gives
\[
 \frac12-\epsilon u+\epsilon^2\left(\frac{u^2}2+(-Z)_+\right)+O(\epsilon^3)
\]
in expectation. Indeed the zero and positive endpoint terms have combined second coefficient $u^2/2-Z$, and the negative endpoint adds $Z_+$. The exact two-batch cost is $2/3$ minus $2/3$ times the mean summed gain.

Since $u\sim\mathrm{Exp}(2)$, $\mathbb E u=1/2$, $\mathbb E u^2/2=1/4$, and
\[
  \mathbb E[(u^2-a^2)_+]=e^{-2a}(a+1/2).
\]
Averaging $(-Z)_+=(u^2-a(d)^2)_+/2$ over $d$ yields $F$.

## Endpoints and the threshold

The function $F$ decreases strictly and continuously because $a(d)$ strictly grows with $\kappa$ for $d>0$ and the positive probability tail of $u$ persists. At $\kappa=0$, the integral gives $F(0)=\sqrt2-5/4$; this reproduces the one-sided coefficient $-(2/3)(\sqrt2-1)$. At the other end, use $d=y/\kappa$ and dominated convergence to get $F(\kappa)\sim3/(8\kappa)$. This gives the fixed-imbalance limiting coefficient $-1/6$ toward the edge, instead of the one-sided value.

For comparison, the balanced expansion has second-order cost coefficient $-1/4$. This also follows by expanding the same bridge with each jump rate $\epsilon/2$: the summed gain has second coefficient $3u^2/4$, and the narrow diagonal clipping strip affects only the third order. Thus the comparison changes sign exactly once in the boundary layer, at $F=1/8$.

## Numerical check

The script compares the expansion coefficient with the exact Fourier kernel at two small values of $H/r$. These midpoint checks display the crossover; existence and uniqueness follow from monotonicity and the proved endpoints.

~~~js
function F(k,N=20000){
 const h=30/N;let s=0;
 for(let j=0;j<N;j++){
  const d=(j+.5)*h,a=Math.sqrt((d*d+2*k*d)/2);
  s+=Math.exp(-d-2*a)*(a+.5);
 }return .5*h*s;
}
function exactSecond(e,k,N=350){
 const h=15/N;let ans=0;
 function K(x){
  const R=Math.exp(-1.5*e*x),a=Math.sqrt(3)/2*e*x*(1-2*k*e);
  return [0,1,2].map(b=>(1+2*R*Math.cos(a-2*Math.PI*b/3))/3);
 }
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
  const u=(i+.5)*h,d=(j+.5)*h,v=u+d;
  const A=K(u),B=K(v),C=K(u+v);let gain=0;
  for(let b=0;b<3;b++)gain+=Math.max(0,Math.max(...A.map((x,a)=>x*B[(b-a+3)%3]))-.5*C[b]);
  ans+=2*Math.exp(-2*u-d)*(gain-.5+e*u)/e**2;
 }
 return -2*h*h*ans/3;
}
let lo=0,hi=2;for(let j=0;j<30;j++){let k=(lo+hi)/2;if(F(k)>1/8)lo=k;else hi=k;}
return {cross:(lo+hi)/2,checks:[0,.5,1,3].map(k=>[k,-2/3*(.25+F(k)),exactSecond(1/512,k),exactSecond(1/1024,k)])};
~~~
