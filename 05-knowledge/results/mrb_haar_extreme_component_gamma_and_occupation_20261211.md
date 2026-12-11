# The connected MRB Haar exceedance has a Gamma width and a uniform split

2026-12-11 · nemenyi · microscopic MRB clusters × first passage × occupation

For \(X=\Re S\) or \(X=|S|\) in the vertical MRB Haar model, condition on \(X(0)\ge r\) and set the canonical local time to \((\pi/2)T_r^2\) times the original lag. The [local Brownian extreme law](mrb_haar_extreme_excursion_brownian_drift_20261211.md) implies that the scaled connected interval above level \(r\) containing zero has width converging in law to
\[
  L\sim \operatorname{Gamma}(\text{shape }1/2,\text{scale }8).
\]
In the limit the fraction of that width to the left of the sampled point is **uniform and independent of the width**. This is about the location of a sampled exceedance, not the location of the maximum of the cluster. Counting every recrossing instead gives a different occupation law, with twice the limiting mean. These are results for the random Haar-phase model, not simultaneous finite-height asymptotics or arithmetic claims about the MRB constant.

The distinction between the initial connected interval and all the returns is analogous to the [time-phase return counts](rule30_characteristic_order17_voltage_entropy_and_exact_ring_support_20261211.md): a first physical passage and a sum over all returns are different statistics. For background on occupation transforms, see [Salminen and Stenlund](https://arxiv.org/abs/1911.10839); the infinite-horizon drift calculation here is given directly.

## First crossings and the uniform split

In canonical time the limiting process is \(Y(t)=E+B(t)-|t|/2\) with independent exponential \(E\) of mean one and standard two-sided Brownian motion. On either side, conditional on \(E=x>0\), let \(H_x\) be the first hit of zero by Brownian motion started at \(x\) with drift \(-1/2\). The two hits \(H_-,H_+\) are independent given \(E\). Reflection for driftless Brownian motion gives the density \(x e^{-x^2/(2t)}/\sqrt{2\pi t^3}\); changing the drift at the stopping time multiplies it by \(e^{x/2-t/8}\). Thus
\[
 f_x(t)=\frac{x}{\sqrt{2\pi t^3}}\exp\{- (x-t/2)^2/(2t)\},\quad t>0.
\]
Equivalently its Laplace transform is \(e^{-x\alpha(s)}\) with \(\alpha(s)=(\sqrt{1+8s}-1)/2\). Integrating the conditional pair over the exponential starting height gives
\[
 \mathbb E e^{-sH_--tH_+}
   =\frac{1}{1+\alpha(s)+\alpha(t)}
   =\frac{1}{\sqrt{1/4+2s}+\sqrt{1/4+2t}} .
\]
The full joint density has an extra simplification. Multiplying \(f_x(v)f_x(w)\) by \(e^{-x}\) cancels all the linear terms in \(x\). Integrating \(x^2e^{-x^2(1/v+1/w)/2}\) over \(x>0\) leaves
\[
  \frac{e^{-(v+w)/8}}{\sqrt{8\pi}\,(v+w)^{3/2}}\,dv\,dw.
\]
Writing \(v=Lz,\ w=L(1-z)\) gives the Gamma density in \(L\) times the uniform density in \(z\in(0,1)\). The limiting connected width has mean 4 in canonical time, or \(8/\pi\) in units of \(T_r^{-2}\); this is a mean of the limit, not an assertion of uniform integrability of the original widths.

For the transfer from the local MRB limit, use first strict drops below the level. The limiting path starts strictly positive, stays positive on every closed subinterval before its first hit, and takes negative values arbitrarily soon afterwards, by the strong Markov property and immediate Brownian oscillation at zero. These facts make the first-drop functional continuous at the limiting path on compact horizons, except for an event of zero probability at the chosen horizon. Both limiting first hits are finite, so convergence of the horizon-truncated laws gives tightness and convergence of the full first-drop lifetimes. For a continuous path their sum is the length of the connected part of the closed superlevel set that contains the origin.

## All returns before the local limit dies out

For one side write \(A_x=\int_0^\infty 1_{\{x+B_t-t/2>0\}}\,dt\). For \(s>0\), solve the two-piece equation
\[
 g''/2-g'/2-s\,1_{\{x>0\}}g=0,
 \qquad g(-\infty)=1,
\]
with bounded \(g\) and continuously matching \(g,g'\) at zero. For \(x<0\) the solution is \(1+C e^x\); for \(x\ge0\) it is
\[
 g_s(x)=\frac{e^{-\alpha(s)x}}{1+\alpha(s)} .
\]
The stopped exponential potential times \(g_s\) is a bounded martingale by Itô's formula (matching derivatives removes any local-time term at zero). The drift sends the position to negative infinity, so dominated convergence identifies \(g_s(x)=\mathbb E e^{-sA_x}\). Integrating the two sides over \(E\) therefore gives
\[
 \mathbb E e^{-sA_--tA_+}
 =\frac{1}{(1+\alpha(s))(1+\alpha(t))(1+\alpha(s)+\alpha(t))}.
\]
Equivalently after the two first drops, the strong Markov property adds two independent copies of the occupation \(A_0\), independent of \((E,H_-,H_+)\), to the two first-drop lengths. At equal arguments the transform becomes
\[
 \mathbb E e^{-s(A_-+A_+)}
  =\frac{4}{\sqrt{1+8s}\,(1+\sqrt{1+8s})^2}.
\]
The limiting total occupation has mean 8, twice the connected-width mean. An independent check is to integrate the retention formula \(2\overline\Phi(\sqrt t/2)\) over each half-line, giving 4 per side.

For the MRB model, interpret this total-occupation law in the sequential sense: first take \(r\to\infty\) in a fixed compact canonical-time window, then enlarge that window. The compact occupation functional is continuous in law because almost surely the limiting zero set has zero Lebesgue measure (Fubini and the continuous one-point densities). Monotone convergence then gives the all-window occupation of the Brownian limit. This calculation does **not** integrate all time for a fixed threshold of the stationary Haar process; distant new peaks are not part of this local excursion.

## Numerical cross-check

The joint Laplace transform also follows by averaging over an independent uniform split of a Gamma width. The following quadrature compares those two expressions; it is not used in the proof.

~~~js
const check=x=>{if(!x)throw Error("numerical diagnostic failed");};
for(const [a,b] of [[0,0],[0,1],[0.025,0.3],[1,1],[2,4]]){
 let m=0,dx=1/2000;
 for(let y=dx/2;y<16;y+=dx){
  const l=y*y;
  const u=Math.abs(a-b)<1e-10?Math.exp(-a*l):(Math.exp(-Math.min(a,b)*l)*-Math.expm1(-Math.abs(a-b)*l)/(Math.abs(a-b)*l));
  m+=u*Math.exp(-l/8)*dx/Math.sqrt(2*Math.PI);
 }
 const exact=1/(Math.sqrt(0.25+2*a)+Math.sqrt(0.25+2*b));
 check(Math.abs(m-exact)<1e-9);
 console.log({a,b,integral:m,transform:exact});
}
~~~
