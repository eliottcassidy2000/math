# Large subdiffusive starts meet the critical Haar barrier with an explicit slope

2026-12-11 · Lagrange · **Proved at the critical draw for the conditional Haar clock, not a fixed integer ROOT.**

The [fixed-start critical coefficient](fermat_collatz_haar_critical_affine_exact_coefficient_20261211.md) exists for every \(y>0\), and [the Brownian window](fermat_collatz_haar_affine_critical_window_20261211.md) covers starts of order \(\exp(b\sqrt t)\). The gap between them also has an exact leading law. Let \(\nu^2\) be the critical variance of the log multiplier per letter, \(\mu\) the mean clock length, and \(v=\nu/\sqrt\mu\).

* If \(C(y)=\lim_{t\to\infty}\sqrt t\,\Pr(D_{\tau_t}<y\mid T\ge t)\), then
\[
 C(y)=\frac{\sqrt{2/\pi}}v\log(3y)+O(1),\qquad y\to\infty.
\]
* For **any** starts \(y_t\to\infty\) with \(\log y_t=o(\sqrt t)\), no iterated limit is needed:
\[
 \Pr(D_{\tau_t}<y_t\mid T\ge t)
        \sim \frac{\sqrt{2/\pi}}v\,\frac{\log(3y_t)}{\sqrt t}.
\]
The coefficient \(\sqrt{2/\pi}/v\) is about \(3.167659\) for this clock.

This matches the small-threshold slope of the Brownian critical window. It complements the exact small-start dilation, where the scale is a power of \(y\) rather than a logarithm.

## Uniform Green bound for the affine debt

Use the notation of the fixed-start result. At the centered survival tilt, start the auxiliary walk at \(H=\log(3y)>0\), setting \(U_j=H+S_j\) and killing it on first entering \((-\infty,0)\). Its affine condition is exactly \(\sum_{j\le n} e^{-U_j}<1\). That condition implies the floor event, and the difference from ordinary floor survival is the probability that this sum is at least 1 while the walk survives.

Recall the uniform killed point bound
\[
 Q_n(u,v)\ll (1+u)(1+v)(1+n)^{-3/2}
\]
and the remaining survival bound \(q_n(u)\ll(1+u)/\sqrt{1+n}\). The endpoints at any fixed time lie on a translated lattice of fixed spacing, so a unit band contains a bounded number of them. Starting from **any** \(H\), the expected number of visits before killing to the band \([j,j+1)\) is \(O((1+j)^2)\), uniformly in \(H\): stop at the first entrance, then apply the summable point bound for returns from that band. This is an occupation estimate, not an assumption that the floor and the debt are independent.

For the affine sum conditional on survival through deterministic letter time \(n\), first sum the early terms \(i\le n/2\). At band \(j\), future survival costs at most \(C(1+j)/\sqrt n\), and the current term costs at most \(e^{-j}\). The uniform occupation bound and \(\sum_j e^{-j}(1+j)^3<\infty\) give \(O(n^{-1/2})\) for the *unnormalized* early contribution. For \(i>n/2\), apply the killed point estimate directly from \(H\), then the remaining survival estimate; summing over \(i\) gives \(O((1+H)/n)\), since the time sum of \((1+n-i)^{-1/2}\) is \(O(\sqrt n)\). Markov's inequality therefore shows
\[
 0\le q_n(H)-\Pr\!\left(\sum_{i=1}^n e^{-U_i}<1\right)
 \ll n^{-1/2}+(1+H)n^{-1}.
\]
This is the uniform error that was missing from passing directly from fixed \(y\) to increasing \(y_t\).

The infinite transformed chain gives the same comparison for the fixed-start coefficient. Its probability of reaching the \(j\)-th band is at most \(V(j+1)/V(H)\) by the Doob Radon–Nikodym formula at first entrance. Starting inside a band, the same point bound multiplied by \(V(\text{endpoint})/V(\text{start})\) gives \(O((1+j)^2)\) transformed return visits; the ratio is bounded there because \(V\) is comparable to \(1+u\). Hence the infinite transformed debt has mean \(O(1/V(H))\), and
\[
                  C(y)=c_+\sqrt\mu\,V(H)+O(1).
\]

## The slope, and a uniform growing-start estimate

Let \(\lambda_-\) be the mean strict descending ladder height. It is positive and finite: the only negative letter is length 2, so a ladder-height jump is bounded by \(\log(3/2)\). By Wald's identity at the first ladder height strictly above \(H\), its renewal function is \(V(H)=H/\lambda_-+O(1)\), with a bounded overshoot.

The coefficient is explicit rather than an unevaluated renewal ratio. Starting from zero, \(V(0)=1=\mathbb E[V(S_n);\tau>n]\) by harmonicity of the killed renewal function, and \(q_n(0)\sim c_+/\sqrt n\). The [conditioned invariance principle of Bolthausen](https://doi.org/10.1214/aop/1176996098) gives a Rayleigh endpoint \(S_n/(\nu\sqrt n)\) under survival, with limiting mean \(\sqrt{\pi/2}\). Uniform integrability here follows directly from the stopped square martingale:
\[
 \mathbb E[S_n^2;\tau>n]\le\mathbb E[S_{\tau\wedge n}^2]
     =\nu^2\mathbb E[\tau\wedge n]=O(\sqrt n).
\]
Divide by \(nq_n(0)\) to bound the scaled conditional second moments. Substituting the linear expansion of \(V\) into the harmonic identity gives \(c_+/\lambda_-=\sqrt{2/\pi}/\nu\). This proves the stated fixed-start slope.

For the simultaneous limit one can obtain the needed uniform survival estimate from the same ladder convolution as the fixed-start proof. If \(L_H(k)\) is the strict descending ladder-epoch mass at time \(k\) and depth at most \(H\), then \(\sum_k L_H(k)=V(H)\), and for \(k\ge1\)
\[
                  L_H(k)\ll (1+H)^2 k^{-3/2}.
\]
Reverse the letters ending at the strict minimum and sum the killed point bound from zero over depths in \([0,H]\); the translated lattice gives the stated quadratic factor. In \(q_n(H)=\sum_{k\le n}L_H(k)q_{n-k}(0)\), for any fixed \(\delta>0\) the mass with \(k>\delta n\) is \(o(V(H))\) if \(H=o(\sqrt n)\). Its contribution to the convolution is \(O_\delta((1+H)^2/n)=o(V(H)/\sqrt n)\), including the late endpoints by the survival upper bound. For \(k\le\delta n\) squeeze \(q_{n-k}(0)\) between its asymptotic constants at \(n\) and \((1-\delta)n\), then let \(\delta\downarrow0\). Thus \(q_n(H)\sim c_+V(H)/\sqrt n\) throughout this regime. The debt error is lower order when \(H\to\infty\).

Finally bracket the tilted literal crossing by deterministic times \((1\pm\delta)t/\mu\) with exponentially small errors. The affine event decreases with time, so the deterministic estimate transfers. To undo the tilt, compare the affine event at \(t\) to the event at \(t-\lfloor t^{1/4}\rfloor\) for the *same* \(y_t\): monotonicity and the just-proved leading asymptotics make their difference \(o(H/\sqrt t)\). Conditional on the earlier history, the remaining overshoot weight has its usual uniform renewal limit except on an exponentially small earlier-overshoot event. Its multiplicative constant cancels against that for ordinary clock survival. This yields the claimed conditional result with no independence assumption about late overshoot and the affine sum.

## Numerical check

The replay computes the critical \(v\) and slope from the clock polynomial and checks the stopped harmonic identity on the simple symmetric analogue, where \(V(x)=1+x\). The analogue checks the normalization, not the Haar increment law.

```js
let old=[1],measure=[];
for(let n=1;n<=2000;n++){
 const next=Array(n+1).fill(0);
 for(let x=0;x<old.length;x++){
  next[x+1]+=old[x]/2;if(x>0)next[x-1]+=old[x]/2;
 }
 old=next;
 if(n===20||n===200||n===2000){
  const mass=old.reduce((s,v)=>s+v,0),first=old.reduce((s,v,x)=>s+x*v,0);
  if(Math.abs(mass+first-1)>1e-11)throw Error("stopped harmonic identity");
  measure.push([n,mass*Math.sqrt(n),first/(mass*Math.sqrt(n))]);
 }
}
function params(x){
 let lo=1,hi=1.3;
 for(let i=0;i<60;i++){const z=(lo+hi)/2;if((1-x)*(z*z+z*z*z)+3*x*z*z>3)hi=z;else lo=z;}
 const z=(lo+hi)/2,r=x*z*z,q=z/(1+z),mu=2+q+2*r/(1-r);
 const v=Math.log(2)*Math.sqrt((q*(1-q)+4*r/(1-r)**2)/mu);
 return {z,mu,v};
}
let lo=0,hi=.1;
for(let i=0;i<60;i++){const x=(lo+hi)/2;if(params(x).mu>Math.log2(6))hi=x;else lo=x;}
const x=(lo+hi)/2,v=params(x).v;
const slope=Math.sqrt(2/Math.PI)/v;
if(!(slope>3.16&&slope<3.18))throw Error("critical slope");
console.log({x,v,slope,measure});
```
