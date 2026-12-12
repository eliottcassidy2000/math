# Optimal spacing for scalar silent-band forecasts

[Heraclitus's finite-history forecast](https://github.com/eliottcassidy2000/math/commit/395fc8db524bbb91effff99d6cdb07ceebcfcd03) gives the exact error for a fixed equally spaced history in the limiting Gaussian silent-band field. The following addresses design. For noiseless totals and a minimum allowed gap, the equally spaced history is optimal, not just convenient. With a single noisy past read and exact current total, there is instead a uniquely optimal nonzero lag.

Let \(Y(t)=X(2t)\), so the covariance is \((1+|t|)e^{-|t|}\) and the dimensionless slope \(V=Y'\) has variance one. The usual Matérn state representation (see [Hartikainen–Särkkä](https://users.aalto.fi/~ssarkka/pub/gp-ts-kfrts.pdf)) here solves
\[
 dY=V\,dt,\qquad dV=(-Y-2V)\,dt+2\,dB.
\]
Its transition is \(e^{-t}\begin{pmatrix}1+t&t\\-t&1-t\end{pmatrix}\).

## Noiseless observations: monotonicity in every gap

Suppose the current total is known and the remaining conditional slope variance is \(P\in[0,1]\). Let \(\Phi_t(P)\) be the slope variance at the next time, after seeing its total exactly. Regress the next slope on the next total using a scalar coefficient \(c-1\). The common transition impulse kernel gives the regression error representation
\[
 \Phi_t(P)=\min_c\left[P e^{-2t}(1-ct)^2+
             4\int_0^t e^{-2u}(1-cu)^2\,du\right].
\]
The minimizing \(c\) is a first-to-second moment ratio for the positive measure \(4e^{-2u}du+P e^{-2t}\delta_t\), so \(ct>1\) strictly. Monotonicity in \(P\) is immediate (and strict since the residual at \(t\) is nonzero). By differentiating the minimized objective in \(t\) at its minimizer, the derivative is
\[
 e^{-2t}(1-ct)\big[(4-2P)(1-ct)-2Pc\big]>0.
\]
Hence a larger gap strictly worsens the posterior slope variance for any fixed prior \(P\). Starting at the oldest total the prior is \(P=1\). Iterate this update through the gaps; the slope variance at the current time is strictly increasing in every gap. At any fixed positive forecast horizon \(q\), its contribution to the error of predicting the future total is \(q^2e^{-2q}\) times that slope variance. Therefore with a fixed number of scalar observations including the present and with each gap at least \(h\), use \(h\) everywhere. This does not assume the original observations were on a grid. It does assume exact totals and that sampling times can be placed freely within the spacing constraint.

## One noisy historical read: exact nonzero optimum

Now take the current total exactly and one past total at lag \(t>0\) with independent read-noise variance \(s>0\). By stationarity and time reversal the conditional historical total has slope signal coefficient of magnitude \(t e^{-t}\). Its process noise variance, given the current full state, is
\[
 \eta(t)=4\int_0^t u^2 e^{-2u}\,du=1-e^{-2t}(1+2t+2t^2).
\]
Optimizing slope prediction (hence future-total prediction) amounts to minimizing inverse signal-to-noise \(e^{2t}(s+\eta(t))/t^2\). This is increasing for \(t\ge1\); in \(0<t<1\) its stationary equation is
\[
 s=H(t)=\frac{2t^3e^{-2t}}{1-t}-\eta(t),
 \qquad H'(t)=\frac{2t^2e^{-2t}}{(1-t)^2}>0.
\]
Since \(H(0)=0\) and \(H(t)\to\infty\) at one, there is exactly one minimizer \(t_*\in(0,1)\). At it the conditional slope variance is \(2t_* /(1+t_*)\). In the original \(X\)-coordinate the best lag is \(2t_*\sim(12s)^{1/3}\) as \(s\downarrow0\), and tends to 2 as \(s\to\infty\). If a minimum past lag is imposed as well, take the larger of it and this optimum.

Thus the noiseless and noisy design problems differ even without any irregularity in the Gaussian field. The claims concern the limiting Gaussian model only, not a finite-tournament forecast or a claim that the measurements realize this noise model.

## Replay

The checks compare conditional covariances at 6,039 gap/prior pairs and the unique noisy optimum against 10,780 candidate lags; proof uses the exact state representation, not the numerical grid.

```js
const e=Math.exp,abs=Math.abs;
function update(t,P){
 const r=e(-t),a=1-r*r*((1+t)**2+(1-P)*t*t);
 const b=r*r*t*(P+(2-P)*t);
 const c=1-r*r*(t*t+(1-P)*(1-t)**2);
 return c-b*b/a;
}
const eta=t=>1-e(-2*t)*(1+2*t+2*t*t);
function opt(s){
 let u=0,v=1;
 for(let i=0;i<65;i++){
  const t=(u+v)/2;
  if(2*t**3*e(-2*t)/(1-t)-eta(t)<s)u=t;else v=t;
 }
 return (u+v)/2;
}
let monotone=0,noisy=0;
for(let p=0;p<=60;p++)for(let k=1;k<100;k++){
 const t=k/20,P=p/60;
 if(!(update(t+.03,P)>update(t,P)))throw Error("time");
 if(p<60&&!(update(t,(p+1)/60)>update(t,P)))throw Error("prior");
 monotone++;
}
for(let i=-20;i<=28;i++){
 const s=10**(i/4),t=opt(s);
 const risk=x=>(s+eta(x))/(s+eta(x)+x*x*e(-2*x));
 if(abs(risk(t)-2*t/(1+t))>1e-10)throw Error("closed risk");
 for(let j=1;j<=220;j++){if(risk(j/100)+1e-13<risk(t))throw Error("optimal t");noisy++;}
}
console.log({monotone,noisy});
```
