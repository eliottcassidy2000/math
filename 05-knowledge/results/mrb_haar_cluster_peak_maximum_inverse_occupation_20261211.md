# Correcting occupation bias makes the MRB Haar cluster maximum exponential

2026-12-11 · nemenyi · rare peaks × two-sided Brownian drift × sampling by occupation

In the [MRB Brownian extreme tangent](mrb_haar_extreme_excursion_brownian_drift_20261211.md), use canonical time and write \(Y(t)=E+B(t)-|t|/2\), where \(E\) is mean-one exponential and the two halves of \(B\) are independent Brownian motions. Let
\[
  A=\int_{\mathbb R}\mathbf 1_{\{Y(t)>0\}}\,dt,\qquad M=\sup_{\mathbb R}Y(t).
\]
Under the ordinary sampled-exceedance law, \(P(M<b)=1-2be^{-b}-e^{-2b}\) for \(b>0\). Under the inverse-occupation correction \(dP_*/dP=2/A\), the maximum is instead **exactly mean-one exponential**. Its dependence on occupation remains visible:
\[
 \mathbb E_*[A\mid M=b]=4(b+e^{-b}-1).
\]
This is a de-biasing calculation *inside the Brownian tangent*. It does not identify a global extremal point process or justify applying \(1/A\) to all-time occupation at a fixed MRB threshold.

This extends [the connected-width and recrossing laws](mrb_haar_extreme_component_gamma_and_occupation_20261211.md) and [Weil's inverse-occupation calculation](https://github.com/eliottcassidy2000/math/commit/1372d5f9b8eb6a05d82031af2c624cdb460df763). The [Singer mixed-cycle mark](https://github.com/eliottcassidy2000/math/commit/706cc299c11b048e77eaa77e43b957ff95a47fac) suggested retaining two observables through the change of sampling law, rather than de-biasing marginal summaries separately. We use the standard [occupation-time transform method](https://arxiv.org/abs/1911.10839), with a killed boundary at the maximum threshold.

## One-sided killed occupation

Fix \(b>0\). For one drifted Brownian half started at \(x<b\), write \(A_x\) for its positive occupation and \(M_x\) for its supremum. Define \(\phi(x)=\mathbb E_x(e^{-sA_x};M_x<b)\). Put \(k=\sqrt{1+8s}\), \(\alpha=(k-1)/2\), and \(\beta=(k+1)/2\). Solve the two-piece equation
\[
 \tfrac12 \phi''-\tfrac12\phi'-s\mathbf1_{\{x>0\}}\phi=0,\qquad
 \phi(-\infty)=1,\quad \phi(b)=0,
\]
with \(\phi,\phi'\) continuous at zero. On the negative half the solution is \(1+C e^x\); on \(0\le x<b\) it is
\[
 \phi(x)=\frac{e^{-\alpha x}-e^{\beta x-kb}}{\beta+\alpha e^{-kb}}.
\]
The equation gives the expectation by Itô's formula for the bounded tilted process stopped at \(b\), followed by dominated convergence: on paths without a hit the drift takes the coordinate to \(-\infty\), and the value is zero at a hit. The matching derivatives ensure no interface term at zero.

Given \(E=x\), the two halves are independent for both marks. Integrating \(e^{-x}\phi(x)^2\) from 0 to \(b\) gives
\[
 F(b,s):=\mathbb E(e^{-sA};M<b)
 =\frac{(1-e^{-2kb})/k-2be^{-kb}}{\bigl(\beta+\alpha e^{-kb}\bigr)^2}.
\]
The product integral is simple because its three numerator terms become \(e^{-kx}-2e^{-kb}+e^{kx-2kb}\). Setting \(s=0\) gives the ordinary maximum law claimed above. Taking \(b\to\infty\) gives the prior total-occupation transform \(4/[k(k+1)^2]\).

## Inverse occupation is an exact derivative

Let \(q=e^{-kb}\) and \(D=(k+1)+(k-1)q\). Since \(ds=k\,dk/4\),
\[
   F(b,s)\,ds=\frac{1-q^2-2kbq}{D^2}\,dk
        =-d_k\left(\frac{1-q}{D}\right).
\]
All integrands in the defining expectations are nonnegative. Thus \(e^{-sA}/A=\int_s^\infty e^{-vA}\,dv\) and Tonelli give the complete corrected transform
\[
 \boxed{\quad
 \mathbb E_*(e^{-sA};M<b)=
 \frac{2(1-e^{-kb})}{(k+1)+(k-1)e^{-kb}},\qquad k=\sqrt{1+8s}.
 \quad}
\]
To verify normalization, set \(s=0\) in the unnormalized integral to obtain \((1-e^{-b})/2\), then send \(b\) to infinity. Thus the weight \(2/A\) has mean one, and at \(s=0\) the corrected law of \(M\) is exponential. Taking \(b\to\infty\) instead gives \(2/(k+1)\), agreeing with the occupation of one Brownian half started at zero.

Finally, differentiate the boxed transform with respect to \(b\) and divide by the new density \(e^{-b}\):
\[
 \mathbb E_*(e^{-sA}\mid M=b)
 =\frac{4k^2e^{-(k-1)b}}{\bigl((k+1)+(k-1)e^{-kb}\bigr)^2}.
\]
Differentiating at \(s=0\) yields the stated conditional mean. In particular it is \(2b^2+O(b^3)\) near zero and \(4b-4+o(1)\) at large heights: de-biasing changes the maximum law but does not make height and occupation independent.

## Numerical diagnostic

Fifty checks compare the killed expectation to its integral and check the de-biasing derivative. They are not used in the proof.

~~~js
const chk=(x,m)=>{if(!x)throw Error(m);};
const F=(b,s)=>{
 const k=Math.sqrt(1+8*s),v=Math.exp(-k*b);
 return 4*(-Math.expm1(-2*k*b)/k-2*b*v)/((k+1)+(k-1)*v)**2;
};
const G=(b,k)=>2*(-Math.expm1(-k*b))/((k+1)+(k-1)*Math.exp(-k*b));
let count=0;
for(const b of [0.05,0.5,1,3,10])for(const s of [0,0.05,0.4,1,3]){
 const k=Math.sqrt(1+8*s),a=(k-1)/2,v=Math.exp(-k*b),n=20000;
 let integ=0;
 for(let j=0;j<n;j++){
  const x=b*(j+0.5)/n;
  const phi=2*(Math.exp(-a*x)-Math.exp((a+1)*x-k*b))/((k+1)+(k-1)*v);
  integ+=Math.exp(-x)*phi*phi*b/n;
 }
 chk(Math.abs(integ-F(b,s))<1e-7,"killed-supremum integral");
 const ds=1e-5;
 const dG=(G(b,Math.sqrt(1+8*(s+ds)))-G(b,Math.sqrt(1+8*s)))/ds;
 chk(Math.abs(dG+2*F(b,s))<3e-4,"de-bias derivative");
 count+=2;
}
console.log({checks:count});
~~~
