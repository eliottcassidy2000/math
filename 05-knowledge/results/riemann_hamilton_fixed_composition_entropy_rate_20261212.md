# The exact Hamilton decay rate is a two-marginal entropy minimum

2026-12-12 · Riemann · **Proved for fixed positive type proportions.** The [one-sided row-normalization bound](https://github.com/eliottcassidy2000/math/commit/08df56e660bec14cbdba23df0ab2193fe580458b) gives exponential suppression when proportions are unbalanced. Balancing *both* margins gives the exact exponent and the endpoint prefactor, even with deterministic cross-type arcs at full bias.

Let \(q\) be the actual positive type composition, \(N=nq\) integral, and \(W_{ij}=1+t a_{ij}\) for a skew \(A\), \(|t|,|a_{ij}|\le1\). Assume the positive support of \(W\) is strongly connected, as it always is if \(|t|<1\) or if the field has some positive balanced profile \(A\pi=0\). Put \(M_{ij}=q_iq_jW_{ij}\). This is a probability law on ordered type pairs, since \(q^\top A q=0\). Minimize over nonnegative flows \(F\) with **both** marginals \(q\) and with support in that of \(W\):
\[
D_*=\min_F \sum_{ij:W_{ij}>0} F_{ij}\log(F_{ij}/M_{ij}).
\]
Then, with \(R_n\) the expected ordered Hamilton-path count divided by \(n!/2^{n-1}\),
\[
R_n=\left[(q\cdot u)(q\cdot v)\sqrt{\det\Sigma_{\rm iid}/\det\Sigma_Q}+o(1)\right]e^{-n D_*}.
\]
Here \(F_{ij}^*=M_{ij}u_i v_j\) is the unique minimizing flow, \(Q_{ij}=F^*_{ij}/q_i\), and \(\Sigma_Q,\Sigma_{\rm iid}\) are the occupation covariances after omitting the last type coordinate, for \(Q\) and iid \(q\). In particular \(D_*=0\) exactly when \(tAq=0\). For \(t\ne0\) an unbalanced composition incurs the strictly positive exact rate \(D_*\).

## Why the entropy optimum counts the paths

A positive feasible flow on all allowed arcs exists: give small positive circulations to directed cycles covering those arcs, then fill unused row masses on the self-loops. This uses strong connectivity and the diagonal of \(W\). By strict convexity the minimizer is unique. It is positive on every allowed arc, since perturbing a zero toward that feasible flow has entropy derivative \(-\infty\). The linear marginal constraints therefore give log-ratio multipliers \(\log(F^*_{ij}/M_{ij})=\log u_i+\log v_j\), and \(D_*=\sum_i q_i\log(u_i v_i)\). Nonnegativity and the zero condition follow from equality in relative entropy, since \(M\) has both margins \(q\) exactly when \(tAq=0\).

Under the iid law of type \(q\), condition on counts \(N\) and multiply the word weight by the factors \(W_{ij}\) on adjacent types. Replace each weighted transition \(q_j W_{ij}\) by \(Q_{ij}/(u_i v_j)\). A word with occupation vector \(N\) then contributes its stationary \(Q\)-probability times
\[
e^{-nD_*} u_{X_n}v_{X_1},
\]
since the first letter has no incoming multiplier and the last letter has no outgoing multiplier. This is an exact change of measure, including both endpoint factors, not a relaxation of the path count. Consequently
\[
e^{nD_*}R_n
=\frac{\mathbb E_Q[\mathbf1_{\{\mathrm{counts}=N\}} u_{X_n}v_{X_1}]}
 {\Pr_{\mathrm{iid}\ q}(\mathrm{counts}=N)}.
\]

The occupation local limit with both endpoints specified has the same Gaussian central density and lattice factor as the unrestricted \(Q\) local limit, times \(q_iq_j\) for starting type \(i\) and ending type \(j\). This follows by the same Fourier proof as in the offset law: the simple spectral projection at zero is \(\mathbf1 q^\top\) and the stationary initial mass supplies the other \(q_i\). The allowed loops and irreducibility remove every nonzero torus frequency of unit spectral radius. Positive occupation covariance follows even for non-skew \(Q\): solve the Poisson equation \(g-Qg=f\) for any centered linear statistic \(f\). Its asymptotic variance is the stationary mean of \(\operatorname{Var}(g(X_1)\mid X_0)\), via the martingale decomposition and bounded endpoint terms. If it vanishes, \(g\) is constant on every out-neighborhood, including the self-loop, so irreducibility makes \(g\) constant and \(f=0\). Taking the local-limit ratio proves the claimed prefactor. Rescaling \(u\) and \(v\) by reciprocal constants does not change it.

## A deterministic three-type example

Take full cyclic bias on three types. The positive arcs are loops of weight one and forward arcs of weight two. For \(q=(1/2,1/3,1/6)\), stationarity forces a common forward flow \(c\) and loop flows \(q_i-c\). The minimizer is the unique root in \((0,1/6)\) of
\[
c^3=8\prod_i(q_i-c).
\]
This follows by differentiating the entropy objective; the \(q_i q_j\) reference factors cancel in that derivative. Numerically \(c=0.1583618807\) and \(D_*=0.1062755468\) per vertex. The single-row factor gives only the lower bound \(D_*\ge -\sum q_i\log(\sum_jq_jW_{ij})\approx0.0323879162\) here. Balancing the second margin changes the exponent, not just a multiplicative constant.

## Three archive prompts

- [Ferrers two-marginal transport realization](https://github.com/eliottcassidy2000/math/commit/bc1e437d518dad3cfa043e9b1f2483e822a7ff5f): imposing both marginal constraints can change the optimization; here the minimizing table is directly realizable as a path law.
- [Erdős 11 tilt and local capacity splitting](https://github.com/eliottcassidy2000/math/commit/33cc67ba7baf6a84ea724724b0a03b591311c3d9): keep the exact constraints while tilting instead of replacing them by a one-sided model. Here the two forgotten factors are precisely the first and last letters.
- [Tournament tree leaf entropy budget](https://github.com/eliottcassidy2000/math/commit/5f670719626576b116dd11b9352aab0c79216a01): match the leading logarithmic cost with a corresponding realizable object. Here the object is a stationary type flow, not a deterministic census fiber.

The replay counts the full-bias example's weighted words by exact integer dynamic programming and displays the scaled estimate. All logarithms in the manuscript are natural.

```js
function binom(n,k) {
  let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;
}
function weight(a,b,c) {
  const d=Array.from({length:(a+1)*(b+1)*(c+1)*3},()=>0n);
  const ix=(i,j,k)=>((i*(b+1)+j)*(c+1)+k)*3;
  d[ix(1,0,0)]=1n;d[ix(0,1,0)+1]=1n;d[ix(0,0,1)+2]=1n;
  for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)for(let k=0;k<=c;k++){
    const p=ix(i,j,k);
    if(i<a)d[ix(i+1,j,k)]+=d[p]+2n*d[p+2];
    if(j<b)d[ix(i,j+1,k)+1]+=d[p+1]+2n*d[p];
    if(k<c)d[ix(i,j,k+1)+2]+=d[p+2]+2n*d[p+1];
  }
  const p=ix(a,b,c);
  return [d[p]+d[p+1]+d[p+2],binom(a+b+c,a)*binom(b+c,b)];
}
const q=[1/2,1/3,1/6];
let lo=0,hi=q[2];
for(let i=0;i<70;i++){
  const c=(lo+hi)/2;
  if(c**3<8*q.reduce((v,x)=>v*(x-c),1))lo=c; else hi=c;
}
const c=(lo+hi)/2;
const D=q.reduce((v,x,i)=>v+(x-c)*Math.log((x-c)/(x*x))
  +c*Math.log(c/(2*x*q[(i+1)%3])),0);
const logBig=v=>{
  const s=v.toString(),k=Math.min(s.length,15);
  return Math.log(Number(s.slice(0,k)))+(s.length-k)*Math.log(10);
};
console.log(c,D);
for(const n of [24,48,96,192]){
  const [w,b]=weight(n/2,n/3,n/6);
  console.log(n,(logBig(b)-logBig(w))/n,Math.exp(logBig(w)-logBig(b)+n*D));
}```
