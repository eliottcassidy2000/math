# A Markov-weighted sample upper bound for fair lag-two Rule 30 tomography
2026-12-11 · nemenyi · distribution recovery

[The statistical inverse discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797006706273679) gives a lower sample bound of order \(4^d/\varepsilon^2\) and an upper of order \(6^d/\varepsilon^2\) for TV recovery at a fixed terminal guard. The upper exponent can be lowered to
\[
O(\beta^d/\varepsilon^2),\qquad
\beta=4+4/s^2=5.937749724\ldots,\qquad (1+s)^2=4+4/s^2,\quad s>0 .
\]
The lower bound is not matched. The improvement uses a different weight for a latent \(1\to0\) transition than for \(1\to1\); independent position weights miss that distinction.

## The relevant Markov law is on inverse *addresses*

Write \(P\) for the fair square channel, \(v_t\) for the latent bits with fixed guard \(v_d=a\), \(u_t\) for its output bits, and \(N[u,v]=(P^{-1})_{u,v}\). By the [two-branch inverse](https://github.com/eliottcassidy2000/math/blob/bc6fc6c0b85410d156a9392f892791f9bcc62bbe/05-knowledge/results/cauchy_rule30_biased_inverse_exact_norm_normal_form_20261211.md), its magnitude is \(2^{z(v)}\) if the event \(E_v\) holds, and zero otherwise, where \(z(v)\) counts zeros before the guard and
\[
E_v=\{u_t=v_{t+1}\text{ wherever }v_t=0\}.
\]
Indeed the latent-zero row in each inverse factor has coefficients 0 or 2, while the latent-one row has coefficients \(+1,-1\).

Fix an actual latent source word \(w\). Its output bits are independent: they are fair where \(w_t=0\) and equal \(1-w_{t+1}\) where \(w_t=1\). Consequently \(2^{z(v)}\Pr(E_v\mid w)\) is a product of two-by-two transition weights for \(v_t\to v_{t+1}\). Both row sums are 2: the row for current state 1 is \((1,1)\); the row for state 0 is \((1,1)\) if \(w_t=0\), and is otherwise deterministic, with weight 2 to \(1-w_{t+1}\). Thus the row-normalized **auxiliary** path has a fair next bit whenever its current \(v_t=1\), uniformly over the unknown \(w\). The actual hidden law is not being replaced by this auxiliary process.

Choose \(q\in(0,1)\), and let \(R_q(v)\) be the product of likelihood ratios along state-1 transitions, \(2q\) for \(1\to0\) and \(2(1-q)\) for \(1\to1\); a state-0 transition has ratio one. The product with \(R_q\) is again a probability transition chain after division by 2 at each site. Summing over all first bits and all paths with fixed guard loses at most a factor 2 relative to a normalized initial law:
\[
 \sum_{v:v_d=a}2^{z(v)}R_q(v)\Pr(E_v\mid w)\le2^{d+1}.
\]
The same inequality holds for every mixture of true source words.

## Weighted error and optimal tilt within this method

Let \(h(v)=2^{z(v)}/R_q(v)\). Empirical output frequencies times \(P^{-1}\) give an unbiased signed estimator. Its expected \(\ell^1\) error with \(n\) samples is at most
\[
 n^{-1/2}\left(\sum_v h(v)\right)^{1/2}
 \left(\sum_{u,v}\Pr(u)N[u,v]^2/h(v)\right)^{1/2}
 \le \sqrt{2^{d+1}\sum_v h(v)/n}.
\]
The first sum is a two-state transfer with initial row \((1,1)\), final guard, and matrix
\[
 H_q=\begin{pmatrix}2&2\\ (2q)^{-1}&(2(1-q))^{-1}\end{pmatrix}.
\]
Take \(q=s/(1+s)\). Then \((s^2,1)^T\) is a positive eigenvector of \(H_q\) with eigenvalue \(\rho=2+2/s^2\), because the second entry of its image is exactly \((1+s)^2/2\). The defining equation has a unique positive root by strict monotonicity of its two sides. Comparison of the final basis vector with this positive eigenvector gives \(\sum_v h(v)=O(\rho^d)\), uniformly for both guards. Project the signed estimate to the simplex in \(\ell^1\), which multiplies the error by at most two; Markov's inequality then gives probability at least \(2/3\) at the claimed sample size.

In fact \(\rho\) is optimal among this type of local likelihood tilt (even if allowed to change it with the step and address prefix). For a future positive weight vector \((h_0,h_1)\), the state-0 likelihood factors must each be at most 1 to normalize against either deterministic transition. State 1 allows factors \(r_0,r_1>0\) with \(r_0+r_1\le2\). The best backward map for the first sum is then
\[
 \Psi(h_0,h_1)=\big(2(h_0+h_1),\;(\sqrt{h_0}+\sqrt{h_1})^2/2\big),
\]
by optimizing \(h_0/r_0+h_1/r_1\). The same eigenvector satisfies \(\Psi(h)=\rho h\). From either guard, one backward step gives a strictly positive vector; monotonicity and homogeneity compare repeated steps with constant multiples of \(h\). This is an optimal base for that normalization rule, not an optimal minimax claim.

## Exact replay

Check 2,728 inverse identities against the direct channel, 2,044 tilted mass cases using a rational check-tilt, and the algebraic value of the optimized base.


```js

const bit=(x,t)=>(x>>>t)&1;
function inv(v,u,a,d){
 const z=v+(a<<d);let c=1n;
 for(let t=0;t<d;t++){
  if(!bit(z,t)){if(bit(u,t)!==bit(z,t+1))return 0n;c*=2n;}
  else if(bit(u,t)===bit(z,t+1))c=-c;
 }
 return c;
}
function P(w,u,a,d){
 const z=w+(a<<d);let q=1n;
 for(let t=0;t<d;t++)if(bit(z,t)){
  if(bit(u,t)===bit(z,t+1))return 0n;q*=2n;
 }
 return q; // actual probability is q/2^d
}
let inverse=0,tilts=0;
for(let d=1;d<=5;d++)for(let a=0;a<2;a++){
 const n=1<<d;
 for(let w=0;w<n;w++)for(let v=0;v<n;v++){
  let z=0n;for(let u=0;u<n;u++)z+=P(w,u,a,d)*inv(v,u,a,d);
  if(z!==(w===v?BigInt(n):0n))throw Error("inverse");
  inverse++;
 }
}
for(let d=1;d<=9;d++)for(let a=0;a<2;a++)for(let w=0;w<1<<d;w++){
 const W=w+(a<<d);let x=1n,y=1n; // two unnormalized initial choices
 for(let t=0;t<d;t++){
  const p=bit(W,t),q=bit(W,t+1);
  const c0=!p?5n:q?10n:0n,c1=!p?5n:q?0n:10n;
  [x,y]=[c0*x+6n*y,c1*x+4n*y]; // row sums 10
 }
 if(x+y!==2n*10n**BigInt(d))throw Error("tilt mass");
 const k=a?y:x;
 if(k>2n*10n**BigInt(d))throw Error("terminal bound");
 if(d<=6){
  let sum=0n;
  for(let v=0;v<1<<d;v++){
   const V=v+(a<<d);let product=1n;
   for(let t=0;t<d;t++){
    const cur=bit(V,t),next=bit(V,t+1),p=bit(W,t),q=bit(W,t+1);
    product*=cur?(next?4n:6n):!p?5n:next!==q?10n:0n;
   }
   sum+=product;
  }
  if(sum!==k)throw Error("enumeration");
 }
 tilts++;
}
let lo=1,hi=2;for(let i=0;i<70;i++){const s=(hi+lo)/2;if((1+s)**2>4+4/s**2)hi=s;else lo=s;}
const s=(hi+lo)/2,q=s/(1+s),base=4+4/s**2;
if(!(base>5.9377&&base<5.9378))throw Error("rate");
console.log({inverse,tilts,q,base});

```
