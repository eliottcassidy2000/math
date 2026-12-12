# Erdős #25: near-Poisson short-window variance for coprime private tests

**PROVED, finite banks and uniform origins on a whole CRT period.** For pairwise coprime moduli \(q_i\ge2\) and arbitrary phases \(a_i\), let \(f(n)=1_{\{\#\{i:n\equiv a_i\bmod q_i\}\ge j\}}\), let \(\mu=\mathbb E f\), and let \(Y_X\) count hits in \(X\) consecutive integer sites with starting residue uniform on the common period. For every integer \(X\ge1\),
\[
 \operatorname{Var}(Y_X)\ll \mu X\log(2+j).
\]
At fixed rare load \(\sum_i1/q_i=\alpha j+o(j)\), \(0<\alpha<1\), uniformly for \(1\le X\le e^{C_0 j}\) with fixed \(C_0\), the stronger bound is
\[
 \operatorname{Var}(Y_X)\le (1+o(1))\mu X.
\]
In particular, relative mean-square concentration follows whenever \(\mu X\to\infty\) in this rare-load regime, with no extra logarithmic factor. Below the scale \(1/\mu\), the probability of seeing even one hit is at most \(\mu X\). These statements do not give uniform discrepancy for every origin and do not solve [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). If using the original delayed tests, apply the estimates to windows sampled after the largest modulus with origins distributed uniformly modulo the full period.

## 1. Project one progression, not its expanded coefficients

Write \(p_i=1/q_i\) and \(A_i(n)=1_{\{n\equiv a_i\bmod q_i\}}\). The CRT supplies independent uniform coordinates. A nonconstant orthonormal basis element for functions of the hits on support \(S\) is
\[
 \psi_S(n)=\frac{\prod_{i\in S}(A_i(n)-p_i)}{\sqrt{\prod_{i\in S}p_i(1-p_i)}}.
\]
Expand \(f=\mu+\sum_{S\ne\varnothing}b_S\psi_S\). Translation and window summation preserve the subspace of functions with zero average in every coordinate of exactly \(S\). Different supports stay orthogonal **after** window summation. The unnormalized numerator is the projection of \(\prod_{i\in S}A_i\) to this subspace. Projection commutes with summing the window, and \(\prod A_i\) is just one progression modulo \(Q_S=\prod_{i\in S}q_i\). Its count variance is \((X\bmod Q_S)(Q_S-(X\bmod Q_S))/Q_S^2\le X/Q_S\). Hence
\[
 \Big\|\sum_{t=1}^X\psi_S(n+t)\Big\|_2^2 \le X\prod_{i\in S}(1-p_i)^{-1}.
\]
The product is \(O(\log(2+|S|))\): choose one distinct prime divisor from each \(q_i\); primes at most \(|S|\) are bounded by the classical Mertens product and larger primes contribute a bounded factor. The total weight satisfies \(\sum_{S\ne\varnothing}b_S^2=\mu(1-\mu)\). Also the product-space influence identity gives
\[
 \sum_S |S|b_S^2
   =\sum_i p_i(1-p_i)\Pr(N-A_i=j-1)
   \le j\Pr(N=j)\le j\mu,\qquad N=\sum_i A_i .
\]
Indeed, condition on all coordinates other than \(i\) and compute the Bernoulli variance in \(i\). Jensen's inequality, using the missing weight up to \(\mu\) at support size zero, proves the logarithmic bound.

## 2. A high modulus brings the variance factor down to one

Write \(V_S=\|\sum_{t=1}^X\prod_{i\in S}(A_i(n+t)-p_i)\|_2^2\), without normalization. If \(r_T=X\bmod Q_T\), including \(Q_\varnothing=1\), the exact lag calculation gives
\[
 Q_S^2 V_S=\sum_{T\subseteq S}(-1)^{|S\setminus T|}\,r_T(Q_T-r_T).
\]
For this, the one-coordinate lag covariance is \(p_i(1_{\{q_i\mid h\}}-p_i)\); sum the product over the two window sites, and use \(X^2/Q_T+r_T(1-r_T/Q_T)\) for their number of congruent pairs modulo \(Q_T\). All \(X^2\) main terms cancel. If \(Q_T>X\), the displayed summand before its sign is \(X(Q_T-X)\). For \(Q_T\le X\), subtracting that surrogate gives a nonnegative correction of at most \(X^2\). Consequently
\[
 |Q_S^2 V_S-X\prod_{i\in S}(q_i-1)|\le 2^{|S|}X^2,\qquad
 \Big\|\sum_{t=1}^X\psi_S(n+t)\Big\|_2^2
 \le X\left(1+\frac{4X}{q_*-1}\right)
\]
for any \(q_*\) in \(S\). In the last line use \(2^{|S|}/\prod_{i\in S}(q_i-1)\le4/(q_*-1)\), since at most one other modulus is 2 and all others are at least 3.

For the rare-load conclusion set \(H=\{i:q_i\le Xe^{\sqrt j}\}\). Its load is \(O(\log j)\) by the distinct prime divisors and Mertens, uniformly when \(X\le e^{C_0 j}\). The contribution of every support meeting \(H^c\) has the previous norm bound \((1+o(1))X\). The supports contained in \(H\) have combined squared coefficient mass at most
\[
 \mathbb E\big(\mathbb E[f\mid (A_i)_{i\in H}]\big)^2
 \le \Pr(N_H>\varepsilon j)+\Pr(N_{H^c}\ge (1-\varepsilon)j)^2,
 \qquad \varepsilon=(\log j)^{-1/2}.
\]
The first term is \(\exp(-\omega(j))\) by the Bernoulli exponential bound. The second is at most \(\exp(-(2I_\alpha+o(1))j)\), where \(I_\alpha=\alpha-1-\log\alpha>0\). Also \(\mu=\exp(-(I_\alpha+o(1))j)\). To see the lower half of this last statement, note that \(\sum_i p_i^2=O(1)\) and tilt by \(e^{tN}\) with \(e^t=(j+j^{2/3})/\sum_i p_i\). The tilted mean is \(j+j^{2/3}+O(1)\), the variance is \(O(j)\), and the probability of \(j\le N\le j+2j^{2/3}\) tends to one. Undoing the tilt gives the matching exponential rate. Therefore the small-support mass is exponentially smaller than \(\mu\). Its window multiplier is at most \(O(X\log(Xe^{\sqrt j}+2))=O(jX)\) by the progression projection and Mertens. This proves the upper variance constant \(1+o(1)\). For \(X>e^{(I_\alpha+1)j}\) the original logarithmic bound already gives relative concentration, so no upper bound on \(X\) is needed for that consequence.

## 3. A core split pays prime-chart multiplicity, not chart-intersection degree

Use the [core split notation](erdos25_coprime_private_core_split_startup_erdos_20261211.md): choose \(D\). In chart \(t\bmod D\), the live tests become residual tests modulo \(q_i/(q_i,D)\) on the quotient variable, and the residual moduli greater than one are pairwise coprime *within that chart*. Remove deterministic hits from its quota, and let \(\mu_t\) be the Haar mass of the resulting indicator. Let \(L_t'\) be the lcm of the residual moduli used in a nonconstant chart (1 for a constant chart); let \(L=\operatorname{lcm}_t L_t'\). Draw the start uniformly modulo \(DL\) and retain its residue \(u\bmod D\). Put \(G_X(u)=\sum_{s=1}^X\mu_{u+s\bmod D}\) and \(R=\max_p|\{t:p\mid L_t'\}|\), counting how many charts read any single residual prime. Then
\[
 \operatorname{Var}(Y_X)\le
 \operatorname{Var}_{u\bmod D}G_X(u)+O\big(R\mu X\log(2+j)\big),\qquad \mu=D^{-1}\sum_t\mu_t .
\]
In fact, condition on \(u\), so the common quotient origin is uniform modulo \(L\). The deviation in each chart is a centered function of that origin modulo \(L_t'\). Decompose these functions by the CRT support of independent prime-power coordinates of the quotient, not by a graph of pairs of charts. At any nonempty support, at most \(R\) chart terms can occur. Cauchy–Schwarz on that support and orthogonality across supports bound the conditional variance by \(R\) times the sum of individual chart variances. Apply the first bound at each chart's actual quotient window length (length zero contributes nothing). The averages of these lengths weighted by \(\mu_t\) sum to \(X\mu\). The other term is exactly the conditional-mean variance. In particular a chart dependency graph can be complete even with \(R=2\), by giving each pair a separate shared residual prime. Conversely a single rare chart can block all early windows in certain core residues, even if \(R=1\). The core-mean term must not be dropped.

These variance estimates complement [uniform startup](erdos25_co_live_overlap_block_startup_erdos_20261211.md) and [compatible-face discrepancy bounds](erdos25_bounded_core_tree_certificate_erdos_20261212.md). The new scale is for a uniform origin over the potentially enormous full period. Showing that sufficiently early or harmonically sampled origins model these statistics is a separate step.

## Exact replay

Node.js, no dependencies. The first loop compares the projection bound, remainder identity and high-modulus correction with exact integer averaging on 2,346 nonempty CRT-support windows. The second checks the conditional covariance bound on 90 windows of three charts whose overlap graph is complete but whose single-prime multiplicity is two. In 37 windows the variance of the sum exceeds the sum of its variances, so pretending the chart terms are independent actually fails in this example.

```js
const mul=(a,b)=>a*b, pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};
function exactLayers(bank){
 let n=0;
 for(let mask=1;mask<1<<bank.length;mask++){
  const q=bank.filter((_,i)=>mask>>i&1),Q=q.reduce(mul,1),d=q.length;
  const K=Array.from({length:1<<d},(_,m)=>q.filter((_,i)=>m>>i&1).reduce(mul,1));
  const J=q.map((p,i)=>(i+2)%p), P=[0n];
  for(let u=0;u<2*Q;u++){
   const f=q.map((p,i)=>u%p===J[i]?BigInt(p-1):-1n).reduce(mul,1n);
   P.push(P.at(-1)+f);
  }
  for(const X of Array.from({length:Math.min(30,Q)},(_,i)=>i+1).concat([Math.floor(Q/2),Q,Q+1])){
   const r=X%Q;
   let val=0n;
   for(let u=0;u<Q;u++){const f=P[u+r]-P[u];val+=f*f}
   let expected=0n, small=0;
   K.forEach((p,m)=>{expected+=BigInt((d-pop(m))%2?-1:1)*BigInt(X%p)*BigInt(p-X%p);if(p<=X)small++});
   if(val!==BigInt(Q)*expected)throw Error("remainder formula");
   if(expected>BigInt(r)*BigInt(Q-r))throw Error("projection");
   const diff=expected-BigInt(X)*q.map(p=>BigInt(p-1)).reduce(mul,1n);
   const rad=BigInt(small)*BigInt(X)**2n;
   if(diff>rad||-diff>rad)throw Error("high carrier");
   n++;
  }
 }
 return n;
}
const banks=[[2,3,5,7],[4,9,5,7],[2,3,25,49],[3,4,11,13],[2,9,5,11,7]];
const checks=banks.reduce((s,q)=>s+exactLayers(q),0);
const D=3,L=4900,C=[[2,5],[4,7],[25,49]],seed=[0,3,2],gcd=(a,b)=>b?gcd(b,a%b):a;
if(C.some((q,t)=>C.some((p,s)=>t!==s&&!q.some(a=>p.some(b=>gcd(a,b)>1)))))throw Error("not K3");
let checked=0, strictlyAboveOne=0;
for(const j of [1,2])for(const X of [1,2,3,4,6,9,16,23,32,48,63,99,142,198,309])for(let u=0;u<D;u++){
 const n=[0n,0n,0n],sq=[0n,0n,0n];let ss=0n;
 const offsets=Array.from({length:D},(_,t)=>Array.from({length:X},(_,i)=>i+1).filter(a=>(u+a)%D===t).map(a=>Math.floor((u+a)/D)));
 for(let h=0;h<L;h++){
  const a=C.map((q,t)=>BigInt(offsets[t].filter(v=>q.filter((c,i)=>(h+v)%c===(seed[t]+i)%c).length>=j).length));
  a.forEach((v,i)=>{n[i]+=v;sq[i]+=v*v});
  const s=a.reduce((p,v)=>p+v,0n);ss+=s*s;
 }
 const sums=n.reduce((p,v)=>p+v,0n), varSum=BigInt(L)*ss-sums*sums;
 const sumVar=n.reduce((p,v,i)=>p+BigInt(L)*sq[i]-v*v,0n);
 if(varSum>2n*sumVar)throw Error("chart variance");
 if(varSum>sumVar)strictlyAboveOne++;
 checked++;
}
console.log({checks,checked,strictlyAboveOne});
```
