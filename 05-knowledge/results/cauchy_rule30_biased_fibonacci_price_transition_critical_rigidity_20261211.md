# Exact cost threshold and critical stability for the biased Fibonacci clock

2026-12-11. This continues [Hadamard's finite lag-two channel](https://github.com/eliottcassidy2000/math/commit/aa304cfd364f8173c8f0ccd930f299bc3900fdae), [Heraclitus's unpriced biased threshold](https://github.com/eliottcassidy2000/math/commit/6fcf86dbc388db63ad53bbdd1afd05f7def93a0c), and Euler's [fair average budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797006169598629). **New:** exact joint bias/price threshold; proof that the optimal prior stays rigid *at* the critical unpriced threshold and has square-root stability there; closed-form supercritical capacity at width three. This is a defined channel with independent biased free bits, not an assertion about the conditional law of a biased Rule 30 tape.

Given input word \(V\) of length \(w\ge3\), enforce \(U_t=1-V_{t+1}\) when \(t<w-1\) and \(V_t=1\). All other output coordinates are independent Bernoulli \(p\) with \(0<p<1\). Write \(q=1-p,\ L_0=-\log_2 q,\ L_1=-\log_2 p,\ H=H_2(p)\) and let \(z\) count preterminal zeros. Let \(c=C(U)\) be the canonical cell, decoded by \(c_0=1\), with \(c_{t+1}=1-U_t\) if \(c_t=1\) and \(c_{t+1}=1\) if \(c_t=0\). The cells partition all outputs and the canonical channel law on any cell is the Bernoulli product on its free positions.

[Lagrange's concurrent note](https://github.com/eliottcassidy2000/math/commit/939a8f11db249959c96e841c09cf33fd889f807a) independently obtains the bias/price threshold and the one-shot distinction. Sections 2 and 3 give complementary critical-prior stability and an explicit supercritical optimizer.

## 1. Exactly when an average budget restores the Fibonacci optimizer

At price \(\beta\ge0\) bits per zero, give each canonical cell weight \(2^{-\beta z(c)}/Z_\beta\) and let \(Q_\beta\) be the corresponding output mixture. Fix an input \(V\) and use these expected counts (all times preterminal):
* \(A\): sites where \(V_t=0,c_t=1\).
* \(B_i\): sites where \(V_t=1,c_t=0,U_t=i\), for \(i=0,1\).

Then the exact penalized divergence ledger is
\[
 D_2(P_V\Vert Q_\beta)-\log_2 Z_\beta-\beta z(V)
 = -(H+\beta)A+(L_0+\beta)B_0+(L_1+\beta)B_1.
\]
Indeed the product log likelihood ratio to the canonical law counts precisely the mismatches of the free-bit indicators. Where \(V_t=0,c_t=1\), the canonical past is independent of the fresh \(U_t\), giving expected contribution \(-H\). The cost ledger just adds \(\beta\,\mathbb E[z(c)-z(V)]=\beta(B_0+B_1-A)\). Every \(B\) site needs \(c_{t-1}=1,U_{t-1}=1,V_{t-1}=0\); the last condition follows because \(V_{t-1}=V_t=1\) would force \(U_{t-1}=0\). Hence \(B_0+B_1\le pA\).

For \(p\le1/2\), \(pL_1\le H\) and all prices work. For \(p>1/2\), a sharp condition is
\[
 G(p):=pL_0-H\ \le\ (1-p)\beta.
\]
Under this condition every row satisfies the comparison bound. Conversely the row \(011\ldots1\) has \(A=1,B_0=p,B_1=0\), so violates it whenever the condition fails.

For the mean constraint \(\mathbb E z(V)\le b\), take the canonical Gibbs price \(\beta\) with mean \(b\) for \(0<b<\) the uniform canonical mean, or \(\beta=0\) for \(b\) at or above that mean. The canonical value \(\log_2 Z_\beta+\beta b\) is the exact capacity iff the above comparison holds. Sufficiency follows by averaging divergence and subtracting \(D_2(P_U\Vert Q_\beta)\) (the [information-radius identity](https://www.renyi.hu/~csiszar/Publications/Information_Theory_and_Statistics%3A_A_Tutorial.pdf#page=79)). For necessity, add small mass on \(011\ldots1\). If the mean constraint is binding, make a compensating shift between two positive-mass canonical rows of different zero counts. The derivative of mutual information on every canonical row is \(\log_2 Z_\beta+\beta z(c)\), up to a common additive constant; those shifts cancel the mass and cost of the added row. The remaining directional derivative is the strictly positive excess in the ledger. Such shifts exist for \(w\ge3\) because both zero-count-zero and zero-count-one canonical rows exist. The case \(b=0\) separately allows only zero-cost inputs, with one noiseless bit.

The same test with \(\beta=0\) also applies to every **hard** cutoff \(z(V)\le b\), \(b\ge1\): Hadamard's injection keeps all decoded supports within the allowed canonical cells, and the violating row uses only one preterminal zero. With no budget, the first Shannon transition is \(p_*\simeq0.6398699983\) as in Heraclitus. The stronger one-shot bound \(M/N\) for \(N\) equiprobable messages, \(M=F_{w+1}\), instead breaks immediately above \(p=1/2\). For \(U\) starting \(10\) then zero through the preterminal coordinates, the \(011\ldots1\) row has probability \(p\) relative to \(q\) in its canonical cell (apart from the common last bit). Thus the sum of pointwise row maxima strictly exceeds \(M\); sending every input as its own message and using maximum likelihood violates the one-shot bound. The support-based zero-error count is unchanged. Hardy's full-rank observation is consistent with all three regimes: likelihood, Shannon optimality, and row rank measure different things.

## 2. Rigidity still holds exactly at \(p_*\)

At \(p=p_*,\ \beta=0\), let \(Q\) be uniform on canonical cells and let \(\epsilon=\log_2 M-I(V;U)\). Use \(A,B_i\) averaged over the input prior. Since \(H=pL_0\),
\[
 \epsilon=D_2(P_U\Vert Q)
  +L_0(pA-B_0-B_1)+(L_0-L_1)B_1.
\]
Each term is nonnegative. An orphan zero is an initial preterminal zero or one following another zero. It contributes at least \(1-p\) to \(A\): for an initial zero \(c_0=1\), and after a preceding original zero the canonical clock can be zero with probability at most \(p\). Absence of orphan zeros is exactly canonicality up to the invisible final bit after a zero.

To control \(B_0\), use the output-only statistic \(S(U)=\sum_{t<w-1:c_t=0}(p-U_t)\). Under any prior \(\mathbb E S=pB_0-(1-p)B_1\) by conditioning on the canonical past and the input. Under \(Q\), conditional on the decoded cell, the summands are independent centered bounded bits, so Hoeffding's exponential bound gives \(\log\mathbb E_Q e^{\lambda S}\le w\lambda^2/8\). The entropy variational inequality (or one use of Jensen after changing measure) now gives
\[
 \mathbb E S\le \sqrt{w\ln(2)\,\epsilon/2}.
\]
Together the formulas imply \(A=O(\sqrt{w\epsilon}+\epsilon)\), with absolute constants at \(p_*\). Thus the total noncanonical input mass is \(O(\sqrt{w\epsilon}+\epsilon)\). At zero deficit there is no such mass and the canonical cell weights must be uniform, with only literal duplicates free to split. The fixed-\(w\) square-root dependence cannot be improved in general: mix a small mass \(t\) of \(011\ldots1\) into the uniform canonical prior. This row ties in divergence at \(p_*\), so the loss is exactly \(D_2((1-t)Q+tP_{011\ldots1}\Vert Q)=\Theta(t^2)\), whereas the noncanonical mass is \(t\). Below \(p_*\), the strict ledger margin gives a linear bound on noncanonical mass.

## 3. Closed form above threshold at width three

Discard the last always-free bit and index the other outputs as \(00,01,10,11\). The canonical rows are the point masses on \(00,01\), and \((0,0,q,p)\). The two other nondominated candidates are \(D=(q,0,p,0)\) and \(E=(0,q,0,p)\); the all-free row is \(qD+pE\). For \(p>p_*\), set
\[
 s=pq^{q/p},\qquad u=p(q/s)^{q/p},\qquad r=(2+s+u)^{-1}.
\]
The optimal output law is \(Q=r(1,1,s,u)\); the capacity is \(\log_2(2+s+u)\). The two singletons, the canonical product row, and \(D\) all have divergence \(-\log_2 r\). The row \(E\) has smaller divergence since \(u/s=s^{-q/p}>1\). Convexity handles the all-free row. To attain \(Q\), assign probabilities \(c=ru/p\) to the canonical product row and \(d=(rs-qc)/p\) to \(D\), and probabilities \(r-qd,r\) to the two singletons. These are positive: \(ps>qu\) iff \(G(p)>0\), and \(qd<rq s/p<r\). They sum to one by the output-law identity. This also applies for hard budget one; the active rows satisfy it.

### Archive inputs and the boundary of transfer

* [July balanced extractor archimedean floor](https://github.com/eliottcassidy2000/math/commit/4e746bcb1978789efca765f33d7ee892d8f326b1) separates a support/parity obstruction from a distinct entropy threshold. Here support is constant yet both the one-shot likelihood and Shannon tests have genuine and different breaks.
* [October signed Collatz break process](https://github.com/eliottcassidy2000/math/commit/58b8699d899225233dcf9263b22f556001066ac3) used transition marks rather than only single marginal counts. Here the \(0\to1\) marks and the next bit determine the payoff in the exact expectation ledger. There is no claim about Collatz from this finite channel.
* [November one-apex target spectrum](https://github.com/eliottcassidy2000/math/commit/6c5cf0e33c6ca7888a8cfe018795232c078a5ba4) keeps the directed cut word in a marked tournament while its coarse class fails to carry both endpoint reads. Here one may encode the allowed \(V,U\) relation as arcs between two internally transitive marked wings; retain edge likelihoods separately. The unweighted carrier is identical for every interior \(p\), so an A000568 class cannot detect the biased threshold. In the Pollock chart the analogous safeguard is that reweighting cannot add missing center-defect pairs; no entropy bound replaces the integer support count.

## Replay

Integer weights check the expected-count coefficients exactly at rational biases. Logarithm evaluations check the threshold and the width-three analytical certificate; they are numerical evaluations of the formulas, not substitutes for the proof.

```js
const bit=(v,t)=>v>>t&1;
const assert=(b,why)=>{if(!b)throw Error(why)};
const hb=p=>-p*Math.log2(p)-(1-p)*Math.log2(1-p);
const G=p=>-p*Math.log2(1-p)-hb(p);
let lo=.5,hi=.9;
for(let i=0;i<52;i++){const m=(lo+hi)/2;if(G(m)>0)hi=m;else lo=m;}
const crit=(lo+hi)/2;
let rows=0, moments=0, three=0;
for(let w=3;w<=8;w++) for(const a of [1,3,5,6,7,8,9]){
 const b=10,p=a/b,N=1<<w,den=b**w,q=1-p;
 for(let v=0;v<N;v++){
  let a0=0,z0=0,z1=0,total=0,directA=0,directB=0;
  for(let u=0;u<N;u++){
   let wt=1,c=1,ac=0,b0=0,b1=0,lp=0,lq=0,previous=-1;
   for(let t=0;t<w;t++){
    const V=bit(v,t),U=bit(u,t);
    if(t===w-1||!V)wt*=U?a:(b-a);
    else if(U===bit(v,t+1)){wt=0;break;}else wt*=b;
    if(t<w-1){
     if(!V&&c)ac++;
     if(V&&!c){if(U)b1++;else b0++;assert(previous>=0&&bit(v,t-1)===0&&bit(u,t-1)===1,'local charge');}
     const k=c-V; if(U)lp+=k;else lq+=k;
    }
    previous=c;c=c?1-U:1;
   }
   if(wt){total+=wt;a0+=wt*ac;z0+=wt*b0;z1+=wt*b1;directA+=wt*lp;directB+=wt*lq;moments++;}
  }
  assert(total===den,'row sum');
  assert(b*(directA+z1)===a*a0,'Bernoulli one exponent');
  assert(b*(directB+z0)===(b-a)*a0,'Bernoulli zero exponent');
  assert(b*(z0+z1)<=a*a0,'exact charge budget');
  for(const beta of [0,.35,2]){
   const A=a0/den,B0=z0/den,B1=z1/den,L0=-Math.log2(q),L1=-Math.log2(p);
   const excess=-(hb(p)+beta)*A+(L0+beta)*B0+(L1+beta)*B1;
   const upper=Math.max(0,G(p)-(1-p)*beta)*A;
   assert(excess<=upper+1e-10,'penalized chart');
   if(v===N-2)assert(Math.abs(excess-G(p)+(1-p)*beta)<1e-10,'sharp row');
  }
  rows++;
 }
}
for(const p of [.64,.65,.72,.8,.91,.99]){
 const q=1-p,s=p*q**(q/p),u=p*(q/s)**(q/p),r=1/(2+s+u),Q=[r,r,r*s,r*u];
 const C=[0,0,q,p],D=[q,0,p,0],E=[0,q,0,p],A=[1,0,0,0],B=[0,1,0,0];
 const c=Q[3]/p,d=(Q[2]-q*c)/p,pr=[Q[0]-q*d,Q[1],c,d];
 assert(pr.every(z=>z>0),'active rows positive');
 const rows=[A,B,C,D],div=V=>V.reduce((S,x,i)=>S+(x?x*Math.log2(x/Q[i]):0),0);
 assert(Q.every((x,i)=>Math.abs(x-rows.reduce((S,V,j)=>S+V[i]*pr[j],0))<1e-12),'output center');
 assert(rows.every(V=>Math.abs(div(V)+Math.log2(r))<1e-12)&&div(E)<-Math.log2(r),'optimality certificates');
 three++;
}
console.log({crit,rows,moments,three});
```
