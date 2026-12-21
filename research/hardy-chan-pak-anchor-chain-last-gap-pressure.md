# A three-state growth certificate for the Chan–Pak anchor chain

[Riemann's anchor transfer](https://github.com/eliottcassidy2000/math/blob/16317e6c2515dc6a696649670980bf5ea1d9b7ee/research/riemann-chan-pak-anchor-chain-marked-transfer-reset.md) is an exact physical tournament construction. His [prime sparsity proof](https://github.com/eliottcassidy2000/math/blob/36c2067bd5909326712a042c4dd07dac9a1ca683/research/riemann-chan-pak-anchor-chain-prime-spectrum-limit.md) gives O_r(X^0.96) Hamiltonian counts at most X with at most r prime factors. **Retaining just three classes of the last positive gap improves this to O_r(X^0.953).** This is an upper bound for the same grammar, not a lower bound and not an obstruction to Chan–Pak outside it.

## Do not forget the last positive gap

Use H=A+2E+P, S=A+O+E+P and the zero map Z from the transfer. After a positive gap t₀ the state has O=E=0 and P/A=2^t₀ S_old/H_old≥2^t₀. The inequality S_old≥H_old follows from O≥E as in the source proof. Record state i=1,2,3 according to t₀=1,2,≥3, giving the lower bounds p_i=2,4,8 for P/A.

For a following block of k≥1 zeros and then a positive gap t, put u=Z^k(1,0,0,0), v=Z^k(0,0,0,1). Its exact readout growth factor is the (A,P)-weighted average of H(u)+2^t S(u) and H(v)+2^t S(v). Both H(v)≥H(u) and S(v)≥S(u) (the source checks the first cases, then the nonnegative vector difference propagates). So the lower bound from reading only i is
```
b_i(k,t)=[H(u)+p_i H(v)+2^t(S(u)+p_i S(v))]/(1+p_i).
```
The destination state is j=min(t,3). This makes the word growth estimate a positive three-state operator, rather than using one worst-case gain at every rung.

## Certified weighted pressure

Take exponent s=953/1000 and test vector w=(1000000,980580,968120). Define M_ij as the sum of b_i(k,t)^(-s) over k≥1 and positive t in destination class j. The integer checks below prove each row of Mw is less than 0.9999 w_i (the three ratios are each below 0.99963 with the chosen enclosures). For two gap tails, the inequality 2^(-s)<0.52 and the fact that S at least doubles every two zeros make both bounds geometric. For the finitely many terms the final integer power inequality certifies each upper bound; floating point nominates an initial grid index only.

Thus the sums of inverse-s powers of growth over all lock-free histories converge geometrically in the number of blocks: in the weighted sup norm the positive operator has norm <1. The initial positive block and the final zeros have summable inverse-s costs, by the same source estimates. A zero-length separator between positives replaces the state with (H,2^t H), so each such lock increases the common divisor by a factor ≥3 and the divisor persists. A count with at most r prime factors has at most r of these locks. Each lock has finite inverse-s growth sum, bounded by Σ_(t≥1)(1+2^t)^(-s), and leads to one of the same three states. Interleaving a bounded number of such bounded operators with the convergent nonlocked stretches gives a finite total inverse-s sum. Distinct counts ≤X then cost at least X^(-s) each, giving the claim. We have not used any additional divisibility from the 13-zero reset.

This is a concrete use of the automorphism-tower lesson: the scalar growth bound loses the dependence between consecutive rungs, but the full state is unnecessary for this obstruction. Three named classes recover a stronger bound. It does not yield a constructive mechanism for missing prime counts.

```js
const Q=10000000000n, N=953n, D=1000n;
function upper(a,b){
 let r=BigInt(Math.ceil(Number(Q)*(Number(a)/Number(b))**(-Number(N)/Number(D))));
 while(r**D*a**N<Q**D*b**N)r++;
 return r;
}
const Z=([A,O,E,P])=>[A+2n*E+P,A+E,O,P],H=x=>x[0]+2n*x[2]+x[3],S=x=>x.reduce((a,b)=>a+b,0n);
const bin=[2n,4n,8n],w=[1000000n,980580n,968120n];
const r=52n,s=100n;
if(r**D*2n**N<=s**D)throw Error("geometric ratio");
for(let i=0;i<3;i++){
 const p=bin[i];let u=[1n,0n,0n,0n],v=[0n,0n,0n,1n],small=0n,T=0n,K=0n;
 for(let k=1;k<=22;k++){
  u=Z(u);v=Z(v);
  const A=H(u)+p*H(v),B=S(u)+p*S(v),L=p+1n;
  if(k<=20){for(let t=1;t<=20;t++)small+=upper(A+(1n<<BigInt(t))*B,L)*w[Math.min(t-1,2)];T+=upper(B,L);}
  else K+=upper(B,L);
 }
 // t >= 21 for k<=20, both parity tails k>=21 for all t>=1.
 const tailT=(T*w[2]*r**21n)/(s**20n*(s-r))+1n;
 const tailK=(K*w[0]*r*s)/((s-r)**2n)+1n;
 const B=small+tailT+tailK;
 if(B*10000n>=Q*w[i]*9999n)throw Error("not subcritical");
 console.log(i,Number(B)/Number(Q*w[i]));
}
```
