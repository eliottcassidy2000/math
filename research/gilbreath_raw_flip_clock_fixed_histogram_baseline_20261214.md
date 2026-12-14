# The 42,218-flip handoff: a fixed-histogram baseline

Start from the [linear dyadic decoder](https://github.com/eliottcassidy2000/math/commit/e9ca57768224425146e18ce703a136ab1c88ba2f), [reciprocal parity-handoff calibration](https://github.com/eliottcassidy2000/math/commit/6961f489674df101089ba612cb94b9c035a807ab), and [fixed-count driver bridge](https://github.com/eliottcassidy2000/math/commit/38b57f8c2d538c0597e2171503ede2be2b7bec32). Fixing the bit histogram changes both the center and the variance of the edit benchmark; neither is a conclusion about prime-gap independence.

At adjacent widths and depth r=P−1 with P dyadic, all bits must become constant on raw chains modulo P. For equal edit prices the exact cost F is sum_j min(X_j,l_j−X_j), with X_j occupied bits and l_j chain lengths. For iid fair bits the X_j are independent binomials. When W bits are uniformly allocated without replacement among N sites, the joint law is multivariate hypergeometric: its exact generating polynomial is
```
  E z^F = [u^W] ∏_j (∑_(i=0)^l_j binom(l_j,i) u^i z^min(i,l_j−i))
             / binom(N,W).
```
This gives the full finite conditional distribution. For moments no full coefficient enumeration is needed. Each X_j is hypergeometric (N,W,l_j). Given X_j=i, any other chain count X_k is hypergeometric (N−l_j,W−i,l_k). Use these conditional means for all cross covariances; pretending the chains remain independent would overstate the variance. The covariances only depend on chain lengths, which differ by at most one.

## Actual finite prime tape

Sieve the first 100,002 odd primes, from 3 through 1,299,763, giving 100,001 half-gap parity bits. At P=1024 there are 351 chains of length 97 and 673 of length 98. There are 57,362 ones and 42,639 zeros. Majority yields the published 42,218 flips, reducing the constant-one edit by 421. Exactly 83 chains prefer zero strictly.

Rounded expectations and standard deviations:
- Fair iid: mean 45,966.69; SD 95.45.
- Iid with its parameter set to the observed one fraction: mean 42,319.29; SD 140.58.
- Uniform shuffle at the observed exact count: mean 42,319.96; SD 43.45.

The observed global imbalance accounts for nearly all the departure of the cost from the fair-bit mean. The residual below the fixed-count mean is 101.96 flips, or 2.35 fixed-count standard deviations. This is a calibration on an explicitly specified finite control, not a normal p-value, a generic conjecture about primes, or evidence that 42,218 edits could be made by altering consecutive primes. The unconditioned biased iid control is also not interchangeable with its fixed-count version.

## Reproduce the moment calculation

```js
const N=100001,W=57362,counts={97:351,98:673};
function hyp(N,W,L){
 const lo=Math.max(0,L-(N-W)),hi=Math.min(L,W),a=new Float64Array(L+1);
 a[lo]=1;let sum=1;
 for(let k=lo;k<hi;k++){
  a[k+1]=a[k]*(W-k)*(L-k)/((k+1)*(N-W-L+k+1));sum+=a[k+1];
 }
 return [...a].map(x=>x/sum);
}
const g=(i,L)=>Math.min(i,L-i), data={};let E=0,V=0;
for(const L of [97,98]){
 const p=hyp(N,W,L),e=p.reduce((s,q,i)=>s+q*g(i,L),0);
 data[L]={p,e};E+=counts[L]*e;
 V+=counts[L]*p.reduce((s,q,i)=>s+q*(g(i,L)-e)**2,0);
}
for(const L of [97,98])for(const M of [97,98]){
 const a=data[L],b=data[M];
 const cov=a.p.reduce((s,q,i)=>{
   if(!q)return s;
   const cond=hyp(N-L,W-i,M).reduce((v,w,j)=>v+w*g(j,M),0);
   return s+q*(g(i,L)-a.e)*(cond-b.e);
 },0);
 V+=counts[L]*(counts[M]-(L===M))*cov;
}
console.log(E,V,Math.sqrt(V));
```

The appropriate stronger control, if needed, is to condition on consecutive prime-class transition totals or use a test statistic at several powers of two simultaneously; neither is supplied by conditioning only on the single-site parity histogram.
