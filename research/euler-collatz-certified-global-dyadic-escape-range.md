# A whole-phase certified range for the stationary escape coefficient

The [named-phase directed-rounding ledger](./hadamard-collatz-escape-phase-named-2p65-percent-separation.md) brackets the stationary CDF F rigorously. Reuse exactly the same two rounded chains, but query 129 endpoints k/256, k=128,…,256, instead of only 3/4 and 1. Since F is increasing, for k/256≤u≤(k+1)/256,
```
F(k/256)/(2(k+1)/256) ≤ F(u)/(2u) ≤ F((k+1)/256)/(2k/256).
```
All endpoints have exact dyadic grid queries. This proves the global range **0.14031 < F(u)/(2u) < 0.14617**, uniformly over the dyadic phase. Also the lower endpoint of the certified interval at u=191/256 (equivalently 191/512) compared with the upper endpoint at phase 1/4 gives a ratio **greater than 1.02663**. No assertion is made that either tested value is extremal, nor that the continuous global range bound is sharp.

## Exact ledger changes

Run the linked verifier, with the return line inside `process` changed to `return {lost:P-total,F};`. Replace everything after the two calls to `process` by:
```js
const g=65536n-11n,h=65536n,W=BigInt(P);
const raw=k=>BigInt(k)*scale/256n;
for(let k=128;k<256;k++){
 const lo=g*BigInt(U.F(raw(k)))*128n;
 const lden=h*W*BigInt(k+1);
 const hi=BigInt(L.F(raw(k+1))+L.lost)*128n;
 const hden=W*BigInt(k);
 if(100000n*lo<=14031n*lden||100000n*hi>=14617n*hden)throw Error("phase cell "+k);
}
const a=g*BigInt(U.F(raw(191)))*256n,b=h*BigInt(L.F(scale)+L.lost)*191n;
if(100000n*a<=102663n*b)throw Error("named spread");
```
No Markov mixing or differentiability assumption is needed to interpolate the cells. The limiting coefficient, not the finite-b escape rate itself, is what the uniform band bounds.
