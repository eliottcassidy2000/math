# An anchored right edge stays complete under its maximal safe append

Use the half-gap triangle starting with odd primes 3,5,… adjacent to the prime-2 wall. The right edge e=(e_0,…,e_(n−1)) is ordered from the top down. The [complete-interval criterion](https://github.com/eliottcassidy2000/math/blob/d5519c289d5fcb6976f58e8c3e368b0574e7ff94/research/erdos-gilbreath-anchored-right-edge-complete-interval-and-shortest-hole.md) is
```
e_i ≤ 1+Σ_{j>i} e_j  for all i.
```
When this holds, the next half-gap gives a binary wall input exactly when g is in [0,K], where K=1+Σ e_i. This note separates the capacity of the next append from the ability to *pass an interval guarantee to another step*.

## A universal transition at the upper endpoint

Choose g=K. The new edge has b_i=1+Σ_{j≥i} e_j for 0≤i≤n, because every subtraction is on the nonfolding branch. In particular b_n=1 and
```
b_i = e_i+b_(i+1) ≤ 2 b_(i+1).
```
Any such ladder ending in one passes the new complete-interval test: from b_(i+1)≤1+Σ_{j>i+1}b_j deduce b_i≤2b_(i+1)≤1+Σ_{j>i}b_j. So the maximal binary-safe gap always certifies the next interval, regardless of primality.

The adjacent safe gap g=K−1 need not do the same. For e=(2,2,1), it yields (5,3,1,0), which has a positive hole at the next half-gap 5 (the apex is 2). Thus upper-endpoint preservation is not a statement about every cold transition.

## Repeating the endpoint choice necessarily reaches a composite

Reverse the edge into a polynomial C(z)=Σ_{i=0}^{n−1} e_(n−1−i) z^i. Up to the new edge length, the map is C↦(1+zC)/(1−z). Its fixed formal series is F=1/(1−2z), and after t steps the difference from F is multiplied by (z/(1−z))^t. The marked endpoint after t maximal appends is therefore
```
P_t = P_0 + 2^(n+1)(2^t−1)
      + 2[z^n] (C(z)−F(z)) ((1−z)^(−t)−1).
```
This follows by reading the highest edge coefficient after each step and summing the geometric series in (1−z)^(−1). Truncation at the current length is harmless because the difference map raises degree at every step.

If P_0=p is the last prime of an actual prefix, then n<p. At t=p·ord_p(2), the exponential term vanishes modulo p, and (1−z)^(−t) is 1 through degree n modulo p because (1−z)^p=1−z^p in characteristic p. Hence P_t is a strictly larger multiple of p, so composite. This rules out following the always-safe endpoint forever with prime marks, without requiring an assertion about all intervening candidate points. For the actual prefix through 29, the first two maximal choices already give 41 and 87.

## Exact finite comparison with every safe alternative

For each actual prefix whose next actual prime is at most 9973, check every hypothetical integer half-gap from 0 through its complete-interval endpoint. Of 398,979 choices, exactly one is cold but fails the *next* complete-interval test: after 29 use half-gap 4, which skips the actual 31 and marks 37. The new edge is (4,1,0,0,0,0,0,0,1). Its only hole inside its new bounded span is at **zero**, not a legal positive prime half-gap: directly composing its folds sends 1,…,7 to (1,0,1,0,1,0,1). All actual appends in the tested range preserve the full interval.

This is a finite prime-prefix strengthening plus a synthetic endpoint law. It does not show that actual prime gaps always fit the witness interval or that the strengthened property persists for all prefixes.

```js
const N=10000, P=[], bad=new Uint8Array(N+1);
for(let p=2;p<=N;p++) if(!bad[p]){P.push(p);for(let t=p*p;t<=N;t+=p)bad[t]=1;}
function append(e,g,b){b[0]=g;for(let i=0;i<e.length;i++)b[i+1]=g=Math.abs(g-e[i]);}
function budget(b){let K=1;for(let i=b.length-1;i>=0;i--){if(b[i]>K)return -i-1;K+=b[i];}return K;}
let e=new Uint32Array(0), rejected=[], tests=0, failures=0,maxCap=0;
for(let i=2;i<P.length;i++){
 const b=new Uint32Array(e.length+1), K=budget(e);
 if(K<0)throw Error("old interval");
 maxCap=Math.max(maxCap,K);
 for(let g=0;g<=K;g++){
  append(e,g,b);tests++;
  if(b.at(-1)>1)throw Error("old interval witness "+P[i-1]);
  const M=budget(b);
  if(M<0){failures++;if(rejected.length<40)rejected.push([P[i-1],g,-M-1,b.length,[...b].slice(0,17),b.at(-1)]);}
 }
 append(e,(P[i]-P[i-1])/2,b);
 if(budget(b)<0)throw Error("actual append");
 e=b;
}
if(tests!==398979||failures!==1||maxCap!==719||
 JSON.stringify(rejected)!==JSON.stringify([[29,4,0,9,[4,1,0,0,0,0,0,0,1],1]]))throw Error("hypothetical append census");
let edge=[];for(const g of [1,1,2,1,2,1,2,3]){
 let z=BigInt(g),b=[z];for(const a of edge)b.push(z=z>=a?z-a:a-z);
 edge=b;
}
let current=29n;for(const want of [41n,87n]){
 const d=1n+edge.reduce((a,b)=>a+b,0n);
 current+=2n*d;
 let x=d,t=[x];for(const a of edge)t.push(x-=a);
 if(x!==1n||current!==want)throw Error("maximum-append check");
 edge=t;
}
```
