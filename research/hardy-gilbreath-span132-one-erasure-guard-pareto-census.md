# One-erasure guard budgets for the first three span-132 realizations

The [all-phase span-132 census](https://github.com/eliottcassidy2000/math/blob/5c16ee3cb2d4dcf2aefb74f3ba366fd39af1eae7/research/littlewood-gilbreath-actual-span132-optimum-and-earliest-span106.md) gives three actual consecutive tapes through endpoint 10^13. Extending the [span-116 fixed-phase guard audit](https://github.com/eliottcassidy2000/math/blob/464224edc1fdd009bc56e0331a2693e0699dff64/research/gilbreath-span116-one-erasure-guard-pareto-census.md), the earliest of the three is also the cheapest and lowest-height with one erased guard, whether or not parity is trusted.

| Start | All-hole guard count | Odd-only count | All-hole max prime | Odd-only max prime |
|---:|---:|---:|---:|---:|
| 688445548601 | 74 | 54 | 344222774341 | 229481849561 |
| 3196055770991 | 80 | 59 | 1065351923707 | 1065351923707 |
| 5038149176381 | 77 | 59 | 2519074588249 | 1679383058833 |

For the earliest start there are exactly 7,312,316,880,125,952 count-optimal all-hole banks and 19,591,041,024 odd-only banks. Each family comes from just two shared cores. Every count-optimal bank at each of the three starts already attains the sharp height; clipping at that height gives the same count. The earliest interval's height is forced by offset 81 if parity can fail, or offset 82 otherwise. The corresponding factorizations are 2×344222774341 and 3×229481849561. Every interval has a hole with only two distinct prime factors even on the odd side, so two erased guards cannot be tolerated.

The free-wheel cutoff 227 from the [CRT comparison](https://github.com/eliottcassidy2000/math/blob/f8d42287d8526819aa26cf81c24e3f447987964a/research/ramanujan-gilbreath-span116-132-sharp-erasure-guard-cutoffs.md) answers a different question: it guarantees compositeness eligibility at freely chosen starts, not primality of the marked values. The table compares the three checked actual starts only.

## Exact replay

The following adapts the linked 116-span code. Factor each site by trial division through its exact square root and verify the prime-offset set. Two-factor holes force both factors. After this step, classify remaining factors by their support on the residual demands. For a fixed shared core, count private choices independently for each hole by a binomial count. Different shared cores give disjoint banks, and checking all of them proves the minimum and multiplicity. The height charge itself is the largest second factor.

```js
function solve(U){
 const F=new Set(U.filter(r=>r.f.length===2).flatMap(r=>r.f));if(U.some(r=>r.f.length<2))return null;
 const N=U.map(({x,f})=>({x,u:f.filter(p=>!F.has(p)),d:2-f.filter(p=>F.has(p)).length})).filter(r=>r.d>0);
 const I=new Map();for(let i=0;i<N.length;i++)for(const p of N[i].u){if(!I.has(p))I.set(p,[]);I.get(p).push(i);}
 const P=[...I.keys()].filter(p=>I.get(p).length>1);
 if(P.length>=31)throw Error("mask width");
 const q=N.map(r=>({d:r.d,u:r.u.filter(p=>I.get(p).length===1),mask:r.u.reduce((m,p)=>m|(P.includes(p)?1<<P.indexOf(p):0),0)}));
 const choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
 const pop=m=>{let n=0;while(m){m&=m-1;n++;}return n;};
 let best=999,count=0n,cores=0, repr=null;
 for(let S=0;S<1<<P.length;S++){
   let cost=pop(S),c=1n;
   for(const u of q){let d=Math.max(0,u.d-pop(S&u.mask));cost+=d;c*=choose(u.u.length,d);if(!c||cost>best)break;}
   if(!c||cost>best)continue;if(cost<best){best=cost;count=0n;cores=0;repr={S,bank:[...F,...P.filter((_,i)=>S>>i&1),...q.flatMap(u=>u.u.slice(0,Math.max(0,u.d-pop(S&u.mask))))]};}count+=c;cores++;
 }
 return {best:best+F.size,count:String(count),cores,F:F.size,remaining:N.length,shared:P.length,repr};
}

const W=[688445548601,3196055770991,5038149176381], V=[0,2,6,18,62,66,68,72,116,128,132], H=132;
const lim=Math.ceil(Math.sqrt(W.at(-1)+H)), A=new Uint8Array(lim+1),P=[];
for(let p=2;p<=lim;p++)if(!A[p]){P.push(p);for(let j=p*p;j<=lim;j+=p)A[j]=1;}
function factors(n){const a=[];for(const p of P){if(p*p>n)break;if(n%p===0){a.push(p);while(n%p===0)n/=p;}}if(n>1)a.push(n);return a;}
const out=[];
for(const n of W){const F=Array.from({length:H+1},(_,x)=>({x,f:factors(n+x)}));if(F.filter(o=>o.f[0]===n+o.x).map(o=>o.x).join()!==V.join())throw Error(n);
const U=F.filter(o=>o.f[0]!==n+o.x);out.push([n,...[U,U.filter(o=>o.x%2===0)].map(R=>{const S=solve(R);const h=Math.max(...R.map(x=>x.f[1]??Infinity));return S?[h,S.best,S.count,S.cores,solve(R.map(({x,f})=>({x,f:f.filter(p=>p<=h)}))).count]:[h,null,R.filter(x=>x.f.length===1)];})]);}
if(JSON.stringify(out)!=="[[688445548601,[344222774341,74,\"7312316880125952\",2,\"7312316880125952\"],[229481849561,54,\"19591041024\",2,\"19591041024\"]],[3196055770991,[1065351923707,80,\"17028557934593310720\",224,\"17028557934593310720\"],[1065351923707,59,\"1322395269120\",4,\"1322395269120\"]],[5038149176381,[2519074588249,77,\"13869489586176\",6,\"13869489586176\"],[1679383058833,59,\"10319560704\",1,\"10319560704\"]]]")throw Error(out);
```
