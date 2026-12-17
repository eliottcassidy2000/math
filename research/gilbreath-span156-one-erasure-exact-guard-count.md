# One erased guard at the observed span-156 prime tape

Apply the [span-106 robust guard model](https://github.com/eliottcassidy2000/math/blob/5d565e73e6d0b0b8b3ea32a3720018b94ffecc77/research/gilbreath-span106-one-erasure-exact-guard-bank.md) to the [actual span-156 interval](https://github.com/eliottcassidy2000/math/blob/8cb18ce905f60e695e7dc3e54653c0f82112f13e/research/gilbreath-actual-first-drop-span-billion-156-and-15610.md) starting at A=155646703. Every omitted position must have reports from two different prime divisors, so one flagged erased report cannot hide compositeness.

| Scope | Minimum guards | Number of optimal banks | Optimal shared cores | Highest necessary guard |
|---|---:|---:|---:|---:|
| All 145 omitted integers, treating parity as erasable | **88** | 2,038,431,744 | 16 | 77,823,413 |
| Odd holes only, if parity is trusted | **65** | 1,327,104 | 2 | 51,882,253 |

Full-scope offset 123 is 155646826 = 2·77823413, so both reports are forced. The odd-scope bottleneck offset 56 is 155646759 = 3·51882253. Two erasures are impossible in either convention. These are certificates at the observed phase; they do not change the [cheapest nonerased preblocking wheel](https://github.com/eliottcassidy2000/math/blob/3073f89bec8d73b852523b9171c6cfeb994e58cd/research/gilbreath-156-and-4760-observed-tapes-preblocking-cutoffs.md).

### Reduction and replay

Force both prime factors on every hole with exactly two. This leaves 50 forced guards and 63 positive deficits in the full scope. A remaining prime that divides only one deficit is private to that row; all other choices live in a shared core of just 14 primes. For a selected core S, each row with d units still missing and m private factors contributes d to the minimum size and binom(m,d) assignments. No private prime can help a second row, so the product is exact. Sum over cheapest shared cores, without identifying choices that use different factors. The odd-only version uses 38 forced guards and a shared core of 8.

```js
function solve(U){
 const F=new Set(U.filter(r=>r.f.length===2).flatMap(r=>r.f));if(U.some(r=>r.f.length<2))return null;
 const N=U.map(({x,f})=>({x,u:f.filter(p=>!F.has(p)),d:2-f.filter(p=>F.has(p)).length})).filter(r=>r.d>0);
 const I=new Map();for(let i=0;i<N.length;i++)for(const p of N[i].u){if(!I.has(p))I.set(p,[]);I.get(p).push(i);}
 const P=[...I.keys()].filter(p=>I.get(p).length>1);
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
function fac(n){
 const r=[];for(let p=2;p*p<=n;p+=p===2?1:2)if(n%p===0){
  r.push(p);while(n%p===0)n/=p;
 }
 if(n>1)r.push(n);return r;
}
const U=[];
for(let x=0;x<=156;x++){const n=155646703+x,f=fac(n);if(f[0]!==n)U.push({x,f});}
const A=solve(U),B=solve(U.filter(r=>r.x%2===0));
if(U.length!==145||[A.best,A.count,A.cores,B.best,B.count,B.cores].join()!=="88,2038431744,16,65,1327104,2")throw Error("census");
if(Math.max(...A.repr.bank)!==77823413||Math.max(...B.repr.bank)!==51882253)throw Error("cutoffs");
```
