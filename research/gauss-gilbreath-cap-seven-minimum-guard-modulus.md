# Minimum guard modulus differs from minimum prime cutoff

Fix parity and all forced marked-wheel phases explicitly, then minimize the full squarefree CRT modulus among guards covering all omitted sites. Compare with the [cutoff census](https://github.com/eliottcassidy2000/math/blob/5cdda3a81978135d0898471ed6665b4ea5fbf701/research/gauss-gilbreath-cap-seven-exact-adjacency-cutoffs.md).

| Lane-zero cap-seven shape | Minimax prime cutoff | Smallest guard modulus at that cutoff | Globally smallest guard modulus | Largest prime in displayed global optimum |
|---|---:|---:|---:|---:|
| Nine transitions, actual-hit shape | 37 | 7420738134810 | 1889753189610 | 41 |
| Fourteen transitions, wheel maximum | 43 | 13082761331670030 | 520169805385230 | 53 |

Thus permitting a single larger cutoff can yield a much denser progression: a factor of about 3.93 or 25.15, respectively. This compares guard progressions, not densities of actual simultaneous prime hits. The same minima hold for the reverse shapes by reflecting the named phases.

Proof: for every prime up to the span, extend exact hole-mask states by one permissible residue or no guard at that prime. Charge multiplication by the prime; only the smallest cost at a fixed mask can help. For primes larger than the span, one prime can cover at most one hole, and any such prime is eligible at every hole. If k holes remain, the globally least expensive tail consists of the first k primes larger than the span. This proves the unlimited-prime optimum using finitely many masks. A known feasible product caps the DP; products retained below 2^53 are exact, and a rounded product above that bound cannot be mistaken for an affordable one.

```js
const rows=[{"w":"37651545154515673","upper":62298863484143,"product":2476999073263,"m":"520169805385230","x":"185235067383167","P":[[3,1],[5,3],[7,3],[11,1],[13,4],[17,1],[19,14],[23,4],[29,2],[37,36],[41,34],[53,26]]},{"w":"765154515673","upper":247357937827,"product":62991772987,"m":"1889753189610","x":"1003093216403","P":[[3,1],[5,2],[11,8],[13,8],[17,3],[19,6],[29,21],[31,18],[37,24],[41,2]]}];
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(i=>p%i);
const pc=n=>{let s=0;for(;n;n&=n-1)s++;return s;};
for(const {w,upper,product,m,x,P} of rows){
 const O=[0];for(const g of w)O.push(O.at(-1)+2*Number(g));const span=O.at(-1);
 const all=Array.from({length:span+1},(_,p)=>p).filter(p=>p>2&&prime(p));
 const occupied=p=>new Set(O.map(h=>h%p));
 const forced=all.filter(p=>occupied(p).size===p-1).map(p=>[p,Array.from({length:p},(_,r)=>r).find(r=>!occupied(p).has(r))]);
 const holes=Array.from({length:span/2},(_,i)=>2*i).filter(h=>!O.includes(h));
 const H=holes.filter(h=>!forced.some(([p,a])=>h%p===a));
 const N=1<<H.length;let dp=new Float64Array(N).fill(Infinity);dp[0]=1;
 for(const p of all.filter(p=>!forced.some(([q])=>p===q))){
  const bad=occupied(p),M=new Map();H.forEach((h,i)=>{const r=h%p;if(!bad.has(r))M.set(r,(M.get(r)??0)|(1<<i));});
  const nxt=dp.slice();for(let u=0;u<N;u++){const c=dp[u]*p;if(c>upper)continue;for(const v of M.values())if(c<nxt[u|v])nxt[u|v]=c;}dp=nxt;
 }
 const tail=[1];for(let p=span+1;tail.length<=H.length;p++)if(prime(p))tail.push(tail.at(-1)*p);
 let best=Infinity;for(let u=0;u<N;u++)best=Math.min(best,dp[u]*tail[H.length-pc(u)]);
 const base=forced.reduce((d,[p])=>d*BigInt(p),2n);
 if(best!==product||base*BigInt(best)!==BigInt(m))throw Error("optimum");
 if(P.some(([p,a])=>!prime(p)||O.some(h=>h%p===a))||new Set(P.map(([p])=>p)).size!==P.length||holes.some(h=>!P.some(([p,a])=>h%p===a)))throw Error("guard");
 if(P.reduce((d,[p])=>d*BigInt(p),2n)!==BigInt(m)||BigInt(x)%2n!==1n||P.some(([p,a])=>(BigInt(x)+BigInt(a))%BigInt(p)))throw Error("CRT");
}
console.log("both minimum moduli certified");
```
