# A one-hole repair budget drops the actual cap-seven shape's best wheel from 131 to 89

Starting from [Gauss's exact unconditional complete-guard peaks](https://github.com/eliottcassidy2000/math/blob/0f8c3a0022a57387be586151835f0117068c08c1/research/gauss-gilbreath-cap-seven-guard-density-peak.md), allow at most h unresolved sites. The objective is the fraction of **all** wheel phases protecting every mark and leaving at most h omitted sites to check. Below are the first maximizing prime cutoffs among prefix wheels:

| Half-gap shape | h=0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| 724272427242 | 43 | 37 | 23 | 23 | 17 | 13 |
| 651545154515 | 61 | 47 | 41 | 29 | 19 | 17 |
| 724272427246 | 61 | 43 | 37 | 23 | 23 | 19 |
| 765154515451 | 79 | 61 | 43 | 41 | 23 | 23 |
| 376515451545 | 101 | 71 | 53 | 41 | 31 | 23 |
| 765154515673 | 131 | 89 | 67 | 53 | 37 | 31 |

The final row is the actual record's **shape**, not its attained phase. At a one-hole budget the optimal accepted phase density is about 15.50 times the zero-hole peak. An accepted phase may still hide extra primes; the budget is a bound on unresolved sites, not a primality or adjacency certificate.

## A finite certificate for every budget

Above the span let k be the number of marks, q=p−k, and a_j the unnormalized count of marked-safe phases leaving j holes. The update is a'_j=(q−j)a_j+(j+1)a_(j+1). Put S_h=sum_(j≤h) a_j, b=(h+1)a_(h+1), R=b/S_h. Summing the update telescopes to S'_h=q S_h+b. Dividing by the additional full-wheel factor p, the budgeted density thus increases iff R>k.

Gauss's factorial-weighted log-concavity guarantees the ratios r_j=(j+1)a_(j+1)/a_j decrease in j and retain that property above the span. The replay checks this seed property separately for all six mixtures; it does not infer log-concavity for mixtures from real-rootedness for deterministic seeds. If b>0 then b'=b(q−h−1+r_(h+1)). The weighted mean of r_j for j≤h is at most h+R, since the numerator of that mean telescopes to sum_(1≤j≤h) j a_j+b. Thus r_(h+1)≤h+R, and R'=R(q−h−1+r_(h+1))/(q+R)≤R(1−1/(q+R))<R. If b=0 on the contiguous support, it stays zero. Once R<k there can be no resurgence. Exact cross-multiplication at the finite wheels finds each first maximum. Reflection does not change any count.

## Exact replay (Node.js)

```js

const words=["724272427242","651545154515","724272427246","765154515451","376515451545","765154515673"];
const primes=[];for(let p=2;p<=1000;p++)if(primes.every(d=>d*d>p||p%d))primes.push(p);
const pc=n=>{let x=0;for(;n;n&=n-1)x++;return x;};
function caps(w){
 const A=[0];for(const d of w)A.push(A.at(-1)+2*Number(d));
 const rows=primes.filter(p=>p<=110).map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>(x+r)%p))]);
 const U=Array.from({length:A.at(-1)-1},(_,i)=>i+1).filter(x=>!A.includes(x));
 const H=U.filter(h=>rows.every(([p,V])=>V.length!==1||(h+V[0])%p));
 const F=U.filter(h=>!H.includes(h));
 const leftEarly=p=>F.filter(h=>rows.every(([q,V])=>q>p||V.length!==1||(h+V[0])%q)).length;
 let D=new Map([[0,1n]]),M=1n, B=Array.from({length:6},()=>[0,0n,1n]);
 const S=(a,h)=>a.slice(0,h+1).reduce((s,t)=>s+t,0n);
 function check(a,p){
 for(let h=0;h<6;h++){const s=S(a,h);if(s*B[h][2]>M*B[h][1])B[h]=[p,s,M];}
 }
 function hist(offset){const a=Array(H.length+1+offset).fill(0n);for(const[m,c]of D)a[offset+H.length-pc(m)]+=c;return a;}
 check(hist(F.length),1);
 for(const[p,V] of rows){M*=BigInt(p);
 const masks=new Map;for(const r of V){const m=H.reduce((s,h,i)=>s|((h+r)%p===0?1<<i:0),0);masks.set(m,(masks.get(m)??0n)+1n);}
 const J=new Map;for(const[s,c]of D)for(const[m,t]of masks){const a=s|m;J.set(a,(J.get(a)??0n)+c*t);}D=J;
 check(hist(leftEarly(p)),p);
 }
 let a=hist(0), pLast=109;
 while(!a.at(-1))a.pop();
 if(a.some(v=>v===0n))throw Error("gap");
 for(let j=1;j+1<a.length;j++)if(BigInt(j+1)*a[j-1]*a[j+1]>BigInt(j)*a[j]*a[j])throw Error("log concavity");
 const descending=a=>Array.from({length:6},(_,h)=>BigInt(h+1)*(a[h+1]??0n)<13n*S(a,h)).every(Boolean);
 for(const p of primes.filter(p=>p>110)){if(descending(a))break;const q=BigInt(p-13);a=a.map((v,j)=>v*(q-BigInt(j))+BigInt(j+1)*(a[j+1]??0n));M*=BigInt(p);check(a,p);pLast=p;}
 if(!descending(a))throw Error("cutoff");
 return [w,B.map(z=>z[0]),B.map(z=>Number(z[1])/Number(z[2])),pLast];
}
const result=words.map(caps);
const want=[[43,37,23,23,17,13],[61,47,41,29,19,17],[61,43,37,23,23,19],[79,61,43,41,23,23],[101,71,53,41,31,23],[131,89,67,53,37,31]];
if(JSON.stringify(result.map(x=>x[1]))!==JSON.stringify(want))throw Error('peaks');
console.log(result);
```

## Archive lenses

- [March tournament Eulerian polynomial counterexamples](https://github.com/eliottcassidy2000/math/commit/bfc91997d637d6ba03f68859c5948fb67b6ee83f): do not transfer log-concavity on a mere analogy. Here it is a checked hypothesis about the six specific mixtures.
- [June LRC finite-base certificate](https://github.com/eliottcassidy2000/math/commit/20954b56cc8ddd96fa9728a450525e555b43f2a8): isolate a provable stopping criterion, rather than assuming a large finite replay reaches the optimum.
- [March spectator-coordinate ratios](https://github.com/eliottcassidy2000/math/commit/feed451d9d5f93c6f6ea6fb291ed3af025296211): keep the whole normalization when allowing an extra choice. Here the new numerator term is the one bin just outside the allowed budget, but the denominator still pays the full factor p.
