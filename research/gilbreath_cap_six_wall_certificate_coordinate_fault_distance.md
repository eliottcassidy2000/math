# Faults in the cap-six wall certificate reduce to interval multicovers

The [cap-six interval certificate](https://github.com/eliottcassidy2000/math/blob/e3fce0e0086208ee01ec8be91124023dd85bc9b6/research/ramanujan_gilbreath_cap_six_minimal_interval_wall_certificate_20261215.md) starts with a supplied row (1,2x_0,...), x_i∈{0,1,2,3}, and supplied parity of x. Let P be the initial positions whose high bits must be zero. Let the wall condition at later times be that each minimal interval contains a separator (a 1 or 2). **New:** exact coordinate stability of a particular safe tape against adversarial errors and known erasures.

This is a positive-instance certificate: fix a safe reference tape, choose read positions, and require that no *unsafe* tape with the same supplied cap and parity can give the same faulted transcript. We do not require every different safe tape to be accepted by this one reference certificate.

## Exact distance

With e adversarial wrong replies and s known erasures put D=2e+s+1. Each position may be read several times if explicitly allowed; multiplicity counts separately faultable replies.

- Every prescribed initial position in P must be read at least D times. Flipping that bit alone can make a reference tape unsafe.
- Every minimal interval must contain at least D selected copies of its **actual** separator positions. Necessity follows by changing exactly the separator positions in that interval into nonseparators (the parity remains fixed). Sufficiency holds because every unsafe tape changes at least one mandatory bit or flips all actual separators in some violated interval.

The distinction between exact height and a separator is only one bit at each site once ordinary parity is fixed. The preceding distance criterion is both necessary and sufficient: two reference/unsafe words at distance at most 2e+s can be made to agree by erasing and splitting the required flips, and distance at least D excludes that. Accepting transcripts at distance at most e from the safe reference after the erasures gives one explicit decoder.

## Minimum coordinate prices

With repetitions allowed, the optimal nonnegative additive read cost is **exactly D times the clean certificate cost**, even if different positions have different per-copy prices. Order the selected separator copies by coordinate (breaking ties arbitrarily) and color them cyclically with D colors. The copies inside any interval are consecutive in that order. If at least D of them are present, all colors are represented, so each color alone hits every interval. The mandatory initial coordinates have disjoint cost and require D copies each. Conversely repeat an optimal clean bank D times.

Without repetitions, if D≥2 and P is nonempty, there is no certificate. Otherwise use the actual separator set as admissible sites. Feasibility is exactly that each minimal interval contain at least D admissible sites. For equal prices an optimal bank is obtained by processing intervals in increasing right endpoint and filling each deficit with its largest still-unused admissible sites. For the exchange argument, take an optimal bank agreeing with the choices already fixed. Any missing greedy choice can replace a no-larger unfixed selected point inside the current interval; later intervals containing the removed point cannot lose coverage, since their right endpoints are at least the current one's. The previous intervals already have enough fixed choices. This prices distinct coordinate replies, not interval XOR probes as in [the cap-three fault test](https://github.com/eliottcassidy2000/math/blob/c43c7eeaae3a2e675422c157276569927e91a3a6/research/weil_gilbreath_singleton_apex_interval_xor_fault_cost.md).

## Replay on actual prime prefixes

At the checked cap-six row of the first 10,000 primes (depth 56 from the primes), the clean bank uses five coordinates. There are seven minimal intervals with a unique actual separator, including the singleton [0,0]. Thus **no distinct-coordinate bank can survive even one erasure**, not even the entire row. Allowing repeat replies, one erasure costs ten and one adversarial wrong reply costs fifteen. At the 100- and 1,000-prime samples the mandatory initial positions additionally give the same impossibility without repetition. These prices rely on the given parity, row cap and earlier wall check; no infinite-prime claim or protection against a corrupted underlying stored height follows from repeating a read.

Archive guides: the [persistent strip horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/14943350d7e53958d7a16716bb70ee05300063f7/abstract-concepts/gilbreath-persistent-strip-sharp-memory-horizon.md) explains why the shape matters; [two-seam fault pricing](https://github.com/eliottcassidy2000/math/blob/63e669ab75c1d5f7c0e8006f85875c9f41824850/research/petersen-adaptive-target-seam-fault-budgets.md) distinguishes erasure from a wrong reply; the [minimum-coset margin for rank two](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2e8f270e359b00b6418aec5503da38adbe1775ff/notes/project11-frobenius-erasure-trace-dual-rank.md) motivates counting only witness classes that can hide an unsafe alternative.

```js
console.log((()=>{
function solve(n){
 let z=new Uint8Array(200000),p=[2];for(let j=3;p.length<n;j+=2){if(!z[j]){p.push(j);for(let k=j*j;k<z.length;k+=2*j)z[k]=1;}}
 let row=p.slice(1).map((x,i)=>x-p[i]),t=0;while(row[0]!==1||row.slice(1).some(x=>x>6)){if(row[0]!==1)throw Error("wall");row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));t++;}
 const A=row.slice(1).map(x=>x/2),len=A.length,B=2**Math.ceil(Math.log2(len)),q=new Uint8Array(B);
 A.forEach((x,i)=>{q[i]=x&1;});for(let b=1;b<B;b*=2)for(let i=0;i<B;i++)if(i&b)q[i]^=q[i^b];
 let odds=[];for(let j=0;j<len;j++)if(q[j])odds.push(j);
 let initial=odds[0]??len,min=[],prev=0;
 for(let a=0;a<odds.length;a++){let j=odds[a],L=(odds[a+1]??len)-j;for(let i=prev;i<L;i++)min.push([i,i+j]);prev=Math.max(prev,L);}
 const sep=A.map((x,i)=>x===1||x===2?i:-1).filter(i=>i>=0);
 const available=min.map(([l,r])=>sep.filter(x=>l<=x&&x<=r).length);
 function solveD(D){
   if(initial&&D>1||available.some(x=>x<D))return null;
   let S=new Set();for(let [l,r] of min){let need=D-[...S].filter(x=>l<=x&&x<=r).length;for(let j=sep.length-1;j>=0&&need>0;j--){let x=sep[j];if(l<=x&&x<=r&&!S.has(x)){S.add(x);need--;}}if(need>0)throw Error("greedy");}
   return [...S].sort((a,b)=>a-b);
 }
 return {n,depth:t+1,initial,min,available,greedy:[1,2,3,4,5].map(solveD),repeat:[1,2,3,4,5].map(x=>(initial+solveD(1).length)*x)};
}
return [100,1000,10000].map(solve);
})());
```
