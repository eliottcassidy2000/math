# Sharp bridge caps for the ten marked extremal Gilbreath triangles

The [two-family CRT separation](https://github.com/eliottcassidy2000/math/commit/9ed1dfda2caa2f2cb9904d7661f711ca55daa3b4) excludes overlap and abutment of the ten depth-37 templates and computes their minimum positive end-to-start distance on the wheel through 23. The [CRT moat](https://github.com/eliottcassidy2000/math/commit/3b7bb02a1bf5d108a12d59e0e0f636110685f277) and the [stronger blocked run](https://github.com/eliottcassidy2000/abstract-structures/blob/b09f8c59346d6d6c80992444bc9507aec0ae6fae/abstract-concepts/gilbreath-marked-prime-comparisons/two-hot-extremal-spacer-forces-large-gap.md) give lower bounds for the gap cap. The exact thresholds are as follows. The cap here is on **half-gaps**, not normalized digits or physical prime gaps.

| Half-gap cap | Maximum occurrences in the union of the ten templates | Maximum for either family alone |
|---|---:|---:|
| 9–17 | 1 | 1 |
| 18–19 | 4 | 2 |
| at least 20 | unbounded, with periodic witnesses | unbounded |

There is no hot quota outside the marked triangles. The first bridge requires normalized cap 17, or physical gap 36. The first indefinitely repeated arrangement requires normalized cap 19, or physical gap 40. These statements concern the exact fixed wheel, not occurrence of consecutive primes.

## Bottleneck lemma

Once placed, the final offset a of a left template and first offset b of a right template are legal sites. Every gap between consecutive legal sites of the full wheel inside [a,b] must be crossed by any admissible spacer. Conversely, taking *all* legal sites strictly between the endpoints attains the maximum of those wheel gaps and changes nothing inside either marked word. Thus maximum wheel gap is the exact minimum cap, not just a lower bound.

For each of the ten words, translate the offset set independently modulo the eight primes 3 through 23, then combine the allowed start classes by CRT. This gives 16 marked placements modulo Q=111,546,435 (different words at the same phase count separately). For each ordered pair, use the first lift of the second start strictly beyond the first end. A later admissible lift cannot improve the bottleneck: it crosses the first bridge interval as well. Any lift at least a period beyond that first bridge necessarily crosses a gap of size 20. Prior overlap and abutment exclusion justifies using only positive spacers.

Split the complete wheel at every marked start and end, all legal sites. One scan over exactly 36,495,360 legal sites (counting the right wrap instead of the initial site) gives the maximum in each of the 21 arcs. Apply the lemma to the 256 ordered pairs: 17 require exactly 18 and 239 require exactly 20. This is a directed graph on typed placements, with the edge carrying its period lift, rather than a graph of bare template identities.

The 17-edge graph is acyclic and its longest path has four vertices. An explicit path of zero-based template types 2,8,7,5 starts at 105795748, 108115454, 114977306, 117297014 in half-gap units. In each individual family the longest path has two vertices. The pointwise bridge construction proves attainability, including compatible lifts along the displayed chain. At cap 20 every wheel gap is allowed, so a single template and its period shifts already give arbitrarily many occurrences with periodic spacers. This explains why single-bridge feasibility and indefinite recurrence have different costs.

For the wider dictionary, compare [seam-retention tie blocks](https://github.com/eliottcassidy2000/math/commit/5d505cbbc46f89507440d9761e58b5290ca272f0): there the spacers are unrestricted above and one wants independent-set density and a secondary reward; here the hard height cap makes the available spacer set an exact bottleneck graph. Neither construction implies bounded gaps or a prime-3 boundary.

## Replay

```js
const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"];
const primes=[3,5,7,11,13,17,19,23], Q=primes.reduce((a,b)=>a*b,1), q=15015;
const steps=w=>[...w].reduce((a,g)=>a.concat(a.at(-1)+1+Number(g)),[0]);
const M=W.flatMap((w,id)=>{
 const z=steps(w);let r=[0],m=1;
 for(const p of primes){
  const veto=new Set(z.map(a=>(p-a%p)%p));
  r=r.flatMap(j=>Array.from({length:p},(_,k)=>j+k*m).filter(x=>!veto.has(x%p)));m*=p;
 }
 return r.map(x=>({id,x,end:x+z.at(-1),cap:Math.max(...[...w].map(g=>1+Number(g)))}));
}).sort((a,b)=>a.x-b.x);
const B=[...new Set([1,Q+1,...M.flatMap(a=>[a.x,a.end])])].sort((a,b)=>a-b);
const seg=B.slice(1).map((b,j)=>({l:B[j],r:b,h:0,at:-1}));
const ok5=Array.from({length:q},(_,i)=>i).filter(x=>[3,5,7,11,13].every(p=>x%p));
let last=1,i=0,n=0;
function pass(x){
 if(x<=last)return;
 while(x>seg[i].r){if(last!==seg[i].r)throw Error('boundary');i++;}
 const d=x-last;if(d>seg[i].h){seg[i].h=d;seg[i].at=last;}
 last=x;n++;
}
for(let k=0;k<Q;k+=q)for(const a of ok5){const x=k+a;if(x%17&&x%19&&x%23)pass(x);}
pass(Q+1);
if(seg.some(s=>!s.h))throw Error('empty segment');
function bridge(a,b){
 const d=b.x+(b.x>a.end?0:Q), part=seg.filter(s=>a.end<=s.l&&s.r<=Math.min(d,Q+1));
 if(d>Q+1)part.push(...seg.filter(s=>1<=s.l&&s.r<=d-Q));
 return [Math.max(a.cap,b.cap,...part.map(s=>s.h)),d-a.end];
}
const T=M.flatMap(a=>M.map(b=>({a,b,v:bridge(a,b)}))).sort((x,y)=>x.v[0]-y.v[0]||x.v[1]-y.v[1]);
const key=a=>a.id+":"+a.x;
const E=T.filter(t=>t.v[0]===18);
const A=new Map(M.map(a=>[key(a),[]]));
for(const t of E)A.get(key(t.a)).push(t.b);
function longest(a,keep,seen=[]){
 if(seen.includes(key(a)))throw Error("directed cycle");
 return 1+Math.max(0,...A.get(key(a)).filter(keep).map(b=>longest(b,keep,[...seen,key(a)])));
}
function maxChain(keep){return Math.max(...M.filter(keep).map(a=>longest(a,keep)));}
const counts=[n,Q,M.length,E.length,T.length-E.length,maxChain(()=>true),maxChain(a=>a.id>=6),maxChain(a=>a.id<6)];
if(String(counts)!=="36495360,111546435,16,17,239,4,2,2")throw Error(String(counts));
if(T.some(t=>![18,20].includes(t.v[0])))throw Error("new bottleneck");
console.log(counts);
```
