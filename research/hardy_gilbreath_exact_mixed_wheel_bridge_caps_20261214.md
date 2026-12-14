# Extremal depth-37 cones need a 36-unit prime-value gap between them

Take the ten marked extreme gap words from [Hadamard's mixed-template list](https://github.com/eliottcassidy2000/math/commit/9ed1dfda2caa2f2cb9904d7661f711ca55daa3b4): six five-hot words and four two-hot words. Keep all prime-wheel restrictions through 23, but impose no hot quota on the intervening tape. The **sharp finite-wheel minimum of the largest intervening half-gap is 18** for every family pairing: five/five, two/two, or mixed. In prime-value units it is 36. Further, among bridges at this sharp cap, the fewest saturated gaps is respectively **8, 2, or 1**. Thus an actual strip above 23 with all gaps ≤34 cannot contain two of the named cones. This is an unconditional *necessary* bound for such actual prime occurrences; the attaining bridges are wheel-legal, not known to be consecutive primes.

These results refine [the CRT moat at half-gap cap 10](https://github.com/eliottcassidy2000/math/commit/3b7bb02a1bf5d108a12d59e0e0f636110685f277), [the half-step-16 wheel components](https://github.com/eliottcassidy2000/math/commit/3ef94c37754856940cbe47bd076395451f822c4a), and [the two-hot gap-radius certificate](https://github.com/eliottcassidy2000/math/commit/45e37e2d2f838bbedb077b761e8d89e656922f39). The connector result preserves both marked endpoint placements, not just the largest gap of the whole wheel.

## Exact bottleneck and exact saturation counts

Normalize positions to half-gap coordinates. For a raw word g, its position offsets are the partial sums of g+1 including zero. At each odd prime forbid precisely the negatives of those offsets as starting residues. CRT combines the remaining residues for each type, giving start counts (1,1,2,1,1,2,2,2,2,2) modulo Q=111,546,435 in the order in the replay. Record the starts and end positions as a common cut list: there are 20 distinct cuts modulo Q. The initial and final windows cannot overlap or abut by the [marked pair audit](https://github.com/eliottcassidy2000/math/commit/9ed1dfda2caa2f2cb9904d7661f711ca55daa3b4).

For each ordered pair of start classes take the first lift of the second class strictly after the first end. Scanning the complete sorted wheel units between those endpoints gives the smallest possible maximum spacing of any connector: dropping a unit merges some consecutive gaps, so it cannot reduce the maximum. A later lift only appends a full period to the already required interval and cannot improve the result. At cap exactly 18 every gap of spacing 18 between adjacent wheel sites **forces an actual gap of spacing 18 in the connector**. No point can be inserted in it; omitting either endpoint would increase the gap. Taking all the available sites realizes exactly this number, so the same calculation also minimizes the number of saturated steps.

Enumerate the wheel once, beginning at its first marked cut. For each pair of adjacent marked cuts, store the histogram of the consecutive wheel gaps between them. A connector histogram is the sum over the cut intervals along its oriented arc. The entire wheel has 36,495,360 units with maximum gap 20 (twelve copies of that gap), but some eligible marked arcs avoid both 19 and 20. Exact certificate:
```
family           directed placement pairs    pairs at cap 18     min count of gaps 18
five / five                 64                       1                    8
two / two                   64                       8                    2
mixed                      128                       8                    1
```
The mixed optimum uses zero-based types 2 then 8, start classes 105795748 and 108115454; the connector is [105795856,108115454] in half coordinates. It has one gap of 18. The first-to-last legal bridge is attained by using all wheel units strictly between the markers while keeping exactly the required prime offsets (no extra sites) inside the two windows. An odd positive representative of every wheel site with integer half-coordinate x is 2x+Q after a large positive translation by a multiple of 2Q; this restores original units without changing any residues. The other two family types have attaining placements in the replay.

These are cap and pulse-count obstructions for specified marked cones. They say nothing about how often those cones occur in actual primes, other defects, or the prime-3 apex.

## Exact replay

The code generates the ten marked CRT sets, scans one period in blocks of 255255 using the 19 and 23 vetoes, and computes every directed arc. No scan of actual primes is used.
```js
const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"],ps=[3,5,7,11,13,17,19,23];
const mod=(a,p)=>((a%p)+p)%p;
const O=W.map(w=>{const s=[0];for(const d of w)s.push(s.at(-1)+1+(+d));return s;});
const starts=O.map(s=>{
 let r=[0],m=1;
 for(const p of ps){
  const bad=new Set(s.map(z=>mod(-z,p))),out=[];
  for(const x of r)for(let j=0;j<p;j++){const z=x+j*m;if(!bad.has(z%p))out.push(z);}
  r=out;m*=p;
 }return r;
});
const Q=ps.reduce((a,p)=>a*p,1), events=[...new Set(O.flatMap((s,i)=>starts[i].flatMap(t=>[t,mod(t+s.at(-1),Q)])))].sort((a,b)=>a-b);
const N=events.length,gaps=Array.from({length:N},()=>Array(65).fill(0));
const B=255255,units=[];
for(let i=1;i<B;i++)if(ps.slice(0,6).every(p=>i%p))units.push(i);
let last=events[0],j=0,total=0;
for(let anchor=0;anchor<=Q+events[0];anchor+=B)for(const r of units){
 const x=anchor+r;if(x<=events[0])continue;if(x>events[0]+Q)break;if(x%19===0||x%23===0)continue;
 const d=x-last;if(d>=65)throw Error("gap too large");
 gaps[j][d]++;total++;last=x;
 if(x===(j+1===N?events[0]+Q:events[j+1]))j++;
}
if(last!==events[0]+Q||j!==N)throw Error([j,N,last]);
const get=(s,t)=>{
 let a=events.indexOf(mod(s,Q)),b=events.indexOf(mod(t,Q));if(a<0||b<0)throw Error("not an event");
 const z=Array(65).fill(0);let length=0;
 do {if(a===b&&t===s)break;const g=gaps[a];for(let d=1;d<65;d++)z[d]+=g[d];a=(a+1)%N;length++;if(length>N)throw Error("lap");}while(a!==b);
 return z;
};
const cases=Array.from({length:3},()=>[]),maxg=z=>z.findLastIndex(v=>v>0);
for(let i=0;i<W.length;i++)for(let j=0;j<W.length;j++)for(const x of starts[i])for(const y of starts[j]){
 const s=x+O[i].at(-1), t=y+Math.max(0,Math.ceil((s+1-y)/Q))*Q;
 const z=get(s,t);
 const b=z.reduce((q,v,d)=>q+v*d,0);if(b!==t-s)throw Error([b,t-s]);
 const v={i,j,x,y,s,t,z,K:maxg(z)};
 cases[i<6&&j<6?0:i>=6&&j>=6?1:2].push(v);
}
const result=cases.map(v=>{
 const min=Math.min(...v.map(x=>x.K)),w=v.filter(x=>x.K===min);
 const n=w.reduce((z,x)=>Math.min(z,x.z[min]),Infinity);
 const q=w.find(x=>x.z[min]===n);
 return {cases:v.length,cap:min,minimumSaturating:n,capPairs:w.length,witness:{...q,z:q.z.map((v,i)=>[i,v]).filter(([i,v])=>v)}};
});
const G=gaps.reduce((out,z)=>out.map((v,i)=>v+z[i]),Array(65).fill(0));
if(Q!==111546435||N!==20||total!==36495360)throw Error("wheel census");
if(result.map(a=>[a.cases,a.cap,a.capPairs,a.minimumSaturating].join()).join(";")!=="64,18,1,8;64,18,8,2;128,18,8,1")throw Error("bridge table");
console.log({Q,N,total,mks:starts.map(S=>S.length),eventFirst:events[0],global: G.map((z,i)=>[i,z]).filter(([,z])=>z),result});

```

## The saturation price for several consecutive marks

[Hadamard's independent bridge census](https://github.com/eliottcassidy2000/math/commit/a21453740856442d94831a669315309344800556) finds exactly the same 17 feasible placements at physical cap 36 and none newly opened at 38. [Ramanujan's independent graph](https://github.com/eliottcassidy2000/math/commit/9f7cc0c02b52ae440f9221f2bed73ff1e2381f10) establishes the acyclic structure and at most four marks. Retain the gap-18 count as a weight on every feasible edge. This gives the following additional exact cost:

| Number of consecutive marked cones | Minimum number of physical gaps ≥36 between them (cap 36 or 38) |
|---:|---:|
| 2 | 1 |
| 3 | 7 |
| 4 | 8 |

At cap 36 the forced gaps equal 36, and selecting every available connector site attains the lower bound. At cap 38 a skipped site might turn a 36 into a 38, but still cannot put two distinct 36-unit holes inside one gap. No new edge opens at 38, so the lower count for gaps ≥36 persists and is again attained by the cap-36 construction. All four maximum-length paths have family word five–two–two–five and mandatory gap counts 1,6,1. One path of type/start-class pairs is
```
(2,105795748) → (8,108115454) → (6,3430873) → (5,5750579).
```
These are classes modulo Q, with representatives always lifted to the first valid strictly succeeding occurrence in positive position. An added whole lap would cross a 40-unit wheel gap, so there are no different cap-36 or cap-38 edges from delaying by a wheel period. The selected bridges concatenate: adjoining connectors share the *same* fixed marked cone, so they do not overlap internally or change that cone. Both the gap-count lower bound and attainment are about the specified finite wheel; actual primes inherit only the lower bound on those named paths.

The weighted graph replay is obtained by inserting the following before the last console.log of the script above:
```js
const E=cases.flat().filter(x=>x.K<=19), key=(i,x)=>i+"@"+x;
const D=new Map();
for(const e of E){const s=key(e.i,e.x);if(!D.has(s))D.set(s,[]);D.get(s).push(e);}
if(E.length!==17||E.some(e=>e.K!==18))throw Error("not the 17 cap-18 edges");
const min=[Infinity,Infinity,Infinity,Infinity,Infinity],num=min.map(()=>0);
function path(v,k,paid,seen,types){
 if(seen.includes(v))throw Error("cycle");
 num[k]++;min[k]=Math.min(min[k],paid);
 if(k>=4&&(k!==4||types!=="FTTF"||paid!==8))throw Error("four-mark structure");
 for(const e of D.get(v)??[])path(key(e.j,e.y),k+1,paid+e.z[18],seen.concat(v),types+(e.j<6?"F":"T"));
}
for(const v of D.keys())path(v,1,0,[],Number(v.split("@")[0])<6?"F":"T");
if(min.slice(2).join()!=="1,7,8"||num.slice(2).join()!=="17,12,4")throw Error("chain costs");
```
