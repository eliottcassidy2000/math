# Why cutoff12 multiplies the fixed-frame compiler by 4096

Euler's [complete local-span price ladder](https://github.com/eliottcassidy2000/math/blob/5b5af2de68a80dd9ca4dc01191fc000e83f9b6c0/research/euler-gilbreath-wheel1155-all-local-span-costs.md) has a large jump from span11 to12. We can replace the optimization there by a literal physical diamond packing and classify every maximal placement.

**Theorem.** In the fourth-row, span625 frame 527→622, local cutoff6..11 allows exactly three independent primitive binary diamonds, while cutoff12 allows fifteen. The maxima 2³ and 2^15 therefore differ by 2^12, exactly as observed. There are exactly **72 distinct optimal placements of those fifteen physical intervals**, all attainable by legal marked state paths, and they factor as 3×2×2×2×3. This counts placements of primitive intervals, not the count of all optimal label words.

There are three primitive types below or at span12:
```
span   local alternatives
  6    132 / 312
 12    354 / 534
 12    15132 / 33132
```
There are 5,53,5 marked instances of the corresponding types, respectively. No group of span≤12 has more than two paths. All 31 other ambiguous groups are merely extensions of a primitive pair, with an interior common marked seam.

## Exact physical intervals

Collect starts measured in half-gap span from 527. For the three types:
```
132/312:       207,312,417
354/534:       70,88,175,205,235,238,310,340,343,385,403,415,448,508,550,613
15132/33132:   30,240,345
```
The half-gap-six type repeats with exact spacing105, but the 11-filter leaves precisely three positions in the marked frame. The two span-twelve types give 19 distinct additional positions; together there are 22 intervals.

The optimal placements have ten compulsory starts (all span12):
```
30,70,88,175,385,403,448,508,550,613.
```
Choose one interval independently from each of these five clusters:
```
{205..217,207..213}             (2 options)
{235..247,238..250,240..252}     (3 options)
{310..322,312..318}             (2 options)
{340..352,343..355,345..357}     (3 options)
{415..427,417..423}             (2 options).
```
The five clusters are pairwise disjoint in their interiors and disjoint from the ten compulsory intervals (touching endpoints are allowed). Every two intervals within a cluster overlap in their interiors. Consequently there can be no more than fifteen simultaneous primitive diamonds. The marked-state reachability calculation below verifies all 72 combinations, so the interval bound is attained universally over these placements.

There is a direct dictionary with the [72-variant third-row clock at wheel105](https://github.com/eliottcassidy2000/math/blob/e83c509aa6b64725bf7a5f6d364855660dfb2177/research/gilbreath-five-symbol-wheel105-sharp-third-row-clock-29.md). The two three-way clusters choose a local span12 phase by a ternary register; match these with the ordered permutations {335,353,533} in the two ternary clock blocks. The three binary clusters decide whether to use the longer or shorter primitive interval; match these with the three 35↔53 switches. In order this is a reversible 3×2×2×2×3 address on both families. The 72 refers to *different optimal interval placements* here and to *different fixed-row words* there; the coordinate bijection does not assert dynamical equivalence.

## Why primitive diamond packing is exact here

For a marked local group at span≤12, every possible raw path is enumerated in the four-entry wheel state, grouped by fourth-row label and exact final state/span. The exhaustive small-window count proves that groups have size at most2. If a pair has a common interior marked state at a common span, split it there. The observed labels also agree on the two resulting pieces because the state records the necessary difference register and both paths have the same local raw length there or the shared prefixes in this small classification. In the literal classification one of the two pieces is deterministic: otherwise gluing would produce four distinct paths, contradicting the group-size bound. Repeating this reduction yields just one primitive binary diamond and deterministic fragments. This relationship is also checked by literal traces in the replay. All deterministic fragments can be split into individual gaps, each of size≤5.

The optimization for K≤12 is therefore exactly longest path in the acyclic graph ordered by physical span, with unit weight for a primitive diamond and zero for an ordinary gap. The path must carry the full four-entry state and actual fixed endpoints. Starting with every legal initial four-gap state from527, the longest-path DP both verifies all placements and transports the length bitsets. It recovers length intervals165..258 for cutoff6..11 and165..227 at cutoff12.

## Replay

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,4),id=new Map(S.map((x,i)=>[x.join(),i])),W=1155;
const span=r=>((r-527+W)%W*578)%W;
function trace(start,w){let [p,...E]=start,s=0,A=[{s,state:start,t:0}];for(let g of [...w].map(Number)){p=(p+2*g)%W;s+=g;let a=[g],x=g;for(let y of E)a.push(x=Math.abs(x-y));a.pop();E=a;A.push({s,state:[p,...E],t:A.length})}return A}
let groups=[],P=[];
for(let i=0;i<S.length;i++){
 let s=span(S[i][0]);if(s<4||s>=625)continue;let M=new Map();
 function rec(i,u,w,g){if(u){let k=i+":"+w,a=M.get(k);if(a)a.paths.push(g);else M.set(k,{i,u,w,paths:[g]})}
  for(let e=0;e<5;e++)for(let j of T[i][e]){let y=S[j][1];if(u+y<=12&&s+u+y<=625)rec(j,u+y,w+e,g+y)}
 }rec(i,0,"","");
 for(let o of M.values())if(o.paths.length>1){
  if(o.paths.length!==2)throw Error("large group");o.paths.sort();
  let g={from:s,to:s+o.u,start:S[i],end:S[o.i],w:o.w,paths:o.paths};groups.push(g);
  let [a,b]=g.paths.map(w=>trace(g.start,w)),B=new Map(b.map(x=>[[x.s,...x.state].join(),x.t])),common=a.filter(x=>B.has([x.s,...x.state].join()));if(common.some(x=>B.get([x.s,...x.state].join())!==x.t))throw Error("asynchronous seam");
  if(common.length===2)P.push(g);
 }
}
if(groups.length!==94||P.length!==63)throw Error("census");
const keys=[...new Set(P.map(x=>x.from+","+x.to))].sort((a,b)=>+a.split(",")[0]-+b.split(",")[0]),idx=new Map(keys.map((x,i)=>[x,i])),G=new Map();
if(keys.length!==22)throw Error("physical intervals");
for(let p of P){let i=id.get(p.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push({...p,j:id.get(p.end.join()),bit:1n<<BigInt(idx.get(p.from+","+p.to))})}
const ls=b=>{let a=[];for(let i=0;b;i++,b>>=1n)if(b&1n)a.push(i);return a};
function run(K){
 let dp=Array.from({length:626},()=>new Map);
 function init(p,E,s,k){if(k===4){let i=id.get([p,...E].join());if(!dp[s].has(i))dp[s].set(i,{c:0,L:16n,M:new Set([0n])});return}
  for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let x=g,A=[g];for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1)}
 }init(527,[],0,0);
 for(let s=0;s<625;s++)for(let [i,o] of dp[s]){
  let A=[];for(let a of T[i])for(let j of a)A.push({j,u:S[j][1],len:1,c:0,bit:0n});
  for(let p of G.get(i)||[])if(p.to-p.from<=K)A.push({j:p.j,u:p.to-p.from,len:p.paths[0].length,c:1,bit:p.bit});
  for(let e of A){if(s+e.u>625)continue;let m=dp[s+e.u],c=o.c+e.c,L=o.L<<BigInt(e.len),r=m.get(e.j);
   if(!r||c>r.c)m.set(e.j,{c,L,M:new Set([...o.M].map(x=>x|e.bit))});else if(c===r.c){r.L|=L;for(let x of o.M)r.M.add(x|e.bit)}}
 }
 let c=-1,L=0n,M=new Set;for(let r of dp[625].values()){if(r.c>c){c=r.c;L=r.L;M=new Set(r.M)}else if(r.c===c){L|=r.L;for(let x of r.M)M.add(x)}}
 return {c,L:ls(L),placements:M.size};
}
let a=run(6),b=run(12);
if(a.c!==3||a.L.join()!==Array.from({length:94},(_,i)=>165+i).join()||b.c!==15||b.placements!==72||b.L.join()!==Array.from({length:63},(_,i)=>165+i).join())throw Error("packing");
console.log({a,b});
```

The exact placement classification is much smaller than the old max-product search: 22 physical intervals, five overlap clusters, and ten independent singletons. This is a marked interval-packing theorem, not an assertion that the wheel-admissible packets are consecutive primes.
