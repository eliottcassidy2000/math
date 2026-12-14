# All minimal prime wheels at depth 38 with two hot gaps

Start with normalized raw digits g=(prime gap)/2−1. A digit g≥4 is hot. Take at most two hot digits, cap H∈{8,9}, and depth 38 (39 digits, 40 prime offsets including zero). A word passes a prime test if its offsets do not exhaust that residue field. The conclusions are for **all finite admissible words**, not for realizability as consecutive primes.

Put B={3,5,7,23}. The **inclusion-minimal** sufficient wheels are B with the following extras:
```
H=8: {11,13}, {11,17}, {13,17}.
H=9: {11,13}, {11,17}, {13,17,19}.
```
Thus only the four primes in B are individually indispensable, but no wheel on just those four works. At height nine there is a minimal seven-prime wheel as well as the two minimum-size six-prime wheels. Prime 19 is optional but becomes necessary if 11 is omitted. Primes above 37 cannot help. These results complete [the sharp-cutoff paper](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290) and [Ramanujan's smaller sufficient wheel](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21), which gives the {11,13} branch.

## Exact constraints

First the base factors cannot be replaced: the following words already at H=8 have nonbinary apex and exhaust *only* the named prime, including all primes up to 37.

| Prime | Literal word |
|---|---|
| 3 | `000301103213114400030330303313022203033` |
| 5 | `202122013132131202212223131013104021802` |
| 7 | `012021012322212021201322212021024322812` |
| 23 | `010132122322212021087012310123222123101` |

Next, among the bad words passing B, count each word by its exact exhaustion set. All offsets are even, so 2 is never exhausted, and a word with at most 40 offsets cannot exhaust any prime greater than 40. Superset edges of this table can be discarded when finding a hitting set.

| Exhausted primes outside B | H=8 words | H=9 words |
|---|---:|---:|
| 11, 13 | 174 | 182 |
| 11, 13, 17 | 1716 | 1810 |
| 11, 13, 17, 19 | 2408 | 2882 |
| 11, 13, 17, 19, 29 | 94 | 114 |
| 11, 13, 17, 19, 31 | 10 | 16 |
| 11, 13, 17, 29 | 214 | 236 |
| 11, 13, 19 | 384 | 452 |
| 11, 13, 19, 29 | 32 | 52 |
| 11, 13, 19, 31 | 4 | 4 |
| 11, 13, 31 | 2 | 2 |
| 11, 17 | 46 | 46 |
| 11, 17, 19 | 0 | 4 |
| 11, 19 | 0 | 2 |
| 13, 17 | 2 | 2 |
| 13, 17, 19 | 6 | 6 |

The inclusion-minimal edges at H=8 are the three edges of the triangle on 11,13,17. At H=9 add the edge {11,19}. A sufficient wheel must hit each of these exact edges and conversely that covers every row of the table. For example, the new edge {11,19} is witnessed by `321232120123210132197013212223221232101`. These data count literal ordered words, not one per reversal. The test at any greater depth with the same cap and hot quota follows by a bad-parent descent to depth 38.

## Exhaustion

The replay uses the [upstream two-antidiagonal canonical enumerator](https://github.com/eliottcassidy2000/math/blob/5e701b0065ba15aa941be643e3864193dca92290/04-computation/gilbreath_sparse_hot_quotas_and_essential_primes_20261214.js) with only the base prime constraints and no early hit cutoff reached. At each new bad cone attach it to its bad left parent if one exists, and otherwise to its necessarily bad right parent. Queue-free implementation stores the left and right fold antidiagonals. It seeds all width-five cones via ordinary right extensions; all deeper words owned by a single canonical parent are visited once. The parents inherit the same hot cap and tested-wheel admissibility (offsets are translated subsets). Thus no other depth-38 bad word can survive B. The visits including shallow prefixes were 1,502,775 at H=8 and 2,987,427 at H=9. Direct integer folds and literal offset sets independently certify all 5,092 and 5,810 leaves' apex values and exhaustion labels. The replay also checks the four singleton witnesses, absence of duplicate leaves, and all minimal hitting sets.

```js
"use strict";
function run(q, cap=1e7, pset=[3,5,7,11,13,17,19,23,29,31,37,41,43,47], D=46, stop=1,H=6,K=2){
const ps=pset.filter(p=>p!==q), F=ps.map(p=>p>=32?-1:(2**p-1)|0), Fh=ps.map(p=>p<=32?0:(2**(p-32)-1)|0);
const l=Array.from({length:D+1},()=>new Uint8Array(D+1)),r=Array.from({length:D+1},()=>new Uint8Array(D+1));
const ms=Array.from({length:D+1},()=>new Int32Array(ps.length)),hs=Array.from({length:D+1},()=>new Int32Array(ps.length)), es=Array.from({length:D+1},()=>new Uint8Array(ps.length));
const gs=[4,0,3,2,1,6,5,7,8,9,10,11,12].filter(x=>x<=H);const hits=[],hist=new Uint32Array(D+1);let nodes=0;
function add(t,g,left){
const d=t+1, src=left?l[t]:r[t],dst=left?l[d]:r[d],keep=left?r:l;
dst[0]=g;for(let i=0;i<=t;i++)dst[i+1]=Math.abs(dst[i]-src[i]);
const a=dst[d];if(d>=4&&(a<=1||(left&&dst[t]>=2&&t>=4)))return false;
for(let j=0;j<ps.length;j++){const p=ps[j],s=(g+1)%p,e=(es[t][j]+s)%p;let m=ms[t][j],h=hs[t][j];
if(left){
 if(p<32) m=(((m<<s)|(m>>>(p-s)))&F[j])|1;
 else if(s){const k=p-s;let lo=m<<s|1,hi=(h<<s)|(m>>>(32-s));if(k<32)lo|=(m>>>k)|(h<<(32-k));else if(k===32)lo|=h;else lo|=h>>>(k-32); m=lo;h=hi&Fh[j];}else m|=1;
}else if(e<32)m|=1<<e;else h|=1<<(e-32);
if(m===F[j]&&h===Fh[j])return false;
ms[d][j]=m;hs[d][j]=h;es[d][j]=e;
}
for(let i=0;i<=t;i++)keep[d][i]=keep[t][i];keep[d][d]=a;
return true;
}
function dfs(t,w,h){
nodes++;hist[t]++;
if(t===D){hits.push(w);return;}
if(nodes>=cap||hits.length>=stop)return;
for(let g of gs)if(h+(g>=4)<=K)for(let left of [false,true]){if(left&&t<4)continue;if(add(t,g,left)){dfs(t+1,left?g+w:w+g,h+(g>=4));if(nodes>=cap||hits.length>=stop)return;}}
}
ms[0].fill(1);
for(let g of gs){
for(let j=0;j<ps.length;j++){const e=(g+1)%ps[j];es[0][j]=e;ms[0][j]=1|(1<<e);}
l[0][0]=r[0][0]=g;dfs(0,''+g,+(g>=4));if(nodes>=cap||hits.length>=stop)break;
}
return {q,nodes,hits,hist:[...hist]};}

const all=[3,5,7,11,13,17,19,23,29,31,37], base=[3,5,7,23];
const singles={
3:"000301103213114400030330303313022203033",
5:"202122013132131202212223131013104021802",
7:"012021012322212021201322212021024322812",
23:"010132122322212021087012310123222123101"
};
const expected={"8":{"nodes":1502775,"E":{"11,13,17,19":{"n":2408,"w":"322123224801231012232212310101321201232"},"11,13,17":{"n":1716,"w":"232212322480123101223221231010132120123"},"11,13,17,29":{"n":214,"w":"231012321021232123212223210120210750101"},"11,13,17,19,29":{"n":94,"w":"232123222123212321222321012021076101232"},"11,13,19":{"n":384,"w":"201231012321021232101321312322120210750"},"11,13,19,29":{"n":32,"w":"231012321021232101321312322120210750101"},"11,13":{"n":174,"w":"321021232101321312322120210750123212232"},"13,17":{"n":2,"w":"313210123213123210132122232101202108402"},"13,17,19":{"n":6,"w":"210123213123210132122232101202108521232"},"11,13,17,19,31":{"n":10,"w":"021202212321021232101321312322120210840"},"11,13,31":{"n":2,"w":"012202212202131231313213123221202108422"},"11,17":{"n":46,"w":"212322132120123210132107801321012321021"},"11,13,19,31":{"n":4,"w":"120212232102123210132120123212321088120"}},"min":[[11,13],[13,17],[11,17]],"covers":[[11,13],[11,17],[13,17]]},"9":{"nodes":2987427,"E":{"11,13,17,19":{"n":2882,"w":"322123224801231012232212310101321201232"},"11,13,17":{"n":1810,"w":"232212322480123101223221231010132120123"},"11,13,17,29":{"n":236,"w":"231012321021232123212223210120210750101"},"11,13,17,19,29":{"n":114,"w":"232123222123212321222321012021076101232"},"11,13,19":{"n":452,"w":"201231012321021232101321312322120210750"},"11,13,19,29":{"n":52,"w":"231012321021232101321312322120210750101"},"11,13":{"n":182,"w":"321021232101321312322120210750123212232"},"13,17":{"n":2,"w":"313210123213123210132122232101202108402"},"13,17,19":{"n":6,"w":"210123213123210132122232101202108521232"},"11,13,17,19,31":{"n":16,"w":"021202212321021232101321312322120210840"},"11,13,31":{"n":2,"w":"012202212202131231313213123221202108422"},"11,17":{"n":46,"w":"212322132120123210132107801321012321021"},"11,13,19,31":{"n":4,"w":"120212232102123210132120123212321088120"},"11,17,19":{"n":4,"w":"232123212012321013219701321222322123210"},"11,19":{"n":2,"w":"321232120123210132197013212223221232101"}},"min":[[11,13],[13,17],[11,17],[11,19]],"covers":[[11,13],[11,17],[13,17,19]]}};
function grade(w,h){
 let a=[...w].map(Number),total=0,off=[0];
 if(a.length!==39||a.some(x=>x>h)||a.filter(x=>x>=4).length>2)throw Error(w);
 for(const g of a)off.push(total+=2*(g+1));
 while(a.length>1)a=a.slice(1).map((g,j)=>Math.abs(g-a[j]));
 if(a[0]<2)throw Error("binary leaf");
 return all.filter(p=>new Set(off.map(x=>x%p)).size===p).join(",");
}
for(const [p,w] of Object.entries(singles))if(grade(w,8)!==p)throw Error("singleton "+p);
function subset(a,b){return a.every(p=>b.includes(p));}
for(const h of [8,9]){
 const e=expected[h],r=run(0,4000000,base,38,100000,h,2);
 if(r.nodes!==e.nodes||r.nodes>=4000000||r.hits.length>=100000)throw Error("missing exhaustion");
 if(new Set(r.hits).size!==r.hits.length)throw Error("duplicate word");
 const counts={};
 for(const w of r.hits){const k=grade(w,h);counts[k]=(counts[k]??0)+1;}
 if(Object.keys(counts).length!==Object.keys(e.E).length)throw Error("edge count");
 for(const [k,v] of Object.entries(e.E))if(counts[k]!==v.n||grade(v.w,h)!==k)throw Error(k);
 const es=Object.keys(counts).map(k=>k.split(",").map(Number));
 const mins=es.filter(x=>!es.some(y=>y.length<x.length&&subset(y,x)));
 const opts=all.filter(p=>!base.includes(p)),covers=[];
 for(let B=0;B<2**opts.length;B++){const a=opts.filter((_,i)=>B>>i&1);if(mins.every(s=>s.some(p=>a.includes(p))))covers.push(a);}
 const minimal=covers.filter(x=>!covers.some(y=>y.length<x.length&&subset(y,x)));
 if(JSON.stringify(minimal)!==JSON.stringify(e.covers))throw Error("wrong minimal covers");
 console.log({h,visits:r.nodes,leaves:r.hits.length,minimal: minimal.map(a=>[...base,...a].sort((x,y)=>x-y))});
}

```

## The added clause has an exact reliability cost

[Lagrange's independent complete census](https://github.com/eliottcassidy2000/math/commit/9d72eaa268978f26386983ba44af65e6ffd75730) gives the same minimal wheels. To translate the common answer into availability, regard each named prime test as either available or unavailable. At H=8 the optional support graph is the triangle on 11,13,17; at H=9 it is the triangle with the pendant edge 11–19. A choice works precisely when the four mandatory primes are available and the optional available vertices cover this graph. Given all four mandatory tests, only one availability pattern separates the two height caps: 13 and 17 available, 11 and 19 unavailable. In particular if the four mandatory tests are protected, resistance to loss of any single *optional* prime requires all three optional triangle vertices at H=8, and all four optional vertices at H=9. For H=9, omitting 19 from a three-vertex putative robust set leaves the 11-deletion uncovered, while any three-vertex set containing 19 has at most two triangle vertices and cannot survive an arbitrary triangle-vertex deletion. No set is immune to loss of a mandatory test.

If each prime is available independently with common probability t, the exact unconditional drop in success probability on moving from H=8 to H=9 is t^6(1−t)^2, attained only through that pattern. Its maximum is 729/65536 at t=3/4. With distinct independent probabilities, replace t^6(1−t)^2 by the product of the four mandatory availabilities, the availabilities of 13 and 17, and the unavailabilities of 11 and 19. The probability model is only for availability of tests; it assigns no probability to gap words or to genuine primes.
