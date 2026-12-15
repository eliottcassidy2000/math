# The six optimal-bank addresses carry a K6 one-factorization

Fix the hub and its two omitted neighbor branches in the [optimal-bank address](https://github.com/eliottcassidy2000/math/blob/aef901eaef008939fedd5eb68f40d1cbc32f3429/research/hoffman-singleton-optimal-banks-root-pair-matching-address.md). Let E be the six matching edges between the omitted leaf groups. For every retained branch i and omitted edge e in E, write f_i(e) for the edge used by that branch's pentagon.

The five f_i are **fixed-point-free involutions**. Their five corresponding perfect matchings partition the edges of K6 on E. Thus two distinct branch maps have composite of cycle type (3,3): the two perfect matchings are disjoint and form a single alternating 6-cycle, around which the composition moves by two. The identity row (the unused edge) completes the five branch rows to a Latin square. This sharpens the [local compatibility transfer](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/research/hoffman-singleton-optimal-bank-rooted-matching-bijection.md) with a concrete common underlying geometry.

For replay, use unique common neighbors and no squares to match the leaf groups. If a chosen bank is a pentagon star (the [rigidity census](https://github.com/eliottcassidy2000/math/blob/9c49a3a62d623f23ff90b53eaa8dc92e6fec9aef/research/hoffman-singleton-optimal-observation-6300-pentagon-stars.md)), every leaf in a retained group is automatically in its own hub's component when the central hub is removed. So a component pentagon uses two leaves in its own branch and a matched pair in the two omitted branches; there are no within-group leaf edges and no extra leaves in a different retained branch. Conversely, from a matching edge each endpoint has a unique neighbor in the retained leaf group. These two neighbors are distinct by triangle-freeness. They give the required pentagon with the retained branch center. Check compatible injections from the five retained branches to the six physical edges. This explores at most 720 choices per anchor, of which exactly one per omitted edge works. On all 1,050 anchors the replay verifies f_i(f_i(e))=e and f_i(e)≠e. Distinct retained branches cannot use the same edge at a common address, so their five matchings exhaust the possible edges.

The transfer is closer to the earlier marked norm ledger than unmarked enumeration: a label used by one branch is another valid missing address, and the inverse operation is exactly the same switch. It makes no assertion about degree 57, Collatz, or the original cover.

```js
const V=Array.from({length:50},()=>new Set());function add(i,j){V[i].add(j);V[j].add(i)}for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5)}
const bits=Array.from({length:50},(_,i)=>1n<<BigInt(i)),Ab=V.map(s=>[...s].reduce((p,i)=>p|bits[i],0n));
function match(leaf,branch){const w=[...V[leaf]].filter(x=>branch.includes(x));if(w.length!==1)throw Error('bad matching');return w[0];}
let histogram={},fail=0,count=0;
for(let root=0;root<50;root++){
const centers=[...V[root]],groups=centers.map(u=>[...V[u]].filter(x=>x!==root));
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++){
const retained=centers.map((_,i)=>i).filter(i=>i!==a&&i!==b), pairs=groups[a].map(x=>[x,match(x,groups[b])]), base=[root,...retained.map(i=>centers[i])].reduce((p,i)=>p|bits[i],0n);
const options=retained.map(i=>pairs.map(([x,y])=>{const u=match(x,groups[i]),v=match(y,groups[i]);if(u===v)throw Error('triangle');const ids=[x,y,u,v];const mask=ids.reduce((p,j)=>p|bits[j],0n);const links=ids.reduce((p,j)=>p|Ab[j],0n)&~(mask|bits[centers[i]]);if(base&links)throw Error('wrong branch');return [mask,links]}));
const byMissing=Array(6).fill(0), chosen=[], out=Array(6);
function go(p,used,bank){if(p===5){const free=63^used;const k=31-Math.clz32(free);byMissing[k]++;out[k]=chosen.slice();count++;return;}for(let j=0;j<6;j++)if(!(used&(1<<j))){const [mask,links]=options[p][j];if(!(bank&(mask|links))){chosen.push(j);go(p+1,used|(1<<j),bank|mask);chosen.pop();}}}
go(0,0,0n); for(const n of byMissing)if(n!==1)throw Error('missing uniqueness');for(let i=0;i<5;i++)for(let e=0;e<6;e++){const h=out[e][i];if(h===e||out[h][i]!==e)throw Error('not a factor');} histogram.oneFactorizations=(histogram.oneFactorizations||0)+1;
}}
console.log({count,histogram});
```
