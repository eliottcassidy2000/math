# One more round buys seven universal gateways in the span-498 residue graph

The [unique six-gateway menu](https://github.com/eliottcassidy2000/math/blob/225e3bac83212fede5777e7244316fee0a3c391a/research/gilbreath-span-498-unique-mean-optimal-minimum-gateway-menu.md) optimizes five-round decisions with no gateway outage. Keep the same seed, one crossing, and 432 destinations. Now make the clean destination reads first, then reveal which named gateways are unavailable, and require a valid choice after that revelation. Reading a residue and losing a gateway are different faults. The [subset-profile register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md) motivates retaining the whole legal choice set rather than its first member.

**Five rounds:** there are two destinations with just one viable gateway, so even one outage can defeat all 90 gateways with full destination knowledge.

**Six rounds:** exactly seven gateways work for *every* destination. Their indices in the pinned order are 0, 1, 2, 3, 21, 22, 23. Five belong to the unique mean-optimal five-round menu. Any two of the seven form a minimum one-outage menu, with no destination observations; there are exactly 21 such menus. More generally for t≤6, the minimum no-read menu surviving t outages has t+1 gateways, all universal, and up to six outages are possible without the hole or any reads.

## How destination reads buy further redundancy

The table gives the **minimum number of common feasible gateways** guaranteed over destinations after an optimal clean read policy, with all 90 gateways available. Subtract one from an entry to get the maximum number of arbitrary outages it tolerates after those reads.

| Observations | 0 reads | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| No hole, fixed | 7 | 10 | 11 | 18 | 25 | 27 | 27 |
| No hole, adaptive | 7 | 10 | 12 | 19 | 27 | 27 | 27 |
| Hole supplied, one fixed bank | 7 | 10 | 13 | 18 | 27 | 27 | 27 |
| Hole supplied, adaptive | 7 | 10 | 15 | 25 | 27 | 27 | 27 |

The only best one-read coordinate is 97 in both fixed settings. With two adaptive reads and no hole, either 127 or 137 can start an optimal policy. No policy can promise 28 options, since even complete knowledge has a destination with exactly 27.

## Replay

Use the [pinned full triple closure](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md) and the [deadline replay](https://github.com/eliottcassidy2000/math/blob/f7efa374110c17c98a6726b4d1f93e87b3b079b6/research/weil_gilbreath_span_498_minimum_gateway_menu_and_reads.md) through `gate` and `h`. For a report fiber S, its options are the intersection over S. A future deletion set of size t leaves an option exactly when that intersection has size at least t+1. A fixed bank enumerates its report fibers. An adaptive decision takes the maximum over possible next coordinates of the minimum child value, with immediate stopping also allowed.

```js
const dest=q.slice(n), K=dest.length, GG=(1n<<BigInt(gate.size))-1n;
const bi=i=>1n<<BigInt(i), pc=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
const dd=[...gate].map(([g,c])=>[...dist(g).slice(n)].map(x=>x+c));
const opt=T=>dest.map((_,i)=>dd.reduce((s,d,j)=>s|(d[i]<=T?bi(j):0n),0n));
const C=opt(6), C5=opt(5), ids=dest.map((_,i)=>i);
const cols=P.map((_,j)=>j).filter(j=>dest.some(x=>x[j]!==dest[0][j]));
const common=S=>S.reduce((a,i)=>a&C[i],GG);
const u=dd.map((_,j)=>j).filter(j=>common(ids)&bi(j));
if(String(u)!=="0,1,2,3,21,22,23"||C5.filter(x=>pc(x)===1).length!==2)throw Error("gate histogram");
function split(S,f){const m=new Map();
 for(const i of S){const k=f(i);if(!m.has(k))m.set(k,[]);m.get(k).push(i);}
 return [...m.values()];
}
function fixed(mark){
 const best=Array(7).fill(0);
 for(let mask=0;mask<1<<cols.length;mask++){
  const J=cols.filter((_,j)=>mask>>j&1);
  const F=split(ids,i=>[...(mark?[h[i+n]]:[]),...J.map(j=>dest[i].charCodeAt(j))].join());
  best[J.length]=Math.max(best[J.length],Math.min(...F.map(s=>pc(common(s)))));
 }
 return best;
}
const memory=new Map();
function rec(S,d){
 const key=d+":"+S.join();if(memory.has(key))return memory.get(key);
 let best=pc(common(S));
 if(d)for(const j of cols){
  const F=split(S,i=>dest[i][j]);
  if(F.length>1)best=Math.max(best,Math.min(...F.map(t=>rec(t,d-1))));
 }
 memory.set(key,best);return best;
}
const marked=split(ids,i=>h[i+n]), B=Array.from({length:7},(_,i)=>i);
const got=[fixed(false),B.map(d=>rec(ids,d)),fixed(true),B.map(d=>Math.min(...marked.map(s=>rec(s,d))))];
if(String(got)!=="7,10,11,18,25,27,27,7,10,12,19,27,27,27,7,10,13,18,27,27,27,7,10,15,25,27,27,27")throw Error("outage frontier");
```

These paths exist in the fixed residue graph, not necessarily in the prime differences.
