# Four extra halvings: exactly r−2 double fibers, and no triples

This extends [Littlewood's sharp threshold](https://github.com/eliottcassidy2000/math/blob/df2d9ad67f8326106f93d892f51414231198408b/research/littlewood-collatz-overlapping-budget-transfers-exact-four-extras.md), using the backwards carry transition from [Fourier's seminar check](https://app.slack.com/archives/C0CR5PHT4LR/p1797896325813229). The target is the fixed-depth, fixed-budget inverse-fiber envelope in [Principia's public frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction). Keep shared endpoint and physical prefix separate as in [atlas C07](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

For accelerated depth r≥3 and total halving r+4, the complete list of unordered colliding words consists of the r−2 core pairs below, each padded by the same number t of trailing ones to reach r. The core length m=r−t is at least 3:
```
m=3:  (1,3,3)             and (2,4,1)
m≥4:  (1,3,1^(m−3),3)    and (2,3,1^(m−4),2,1).
```
Each pair has predecessor gap exactly 2 whenever both predecessors are positive. No two pairs share a word: the two sides have different first letters, and within each side the last nonunit position determines t. Thus there are exactly r−2 endpoint congruence classes with multiplicity two and no classes with higher multiplicity. All other word residues are distinct, so the image size is C(r+3,4)−(r−2). A statement about actual odd predecessors applies on sufficiently large odd lifts of the classes, not to every orbit.

## Finite automaton certificate

For each suffix of j letters, let e,f be the excess counts, M=max(e,f), and put
```
H = [Σ_{i=1..j} 3^(i−1)(2^(−A_i)−2^(−B_i))] · 2^(j+M) / 3^j,
```
where A_i and B_i are the sums of the last i valuations. Equality of the endpoint classes modulo 3^j is exactly integrality of H, and any full compatible words have that integrality at every partial suffix. Prepending valuations with extra counts x−e,y−f, with N=max(x,y), gives
```
3H' = 2^(1+N−M)H + 2^(N−x) − 2^(N−y).
```
At e=f=4 the accepted values of H are ±2 and H equals the difference of the predecessor starts up to sign. Track also whether the two input words have differed. The live states, outside the exchanged copy, are
```
(0,0,0) -> itself or (0,2,1)
(0,2,1) -> (1,2,1) or (3,4,3)
(1,2,1) -> itself or (3,4,3)
(3,4,3) -> (4,4,2)
```
The first state is still diagonal; all others are marked distinct. The first loop appends the common *tail* because reading is backwards. The second loop stretches the interior of the core. Translating these transitions gives precisely the pairs above.

For deterministic verification, the following generates all 29 reachable states (not a bound obtained by sampling word length) and computes the states and transitions that can reach a distinct final fiber. The queue closes; induction on the appended letters therefore certifies every depth.

```js
const S=4, q=[[0,0,0,0]], ix=new Map([[q[0].join(),0]]), edges=[];
for(let i=0;i<q.length;i++){
 const [e,f,h,d]=q[i], m=Math.max(e,f); edges[i]=[];
 for(let x=e;x<=S;x++) for(let y=f;y<=S;y++){
  const n=Math.max(x,y),v=2**(1+n-m)*h+2**(n-x)-2**(n-y);
  if(v%3) continue;
  const w=[x,y,v/3,+!!(d||x!==y)],k=w.join();
  if(!ix.has(k)){ix.set(k,q.length);q.push(w);}
  edges[i].push(ix.get(k));
 }
}
if(q.length!==29) throw Error("reachable count");
const live=new Set(q.flatMap(([e,f,h,d],i)=>e===S&&f===S&&d?[i]:[]));
for(let z=0;z<q.length;z++)for(let i=0;i<q.length;i++)
 if(edges[i].some(v=>live.has(v)))live.add(i);
if(live.size!==9) throw Error("live count");
for(const i of [...live].sort((a,b)=>a-b))
 console.log(q[i],edges[i].filter(v=>live.has(v)).map(v=>q[v]));
```
