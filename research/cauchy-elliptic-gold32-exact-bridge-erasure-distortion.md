# Exact distortion after erasing Gold32 bridge orders

Keep all optimal orders in the [minimal bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md), but retain only a nonempty subset S of bridge orders.

**Theorem.** For opposite-component optimal orders x,y with orientation vectors u,v on the free bridge pairs, the new distance is
```
d_Kendall(x,y) + 2 d_Hamming(S,[u,v]),
```
where [u,v] is their interval in the orientation cube, and set distance takes the minimum. Same-component endpoints never gain distance. An empty S disconnects the graph.

Relabel (340,543,1564,782,603,1865) as (a,b,c,d,e,f). The schedules are [ab][c][d][ef][tail] and [acd][bef][tail]. A bridge has prefix a c b d and orientation z on [ef][tail]. Its two neighbors have prefixes a b c d and a c d b, respectively. Sort from x to the small neighbor, cross, and sort from the large neighbor to y. The two crossing swaps involving b fix necessary disagreements. Outside the free pairs, the small-side swap (a,b) and the large-side swaps within [acd] and [bef] have disjoint supports as comparison coordinates. Every such difference is therefore crossed exactly once. A free pair changes twice precisely if u and v agree and z disagrees. Hence the route realizes Kendall distance plus twice the Hamming distance from z to [u,v]. Each of the two segments through z is itself Kendall-shortest. Conversely, any opposing route hits a retained z, so its length is at least d_Kendall(x,z)+d_Kendall(z,y), exactly the length of the constructed route through z. Extra bridge-to-bridge swaps cannot improve this lower bound.

For start 55 each ordered gate pair represents 36 endpoint pairs (2 small orders and 18 large orders per orientation vector). The same multiplicity holds in starts 56 and 57. The replay counts:

| Start | Retained | unchanged | +2 | +4 |
|---|---|---:|---:|---:|
| 55 | all four | 576 | 0 | 0 |
| 55 | three | 540 | 36 | 0 |
| 55 | opposite two | 504 | 72 | 0 |
| 55 | adjacent two | 432 | 144 | 0 |
| 55 | one | 324 | 216 | 36 |
| 56 or 57 | both | 144 | 0 | 0 |
| 56 or 57 | one | 108 | 36 | 0 |

A two-bridge budget favors opposite orientations: they halve the number of detours although the worst penalty stays two. This concerns only the prescribed permutation graph and does not allow restoring other first-relaxation orders.

## Archive transfers

- [October square-sum exchange](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/graceful_square_exchange_20261019.md): charge the actual route rather than infer it from endpoint validity; here an orientation mismatch really costs two swaps.
- [Overlap and square palette deficit](https://github.com/eliottcassidy2000/abstract-structures/blob/2651c4605bc281fb492afb91742b665254ae92aa/abstract-concepts/overlap-transfer-and-square-palette-deficit.md): equal retained size is not equal seam compatibility. Here the compatibility test is whether the endpoint interval meets a retained orientation.
- [Rolling tournament overlaps](https://github.com/eliottcassidy2000/abstract-structures/blob/d39719af2b98a3d2f838f1811e098c34ca327fe5/abstract-concepts/tournament-rolling-overlaps-golden-memory-and-label-gauges.md): preserve named transition bits instead of just counting the lifts. These swap and slide graphs are distinct.

## Exhaustive abstract block replay

The check compares the formula with independent graph distances for every nonempty retained set and every opposite-side pair.

```js
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(y=>x+y)):[""];
const block=(...b)=>b.reduce((x,s)=>x.flatMap(t=>perms([...s]).map(u=>t+u)),[""]);
const KD=(a,b)=>[...a].reduce((s,x,i)=>s+[...a.slice(i+1)].filter(y=>b.indexOf(y)<b.indexOf(x)).length,0);
for(const tail of ["gh","h",""]){
 const A=block("ab","c","d","ef",tail), B=block("acd","bef",tail), J=block("a","c","b","d","ef",tail);
 const V=[...A,...B,...J], D=V.map(x=>V.map(y=>KD(x,y)));
 const N=D.map(row=>row.flatMap((v,i)=>v===1?[i]:[]));
 const gate=v=>(v.indexOf("e")>v.indexOf("f")?1:0)+(tail.length===2&&v.indexOf("g")>v.indexOf("h")?2:0);
 const out={};
 for(let k=1;k<1<<J.length;k++){
  const h={},seen=i=>i<A.length+B.length||(k>>(i-A.length-B.length)&1);
  for(let i=0;i<A.length;i++){
   const dist=Array(V.length).fill(-1),Q=[i];dist[i]=0;
   for(let q=0;q<Q.length;q++)for(const j of N[Q[q]])if(seen(j)&&dist[j]===-1){dist[j]=dist[Q[q]]+1;Q.push(j);}
   for(let j=A.length;j<A.length+B.length;j++){
    let r=Infinity;
    for(let m=0;m<J.length;m++)if(k>>m&1)r=Math.min(r,( (gate(V[i])^gate(J[m]))&(gate(V[j])^gate(J[m])) ).toString(2).replace(/0/g,"").length);
    const extra=dist[j]-D[i][j];if(extra!==2*r)throw Error("formula");
    h[extra]=(h[extra]||0)+1;
   }
  }
  out[k]=h;
 }
 console.log(out);
}
```

## All dimensions: two retained orientations

Heraclitus independently found [the same finite erasure law](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md). In an abstract d-dimensional bridge cube with uniform independent endpoint orientations, let two retained vertices have mutual Hamming distance h. Half the detour has law
```
Z + min(X,Y),
Z ~ Bin(d-h,1/4),
(X,Y,h-X-Y) ~ Multinomial(h;1/4,1/4,1/2),
```
with independence between Z and (X,Y). At a shared coordinate the two endpoints must both equal the opposite value to charge either candidate. At a separating coordinate a fixed endpoint value charges only one candidate; a free coordinate charges neither.

Increasing h improves the detour in stochastic order, strictly at some threshold. Change one common coordinate to a separating coordinate. Conditional on X,Y from the other separating coordinates and the remaining common-coordinate charges, the minimum increases with probability 1/4 if X differs from Y (only when the cheaper candidate gets charged), and never increases if X=Y. The common-coordinate version increments with probability 1/4 regardless. Opposite corners therefore optimize every increasing detour cost. The exact zero-detour fraction is 2(3/4)^d - (3/4)^(d-h)(1/2)^h by inclusion-exclusion. This is an abstract cube result, not a claim of additional Gold32 charts.
