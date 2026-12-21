# One physical indexed bit guarantees peak width at most 1490

In the [2909 peak window](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md) with endpoints at ranks 967754 and 968226, read bit 2 of rank **968194** (the extra bit from modulo 4 to modulo 8). Its four compatible values before the read are 14,957,759; 14,957,771; 14,957,827; 14,957,863. The true value is the last. Both answer branches now improve on the 2359 baseline.

| bit | retained values | peak width | peak row | agreement row |
|---|---|---:|---:|---:|
|0|14,957,771 and 14,957,827|1490|19|139|
|1|14,957,759 and 14,957,863|1253|18|112|

Use the exact filtered arithmetic language, trim backward before folding, and use bidirectional structural mode 2 to stability at every step. This is a worst-answer guarantee, unlike [the different bit giving 297 only on the observed branch](https://github.com/eliottcassidy2000/math/blob/8c2d8b6e36394b41125b0450f5e1b5c0f7ca10aa/research/gilbreath-peak-bit-knowing-both-answers.md). It is not a claim about the minimum width of an arbitrary representation or about the unobserved rest of the million-gap tape.

Replace the final loop of the linked 2909 code starting at `let worst=null` with:

```js

const rank=968194,candidates=[];
for(let j=E[rank];j<=L[rank];j++)if(!((C[j]^P[rank])&2))candidates.push(C[j]);
function measure(bit){
 let G=[[[]]],ids=new Map([[E[967754],0]]);
 for(let i=967755;i<=968226;i++){const rows=G.at(-1),next=[],to=new Map();for(const [j,id] of ids)
  for(let y=Math.max(j+1,E[i]);y<=L[i];y++)if(!((C[y]^P[i])&2)&&(i!==rank||((C[y]>>2)&1)===bit)){if(!to.has(y)){to.set(y,next.length);next.push([]);}rows[id].push([(C[y]-C[j])/2,to.get(y)]);}
  G.push(next);ids=to;
 }
 let idx=G.at(-1).map((_,i)=>i);
 for(let k=G.length-2;k>=0;k--){const nr=[],next=[];for(const r of G[k]){const a=r.filter(([,i])=>idx[i]>=0).map(([v,i])=>[v,idx[i]]);next.push(a.length?nr.length:-1);if(a.length)nr.push(a);}G[k]=nr;idx=next;}
 G=reduce(G,2);let peak=0,row=0,kt=-1;
 while(true){const w=count(G).width;if(w>peak){peak=w;kt=row;}if(singleton(G))return {bit,peak,kt,row};G=reduce(foldNFA(G,60000),2);row++;}
}
return {rank,candidates,branches:[measure(0),measure(1)],actual:P[rank]};};
console.log(replay(2909));
```
