# A blind three-tap majority checksum for the fixed suffix decision

[Ramanujan's three-tap solution](https://github.com/eliottcassidy2000/abstract-structures/blob/a7ebfb6a178923f1e0c09e521a1e1ceda29bfe2b/cards/marked-ray-escape/gilbreath-suffix-decision-mixed-bit-erasure-checksum.md) uses the erased position to choose between tap 84 and an XOR. The same optimal tap cost is possible with **no erasure position supplied to either encoder or decoder**: take taps **43,84,127**, zero-fill any erased tap, and retain the majority of those three bits. The decoder needs only the trusted seven-bit block and the one-bit checksum. The six pairs from different decision classes remain separated even when the two endpoints erase **different** taps or one endpoint has no erasure. This is stronger than a common checksum with the erasure still labeled at the decoder.

Let X be the bit vectors of the 58-label shapes; tap 3i+b reads bit b of half-gap i at zero-based indices. As in the suffix decision source, group by the seven Rule 90 bits at row 44, offset 3, and retain only pairs with different successor-hot decisions. These are shape-array index pairs (1,24), (11,16), (12,35), (14,48), (19,28), and (22,51), in the pinned enumerator's order. One index-independent check exists for T iff the following graph is bipartite: for each conflict pair join **every** allowed zero-filled image of the first endpoint to **every** allowed zero-filled image of the other. Use all three erase choices plus the no-erasure choice. A loop is fatal; otherwise either bipartite coloring gives a lawful check. The majority table is the coloring with ones at masks 3,5,6,7. Among all 171-choose-3 supports, exactly nine pass this stronger graph test, the same number as when the decoder still knows the erased tap.

The lower bound of three follows already with the erasure index revealed to both parties: tap 84 is the only single tap splitting all six, so with two reads erasing one would have to leave two different universal taps. No claim is made when a missing bit may be filled with an arbitrary value rather than zero, nor for the predecessor-transport problem or full-shape reconstruction.

## Replay
Prepend the shape enumerator from the [base replay](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) through its closing brace. Then:

```js
const g=shapes()[58].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
const X=g.map(t=>t.flatMap(x=>[x&1,x>>1&1,x>>2&1])),C=new Map();
for(let i=0;i<g.length;i++){
 let r=g[i].map(x=>x&1);for(let j=0;j<44;j++)r=r.slice(1).map((x,t)=>x^r[t]);
 const key=r.slice(3,10).join('');if(!C.has(key))C.set(key,[]);C.get(key).push(i);
}
const hot=g.map(g=>{
 let r=g.slice(0,-1),edge=[];
 while(r.length){edge.push(r.at(-1));r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));}
 while(edge.length&&edge.at(-1)<2)edge.pop();
 const R=edge.reduce((x,b)=>Math.max(b,x-b),0),h=edge.reduce((x,b)=>Math.abs(x-b),g.at(-1));
 return R>0&&h>=R;
});
const E=[...C.values()].filter(r=>r.length===2&&hot[r[0]]!==hot[r[1]]);
const masks=Array.from({length:171},(_,j)=>E.reduce((m,[a,b],i)=>m|((X[a][j]^X[b][j])<<i),0));
function edges(t,both){
 const A=[];
 for(const [a,b] of E){
  const w=[a,b].map(i=>t.reduce((m,j,k)=>m|(X[i][j]<<k),0));
  for(let e=-1;e<3;e++)for(let f=both?-1:e;f<=(both?2:e);f++){
   A.push([e<0?w[0]:w[0]&~(1<<e),f<0?w[1]:w[1]&~(1<<f)]);
  }
 }return A;
}
const good=(t,both)=>{const A=edges(t,both);return Array.from({length:256},(_,z)=>z).some(z=>A.every(([a,b])=>((z>>a)^(z>>b))&1));};
let n=0,m=0;
for(let i=0;i<171;i++)for(let j=i+1;j<171;j++)for(let k=j+1;k<171;k++){
 if(((masks[i]&masks[j])|(masks[i]&masks[k])|(masks[j]&masks[k]))!==63)continue;
 if(good([i,j,k],false))n++;if(good([i,j,k],true))m++;
}
const maj=x=>(232>>x)&1;
if(E.length!==6||masks.flatMap((x,i)=>x===63?[i]:[]).join()!=='84'||n!==9||m!==9||
 !edges([43,84,127],true).every(([a,b])=>maj(a)!==maj(b)))throw Error('certificate');
```
