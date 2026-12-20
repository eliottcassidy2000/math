# The labelled seven-point Paley torus first returns after six arc changes

[Riemann's one-flip puncture](https://github.com/eliottcassidy2000/math/blob/822b1838615fe3e9a0723578eb1f0e2735ef1818/research/riemann-paley7-one-flip-torus-puncture-decoder.md) has an exact separation from the reachability threshold. For Paley(7), with all seven names fixed, take the unsigned cyclic-triangle complex with all 21 potential edges. One flip can puncture the complex. Three flips can break indiscrete reachability. **Six** is the first nonzero Hamming distance to another labelled tournament with a closed cyclic-triangle torus. Exactly 21 labelled boards achieve this nearest return: 14 reverse one directed 6-cycle and seven reverse two disjoint directed triangles. No smaller nontrivial collection of flips restores the torus.

The entire distance distribution of torus boards from the original Paley board is
```
distance: 0  6  7  9 10 11 12 14 15 21
boards:   1 21 21 35 42 42 35 21 21  1
```
This is a labelled Hamming metric, not the quotient by relabeling. In fact all 240 of these boards are relabelings of Paley(7). The original is a torus: the two face shores triangulate the standard seven-vertex periodic torus, as in Riemann's note. Its automorphism group has order 21 (affine translations and three square multipliers; fixing one vertex leaves a directed 3-cycle on its out-neighbors and determines the three incoming neighbors by their distinct profiles). Thus its orbit has 240 labelled boards. The replay finds exactly that many closed connected surface complexes, so no other surface type passes the same local test.

A closed surface on the entire edge set must have 14 cyclic faces, since two incidences per edge count each triangle three times. For a seven-vertex tournament the cyclic count is 35 minus the sum of binomial(outdegree,2); convexity and total outdegree 21 make 14 possible only at the regular score vector. Consequently only the 2,640 labelled regular tournaments need the edge/link test. We check the 21 edge incidences and require connected links; a connected edge-link 2-regular graph is a circle. Finally the ordinary topological cut threshold is three: every directed cut has exactly k(7-k)/2 arcs each way by regularity, and a singleton cut attains the minimum. Arbitrary flips need not preserve regularity.

```js
const audit=()=>{
const P=[1,2,4],E=[],Q=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++){let i=E.length;E.push([a,b]);Q[a*7+b]=i;Q[b*7+a]=i;}
const old=E.reduce((m,[a,b],i)=>m|(P.includes(b-a)?1<<i:0),0);
const F=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++)F.push([a,b,c]);
const arcs=(t,a,b)=>((t>>Q[a*7+b]&1)===(a<b?1:0));
function read(bits){
 let f=[],d=new Uint8Array(21),V=Array.from({length:7},()=>[]);
 for(let [a,b,c] of F)if(arcs(bits,a,b)===arcs(bits,b,c)&&arcs(bits,b,c)===arcs(bits,c,a)){
   f.push([a,b,c]);d[Q[7*a+b]]++;d[Q[7*a+c]]++;d[Q[7*b+c]]++;V[a].push([b,c]);V[b].push([a,c]);V[c].push([a,b]);
 }
 let regular=V.every((_,a)=>[0,1,2,3,4,5,6].filter(b=>b!==a&&arcs(bits,a,b)).length===3);
 const torus=d.every(x=>x===2)&&V.every(edges=>{
  const W=new Set(edges.flat()),todo=[edges[0][0]],seen=new Set(todo);
  for(let i=0;i<todo.length;i++)for(let edge of edges)if(edge.includes(todo[i]))for(let v of edge)if(!seen.has(v)){seen.add(v);todo.push(v);}
  return W.size===seen.size;
 });
 return {f,d:Array.from(d),regular,torus};
}

const incident=Array.from({length:7},(_,a)=>E.reduce((m,[u,v],i)=>m|((a===u||a===v)?1<<i:0),0));
const high=Array.from({length:7},(_,a)=>E.reduce((m,[u,v],i)=>m|(a===v?1<<i:0),0));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let nearest=[];let regular=0,torus=0,distance={},sample={};
for(let w=0;w<(1<<21);w++){
 if(incident.some((m,j)=>pc(m&(w^high[j]))!==3))continue;
 regular++;
 if(read(w).torus){torus++;let d=pc(old^w);distance[d]=(distance[d]||0)+1;if(d===6)nearest.push(E.filter((_,i)=>((old^w)>>i&1)));sample[d]??=E.filter((_,i)=>((old^w)>>i&1));}
}
let nearestTypes={};for(const D of nearest){const V=new Set(D.flat()),seen=new Set,ns=[];for(let x of V)if(!seen.has(x)){const q=[x];seen.add(x);for(let i=0;i<q.length;i++)for(const e of D)if(e.includes(q[i]))for(let v of e)if(!seen.has(v)){seen.add(v);q.push(v);}ns.push(q.length);}nearestTypes[ns]=(nearestTypes[ns]||0)+1;}return {regular,torus,distance,nearestTypes};};
if(JSON.stringify(audit())!=="{\"regular\":2640,\"torus\":240,\"distance\":{\"0\":1,\"6\":21,\"7\":21,\"9\":35,\"10\":42,\"11\":42,\"12\":35,\"14\":21,\"15\":21,\"21\":1},\"nearestTypes\":{\"6\":14,\"3,3\":7}}")throw Error("torus census");
```
