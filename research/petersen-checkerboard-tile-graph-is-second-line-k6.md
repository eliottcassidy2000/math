# A second six-label graph appears after collapsing the crossing tiles

The [15 checkerboard tiles](https://github.com/eliottcassidy2000/math/blob/83a05217ca32bf298f04e088245769d45d77a859/research/petersen-uniform-crossing-covers-fifteen-independent-switches.md) partition the 60 optimal crossing schemes. Give a graph one vertex per tile. Join two tiles by each planar deletion repair appearing in them both. Every repair appears in exactly two tiles, once in each checkerboard within each tile. The resulting graph is simple, and is again **L(K6)**. Its vertices now represent fixed same-omitted-symbol crossing pairs, not the individual Petersen edges in the [earlier L(K6) chart](https://github.com/eliottcassidy2000/math/blob/c178c8b2b45bdf0145d1156782e6cd0938cd4167/research/petersen-planar-repair-graph-is-line-k6.md).

For arbitrary signed drawing weights, call a tile balanced if its two weights on each checkerboard agree. Its repair reports then depend only on one scalar x_i, the sum of its two checkerboard weights (one coefficient per checkerboard, not total mass). Every repair between i and j reads exactly x_i+x_j. Because L(K6) is connected and has triangles, these sums determine the x_i over Q; they also determine integrality of the scalar lift once one odd-cycle half-sum is checked. This is a factorization on the balanced subspace, not on arbitrary weights: the uncollapsed matrix has rank 45.

## Replay

Run the [crossing-to-repair Gram replay](https://github.com/eliottcassidy2000/math/blob/ef179f2d4b0b249b2f4fd213f1256b2c9e17786f/research/petersen-crossing-repair-incidence-gram-spectrum.md) through its definitions of R and D. Each element of R is a four-entry list of repair labels. The following recovers the tiles by their checkerboard relations and checks the new line graph. The linked tile theorem identifies those kernel vectors as the marked same-omitted-symbol tiles.

```js
const free=new Set(R.keys()),tiles=[];
while(free.size){
 const i=free.values().next().value;let T;
 outer:for(const j of free)if(i!==j)for(const k of free)if(k!==i&&k!==j)
 for(const l of free)if(l!==i&&l!==j&&l!==k&&
 R[i].concat(R[j]).sort().join()===R[k].concat(R[l]).sort().join()){
  T=[i,j,k,l];break outer;
 }
 if(!T)throw Error(i);tiles.push(T);T.forEach(t=>free.delete(t));
}
const E=D.map(d=>tiles.map((T,i)=>{
 const hits=T.map(t=>R[t].includes(d));
 if(hits[0]+hits[1]!==hits[2]+hits[3]||hits[0]+hits[1]>1)throw Error(d);
 return hits.some(Boolean)?i:-1;
}).filter(i=>i>=0));
const k=(i,j)=>[i,j].sort((a,b)=>a-b).join();
const A=new Set(E.map(e=>e.join()));
if(tiles.length!==15||E.length!==60||A.size!==60||E.some(e=>e.length!==2))throw Error("tile graph");
const C=[];
for(let m=0;m<1<<15;m++){
 const V=[...tiles.keys()].filter(i=>m>>i&1);
 if(V.length===5&&V.every(i=>V.every(j=>i===j||A.has(k(i,j)))))C.push(V);
}
const labels=tiles.map((_,i)=>C.map((v,j)=>v.includes(i)?j:-1).filter(j=>j>=0));
if(C.length!==6||labels.some(s=>s.length!==2)||new Set(labels.map(x=>x.join())).size!==15)throw Error("six labels");
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)
 if(A.has(k(i,j))!==labels[i].some(a=>labels[j].includes(a)))throw Error("line graph");
```

This second six-label chart explains why the balanced portfolio can be read by the same named edge-sum mechanism as the earlier graph even though the physical meaning of a vertex has changed.
