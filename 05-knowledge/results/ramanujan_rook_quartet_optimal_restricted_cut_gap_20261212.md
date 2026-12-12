# Sharp non-singleton distance at the minimum quartet budget

[Cauchy's product banks](https://github.com/eliottcassidy2000/math/commit/dce77416e73a6d5f6eb51d7afd3eea34bca4f9e2) show that distance-seven banks on a 5×7 cross-cut can keep non-singleton disagreements at nine or above. The optimal non-singleton distance is actually **12**, attained with the same **123** distinct reads. The construction extends to a family of balanced-degree products.

Let horizontal factor degree a and vertical factor degree b be even, both at least 2, with a+b≥6 and a≤2b, b≤2a. Assume n≥a+3, m≥b+3, with n odd if a=2 and m odd if b=2. Put d=a+b+1. There is a legal spanning rook bank with exactly ceil(dmn/2) reads, distance d, and minimum cut size 2d−2 when both shores must have at least two cells. No minimum-budget distance-d bank can have a larger such cut minimum. This is the fixed one-observer model, up to its global complement bit.

## Start thin, then add a matching

Use horizontal steps ±2,…,±(a/2+1) on the n-cycle and vertical steps ±2,…,±(b/2+1) on the m-cycle. Each factor is connected: step 2 generates when its width is odd, and steps 2 and 3 generate whenever both are available. It is vertex-transitive with edge-connectivity equal to its degree (as in Cauchy's factor argument). Their Cartesian product has degree a+b and excludes all ordinary unit edges.

In the unused unit-edge rook graph, take the alternating row snake, without wrapping. Match successive pairs of positions along it. If the number of cells is odd, also add the final path edge, joining the unmatched endpoint to its matched neighbor. This makes every new degree one except a single degree two in odd order. The resulting bank uses exactly ceil(dmn/2) edges, with degree d everywhere except the optional d+1 at that vertex.

## The thin product already protects every shore of size at least three

For a proper selection S having at least three cells on both sides, call a fiber partial if both memberships occur in it. Each partial row costs at least a, each partial column at least b. There are three cases.

* At least two of both types: at least 2(a+b) crossings.
* No partial row: all n columns are partial, costing nb≥2(a+b). The symmetric alternative costs ma. If there is exactly one partial row and different uniform rows occur on its two sides of the membership partition, again all columns are partial.
* Exactly one partial row and all other rows have the same membership: complement S if needed so S lies in that row. Write t=|S|≥3; there are exactly t partial columns. When t≥4 the cut has at least a+tb≥2(a+b) by a≤2b. When t=3, at most three row edges stay inside, so the cut has at least 3a−6+3b≥2(a+b). The cases with exactly one partial column are symmetric.

Consequently the thinner product gives at least 2(a+b) for every cut with at least three cells each side. The extra edges never reduce it. A two-cell shore using a thin-product edge has thin cut 2(a+b)−2 but is *not* an edge of the added bank, so it gains at least two crossings. A nonadjacent two-cell shore already costs 2(a+b), and need not gain anything. Singleton cuts have size d or d+1. This proves both lower cut bounds.

For the matching upper bound, a minimum-budget distance-d bank has degree d at all but at most one vertex, where it can have d+1. It necessarily has an edge between two degree-d vertices (the total exceeds d+1). The endpoints give a two-cell shore with precisely 2d−2 crossings. This is the edge-degree ceiling in the terminology of [Xu and Xu, restricted edge-connectivity](https://www.sciencedirect.com/science/article/pii/S0012365X01002321); the direct argument avoids requiring the final bank to be vertex-transitive. Here the measured minimum ranges over all cuts of shore sizes at least two, not just cuts assumed a priori to leave connected shores.

## Literal 5×7 spectrum at the bottom

Use (a,b)=(4,2). Among relative cross-cut differences there are 34 of weight 7 and one of weight 8 (single cells), no differences of weights 9, 10 or 11, and **115** weight-12 differences, all adjacent pairs of degree-seven cells. To certify the last assertion, any shore of size at least three with boundary 12 would have zero crossings in the added-edge bank, hence be a union of its 16 matching pairs and one three-cell path. The exact enumeration checks the 65,519 such non-small shores modulo complement: none has thin boundary 12. The 115 adjacent pairs also equal 123 minus the eight edges incident to the exceptional degree-eight cell.

The [old Moore duad exact-cover stage](https://github.com/eliottcassidy2000/math/commit/d02f77e59b240a29d719dce2eb4fb899b6cb8138) retains matchings while separately testing their residual incidences. Here the separation is between a base cut certificate and an unused-edge matching; the Moore completion claim does not transfer. The dictionary is physical labeled cells ↔ vertices, quartet XORs ↔ edges, and report-difference weight ↔ cut size; the global complement bit remains invisible. The larger gap distinguishes local rivals without demanding more probes.

## Exact replay

The JS verifies the budget and degree sequence for 121 banks, computes 6,761 exact two-edge-forced cuts at 5×7 (plus a root-to-vertex ordinary minimum), and classifies all minimum non-singleton differences by the added-edge components. For the forced-cut check, a disconnected shore splits into two cuts of size at least seven, so any smaller candidate must contain an internal edge on both sides.

```js
function bank(m,n,a,b){
 const E=new Map(),orig=new Set(),at=(y,x)=>y*n+x;
 function add(i,j,type){const k=Math.min(i,j)+','+Math.max(i,j);if(type&&orig.has(k))throw Error("not disjoint");E.set(k,[i,j]);if(!type)orig.add(k)}
 for(let y=0;y<m;y++)for(let x=0;x<n;x++){
  for(let s=2;s<=a/2+1;s++)add(at(y,x),at(y,(x+s)%n),false);
  for(let s=2;s<=b/2+1;s++)add(at(y,x),at((y+s)%m,x),false);
 }
 const P=Array.from({length:m*n},(_,i)=>{const y=Math.floor(i/n),x=i%n;return at(y,y%2?n-1-x:x)});
 for(let i=1;i<P.length;i+=2)add(P[i-1],P[i],true);
 if(P.length%2)add(P.at(-2),P.at(-1),true);
 return [...E.values()];
}
function flow(N,E,S,T,cap){
 const edges=Array.from({length:N+2},()=>[]),a=N,b=N+1;
 function add(i,j,c,d=0){
  edges[i].push([j,edges[j].length,c]);edges[j].push([i,edges[i].length-1,d]);
 }
 E.forEach(([i,j])=>add(i,j,1,1));S.forEach(i=>add(a,i,cap));T.forEach(j=>add(j,b,cap));
 let f=0;
 while(f<cap){
  const L=new Int16Array(N+2).fill(-1),Q=[a];L[a]=0;
  for(let i=0;i<Q.length;i++)for(const [v,_,w] of edges[Q[i]])if(w&&L[v]<0){L[v]=L[Q[i]]+1;Q.push(v)}
  if(L[b]<0)break;
  const seen=new Uint16Array(N+2);
  function push(u,s){
   if(u===b)return s;
   for(let i=seen[u];i<edges[u].length;i++,seen[u]++){
    const e=edges[u][i],[v,r,w]=e;if(!w||L[v]!==L[u]+1)continue;
    const z=push(v,Math.min(s,w));if(z){e[2]-=z;edges[v][r][2]+=z;return z}
   }
   return 0;
  }
  let d;while(f<cap&&(d=push(a,cap-f)))f+=d;
 }
 return f;
}
function replay(){
 let banks=0;
 for(let m=5;m<=11;m++)for(let n=5;n<=11;n++)for(let a=2;a<=n-3;a+=2)for(let b=2;b<=m-3;b+=2){
  if((a===2&&n%2===0)||(b===2&&m%2===0)||a+b<6||a>2*b||b>2*a)continue;
  const E=bank(m,n,a,b),d=a+b+1,N=m*n,c=new Uint8Array(N);
  if(E.length!==Math.ceil(N*d/2))throw Error("budget");
  for(const [u,v] of E){if(u===v||u%n!==v%n&&Math.floor(u/n)!==Math.floor(v/n))throw Error("not rook");c[u]++;c[v]++}
  if(c.filter(x=>x===d+1).length!==N%2||c.some(x=>x!==d&&x!==d+1))throw Error("degrees");
  banks++;
 }
 const E=bank(5,7,4,2);let checks=0,min=13,one=8;
 for(let i=1;i<35;i++)one=Math.min(one,flow(35,E,[0],[i],8));
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++)if(E[i].every(x=>!E[j].includes(x))){
  const z=flow(35,E,E[i],E[j],13);checks++;min=Math.min(min,z);
 }
 if(one!==7||min!==12)throw Error("restricted");
 return {banks,edges:E.length,checks,one,min,E};
}
function spectrum(){
 const E=bank(5,7,4,2),N=35,base=E.slice(0,105),A=E.slice(105),P=Array.from({length:N},(_,i)=>i);
 function find(i){while(P[i]!==i)i=P[i];return i}
 for(const [i,j] of A)P[find(i)]=find(j);
 const C=[...new Set(P.map((_,i)=>find(i)))],idx=P.map((_,i)=>C.indexOf(find(i)));
 const cc=C.map((_,i)=>idx.filter(x=>x===i).length),mask=(v,i)=>v>>i&1;
 let two=0,bigger=0,small=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let v=0;for(const [x,y] of E)v+=Number((x===i||x===j)!==(y===i||y===j));if(v===12)two++;}
 for(let s=1;s<1<<(C.length-1);s++){
  const size=cc.reduce((a,b,i)=>a+mask(s,i)*b,0);if(size<3||N-size<3)continue;
  let v=0;for(const [i,j] of base)v+=mask(s,idx[i])^mask(s,idx[j]);
  if(v<12)throw Error("larger cut below boundary");
  if(v===12)bigger++;
  small++;
 }
 return {two,bigger,small,components:cc};
}
console.log(replay(),spectrum());
```
