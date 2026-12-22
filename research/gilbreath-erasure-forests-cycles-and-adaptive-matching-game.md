# Pair observers on forests and cycles: when adaptive erasures are static

The [complete-graph triangular law](https://github.com/eliottcassidy2000/math/blob/c2ec118035b9e7df15af5a7d176b9ef4f2525481/research/gilbreath-many-toggle-pair-observer-triangular-erasure-law.md) and [Euler's complete-bipartite rectangular law](https://github.com/eliottcassidy2000/math/blob/737b3068d86e8ae2beb348fe31b7c5f8e10c5b37/research/euler-gilbreath-bipartite-pair-observer-rectangular-erasure-law.md) have an exact arbitrary-graph formulation. This yields new closed cases and identifies a genuine difference between online and preselected erasures.

One query per legal edge of a simple graph G returns both marked bits; private reads of a single bit are also allowed. All reads are physically distinct. There are e announced erasures, no silent errors in the adaptive theorem, and every site has at least e+1 total incident reads. The target is parity on the full Boolean cube, or center versus any one-toggle neighbor. Truthful replies on the center force every site to occur in at least one successful read.

## General recurrence

Let f(G,e) be the number of pair successes the observer can guarantee in the pair game. A probed edge uv, if answered, removes its two endpoints; if erased, it removes only the edge and uses one erasure. Then f=0 on an edgeless graph and
```
f(G,0)=nu(G),
f(G,e)=max_(uv in E) min(1+f(G−u−v,e), f(G−uv,e−1))   (e≥1).
```
Here nu is maximum matching size. The exact adaptive attempt budget is |V|+e−f(G,e).

Upper bound: play the pair game, then settle each unknown vertex by any surviving incident read. It exists because no earlier successful read touched the unknown vertex and at most e reads were erased. Each pair success saves one successful read compared to singleton reads.

For lower bounds answer all successful probes with center bits, so all sites still have to be seen. Induct on the residual graph of unknown sites and available pair edges and the remaining erasure allowance. For a pair query, the two possible continuation costs after the one charged attempt give precisely the min in f, with signs reversed because the observer minimizes total cost. A private or one-unknown query can be answered: deleting its unknown vertex cannot increase f (ignore that vertex in the original pair game). Constant queries cannot improve the cost. The boundary when a truthful query could remove the last unknown site(s) with e>0 causes no lost erasure credit: at one unknown erase until the budget runs out; at two unknowns a final joint query can be erased, leaving an edgeless pair graph and no pair saving. These give the same lower bound and ensure that arbitrary unused erasures are not charged after termination.

## Forests: online equals the static deletion minimum

For every forest,
```
f(G,e)=min_(|D|≤e) nu(G−D)
      =min { |S| : |E(G[V\S])|≤e }.
```
Query a leaf edge repeatedly, recomputing leaves after each successful or erased query. Every accepted leaf edge is safe in the residual graph even after deleting all subsequently erased edges: it is incident to a leaf, so a maximum matching can use it (if its neighbor was paired elsewhere, swap). The resulting matching is maximum in G minus the actual erased pair edges. This establishes the lower guarantee, while the adversary can always preselect a worst deletion set. The second identity is matching–vertex-cover duality for forests: a size-|S| cover of the remaining graph means precisely all edges outside S were deleted or were absent. In particular, on a path P_n,
```
f(P_n,e)=max(0,floor((n−e)/2)).
```
This follows because k vertices can cover at most 2k of the n−1 path edges, with equality until all edges are coverable, by the alternating internal vertices.

## Safe edges: why triangles behave like leaves, but squares need not

An edge uv can be included in a maximum matching of **every edge-deleted subgraph containing uv** exactly when it is not the middle edge of any simple four-vertex path. Necessity: keep just the three edges of that path. Sufficiency: consider a maximum matching omitting uv. When one endpoint is unmatched, exchange the edge at the other endpoint for uv. When both are separately matched, their two matching edges together with uv exhibit the forbidden path. The case of both being unmatched contradicts maximality.

Thus the forest argument extends to all graphs whose blocks are edges or triangles (triangle cacti). Take a leaf block in the block tree. In an end edge choose its leaf edge; in an end triangle choose the edge joining its two non-cut vertices. Both choices are safe. Acceptance and erasure preserve this block class, so the algorithm works for all deletion budgets and attains the static minimum matching number. The vertex-cover reformulation remains specific to bipartite graphs. No converse classification of graphs with zero online penalty is asserted.

Two further direct minimax checks, compared with exhaustive preselected deletions on a bow tie and two triangles joined by a length-two path:
```js
const r=(()=>{function lab(n){
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j,(1<<i)|(1<<j)]);
 const V=(1<<n)-1, memo=new Map,sc=new Map;
 function pc(x){let s=0;while(x){x&=x-1;s++}return s;}
 function cost(U,A,e){
  if(!U)return 0;for(let j=0;j<es.length;j++)if((U&es[j][2])!==es[j][2])A&=~(1<<j);
  const key=[U,A,e].join();if(memo.has(key))return memo.get(key);
  let b=Infinity;for(let W=U;W;W&=W-1){const v=W&-W;b=Math.min(b,1+Math.max(cost(U^v,A,e),e?cost(U,A,e-1):0));}
  for(let W=A;W;W&=W-1){const a=W&-W,j=31-Math.clz32(a);b=Math.min(b,1+Math.max(cost(U^es[j][2],A,e),e?cost(U,A^a,e-1):0));}
  memo.set(key,b);return b;
 }
 function forest(A){const P=Array.from({length:n},(_,i)=>i),find=x=>P[x]===x?x:find(P[x]);for(let i=0;i<es.length;i++)if(A>>i&1){let p=find(es[i][0]),q=find(es[i][1]);if(p===q)return false;P[p]=q;}return true;}
 function cover(A,e){let best=n;for(let s=0;s<=V;s++){if(pc(s)>=best)continue;let c=0;for(let j=0;j<es.length;j++)if((A>>j&1)&&!(s&es[j][2]))c++;if(c<=e)best=pc(s);}return best;}
 function cyc(){let A=0;for(let i=0;i<es.length;i++)if(es[i][1]-es[i][0]===1||es[i][0]===0&&es[i][1]===n-1)A|=1<<i;return A;}
 return {V,es,cost,forest,cover,cyc};
}
let out=[];for(const [n,arcs] of [[5,[[0,1],[1,2],[2,0],[2,3],[3,4],[4,2]]],[7,[[0,1],[1,2],[2,0],[2,3],[3,4],[4,5],[5,6],[6,4]]]]){const {V,es,cost}=lab(n),A=es.reduce((s,[x,y],i)=>s|(arcs.some(([a,b])=>a===x&&b===y||a===y&&b===x)?1<<i:0),0);const nu=(D,U=V)=>{if(!U)return 0;let b=U&-U, best=nu(D,U^b);for(let j=0;j<es.length;j++)if((D>>j&1)&&(es[j][2]&b)&&(es[j][2]&U)===es[j][2])best=Math.max(best,1+nu(D,U^es[j][2]));return best;};let row=[];for(let e=0;e<=7;e++){let best=n;for(let D=A;;D=(D-1)&A){let c=0;for(let m=D;m;m&=m-1)c++;if(c<=e)best=Math.min(best,nu(A^D));if(!D)break;}const a=cost(V,A,e);if(a!==e+n-best)throw Error(JSON.stringify({n,A,e,a,best}));row.push(best);}out.push(row);}return out;})();
if(JSON.stringify(r)!=="[[2,2,1,1,1,1,0,0],[3,3,2,2,2,1,1,1]]")throw Error(JSON.stringify(r));
console.log(r);
```

## Cycles: one bit of true adaptive loss

A first cycle edge exposes P_n if erased and P_(n−2) if answered. Therefore
```
f(C_n,e)= max(1,floor((n−e)/2))  for 0≤e<n;
         0                       for e≥n.
```
If 1≤e<n, the static minimum is instead ceil((n−e)/2): deleting at least one edge makes a forest; a vertex covers at most two original edges, and an independent set of the needed size covers enough edges to leave at most e uncovered. Hence precisely when n−e is odd and at least 3, the online adversary costs one additional attempt. For C_4 with e=1, every predeleted graph still has a perfect matching, but on a live query an adversary can let the first pair succeed and erase its only possible partner.

These leaf and first-cycle strategies do not depend on knowing e. For disjoint unions of paths, cycles, or entire forests, convolve their f profiles by taking min over allocations of the global e to the components. One direction uses the same budget-independent procedures in sequence; the other preassigns each component its share of the erasures. This provides exact all-degree-at-most-two costs.

## Fixed comparison on the same G

If enough distinct private probes are available to fill any shortages, then with h=2t+e+1 the fixed cost is |V|h−b_h(G), where b_h is the largest number of edges in a subgraph of maximum degree h. The one-toggle alternatives force h incident reads at every vertex. A selected set of degree at most h saves exactly one read per edge relative to all-private coverage. If a solution uses a vertex above degree h, removing one of its incident pair edges and replacing the lost incidence at the other endpoint by a private read when necessary does not increase cost; repeat until maximum degree is at most h. Thus fixed faults and adaptive erasures read genuinely different matching parameters.

## Independent small checks

The replay lets the minimax query any private site or pair at each stage; it does not assume a leaf strategy. It covers 1,695 labeled forest/budget tests and 35 cycle/budget tests.
```js
const checked=(()=>{function lab(n){
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j,(1<<i)|(1<<j)]);
 const V=(1<<n)-1, memo=new Map,sc=new Map;
 function pc(x){let s=0;while(x){x&=x-1;s++}return s;}
 function cost(U,A,e){
  if(!U)return 0;for(let j=0;j<es.length;j++)if((U&es[j][2])!==es[j][2])A&=~(1<<j);
  const key=[U,A,e].join();if(memo.has(key))return memo.get(key);
  let b=Infinity;for(let W=U;W;W&=W-1){const v=W&-W;b=Math.min(b,1+Math.max(cost(U^v,A,e),e?cost(U,A,e-1):0));}
  for(let W=A;W;W&=W-1){const a=W&-W,j=31-Math.clz32(a);b=Math.min(b,1+Math.max(cost(U^es[j][2],A,e),e?cost(U,A^a,e-1):0));}
  memo.set(key,b);return b;
 }
 function forest(A){const P=Array.from({length:n},(_,i)=>i),find=x=>P[x]===x?x:find(P[x]);for(let i=0;i<es.length;i++)if(A>>i&1){let p=find(es[i][0]),q=find(es[i][1]);if(p===q)return false;P[p]=q;}return true;}
 function cover(A,e){let best=n;for(let s=0;s<=V;s++){if(pc(s)>=best)continue;let c=0;for(let j=0;j<es.length;j++)if((A>>j&1)&&!(s&es[j][2]))c++;if(c<=e)best=pc(s);}return best;}
 function cyc(){let A=0;for(let i=0;i<es.length;i++)if(es[i][1]-es[i][0]===1||es[i][0]===0&&es[i][1]===n-1)A|=1<<i;return A;}
 return {V,es,cost,forest,cover,cyc};
}
let checks=0,cycleChecks=0;
for(let n=1;n<=5;n++){
 const {es,V,cost,forest,cover}=lab(n);for(let A=0;A<(1<<es.length);A++)if(forest(A))for(let e=0;e<=4;e++){
  let a=cost(V,A,e),b=e+n-cover(A,e);if(a!==b)throw Error(JSON.stringify({n,A,e,a,b}));checks++;
 }
}
for(let n=3;n<=7;n++){const {V,cost,cyc}=lab(n),A=cyc();for(let e=0;e<=n+1;e++){
 const a=cost(V,A,e),b=e+n-(e>=n?0:Math.max(1,Math.floor((n-e)/2)));if(a!==b)throw Error(JSON.stringify({n,e,a,b}));cycleChecks++;
}}
return {checks,cycleChecks};})();
if(checked.checks!==1695||checked.cycleChecks!==35)throw Error(JSON.stringify(checked));
console.log(checked);
```

Three archive transfers: [Y555 Toda tree-gauge versus chord](https://github.com/eliottcassidy2000/math/commit/a3ba4157de135e72878977d99f8900081465bbe6) suggests comparing a tree rule to the first cycle seam; [guarded ternary Ferrers branches](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) suggests carrying the remaining named branch rather than only its size; [ternary Golay centroids and sign](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) suggest separating a local read signature from the global constraint. These are structural transfers; no assertion about arbitrary prime cubes or the leading Gilbreath wall.
