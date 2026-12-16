# Mixed odd-cycle repair and capacitated packing for three independent aspects

For a finite equal-area shape bank, let the collision graph join a pair when their heights multiply to one of three prescribed positive rational constants. Assume the two ratios to a base constant are multiplicatively independent. The [half-turn quotient construction](https://github.com/eliottcassidy2000/math/blob/39766384e3104313c707074067f090f2cf9b7e5f/research/mondrian-three-aspect-collision-honeycomb-odd-girth.md) gives planarity and places every odd cycle around its branch center, including [cycles far from the central bank](https://github.com/eliottcassidy2000/math/blob/679e1788480b355dcdc0dc4c8f385ac235f20b34/research/mondrian-independent-aspect-odd-cycles-outside-every-finite-bank.md). The [concurrent vertex-only repair](https://github.com/eliottcassidy2000/math/blob/cd52135feb7d5bd92a4233949e92fc7f93e882ff/research/mondrian-three-aspect-exact-odd-cycle-transversal-dual-path.md) gives a dual path and a min-max with vertex-disjoint cycles. Here one may price **both** deletion of individual shapes and disabling individual collision comparisons, and the constructive min-max allows arbitrary integral capacities on both.

**Theorem.** On these graphs, the minimum cost of deleting vertices and/or edges to leave a bipartite graph is computable in polynomial time for nonnegative rational costs. For nonnegative integer costs it equals the maximum number of odd cycles counted with multiplicity, such that every vertex and every edge is used no more often than its respective deletion cost. A maximum packing has a polynomial-size encoding as cycles with binary multiplicities. This is not a result on deleting an entire aspect in one operation: the priced edges are named comparisons. It is unrelated to the feasibility of actually packing the shapes in a rectangle.

## Two odd faces, and a mixed dual path

Work componentwise. A bipartite component needs nothing. In a nonbipartite component, the half-turn cover is a bipartite honeycomb, and the projected plane is branched at one point. There are no cover-fixed vertices (the deck involution swaps the two shores); a half-turn-invariant edge projects to a loop and is discarded, so the branch point is off the drawing. Lifting a closed walk changes shores iff the walk has odd length; it changes sheets iff its winding around the branch point is odd. Thus the only odd faces are the bounded face f_* containing the branch point and the outside face f_∞ (for boundary walks count bridges twice). Conversely, in any connected plane graph an odd boundary forces an odd cycle by decomposing the boundary walk. This is a special case of the general [plane odd-cycle packing setting](https://epubs.siam.org/doi/10.1137/110845835), where many odd faces can occur.

Create an auxiliary graph with a node for each primal face and a node for each primal vertex. Moving from a face to an incident vertex costs w(v); moving from that vertex to an incident face costs zero. Also allow direct crossings between the two incident faces of a primal edge e at cost w(e). An unavailable operation is represented by omitting its corresponding transitions. A shortest f_*–f_∞ path gives a repair: delete the vertices it visits and the primal edges it directly crosses. Deleting an edge merges its two sides; deleting a vertex merges all incident faces through its punctured neighborhood. In general the equivalence classes of original faces in the new complement are exactly the components obtained by applying these identifications for all selected elements. Joining f_* to outside therefore leaves no cycle around the branch point. If they remain separate, the merged region containing f_* is bounded and its selected original faces have an odd total boundary parity, so its remaining boundary has an odd cycle. Hence every repair yields an auxiliary connection of cost at most its price. A shortest path may be taken simple, so a resource need not be charged twice; redundant edge deletions already implied by vertex deletion can be dropped.

## Capacitated odd cycles attain the optimum

Take finite integral prices and let d(f) be the mixed distance from f_*; write D=d(f_∞). For each integer i from 0 to D−1 take the original faces whose distance is ≤i. The symmetric difference of their boundaries is an even-degree primal subgraph. It has an odd number of edges because it sums one odd face but not the other. Extract an odd simple cycle from it. Two incident faces of e differ in distance by at most w(e), by their direct crossing. Thus e belongs to at most w(e) boundary layers. Any two incident faces at v differ by at most w(v), via the common vertex. So v occurs in at most w(v) boundary layers as well. The D chosen cycles satisfy both capacities at once. Any repair hits every chosen cycle, so no feasible packing has more cycles. The layers may be grouped into intervals between consecutive distinct face distances, since the face set is constant within each interval. One cycle and a binary multiplicity per interval suffice, with no pseudo-polynomial expansion. For unit vertex weights and edges disabled as repairs, this recovers the vertex-disjoint min-max.

## Arithmetic input does not need factoring

Build the labelled collision graph by exact rational products. In a nonbipartite component a simple odd closed walk found by a coloring search fixes the exponent-chart center. Take its starting vertex to have label n=0. Along edge i substitute `n ↦ b+e_i−n`, with `e_0=0, e_1=(1,0), e_2=(0,1)`. The alternating sum of the observed edge labels on the odd walk determines b from closure. Propagate all other integer coordinate labels through a spanning tree. Independence ensures there are no ambiguities. With `v_1=(3,1), v_2=(3,−1), u=(2,0)`, cover lifts of n have positions `v(n)` and `u+v(b−n)`. Rotation orders follow from the three fixed directions `u−v(e_i)` at one shore and their negatives at the other; the half-turn quotient preserves cyclic order. A rightward ray at the rightmost lifted vertex stays outside the lifted graph and identifies the outer face after quotienting. Face walks and distances can thus be computed with labelled graph operations and integer exponent arithmetic, rather than factoring the rational aspects.

Archive mechanisms: [Planar dual seam gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/planar-flow-replaces-second-mondrian-seam-register.md) identifies a genuinely planar observable; the [Witt first-digit pentagon](https://github.com/eliottcassidy2000/math/blob/fdd78d27b01e64b096295cc1d84502e1444828a3/research/rh-witt-two-prime-perfect-at-first-digit-sharp-pentagon.md) keeps named comparisons rather than treating all pairs alike; the [rooted cycle observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivates retaining the outer/central mark. The analogy does not give a SAT reduction or any claim about a fourth independent aspect, where the natural cover is higher-dimensional.

## Exact replay

The replay compares the mixed shortest-path cost against all ternary vertex assignments (delete, left color, right color) on 320 small weighted banks. Assigning equal colors to retained endpoints forces the corresponding comparison deletion. It also checks the vertex and edge capacities on the boundary layers, using small costs in the tests.

```javascript
const E=[[0,0],[1,0],[0,1]], R=[0,2,1];
function graph(V,b){return V.map(([x,y],i)=>E.map(([a,c])=>V.findIndex(([z,w],j)=>j!==i&&z===b[0]+a-x&&w===b[1]+c-y)));}
function brute(G,w){
 let best=w.reduce((a,b)=>a+b,0);
 for(let mask=0;mask<2**G.length;mask++){
  const cost=w.reduce((a,b,i)=>a+((mask>>i&1)?b:0),0);if(cost>=best)continue;
  let color=G.map(()=>-1),ok=true;
  for(let i=0;i<G.length&&ok;i++)if(!(mask>>i&1)&&color[i]<0){
   let Q=[i];color[i]=0;for(let t=0;t<Q.length&&ok;t++)for(const j of G[Q[t]])if(j>=0&&!(mask>>j&1)){
    if(color[j]<0){color[j]=1-color[Q[t]];Q.push(j);}else if(color[j]===color[Q[t]])ok=false;
   }
  }
  if(ok)best=cost;
 }
 return best;
}
function solve(V,b,w,edgeCost){
 const G=graph(V,b),done=new Set();
 let total=0;
 for(let root=0;root<V.length;root++)if(!done.has(root)){
  const Q=[root];done.add(root);
  for(let t=0;t<Q.length;t++)for(const j of G[Q[t]])if(j>=0&&!done.has(j)){done.add(j);Q.push(j);}
  if(Q.length===1)continue;
  let face=new Map(),F=[];
  for(const i of Q)for(const j of R)if(G[i][j]>=0&&!face.has(3*i+j)){
    let v=i,l=j,L=[];
    while(!face.has(3*v+l)){
     face.set(3*v+l,F.length);L.push([v,l]);
     v=G[v][l];let k=R.indexOf(l);
     do{k=(k+2)%3;}while(G[v][R[k]]<0);
     l=R[k];
    }
    if(v!==i||l!==j)throw Error('rotation');F.push(L);
  }
  const odd=F.map((L,i)=>L.length%2?i:-1).filter(i=>i>=0);
  if(!odd.length)continue;
  if(odd.length!==2)throw Error('two odd faces');
  let best=-Infinity,u=-1,shore=0;
  for(const i of Q){
   const f=3*(V[i][0]+V[i][1]),g=2+3*(b[0]+b[1])-f;
   if(f>best){best=f;u=i;shore=0;} if(g>best){best=g;u=i;shore=1;}
  }
  let outer=face.get(3*u+(shore?0:(G[u][1]>=0?1:2)));
  if(!odd.includes(outer))throw Error('outer');
  const inside=odd.find(i=>i!==outer),d=F.map(()=>Infinity),used=new Set();d[inside]=0;
  for(let t=0;t<F.length;t++){
   let f=-1;for(let j=0;j<F.length;j++)if(!used.has(j)&&(f<0||d[j]<d[f]))f=j;
   used.add(f);
   for(const [i,l] of F[f]){let j=G[i][l],a=face.get(3*j+l);d[a]=Math.min(d[a],d[f]+edgeCost(i,j,l));}
   for(const [i] of F[f])for(const col of R)if(G[i][col]>=0){
    const a=face.get(3*i+col);d[a]=Math.min(d[a],d[f]+w[i]);
   }
  }
  const D=d[outer];total+=D;let cnt=V.map(()=>0), hits=new Map();
  for(let s=0;s<D;s++){
   let degree=V.map(()=>0),edge=0;
   for(const i of Q)for(const l of R)if(G[i][l]>i){
    let j=G[i][l],L=face.get(3*i+l),K=face.get(3*j+l);
    if((d[L]<=s)!==(d[K]<=s)){degree[i]++;degree[j]++;edge++;let id=i*V.length+j;hits.set(id,1+(hits.get(id)??0));if(hits.get(id)>edgeCost(i,j,l))throw Error('edge capacity');}
   }
   if(edge%2!==1||degree.some(a=>a%2))throw Error('odd boundary');
   degree.forEach((a,i)=>{if(a)cnt[i]++});
  }
  if(cnt.some((a,i)=>a>w[i]))throw Error('capacity');
 }
 return total;
}
function bruteMixed(G,w,ec){
 let best=w.reduce((s,x)=>s+x,0),n=G.length;
 for(let b=0;b<3**n;b++){
  let q=b,labels=[],cost=0;
  for(let i=0;i<n;i++){labels[i]=q%3;q=(q-labels[i])/3;if(!labels[i])cost+=w[i];}
  if(cost>=best)continue;
  for(let i=0;i<n;i++)if(labels[i])for(let l=0;l<3;l++){
   const j=G[i][l];if(j>i&&labels[j]===labels[i])cost+=ec(i,j,l);
  }
  best=Math.min(best,cost);
 }
 return best;
}
function replay(){
 let seed=1009,m=0;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>17;}
 const triangle=[[0,1],[1,1],[1,0]],pent=[[-1,1],[1,0],[0,0],[0,1],[1,-1]];
 for(let j=0;j<320;j++){
  const b=[j%2,(j>>1)%2],S=j%3===0?triangle:j%3===1?pent:[],V=S.slice();
  for(let t=0;t<12&&V.length<9;t++){let x=rnd()%5-2,y=rnd()%5-2;if(V.every(([a,c])=>a!==x||c!==y))V.push([x,y]);}
  const w=V.map(()=>rnd()%4),t=rnd(),ec=(i,z,l)=>(Math.min(i,z)+3*Math.max(i,z)+l+t)%5;
  if(solve(V,b,w,ec)!==bruteMixed(graph(V,b),w,ec))throw Error('mixed mismatch '+j);
  m++;
 }
 return m;
}
if(replay()!==320)throw Error('mixed replay');
```
