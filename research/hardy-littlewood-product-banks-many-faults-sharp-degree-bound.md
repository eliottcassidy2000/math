# Fault-tolerant twin-block product banks attain the degree bound

This extends the [one-erasure product bank](https://github.com/eliottcassidy2000/math/blob/e0c9a3eb377b27ecc6d1f0a34d22087693a98fee/research/ramanujan-hardy-littlewood-triple-pools-and-sharp-erasure-graphs.md). For positive block counts, an edge measures y_u+y_v in log coordinates. Allow j flagged erasures and e arbitrary wrong reports. Put d=j+2e+1. For every d≥3 and N≥d²+1, the exact minimum is **ceil(dN/2)** distinct products. In particular a single unflagged lie costs **15 products on ten blocks**, and the ten-block test has a fixed stability constant. All of this is about the observation bank, not a concentration theorem for prime products.

## Distance and construction

The minimum nonzero support size of the signless-incidence map must be at least d. This is equivalent to every graph left after deleting at most d−1 edges having no bipartite component. Indeed each such component supports its alternating gauge, and the kernel is zero on every nonbipartite component. Support distance handles e lies and j erasures by the usual disjoint-ball criterion (two different fits cannot agree at all but j+2e positions). Testing a vector supported on one vertex proves minimum degree at least d, giving the lower bound.

When dN is even start with a connected vertex-transitive d-regular circulant on m=N−d(d−1) vertices: use the first floor(d/2) cyclic neighbor pairs and, for odd d, the antipodal matching. Here m≥d+1 and the antipode exists if needed. Its edge connectivity is d: a smallest side of a minimum cut, chosen of least cardinality and at most half the vertices, is disjoint from any distinct translate by cut submodularity. Transitivity within this side makes the external degree b uniform. If the side has size a, then its cut is ab, and d≤a−1+b≤ab. This proves the needed connectivity without assuming higher connectivity results.

Replace d different vertices by cliques K_d, giving the former d external edges to separate clique vertices. The result is simple, d-regular and contains d edge-disjoint triangles. It remains d-edge-connected. A cut respecting all cliques projects to a base cut. Two partially split cliques already contribute 2(d−1) edges. With just one partial clique, it contributes at least d−1. If no external edge crossed, the base with that vertex removed would force all other blocks to the same side: deleting a vertex cannot disconnect a d-regular d-edge-connected graph, since each resulting component would need at least d edges to that vertex. The partial clique would then have an external crossing after all. Therefore deletion of at most d−1 edges leaves a connected graph and at least one intact triangle.

If d and N are both odd, build on N+1 vertices and contract any external edge incident to an expanded clique. It has no common neighbor at its endpoints (the base is simple and every expanded vertex has just one external neighbor). Thus contraction keeps the graph simple, preserves the d-edge-connectivity and all d edge-disjoint triangles, and leaves exactly (dN+1)/2 edges.

## Two-deletion / one-lie cells

For d=3 the construction starts already at N=10 (expand three vertices of K4); contraction handles N=9. A Petersen graph is another ten-site bank. The following replay checks both and the worst distance from v+ to v− in each surviving bipartite double cover. It is exactly 7 over all vertices and all two-edge deletions in each bank.

```js
const T=[[0,1],[1,2],[2,0],[3,4],[4,5],[5,3],[6,7],[7,8],[8,6],
 [0,3],[1,6],[2,9],[4,7],[5,9],[8,9]];
const P=[];for(let i=0;i<5;i++)P.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);
function run(E){
 let worst=0;
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){
  const a=Array.from({length:20},()=>[]);
  E.forEach(([x,y],k)=>{
   if(k===i||k===j)return;
   for(const [u,v] of [[2*x,2*y+1],[2*x+1,2*y]]){a[u].push(v);a[v].push(u);}
  });
  for(let v=0;v<20;v+=2){
   const d=Array(20).fill(-1),q=[v];d[v]=0;
   for(let i=0;i<q.length;i++)for(const w of a[q[i]])if(d[w]<0){d[w]=d[q[i]]+1;q.push(w);}
   if(d[v+1]<0)throw Error("not observable");worst=Math.max(worst,d[v+1]);
  }
 }
 return worst;
}
if(run(T)!==7||run(P)!==7)throw Error("distance");
```

With one arbitrary wrong report and all other log errors ≤ε, choose any log-count fit within ε on all but one edge. The true and fitted counts differ by log-sums ≤2ε on the graph left after deleting at most two edges. The alternating-walk argument from the one-erasure note gives log-count error at most 7ε. For two flagged erasures and no lies it gives 7ε/2. Repeating fixed ten-block cells keeps separations O(H) when H is the block length. This supplies robust finite reconstruction; the Hardy–Littlewood reduction still requires actual short-block prime products to concentrate.
