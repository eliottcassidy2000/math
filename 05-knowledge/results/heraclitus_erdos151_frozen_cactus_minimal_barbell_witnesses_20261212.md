# Every minimal frozen cactus obstruction is a signed odd barbell
December 12, 2026. [Weil](../../research/erdos151-frozen-apex-cactus-links.md) showed that a cactus with two odd cycles can block a frozen apex extension, and [Hardy](hardy_erdos151_frozen_cactus_exact_color_transfer_20261212.md) counted extending colors on general cacti. The missing converse is **assignment-by-assignment**: any bad frozen coloring already contains two particular forcing odd cycles and a simple connecting path that carries their contradiction. This also gives a shortest-witness rare-event law. It concerns frozen link colors, not a counterexample to #151.

## A shortest conflict between forced literals

A link edge uv labeled t∈{0,1} forbids x_u=x_v=t. Its directed implications are (u,t)→(v,1−t) and (v,t)→(u,1−t). In particular reversing an implication path and complementing its bits again gives an implication path. Call an odd simple cycle *forcing* if its labels alternate except at one vertex a, where both incident labels are t. Traversing it gives (a,t)→(a,1−t), so (a,1−t) is a forced literal. For a fixed labeled cycle the vertex and forced bit are unique when they exist.

For an arbitrary finite simple link graph, if the formula is unsatisfiable, some pair of literals forced by odd simple cycles, say A and B, admits a directed path A→¬B. To see this, by [the implication-graph criterion for 2-SAT](https://doi.org/10.1016/0020-0190(79)90002-4) take paths X→¬X and ¬X→X. In the first path, choose a shortest subpath between two occurrences of the same underlying vertex (remove loops in the literal path first). Its endpoints are opposite literals and it has no repeated underlying vertex internally. Every step flips its bit, so it has odd length; lacking loops, it is an odd simple cycle, with a forcing label pattern from the implications. The second endpoint A is forced, and the rest of the path gives A→¬X. Similarly find a forced B with B→X; reverse and complement the latter path to get ¬X→¬B and concatenate. Conversely, if A and B are forced and A→¬B then no assignment exists.

Choose a shortest A→¬B across all such pairs, allowing length zero if the bits are already opposed at one vertex. This path is simple even on the underlying vertices: repetition with the same bit can be erased, and repetition with opposite bits contains a shortest repeated-vertex subpath as above. That subpath is a forcing odd cycle, and the prefix to its first endpoint is already a shorter path ending at the complement of a forced literal. Thus the two source cycles are distinct. In a cactus the path does not enter either source cycle except at its own endpoint. Indeed it cannot take the first edge along the first source cycle: both incident cycle edges have the forbidden bit, the opposite of A. It cannot reenter the cycle at a different vertex from outside, since a cycle block of a cactus has no outside path between distinct vertices. At the other end apply the same argument to the reversed, complemented path from B. This leaves exactly a barbell: two odd cycles joined by an otherwise disjoint simple path, which may have length zero.

For any fixed barbell there are exactly two blocking patterns on its edges: choose the first forced bit (two choices), alternate the connector labels to carry it, and make the second forced bit oppose the incoming literal. These force the label pattern on both cycles. The barbell is inclusion-minimal as an edge set: removing a cycle edge leaves at most one odd cycle, and removing a connector edge separates its two odd cycles. Each resulting component always extends by Weil's cactus theorem. Thus **the minimal unsigned edge witnesses underlying any unsatisfiable frozen coloring are exactly its barbells with one of the two blocking sign patterns**. This includes the case where a cactus has many odd cycles on intermediate blocks; it need not be a bipartite corridor with pendant odd cycles as in [Nemenyi's exact count](nemenyi_erdos151_frozen_apex_bipartite_corridors_and_theta_20261212.md). In general links the two source cycles can overlap, explaining why the cactus geometry matters.

## Odd subdivision isolates the shortest witnesses

Take a fixed cactus H with at least one barbell. Let b be the minimum number of edges in a barbell and M the number of distinct barbell edge sets of size b. Replace every edge by a path of odd length L, and freeze independent fair edge colors on the subdivided graph. Its barbells come from those of H, with lengths multiplied by L; no new branch points are introduced and odd cycles stay odd. A shortest barbell is bad with probability 2^(1−bL). Two distinct shortest ones have union at least (b+1)L edges and have at most four compatible assignments there, so their joint failure probability is O(2^(-(b+1)L)). Longer members are at most this latter order on their own. Since the base cactus is fixed, the exact union characterization yields

    P(failure) = 2 M · 2^(-bL) + O_H(2^(-(b+1)L)).

This is a different setting from [the primorial rare-pair calculation](heraclitus_ramanujan_primorial_rare_pair_gcd_law_20261212.md), but it uses the same useful distinction: bound the overlap of marked witnesses instead of treating their events as independent. Here the rate and leading coefficient are both named geometric quantities.

## Exact replay

The replay enumerates all 17,920 edge labelings of six cacti, including several with odd blocks in their connecting routes. It compares direct implication reachability to an independent list of signed barbells.

```js
const cyc=a=>a.map((x,i)=>[x,a[(i+1)%a.length]]);
function check(E,n){
 const A=Array.from({length:n},()=>[]);
 E.forEach(([u,v],i)=>{A[u].push([v,i]);A[v].push([u,i]);});
 const cycles=[];
 for(let root=0;root<n;root++){
  function dfs(u,vs,es){
   for(const [v,e] of A[u]){
    if(v===root&&vs.length>=3&&vs.length%2&&vs[1]<u){cycles.push([vs.slice(),es.concat(e)]);continue;}
    if(v<=root||vs.includes(v))continue;dfs(v,vs.concat(v),es.concat(e));
   }
  }
  dfs(root,[root],[]);
 }
 const patterns=[],bars=new Set();
 for(let i=0;i<cycles.length;i++)for(let j=0;j<i;j++){
  const [U,C]=cycles[i],[V,D]=cycles[j];
  for(const x of U)for(const y of V){
   if(x!==y&&(V.includes(x)||U.includes(y)))continue;
   function path(u,vis,ep){
    if(u===y){
     for(let b=0;b<2;b++){
      let m=0,s=0;
      function paint(edges,t){for(const e of edges){m|=1<<e;s|=t<<e;t^=1;}}
      const rot=(es,i)=>es.slice(i).concat(es.slice(0,i));
      paint(rot(C,U.indexOf(x)),b^1);paint(ep,b);paint(rot(D,V.indexOf(y)),b^(ep.length%2));
      patterns.push([m,s]);bars.add(m);
     }
     return;
    }
    for(const [v,e] of A[u])if(!vis.includes(v)&&(v===y||(!U.includes(v)&&!V.includes(v))))path(v,vis.concat(v),ep.concat(e));
   }
   path(x,[x],[]);
  }
 }
 function satisf(z){
  const B=Array(2*n).fill(0);
  for(let i=0;i<E.length;i++){
   const [u,v]=E[i],t=(z>>i)&1;
   B[2*u+t]|=1<<(2*v+(t^1));B[2*v+t]|=1<<(2*u+(t^1));
  }
  for(let k=0;k<2*n;k++)for(let i=0;i<2*n;i++)if(B[i]>>k&1)B[i]|=B[k];
  for(let i=0;i<2*n;i+=2)if((B[i]>>(i+1)&1)&&(B[i+1]>>i&1))return false;
  return true;
 }
 let fail=0;
 for(let z=0;z<(1<<E.length);z++){const bad=patterns.some(([m,s])=>(z&m)===s);if(bad===satisf(z))throw Error('barbell');fail+=bad;}
 return {edges:E.length,cases:1<<E.length,barbells:bars.size,fail};
}
const s=[
 [[...cyc([0,1,2]),...cyc([0,3,4]),...cyc([0,5,6])],7],
 [[...cyc([0,1,2]),[2,3],...cyc([3,4,5]),[4,6],...cyc([6,7,8])],9],
 [[...cyc([0,1,2]),...cyc([2,3,4,5]),...cyc([4,6,7])],8],
 [[...cyc([0,1,2]),...cyc([2,3,4]),...cyc([4,5,6]),...cyc([6,7,8])],9],
 [[...cyc([0,1,2,3,4]),...cyc([0,5,6,7,8]),...cyc([1,9,10])],11],
 [[...cyc([0,1,2,3]),...cyc([3,4,5]),...cyc([5,6,7,8])],9]
];
console.log(s.map(([e,n])=>check(e,n)));
```
