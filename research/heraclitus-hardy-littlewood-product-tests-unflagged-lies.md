# Twin-block product reports with unflagged lies

The [triangle-pool and flagged-erasure result](https://github.com/eliottcassidy2000/math/blob/e0c9a3eb377b27ecc6d1f0a34d22087693a98fee/research/ramanujan-hardy-littlewood-triple-pools-and-sharp-erasure-graphs.md) uses log reports y_i+y_j on pairs of blocks to test normalized twin counts. Here is a sharp extension to **unflagged** lies in that real signless model.

* For one lie and any N≥10, the minimum number of distinct products is ceil(3N/2).
* For any fixed e≥2 and N≥3(2e+1)+2, the minimum is ceil((2e+1)N/2).
* A ten-block cell attains the one-lie minimum with **15 products and largest lag 3**, both optimal for that cell. Its exact minimax amplification of bounded absolute log error, with one arbitrary lie, is **11/2**. Repeat the ten-block cell for a uniformly stable short-block bank.

These are observer results. The twin-prime concentration hypothesis enabling the Hardy–Littlewood application remains open.

## Exact graph condition and sharp error constant

With e unflagged lies and r flagged erasures, the graph works exactly when **after every deletion of at most 2e+r edges, every component still has an odd cycle**. An isolated vertex counts as bipartite. For two candidate log vectors, their difference on agreeing edges is an alternating gauge on each bipartite component. If that kernel is nonzero, divide the deleted edges left after the r flags into two sets of size at most e; each candidate can account for one set of wrong reports and both explain all remaining reports. Conversely the common good reports remove every alternating gauge if the stated graph condition holds.

Suppose retained good log reports have errors bounded by ε, in addition to the e lies. Let D be the largest shortest odd-closed-walk length over all vertices and all graphs obtained by deleting at most 2e+r edges. On a graph left after deleting flags and the union of two candidates' alleged lies, their difference has edge sums of absolute value at most 2ε. In the bipartite double cover, the two copies of a vertex are at distance equal to its shortest odd-closed-walk length. Thus the coordinate diameter of the feasible log vectors is at most εD. Taking the coordinatewise midrange gives minimax radius εD/2. This is exact: choose a worst deletion and its extremizing antisymmetric distance potential, and take the two candidates to be ±ε times the potential. Use midpoints on their common good reports and split the other available deleted edges between their liar sets. Equality holds at the worst vertex. This matches the flagged formula when e=0; the factor 2 on an unflagged lie comes from allowing two different explanations.

## Sharp distinct-product counts for large N

The graph condition forces minimum degree d=2e+1 with r=0, hence at least ceil(dN/2) edges. It is sufficient to have d-edge-connectivity and d edge-disjoint odd cycles: deleting d−1 edges leaves the graph connected and cannot hit all the cycles.

For e≥2 and even N≥3d, take the circulant with differences ±1,…,±e and the antipodal difference N/2. Its degree is d, and connected vertex-transitivity gives d-edge-connectivity ([Mader's theorem and its graph setting](https://onlinelibrary.wiley.com/doi/full/10.1002/jgt.23035)). Consecutive disjoint triples provide d triangles because step 2 is present. For odd N in the asserted range, take the preceding even construction. Replace e disjoint antipodal edges by two-step paths through one new common vertex, and attach that vertex to one other old vertex. The new vertex has degree d; just one old vertex has degree d+1. Any cut splitting old vertices is at least as large as its corresponding old cut, since each altered edge now has a path crossing it whenever its endpoints are separated. The new singleton has degree d. The marked triangles use no antipodal edges, so all d survive.

For e=1, replace three vertices of K4 by triangles, attaching their three outside edges to different triangle vertices. This gives a ten-vertex cubic graph with three disjoint triangles. A triangle replacement preserves 3-edge-connectivity: a split triangle contributes two internal cut edges; if those were the whole cut, contracting it to its majority side would yield an old cut of size one. Cuts respecting the triangle are just old cuts. Repeating triangle replacements yields all larger even orders while retaining three disjoint triangles (replace at most a vertex of one marked triangle, using the new one in its place). For an odd order subdivide one edge outside the three marked triangles and attach the new vertex to a third old vertex. The same cut argument works. These constructions attain the edge lower bound.

## An exact lag-three cell for the prime reduction

Number ten consecutive blocks 0,…,9, and query these pairs:

    0-1, 0-2, 0-3, 1-2, 1-3, 2-4, 3-5, 4-5, 4-6, 5-7, 6-8, 6-9, 7-8, 7-9, 8-9.

The largest index lag is 3. A degree-three endpoint cannot have three distinct neighbors at lag ≤2, so lag 3 is optimal while tolerating one lie. Direct replay after every two-edge deletion gives D=11, for example after deleting 0–1 and 2–4 and observing block 2. The degree bound and replay certify exactly 15 products and amplification 11/2.

~~~js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,4],[3,5],[4,5],[4,6],[5,7],[6,8],[6,9],[7,8],[7,9],[8,9]];
let D=0;
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
  const G=Array.from({length:20},()=>[]);
  E.forEach(([u,v],k)=>{if(k!==i&&k!==j)for(const d of [0,1]){
    G[2*u+d].push(2*v+1-d);G[2*v+1-d].push(2*u+d);
  }});
  for(let v=0;v<10;v++){
    const Q=[2*v],d=Array(20).fill(-1);d[2*v]=0;
    for(let k=0;k<Q.length;k++)for(const x of G[Q[k]])if(d[x]<0){d[x]=d[Q[k]]+1;Q.push(x);}
    if(d[2*v+1]<0)throw Error("bipartite surviving component");
    D=Math.max(D,d[2*v+1]);
  }
}
if(D!==11||E.length!==15||Math.max(...E.map(([u,v])=>v-u))!==3)throw Error("wrong cell");
~~~

Use cells of ten of the linked short blocks. If the reports are close to 1 except for at most one outlier per good cell, and at most one report is corrupted, then outside the union of those two edges each true product is close to 1. Every vertex is on a retained edge, so all normalized counts in that cell are positive. Taking logs and the double-cover estimate gives O(ε) deviation on its whole cell. A δ fraction of bad cells is handled by the linked second-moment/Cauchy–Schwarz argument, giving the same O((ε+√δ)X/log² X+H) shell discrepancy. The largest block separation is one block longer than in the lag-two flagged-erasure cells; this tradeoff is unavoidable for this optimal fixed bank. No unproved concentration estimate is claimed here.

## Addendum: the best lag-three ten-block cell has amplification 9/2

The first cell has sharp amplification 11/2, but is not the best choice. Among all **83** cubic graphs on the ten named consecutive blocks with largest lag at most three, **27** correct one lie. Exactly **six** of them have D=9 and the other **21** have D=11. Thus within the simultaneously optimal product-count and lag budget, the optimal log-error amplification is **9/2**. One optimal edge set is

    0-1, 0-2, 0-3, 1-2, 1-3, 2-4, 3-6, 4-5, 4-7, 5-7, 5-8, 6-8, 6-9, 7-9, 8-9.

The enumeration is exhaustive because, processing vertices from left to right, all already-chosen left neighbors are determined. Enumerate every subset of the next three possible neighbors of the required residual size. On finishing a graph, run the double-cover check for every pair of deleted edges. This is a shorter-lag comparison to [Erdős's independent Petersen bank and mixed-fault budget](https://github.com/eliottcassidy2000/math/blob/879e918d4c1ccaeff428128ac0c93b980efe4e12/research/hardy-littlewood-product-banks-many-faults-sharp-degree-bound.md), not a claim that 9/2 is optimal when arbitrary lags are permitted.

~~~js
const n=10,G=Array.from({length:n},()=>[]),hist={};
let total=0;
function leaf(){
 total++;
 const E=[];for(let i=0;i<n;i++)for(let j of G[i])if(i<j)E.push([i,j]);
 let D=0;
 for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++){
  const T=Array.from({length:2*n},()=>[]);
  E.forEach(([u,v],j)=>{if(j!==a&&j!==b)for(let z=0;z<=1;z++){
   T[2*u+z].push(2*v+1-z);T[2*v+1-z].push(2*u+z);
  }});
  for(let x=0;x<n;x++){
   const W=[2*x],d=Array(2*n).fill(-1);d[2*x]=0;
   for(let k=0;k<W.length;k++)for(let y of T[W[k]])if(d[y]<0){d[y]=d[W[k]]+1;W.push(y);}
   if(d[2*x+1]<0)return;D=Math.max(D,d[2*x+1]);
  }
 }
 hist[D]=(hist[D]||0)+1;
}
function next(i){
 if(i===n){leaf();return;}
 const C=[];for(let j=i+1;j<n&&j<=i+3;j++)if(G[j].length<3)C.push(j);
 function pick(j,k){
  if(!k){next(i+1);return;}
  for(let l=j;l<=C.length-k;l++){const b=C[l];G[i].push(b);G[b].push(i);
   pick(l+1,k-1);G[i].pop();G[b].pop();}
 }
 pick(0,3-G[i].length);
}
next(0);
if(total!==83||JSON.stringify(hist)!=='{"9":6,"11":21}')throw Error(JSON.stringify({total,hist}));
~~~
