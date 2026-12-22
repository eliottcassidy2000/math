# Erdős #151: three pentagon incidences cannot repair a maximal-size square cluster

2026-12-22. Extends [Kaczynski's three-incidence theorem](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624) and [Euler's corrected cover ledger](https://github.com/eliottcassidy2000/math/commit/1f3aafd50ead56fddac19b245b584b743ac535b2). Work in the same reduced degree-nine minimum-obstruction geometry: fully pinched, simple triangle-free cubic module graph H, physical sites are its edges, with four high-face neighbors, four three-page low-arm incidences, and one extra center; maximum physical edge page four, K4-free.

**Theorem.** If a whole square-connected cluster K contains s squares and exactly 2s+2 distinct vertices, then it has at least FOUR pentagon vertex-incidences, counting multiplicity. Consequently if N,S,T,c count modules, squares, pentagons and square clusters of an actual fully pinched component,
   N ≤ 2S+5T−2c.
This excludes equality in the previous three-incidence bound. It does not exclude every fully pinched component or prove #151.

## 1. The equality shape is literally a ladder

Order all cluster squares by a spanning tree of their edge-overlap graph. In a cubic graph intersecting squares share an edge. Each appended square adds at most two vertices. If the final size is 2s+2, every step adds exactly two: it attaches a three-edge path between the endpoints of an existing edge. Both attachment endpoints must have degree two in the existing patch. Starting with one square, on a ladder of at least two squares the only edges with both endpoints still degree two are the two end rungs. Thus every step extends a literal ladder at an end. This does not assume that the whole cluster is induced.

## 2. Three incidences force one pentagon on a length-two path

By the cited theorem there are at least three incidences. Suppose exactly three. Any pentagon touching the cluster contains at least two of its vertices (each square vertex has two square-union edges; a pentagon at it must use at least one). So there is precisely one pentagon P, intersecting K in three vertices. Every touched vertex has a P-neighbor in K, so the intersection is a path of length two in P. Both ends use an external edge of P, and therefore must be degree-two boundary ports of the square union; both internal P edges belong to that square union. On the ladder this forces one of two shapes: s=1 with opposite corners, or s=2 with the two ends of one rail. For s≥3, the four ports are adjacent within an end rung or at graph distance at least 3 between opposite ends; none are joined by a length-two path.

For s=1 there are TWO distinct length-two paths between the opposite corners, both completed by the same exterior three-edge path of P. They produce two distinct pentagons, already six incidences, impossible.

For s=2 the geometry is fixed up to the ladder reflection: rungs 01,23,45; rails 02,24 and 13,35; exterior path 0–6–7–4. The four boundary ports of this eight-vertex ten-edge patch are 1,5,6,7. Their pairwise distances are at most three. A new ordinary edge between any pair would either duplicate an edge, create a triangle, or create another square meeting the cluster (every potentially new distance-three pair includes a ladder vertex). Thus the remaining stubs are distinct physical edge labels. Their external endpoints may coincide; the following conservative compiler does not assume that they do not.

## 3. Exact conservative capacity and page compiler

Enumerate the 2^10 sewing choices on the ten internal edges. At every internal edge v the endpoints have all incident edges named, either other internal edges or boundary stubs. The actual and opposite matchings M[v], O[v] pair its two high-face neighbors on each endpoint independently according to the bit. Define forced high-face adjacency H_i and known low labels L_i from these internal matchings. For every internally determined return i→v→f→x with f=O[v](i), x=M[f](v), record forced adjacency i-x, symmetrically. Remove those already high-face or known low; the rest are R_i. All these adjacencies are physical by the original four-return rule.

For an **internal site only**, there are already exactly four high-face neighbors. Hence |R_i| ≤ 5−|L_i|. This deliberately allows every unknown ordinary low label to absorb a return, counts distinct neighbors not occurrences, and does not use the stronger collar rule that all but the known low arms are extra centers. Do not test this bound at stubs: their unknown outside high-face neighbors may coincide with a named return. All H, L, R edges are nevertheless forced physical edges even when a stub has unknown additional adjacency.

Exactly two sewings pass this weak degree test, one passes K4-freeness, and none pass the page cap. In the sole surviving K4-free chart (bit mask 383 with the listed edge order), known low edge sites 0 and 5 have four forced common neighbors; they permit only three. There are also numerous other page failures. An independent Set implementation reproduced 2,1,0, including the exact mask.

Standalone code (JavaScript):
```js
const E=[[0,1],[2,3],[4,5],[0,2],[1,3],[2,4],[3,5],[0,6],[6,7],[7,4]];
let n=8,m=E.length,deg=Array(n).fill(0),t=n;
E.forEach(([u,v])=>{deg[u]++;deg[v]++});
for(let i=0;i<n;i++)if(deg[i]===2)E.push([i,t++]);
let A=Array.from({length:t},()=>[]);
E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
let H=E.map(([u,v],i)=>new Set([...A[u],...A[v]].filter(j=>j!==i)));
let count=0,free=0,pages=0;
for(let mask=0;mask<2**m;mask++){
 let M=[],O=[],L=E.map(()=>new Set),R=E.map(()=>new Set);
 for(let i=0;i<m;i++){
  let [u,v]=E[i],p=A[u].filter(j=>j!==i),q=A[v].filter(j=>j!==i);
  M[i]=new Map;O[i]=new Map;
  for(let j=0;j<2;j++){
   let a=p[j],b=q[j^((mask>>i)&1)],c=q[j^1^((mask>>i)&1)];
   M[i].set(a,b);M[i].set(b,a);O[i].set(a,c);O[i].set(c,a);
   L[a].add(b);L[b].add(a);
  }
 }
 for(let i=0;i<E.length;i++)for(let v of H[i]){
  let f=O[v]?.get(i),x=M[f]?.get(v);
  if(x===undefined||x===i||H[i].has(x)||L[i].has(x))continue;
  R[i].add(x);R[x].add(i);
 }
 if(R.some((r,i)=>i<m&&r.size>5-L[i].size))continue;
 count++;
 let G=H.map((h,i)=>new Set([...h,...L[i],...R[i]])),hasK=false;
 for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++)
  for(let c=b+1;c<E.length;c++)for(let d=c+1;d<E.length;d++)
   if([[a,b],[a,c],[a,d],[b,c],[b,d],[c,d]].every(([i,j])=>G[i].has(j)))hasK=true;
 if(hasK)continue;
 free++;
 let bad=false;
 for(let i=0;i<E.length;i++)for(let j of G[i])if(i<j){
  let p=[...G[i]].filter(k=>G[j].has(k)).length;
  if(p>(L[i].has(j)?3:4))bad=true;
 }
 if(!bad)pages++;
}
if(count!==2||free!==1||pages!==0)throw Error([count,free,pages]);
console.log(count,free,pages);
```

## 4. Global improvement

Let K_j have s_j squares, n_j vertices and I_j pentagon incidences. Set d_j=2s_j+2−n_j≥0. The cited theorem shows I_j≥3. If d_j=0, the present argument shows I_j≥4; otherwise d_j≥1. Thus d_j+(I_j−2)≥2 for every cluster. Use the exact ledger with Y the repeat pentagon memberships outside the square shore:
   2S+5T−N = Σ_j [d_j+I_j−2]+Y ≥2c.
This is stronger than simply tightening the average bound: it isolates the two permissible ways to pay the local extra unit (nonladder overlap deficit or additional pentagon intersection).

## Archive extensions

- [June dyadic gate ladder, THM-457 and MISTAKE-069](https://github.com/eliottcassidy2000/math/commit/9d0b48f6a350bcde91d1dfc822e4c90c6acbb6ff): cycle exclusion requires the literal entire short-cycle spectrum, not the first detected cycle. The duplicate pentagon on the isolated square is precisely such a second-cycle test.
- [June pentagon as three conflicting triangles in the cycle space](https://github.com/eliottcassidy2000/math/commit/db5c7ce52974aa1f71820b7de020931f1483317b): replacing the two-edge route across a square toggles its boundary and preserves the outer three-edge path. Here the resulting second pentagon is an actual simple cycle, not only a binary cycle-space element.
- [June pair-sum sieve floor companion 2n−1, THM-401](https://github.com/eliottcassidy2000/math/commit/aaa5157574284d59f14437b152ae50434b2ba36e): isolating the exact first increment above an extremal floor converts an average obstruction into a finite witness ledger. Here the first increment in square-cluster contact (I=3 instead of 2) has just two exact ladder shapes.

Next: nonladder clusters with I=3 and ladder clusters with I=4; those are the precise equality candidates of the new combined deficit bound.
