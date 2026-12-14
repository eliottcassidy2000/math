# The sharp leading constant for cap-one four-vertex packing is 12

Fix a graph G with exactly one triangle per edge. Let U be the union of any maximal vertex-disjoint packing of L induced P₄ or 2K₂ blocks. For L≥1,
```
e(G) ≤ 12L²+9L.
```
If G−U contains a triangle, the sharper bound **12L²+3L+3** is exact for every L≥0. Explicit examples attain it, so coefficient 12 cannot be reduced for arbitrary maximal packings. This sharpens the [24L²+6L+3 estimate](https://github.com/eliottcassidy2000/math/blob/ff6680828e32bba4c8644a9dd94b4eabb694a2ef/research/erdos600_square_root_edge_packing_blowup_correction_erdos_20261214.md); it is not a bound on the Erdős #600 gap at every order. For L=0 the original bound of 3 remains valid.

## 1. Packings give an extra linear deficit after triangle stripping

Write T_j for the number of triangles meeting U in j vertices. Then
```
T_2+T_3 = e(G[U])−2T_3.
```
Delete one edge of each triangle inside U, getting a triangle-free J. A block is intact unless some removed edge lay within it. Let b blocks be damaged and g=L−b intact. Triangle edges are disjoint; each damaged block needs a different deletion, so b≤T_3.

Each intact block still has independence number two. The neighbors of any outside vertex within that block form an independent set in J, so the vertex contributes at most two such edges. The intact blocks contain at most 3g internal edges and at most 8 edges per block pair. Between intact and damaged blocks there are at most 8gb edges. Mantel bounds the edges on the 4b damaged vertices by 4b². Consequently
```
e(J) ≤ 3g+8 binom(g,2)+8gb+4b² = 4L²−g.
T_2+T_3 = e(J)−T_3 ≤ 4L²−L.
```
The key is to preserve information about which blocks were damaged: generic Mantel on all 4L vertices would lose the linear −L.

## 2. The leftover one-mark charge depends on whether a triangle remains

As in the [previous residual classification](https://github.com/eliottcassidy2000/math/blob/ff6680828e32bba4c8644a9dd94b4eabb694a2ef/research/erdos600_square_root_edge_packing_blowup_correction_erdos_20261214.md), if H=G−U is triangle-free it is one complete bipartite component plus isolates (possibly edgeless). Each marked vertex witnesses at most one H edge. Thus T₁≤4L and T₀=0, giving 12L²+9L.

If H contains a triangle abc then every further edge is a pendant spoke from that triangle: a cap-one graph has at most one contact per outside vertex to abc, and an edge disjoint from abc would force a P₄ or 2K₂ by the cited classification. All spokes attach to the **same** corner, since spokes at distinct corners give an induced P₄ with the edge between those corners. No old triangle edge of abc can be witnessed by U since it already has a page. Therefore a marked vertex witnessing an H edge must touch the one spoke corner a. The marked witnesses form an independent set: adjacent witnesses sharing a would create an extra page on their contact edge to a, which already carries a spoke triangle. Since each packed block has independence number two, T₁≤2L. With T₀=1 this proves the sharper bound.

## 3. Exact example and finite partial-blowup consequence

Take balanced K_(2L,2L) on U and partition each shore into L named pairs. Align the pairs in L four-vertex blocks and delete just one cross edge in each corresponding block. Each named block is now an induced P₄. Complete every retained U-edge to a triangle with its own fresh vertex. Add a disjoint triangle abc, then for each left-shore vertex u add a triangle on u,a,x_u with x_u new. The left shore is independent, so no extra triangle appears and every edge has exactly one page. The leftover is the triangle abc with all pendant leaves at a, plus isolates. It has no induced P₄ or 2K₂, so the packing is maximal. The total edge count is 3[(4L²−L)+2L+1], attaining the triangle-residual bound. This is sharpness for *some maximal packing*; it makes no claim about maximizing the packing on the example.

With the [four-vertex copy perturbation](https://github.com/eliottcassidy2000/math/blob/82fc58a7b169cbe16f10520ac62df39b007764be/research/erdos600_partial_blowup_positive_four_vertex_rounding_20261214.md), at dilation t=n/m∈[1,2], put δ=min(t−1,2−t). For e=F₁(m)>3 one obtains a correction of at least
```
δ² ceil((sqrt(81+48e)−9)/24) − 1/3
```
over t²e. This improves the leading elementary block constant by √2. It does not supersede the stronger asymptotic [cubic-trace discrepancy bound](https://github.com/eliottcassidy2000/math/blob/68f79cdacee14b8472397cb0597decadee07342e/research/erdos600_cap_one_cubic_trace_three_halves_blowup_bonus_20261214.md).

## Replay and archives

The replay verifies 154 cap-one labelled graphs of orders 3 through 6 with a deterministic greedy packing, plus the equality construction through L=5.
```js
function combinations(a,k,start=0,p=[]){
 if(!k)return [p];
 const out=[];for(let i=start;i<=a.length-k;i++)out.push(...combinations(a,k-1,i+1,[...p,a[i]]));
 return out;
}
function check(adj,known){
 const n=adj.length, X=Array.from({length:n},(_,i)=>i);
 let e=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(adj[i].has(j)){
  e++;
  let ct=0;for(const k of adj[i])if(adj[j].has(k))ct++;
  if(ct!==1)return false;
 }
 let H=X,L=0;
 const good=b=>{const d=b.map(i=>b.filter(j=>adj[i].has(j)).length).sort();
 return d.join()==="1,1,1,1"||d.join()==="1,1,2,2";};
 if(known){L=known.length;H=X.filter(x=>!known.flat().includes(x));
  H=H.filter(v=>H.some(w=>adj[v].has(w)));
  if(!known.every(good)||combinations(H,4).some(good))throw Error("not maximal");
 }else{
  while(true){const b=combinations(H,4).find(good);if(!b)break;L++;H=H.filter(x=>!b.includes(x));}
 }
 const tri=combinations(H,3).some(b=>b.every(i=>b.filter(j=>adj[i].has(j)).length===2));
 if(e>(tri?12*L*L+3*L+3:12*L*L+9*L))throw Error([n,e,L,tri]);
 return {e,L,tri};
}
const make=n=>Array.from({length:n},()=>new Set());
const add=(A,x,y)=>{A[x].add(y);A[y].add(x);};
let count=0;
for(let n=3;n<=6;n++){
 const V=Array.from({length:n},(_,i)=>i), P=combinations(V,2);
 for(let b=0;b<2**P.length;b++){
  const A=make(n);
  for(let i=0;i<P.length;i++)if((b>>i)&1)add(A,...P[i]);
  if(check(A))count++;
 }
}
for(let L=1;L<=5;L++){
 const A=make(4*L+(4*L*L-L)+2*L+3), mark=[];
 let a=4*L,b=a+1,c=a+2,w=a+3;
 const tri=(i,j,k)=>{add(A,i,j);add(A,i,k);add(A,j,k);};
 tri(a,b,c);
 for(let i=0;i<2*L;i++){
  tri(i,a,w++);
  for(let j=0;j<2*L;j++)if(!(i===j&&i%2===0))tri(i,2*L+j,w++);
 }
 for(let j=0;j<L;j++)mark.push([2*j,2*j+1,2*L+2*j,2*L+2*j+1]);
 const ans=check(A,mark);
 if(ans.e!==12*L*L+3*L+3||!ans.tri)throw Error(ans);
}
console.log(count);
```
- [Gcd-fiber compression](https://github.com/eliottcassidy2000/math/blob/1da4abafb8694d63ce39d7596211ecd7bd3b18fb/05-knowledge/results/session120_major_frontier_interfaces_20261030/lrc/LRC.md): distinguish which witnesses a compression removes, not just the number removed.
- [Ferrers rigidity of small-excess Busch seams](https://github.com/eliottcassidy2000/math/blob/bd8d2f237d366d5ba1c156d0607363efeedac5d4/05-knowledge/results/chanpak_ferrers_seams_20261115/README.md): a defect count can budget the exceptional blocks while the intact blocks enforce a common shape.
- [Two-axis saturation census](https://github.com/eliottcassidy2000/math/blob/27b0b0e62bf7ca34bcc732427276f61422f776fd/05-knowledge/results/riemann_two_saturated_axes_cycle_census_20261210.md): count interactions using the restrictions on both marked shores; here the untouched blocks charge the crossing edge budget separately from the damaged part.
