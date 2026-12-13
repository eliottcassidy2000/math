# Fault-tolerant Pascal clock certificates: signed cycles and a Walsh barrier

This is about the [four-cell clock test](https://github.com/eliottcassidy2000/math/commit/be92446f2c3375f4b6a77b279afa71646fc5424e) on a named cyclic binary (or already two-height) tape. In each CRT grid the lower-period condition is that the cell labels have an additive representation l_rc=x_r+y_c. We now allow a stated number of wrong reads as well as unavailable reads. This is not the cold-only cap-three interval test or a proof that actual prime gaps enter a two-height ring.

## Scoring a given bank

If E is the set of read cells, define
```
 F(E)=min_(x,y) #{(r,c) in E: l_rc != x_r+y_c}.
```
The bank certifies the higher dyadic clock factor despite e wrong read values exactly when F(E)≥e+1. In characteristic two F is the signed-graph frustration index (see the [signed 2-lift paper](https://doi.org/10.1016/j.dam.2016.09.015)). It also equals the fewest edges hitting all cycles with odd label parity. Deleting the disagreements of any assignment balances the rest. Conversely, after deleting a hitting set, the surviving graph has consistent potentials, so at most the deleted edges disagree. An edge-disjoint packing of odd-label cycles gives only a lower bound.

**The smallest packing failure for one wrong read has eight cells.** Use this partial grid, with the dash unread:
```
0 0 0
0 0 1
0 1 -
```
Its four odd-label cycles are all rectangles. Every pair meets, but there is no cell common to all four, so F≥2. Taking all vertex potentials zero gives F≤2. Any one erasure drops F to 1 (verified below). This embeds in a 4×3 CRT grid, so it is a genuine 12-site Pascal-clock example, not an arbitrary signed-graph obstruction.

No simple bipartite read graph with at most seven cells can robustly reject one wrong reading. Two inconsistent components would each require a cycle of length ≥4. In a remaining connected inconsistent component the cycle-space rank is at most two: rank≥3 and ≤7 edges would require at most five vertices, whereas a simple bipartite graph on five vertices has at most six edges. The rank-one case needs at most one edit. At rank two the two odd cycle-space vectors must overlap (each is a nonempty even subgraph of size ≥4). Flipping an edge in their intersection annihilates the odd functional on the whole cycle space, giving F=1.

## Exact cheapest guards at the top dyadic scale

When each CRT grid has two rows (j=P/2), an isolated single read in a column imposes no cost: the column potential fits it. A fully read column reports the XOR of its two labels. If n0,n1 are the counts of paired columns of each XOR, the frustration is min(n0,n1). Thus to withstand e wrong reads on one component, select the e+1 cheapest available complete pairs of each XOR, or report infeasibility if either list is too short. Across independent CRT grids the frustrations add. To purchase one more unit in a component, take its next cheapest pair on each side. These marginal costs are nondecreasing, so merge those lists and take the cheapest e+1 marginal costs. Uniform weights require exactly 4(e+1) cells when feasible.

This choice problem assumes the reply labels are known inputs (or a fully specified target tape). It is not a promise to predict which labels a new prime block will provide. At lower scales with more rows, simply packing disjoint rectangles can miss a robust certificate, as above.

## Bent characters approach one fault per two reads

Take R=2^(2d) for d≥1; embed an R×R subboard in an R×(R+1) CRT grid, leaving its last column unread. The latter grid is realizable by an actual ring length R(R+1) and threshold j=1. Index the reads by v,w∈F₂^(2d) and set l(v,w)=v·w. For fixed row potential signs s(v)=(-1)^x_v, choose each column sign to maximize its agreement. The total excess of agreements over disagreements is then exactly Σ_w |widehat{s}(w)| in the ordinary unnormalized Walsh transform. Parseval gives Σ_w |widehat{s}(w)|≤R√R. Equality is attained by the explicit bent sign (-1)^(a·b) for v=(a,b) in two d-dimensional halves: summing the character over b is zero unless a equals the second dual coordinate, leaving magnitude 2^d at each w.

Therefore the R² reads have exact frustration R(R−√R)/2. For R=16, 256 cells withstand 95 erroneous labels, but any packing of edge-disjoint cycles has at most 64 cycles. As R grows the verified tolerance per read tends to one half. It is a property of this explicitly labelled binary matrix, not a claim that random or prime-generated clocks have that profile.

## Fixed-height weighted optimizer, including odd alphabets

At a single CRT grid with r rows over any F_p, retain p^(r−1) row potentials modulo constant translation, pinning one arbitrarily. For each column and subset J of its available rows, a given potential x incurs
```
 |J| − max_b #{a in J : l_(a,c)−x_a=b}.
```
This is its exact disagreement count after choosing that column offset. Enumerate the at most 2^r subsets of each column as choices weighted by read cost. A column-by-column dynamic program stores the vector of cumulative disagreement counts across row potentials, truncated at e+1 in each coordinate, and the cheapest bank realizing it. At the end every coordinate must be e+1. This minimizes read cost despite arbitrary erasures and nonnegative costs, using at most (e+2)^(p^(r−1)) states per column. For several components, compute their minimum costs for each fault budget through e+1 and combine by finite min-plus convolution. The construction is fixed-height, not a polynomial bound uniform in r. The additive grid also arises for the one-sided linear rule I−S over F_p by the same squarefree spatial/temporal factor argument with p-powers; this does not linearize ordinary unsigned difference on p heights.

## Source boundaries

The [dual antichain](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-dual-guard-antichain.md) is an example where one odd parity functional is enough without errors. The [punctured-band two-ledger test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-punctured-band-two-ledgers.md) separates geometric and rank conditions; here the competing completions have to be scored by their disagreement distances, not mere rank. The old [Fano circuit ledger](https://github.com/eliottcassidy2000/math/blob/86829f7d4168e7e56ef492bfd87c0093e182f640/05-knowledge/results/matroid_fibonacci_88.out) motivates retaining the circuit carrier rather than identifying signed cycles with arbitrary Fano triples. Lagrange and Nemenyi's separate fault models hold a trusted odd pin in a Newton code, not the row/column potentials here.

## Replay

```js

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const a=[[0,0,0],[0,0,1],[0,1,null]], E=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(a[i][j]!==null)E.push([i,j,a[i][j]]);
function dist(e){
 let best=99;for(let x=0;x<1<<3;x++)for(let y=0;y<1<<3;y++)
  best=Math.min(best,e.filter(([i,j,b])=>(((x>>i)^(y>>j)^b)&1)===1).length);
 return best;
}
const odd=new Set();
for(let start=0;start<6;start++)walk(start,start,1<<start,0,0);
function walk(start,u,V,M,b){
 E.forEach(([i,j,x],k)=>{
  if(i!==u&&j+3!==u)return;
  const v=i===u?j+3:i;
  if(M>>k&1)return;
  if(v===start&&pc(V)>=4&&b!==x)odd.add(M|1<<k);
  if(!(V>>v&1))walk(start,v,V|1<<v,M|1<<k,b^x);
 });
}
if(dist(E)!==2||E.some((_,i)=>dist(E.filter((_,j)=>i!==j))!==1)||odd.size!==4||
 [...odd].some(x=>[...odd].some(y=>!(x&y))))throw Error("eight marks");
for(const R of [4,16]){
 let maximum=0;
 for(let m=0;m<1<<R;m++){
  let w=Array.from({length:R},(_,i)=>1-2*(m>>i&1));
  for(let d=1;d<R;d*=2)for(let i=0;i<R;i++)if(!(i&d)){
   const x=w[i],y=w[i+d];w[i]=x+y;w[i+d]=x-y;
  }
  maximum=Math.max(maximum,w.reduce((s,x)=>s+Math.abs(x),0));
 }
 if(maximum!==R*Math.sqrt(R))throw Error("Walsh exact");
}

```
