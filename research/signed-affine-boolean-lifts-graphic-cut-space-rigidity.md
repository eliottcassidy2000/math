# Support-preserving affine sign lifts are exactly graph cut-space cosets

The [signed path lift of the odd half-cube](https://github.com/eliottcassidy2000/math/blob/e8952b9d73f628a4fdd661e1f05bff7d8aa792b1/research/all-rank-odd-half-cube-signed-lift-path-boundary.md) is not just one useful construction: within **affine Boolean charts**, its path is forced. More generally, an affine binary family admits such a lift exactly when its direction code is the cut space of a graph.

Let C be a dimension-k subspace of F₂^n and b+C its translate. An affine sign lift here is a real affine map of the k-cube whose values all lie in {−1,0,1}^n and whose reductions mod 2 enumerate b+C. Reduction is the support map for these entries. The condition is on this exact chart class; it does not prohibit nonlinear sign assignments or larger-amplitude charts.

## Why the chart becomes a graph

The affine coefficient and constant of every row are integers, by evaluating the row at zero and at the unit input vectors. Its width on the cube is the sum of the absolute variable coefficients. Since the row range is contained in [−1,1], the width is at most two. Reduction mod 2 therefore depends on at most two input bits.

Make a graph on k input vertices and one ground vertex: a two-bit row joins its two vertices, a one-bit row joins its bit to ground, and a constant row is a loop at ground. Parallel edges are allowed and output coordinates label edges. The direction code is exactly the set of binary edge cut indicators, with ground held zero. Injectivity of the mod-2 chart implies connectedness, since flipping all bits in a component disjoint from ground leaves its edges unchanged. This is the standard reduced incidence representation of a [graphic matroid](https://www2.math.ethz.ch/EMIS/monographs/md/matroiddecompositionbook.pdf#page=35).

Conversely, take a connected graph with this cut code. On an edge uv away from ground use y_u−y_v if its affine offset is 0 and y_u+y_v−1 if the offset is 1. For a ground edge use y_u or 1−y_u; for a loop use the constant 0 or 1. All entries belong to {−1,0,1}, with the exact named support. This proves both directions.

## A primitive integral realization and its scope

Complement vertex bits so all affine offsets are zero on a chosen spanning tree. Those tree rows are signed differences and give a unit k-by-k linear minor by leaf elimination. If the translate is nontrivial (b∉C), some off-tree edge still has offset 1; its constant coefficient is +1 or −1. Together with the tree rows it gives a unit homogenized minor of size k+1. Thus the lift is a primitive integral copy of the affine Boolean cube in its intrinsic rank-(k+1) lattice. Pairing along one active bit gives exact margin 2^(k−1) over every field for k≥1. If b∈C, use the zero translate and compare on the rank-k primitive lattice instead. This is a statement about recovery of a fixed lattice, not preservation of a norm under that change of frame.

## Rigidity for one parity check, and an obstruction with more

For the all-odd family in n coordinates, k=n−1. The graph is connected with n vertices and n edges. Sum of the binary output coordinates has zero linear part, so every vertex has even degree. Thus it is a single cycle (two parallel edges for n=2). Breaking the cycle at ground gives a path of input variables. Complementing bits along that path and multiplying output rows by signs normalizes each internal row to a difference. The two endpoint rows must then have opposite affine offsets by oddness, yielding y_1 and 1−y_(n−1), up to reversing or complementing the path. This recovers the published lift and proves uniqueness up to reordering, sign changes, and cube symmetries. At n=1 the single signed constant is the trivial case.

For a single parity check supported only on some outputs, the same graph has one cycle, and **precisely** the checked edges lie on it (the unique binary dependence); remaining output edges are attached trees. Multiple overlapping parity relations work in this chart class only if they are the cycle relations of one common graph, not if one simply chooses separate paths.

The rank-three binary simplex family on seven output coordinates exhibits the first counting obstruction: its coordinates are the seven distinct nonzero linear forms on F₂³. Any four-vertex graph offers only six distinct nonzero cut-coordinate forms. No translate of this family has a support-preserving affine signed cube chart, even if the columns are freely relabeled (the reduction of an affine chart is automatically an affine parametrization of the same coset). This does not rule out an integral recovery bank with some other sign or coordinate construction.

## Replay of the small odd-chart support census

The checks count ordered coordinate families on fixed input labels for n=2,3,4,5. Every full-rank family with zero sum has degree two everywhere, as predicted.

```js
function count(d){
 const E=[0];for(let i=0;i<d-1;i++){E.push(1<<i);for(let j=0;j<i;j++)E.push((1<<i)|(1<<j));}
 let good=0;
 function visit(L,x){
  if(L.length===d){
   if(x)return;
   const W=L.reduce((S,y)=>new Set([...S,...[...S].map(z=>z^y)]),new Set([0]));
   if(W.size!==1<<(d-1))return;
   const degree=Array(d).fill(0);
   for(const y of L){if(!y)throw Error("unexpected loop");let c=0;for(let i=0;i<d-1;i++)if(y>>i&1){degree[i]++;c++;}if(c===1)degree[d-1]++;}
   if(degree.some(a=>a!==2))throw Error("not a cycle");good++;return;
  }
  for(const y of E)visit([...L,y],x^y);
 }
 visit([],0);return good;
}
if(String([2,3,4,5].map(count))!=="1,6,72,1440")throw Error("cycle census");
```
