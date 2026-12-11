# The Pollock pentagon register: its icosahedral integral seam and exact arc queries

Scope. This starts with Euler's mod-11 register for labeled offsets of an exact nonpaired witness in the original Pollock bank: projective fifth-root addresses give the 24 labeled regular five-vertex tournaments. Riemann independently identified triangle-flip adjacency with the bipartite double of the icosahedron. Here we recover the spatial coordinates from the square of the signed tournament matrix, compute the integral defect of splitting them, and give a sharp information bound even without the spatial coordinates. These results do not assert the existence of an integral Pollock witness at a prescribed height.

## Signed square, one missing bit, and ramified geometry

Use clock labels F_5 (obtain clock order from multiplication by 3 on the fifth roots in F_11). Let S be skew with S_ij=+1 on steps +1,+2. Let E denote the 5-by-5 all-ones matrix. Direct convolution on the clock gives S²_ii=-4, S²_ij=-1 on differences ±1, and S²_ij=3 on differences ±2. Thus

    J = (S² + 5I - E)/2

has off-diagonal sign -1 on the pentagon and +1 on the pentagram, zero diagonal and row sum zero. If A is the pentagram adjacency matrix, J=2A+I-E. The identity A²=I-A+E gives J²=5I-E. Hence the marked six-axis matrix

    C = [[0, 1^t], [1, J]]

satisfies C²=5I. The positive semidefinite Gram matrix I+C/√5 has rank 3 and describes the six icosahedral axes. For the classical conference construction see [Greaves et al., Equiangular lines and the Lemmens–Seidel conjecture](https://arxiv.org/abs/1807.06249). One can also match the six pairs of opposite vertices directly in the coordinates (0,±1,±φ) and cyclic rotations: select a representative of each pair to make its inner product with a chosen representative positive. The five remaining representatives form a pentagonal ring, with inner products ±1/√5 according to whether they are ring neighbors.

The twelve possible labeled pentagons are exactly the twelve labeled J's and the fiber of J has size two: the two clock directions. Equivalently, a permutation preserves J precisely if it belongs to the dihedral group D_5 on the clock, whereas it preserves S precisely if it belongs to the rotations C_5. The other element in each fiber gives -S. Any single directed arc consequently recovers the entire 24-state address from J. This bit is different from Vandermonde permutation parity: reversal is an even clock reflection. Doubling the clock, an odd 4-cycle on its nonzero positions, exchanges J with -J.

Here is the integral construction. Put L=D_6={x∈Z^6 : Σx_i is even}. Then τ=(I+C)/2 acts integrally on L, and τ²=τ+I. In fact τx is integral iff Σx_i is even (every coordinate of (I+C)x reduces to that sum modulo 2); once integral its coordinate sum is 3x_∞+Σ_finite x_i and is even on L. So L is the largest τ-stable sublattice of Z^6. The smallest τ-stable extension of Z^6 is Z^6+Z(1,1,1,1,1,1)/2: τ applied to any coordinate basis vector forces the common half-coordinate, and the extension is stable by the row sums of C. Thus clearing the denominator at 2 and carrying the seam at 5 are different operations.

The rational orthogonal splitting of L uses V={ (0,x):Σx=0 } and its orthogonal W={(a,b,b,b,b,b)}. The intersections with L are A_4 and B={(a,b,b,b,b,b): a+b even}, respectively; both are τ-stable. This splitting is integral at every prime except 5. Precisely,

    L/(A_4 ⊕ B) ≅ F_5  by  x ↦ Σ_finite x_i mod 5.

The map is onto (for example, e_∞+e_0 maps to 1); its kernel has finite-coordinate mean b integral and subtracting (x_∞,b,b,b,b,b) leaves an element of A_4. This vector belongs to B because x_∞+5b is even. C induces zero on the seam because Σ_finite(Cx)_i=5x_∞, so τ induces 3 in F_5. In particular this is not an integral direct sum of the two naturally specified sublattices. On L the Smith invariants of C are (1,1,1,5,5,5): the cokernel is killed by 5 since C²=5I, and its order is 5³ by determinants. Thus the three integral golden blocks reduce to nilpotent chains of exact length two (rank=3 and square zero for C over F_5). The two distinct real eigenspaces do not descend as separate eigenlines there. This is an explicit finite model for gluing, not an absolute shtuka.

## How much oriented data without a Gram matrix?

For *all* regular tournaments on n=2m+1 labeled vertices, a fixed arc bank distinguishes every tournament if and only if its unread undirected edges form a forest. If two equal-score tournaments agree on all read arcs, their differing arcs, oriented as in the first tournament, have indegree equal to outdegree at each vertex. A nonempty difference contains a directed cycle. Conversely any cycle of length r≥3 on the unread edges is directed in some regular tournament: use the regular cyclic tournament on Z/n with steps 1,…,m and place the cycle at successive residues with positive jumps in [1,m] summing to n. Such jumps exist since r≤n≤rm (also for n=3). Relabel the assigned vertices to realize the prescribed cycle. Reversing it preserves every score. Thus the exact minimum fixed bank is binom(n,2)-n+1 for odd n≥3, and the optimal banks are precisely complements of spanning trees.

At n=5 every regular tournament is isomorphic to the clock above: choosing a vertex, order its two out-neighbors by their mutual arc and order its two in-neighbors likewise. The cross directions are then forced by the scores (the first out-neighbor needs one win against the in-neighbors, the second wins against both, and the first in-neighbor already has its two wins). There are exactly 24 labeled possibilities. The sharp fixed budget is six arcs (125 optimal banks), while the sharp adaptive worst-case budget is five: query up to three arcs from a chosen vertex to find its two-out/two-in partition; then query the internal arc of each pair. Five are necessary since 2^4<24. In particular the same 24 states have three different optimal readouts: one arc after the marked Gram square, five adaptive bare arcs, or six fixed bare arcs.

## Exact finite replay (JavaScript)

```js
const assert = b => { if (!b) throw Error("failed"); };
function* perms(a) {
  if (!a.length) { yield []; return; }
  for (const v of a) for (const r of perms(a.filter(x=>x!==v))) yield [v,...r];
}
const arrows=new Set(), gram=new Map();
for(const r of perms([1,2,3,4])){
  const a=[0,...r];
  const S=a.map((x,i)=>a.map((y,j)=>i===j?0:[1,2].includes((y-x+5)%5)?1:-1));
  const J=S.map((row,i)=>row.map((_,j)=>(row.reduce((s,v,k)=>s+v*S[k][j],0)+5*(i===j)-1)/2));
  const C=[[0,1,1,1,1,1], ...J.map(row=>[1,...row])];
  assert(C.every((r,i)=>r.every((_,j)=>r.reduce((s,v,k)=>s+v*C[k][j],0)===5*(i===j))));
  let bits=0,k=0;
  for(let i=0;i<5;i++) for(let j=i+1;j<5;j++,k++) if(S[i][j]>0)bits|=1<<k;
  arrows.add(bits);
  const key=J.flat().join(",");
  if(gram.has(key)) assert((gram.get(key)^bits)===1023);
  gram.set(key,bits);
}
assert(arrows.size===24 && gram.size===12);
const totals=Array(11).fill(0);
for(let mask=0;mask<1024;mask++) if(new Set([...arrows].map(b=>b&mask)).size===24)
  totals[mask.toString(2).replaceAll("0","").length]++;
assert(totals.join()==="0,0,0,0,0,0,125,110,45,10,1");
```
