# Exact Catalan edge-loss transfer across cactus cycles

The [forest residue shortest path](https://github.com/eliottcassidy2000/abstract-structures/blob/bea2567389e54694adc50c5adcb4910f1ec457a1/abstract-concepts/catalan-actual-edge-loss-bridge-transfer.md) prices actual edge loss rather than the number of marked charts. The same method extends to **every bipartite cactus**, allowing loss on the cycle edges themselves. An **odd unicyclic** shore has a simpler one-register formula: its chart labels are all independent, even on the cycle. The difference comes from closing the alternating sign around the loop. Results are in the shared-width chart model with given local loss table, not unrestricted Erdős #600.

Let p=2k+1 be the odd Catalan modulus. Assume the local loss ℓ(t) on a chart labelled t is nonnegative, subadditive on Z/p and ℓ(0)=0. For vertex residues r_v, the chart label of uv is t_uv=r_u+r_v and the mass is W=sum r_v mod p. The transfer formulas allow separate subadditive tables per edge; the worked loss values below use a common table. They concern the eventual chart regime in which residue assignments lift to actual widths.

## Bipartite cactus: each cycle has a mass register and one closure register

Delete one edge from each cycle and root the resulting spanning forest. In each component take bipartition signs ε_v and write s_v=ε_v r_v. Along tree edge e from u to v, the increment is ε_v t_e. Let χ(S)=Σ_(v in S) ε_v, and let S_e be the child subtree. The total mass is
```
W = sum_C χ(C) s_root(C) + sum_e ε_child(e) χ(S_e) t_e.
```
Thus root choices reduce the imposed mass to W mod q, with q=gcd(p,χ(C) for all components). A deleted cycle edge has no contribution to this mass formula, but its label is constrained by adding the increments along the tree path joining its endpoints. In a cactus, these cycle constraints have disjoint edge sets: each cycle is its own block even when two cycles share a vertex. The other blocks are single bridges. Every set of block labels satisfying the cycle closures lifts to actual vertex residues by walking the spanning forest.

For each cycle block compute a cost table F_C(w) for contributed mass w mod q. A two-register min-plus table, with registers (mass mod q, circulation mod p), does it: process each cycle edge with all its p possible labels; the chosen spanning-tree edges have mass coefficient ε_child χ(S_e), the chord has coefficient zero, and circulation uses the indicated signed cycle equation. Retain only final circulation zero. Single bridges give the earlier one-register table. The optimum is the min-plus convolution of these block tables at W mod q. Processing an edge takes O(q p²) operations, so the case q=p is O(p³) per edge; convolution adds O(q²) per block.

Every block table is subadditive: add two feasible label banks coordinatewise; their circulation registers still vanish, their masses add, and local costs do not increase beyond the sum. Consequently one can equivalently use a shortest path on Z/q with moves priced by the block tables. If a shortest path uses the same block twice, add those banks and pay no more. Some optimum uses at most q−1 nonzero-mass blocks. This does not require the real labelled graph to be a forest, only the closure constraints to separate by cycle.

## Odd unicycle: the chord determines the root instead of imposing closure

Choose the omitted edge e_* incident with root v0 of the unique odd cycle. In the spanning tree the other endpoint of e_* is at even distance, so both endpoints have sign +1. With P the tree path between them and χ the signed sum over the entire component,
```
t_* = 2 s_root + sum_(e in P) ε_child(e) t_e .
```
Since 2 is invertible mod p, every edge-label bank is valid and fixes the root. Substitute it into the mass formula. The coefficient of t_* is χ/2, and the tree-edge coefficient is
```
ε_child(e) · (χ(S_e) − (χ/2)·[e in P]).
```
Thus the forest's one-residue shortest-path algorithm applies to **all** edges, with these coefficients. No extra circulation register is needed on an odd unicycle. For a bare odd cycle all coefficients are 1/2; subadditivity collapses the answer to ℓ(2W), matching the [existing weighted chart calculation](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6).

For a tangible non-bare example, attach one leaf to a vertex of C₅. Root there and take the chord incident with that root. The signed charge of the whole graph is zero, so the chord has coefficient zero. With the remaining cycle traversed away from the root and the leaf edge last, the other coefficients are 0,1,0,1,1. All relevant moves then have coefficient 1, and one paid chart achieves minimum ℓ(W) by subadditivity, rather than ℓ(2W) on the bare cycle. The pendant attachment changes actual global residue transport even though the original odd cycle is still present.

This is the cycle-closure analogue of the [mixed wheel boundary graphs](https://github.com/eliottcassidy2000/abstract-structures/blob/77fdf573b72229979445324dd2251979e63f4268/abstract-concepts/window-boundary-graphs-mixed-moduli-periods.md): whether a cycle supplies an extra constraint or recovers a hidden register depends on its marked return, not just its presence. General nonbipartite blocks with several cycles need not separate in this way.

## Small checks

With the directed subadditive test table ℓ(t) equal to the least nonnegative representative of t, brute force gives the asserted odd-cycle and leaf sequences. Two squares joined by a bridge give 2ℓ(W) at modulus 3, agreeing with the balanced bipartite double-cover formula. This check does not assert that the directed test table is the realized Catalan table.

```js
function brute(n,E,p){
 const H=Array(p).fill(Infinity),a=[];
 function go(){
  if(a.length<n){for(let x=0;x<p;x++){a.push(x);go();a.pop();}return;}
  const s=a.reduce((x,y)=>x+y,0)%p;
  const fee=E.reduce((x,[u,v])=>x+(a[u]+a[v])%p,0);
  H[s]=Math.min(H[s],fee);
 }
 go();return H.join();
}
const C5=[[0,1],[1,2],[2,3],[3,4],[4,0]];
if(brute(5,C5,5)!=="0,2,4,1,3"||brute(6,[...C5,[0,5]],5)!=="0,1,2,3,4")
 throw Error("odd closure control");
const two=[[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[0,5]];
if(brute(8,two,3)!=="0,2,4")throw Error("bipartite cactus control");
```