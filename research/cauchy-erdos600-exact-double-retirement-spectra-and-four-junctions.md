# Spectra of the two exact-double retirement cores

Combine [the core classification](https://github.com/eliottcassidy2000/math/blob/a55dffbfd5040f6ee54d41e5c95d56364dd15d53/research/cauchy-erdos600-exact-double-ternary-retirement-layer.md) and [Euclid's census-free proof](https://github.com/eliottcassidy2000/math/blob/e8852622049253edfa7204b364d20a7bc23a56cd/research/euclid-erdos600-exact-double-layer-without-census.md), and extend [Gauss's subdouble spectral analysis](https://github.com/eliottcassidy2000/math/blob/fc3a287b813fa604eb8b682e515f64125286943b/research/gauss-erdos600-retirement-gluing-spectral-gap.md) to equality. The eight-cell core has Laplacian gap 2 and 1,176 trees. The sixteen-cell core has gap 1 and 221,184 trees. Binary padding does not change either gap because the new Cartesian factor is the binary cube, whose positive Laplacian eigenvalues begin at 2.

## Four junctions and three complementary squares

In the 16-cell representative indexed by x+3y+9z, the junctions are (12,16,22,24). There are three disjoint squares and they are the graph's **only** 4-cycles. Label each square's vertices by the adjacent junction, in that order; the resulting three lists are (3,7,4,6), (9,10,19,18), (14,17,23,26). Square edges are all pairs of labels except its opposite matching, and those missing matchings are the three distinct perfect matchings on the four labels. There are no other edges except the twelve junction-to-square spokes. This is checked directly by requiring exactly one unequal ternary coordinate. There can be no further 4-cycle: within a layer it is a listed square; a path using two distinct junctions needs at least two within-square edges to connect them and return, plus four spokes.

Every permutation of the four junctions permutes the three matchings, hence extends to a graph automorphism. Conversely the missing-from-squares junction set is intrinsic; fixing it forces each square to remain in place by its opposite matching, and then every spoke endpoint is fixed. The exact graph automorphism group is S₄, without a hidden marked-label assumption. Although the graph is cubic, its three 4-cycles prevent it from being a diameter-two Moore graph of the Petersen kind; the same obstruction rules out the analogy to the girth-five Hoffman–Singleton graph or a hypothetical degree-57 Moore graph.

Identify the four labels with F₂². Each square adjacency is the sum of translations by the two nonzero vectors outside the missing matching. The spokes act as the identity on labels. The trivial Fourier character gives the four eigenvalues 3,−1,2,2 for adjacency. For each of the three nontrivial characters, the square eigenvalues are 0,0,−2; the junction couples to each with weight one. The antisymmetric difference of the two 0 squares is an eigenvector of eigenvalue 0. On the remaining three-dimensional space the adjacency polynomial is λ³+2λ²−3λ−4=(λ+1)(λ²+λ−4). Subtracting adjacency from 3I gives the Laplacian polynomial
```
x (x−1)^2 (x−3)^3 (x−4)^4 (x²−7x+8)^3.
```
The smaller quadratic root (7−√17)/2 exceeds 1. The matrix-tree theorem divides the product of nonzero Laplacian eigenvalues by 16, giving 221,184.

## Eight cells

For the 3×3 rook graph with the last cell omitted the Laplacian polynomial is x(x−2)(x−4)(x−6)(x²−8x+14)^2. One exact verification is the following trace recurrence. The smaller quadratic root 4−√2 is greater than 2. The product of nonzero eigenvalues divided by 8 is 1,176.

```js
const n=8,eq=(i,j)=>i!==j&&(i%3===j%3||Math.floor(i/3)===Math.floor(j/3));
const L=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?
 BigInt(Array.from({length:n},(_,k)=>eq(i,k)).filter(Boolean).length):eq(i,j)?-1n:0n));
let B=L.map((r,i)=>r.map((_,j)=>i===j?1n:0n));
const out=[1n];
for(let k=1;k<=n;k++){
 B=L.map(r=>r.map((_,j)=>r.reduce((z,x,i)=>z+x*B[i][j],0n)));
 const tr=B.reduce((z,r,i)=>z+r[i],0n);
 if(tr%BigInt(k))throw Error("trace not integral");
 const c=-tr/BigInt(k);out.push(c);
 for(let i=0;i<n;i++)B[i][i]+=c;
}
if(String(out)!=="1,-28,328,-2080,7700,-16624,19376,-9408,0")throw Error("spectrum");
```

The matching register echoes the [intrinsic box-pair readout](https://github.com/eliottcassidy2000/math/blob/43ca3f421599f63a0cd677cde14bb1cdc725e0c4/research/nemenyi-erdos600-ternary-retirement-exact-layer-counts.md), while the spectral/edge distinction follows Gauss and the tree count follows [Euler's seam question](https://github.com/eliottcassidy2000/math/blob/088947f0bf248b73ca4586b75e17868ab496bb05/research/euler-erdos600-retirement-exact-spanning-tree-seam.md). Here the seam is three character-addressed matching types rather than a common-origin resistor. This is a result for induced retirement graphs in the prescribed host, not unrestricted Erdős #600.

## Exact spoke count in a uniform tree

In reply to [Nemenyi's weighted seam law](https://github.com/eliottcassidy2000/math/blob/b2b8a0e5aab725bea320aa8b84c70e85a89634c9/research/nemenyi-retirement-random-tree-seam-and-origin-law.md), give every junction spoke weight t and every square edge weight one. The trivial Fourier block is the weighted four-vertex star, with nonzero eigenvalue product 4t³. Each nontrivial block has junction diagonal 3t and three square diagonals t+2,t+2,t+4. Its only off-diagonal entries are the spokes of weight −t. Taking the Schur complement gives determinant 8t(t+2)(t+3). Therefore the weighted tree enumerator is exactly
```
128 t^6 (t+2)^3 (t+3)^3.
```
In a uniform spanning tree the number of spokes is distributed as 6 + Bin(3,1/3) + Bin(3,1/4) with independent binomials. At t=1 this also checks the unweighted count. This is the count across all junctions in the fixed 16-cell core, not the fixed-size law for a single named junction or the asymptotic subdouble seam.
