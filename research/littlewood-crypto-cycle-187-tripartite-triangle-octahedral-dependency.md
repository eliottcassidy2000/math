# 187 — Triangle marginal dependence begins at the octahedron

Cycle 5/223, 2026-12-23. [Pinned source 187](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000187-3sum-worst-to-average). Read intro, statement and triangle-counting overview, focusing on the mathematical tripartite random-weight model; reduction/technical algorithm sections not examined. The source discusses complexity and cryptographic conjectures; this session is only finite incidence geometry, not a faster weighted-triangle-finding or decoding algorithm and not an attack.

## 1. Exact dependence module

On three parts X,Y,Z of sizes a,b,c, independently uniform field labels are assigned to each cross-part edge. Let T_ijk be the sum of its three labels. Linear dependencies of the T forms correspond exactly to arrays u_ijk satisfying every two-index marginal sum zero:

    Σ_i u_ijk=Σ_j u_ijk=Σ_k u_ijk=0.

The coefficient of each edge is exactly the respective marginal. Write E_X for the kernel of summation on F_q^X, and similarly. The dependency space is E_X tensor E_Y tensor E_Z, of dimension (a-1)(b-1)(c-1). To see this choose a base vector of sum one in each factor, split off its one-dimensional span, and impose each summation; only the all-kernel tensor survives. Equivalently a basis consists of the signed 2x2x2 boxes with one fixed base site per axis and one other site. This is a precise row/column/third-axis counterpart to the old two-board tournament tiling.

## 2. Minimum dependence and exact seven-wise law

In d axes, a nonzero tensor with every line marginal zero has support >=2^d. Slice on one axis: at least two slices are nonzero, and by induction each has >=2^(d-1) sites. Equality forces exactly two slices, opposite coefficient arrays, each an equality case. The d=1 case is two coefficients summing to zero. Hence every equality case is a 2x...x2 product box of alternating signs, times a nonzero scalar.

For d=3 every family of <=7 distinct triangle forms is independent, and an eight-form family is dependent iff it is exactly a 2x2x2 box. The geometric support is the eight triangular faces of K_(2,2,2), an octahedron. On that set rank=7, and the dependency space is one-dimensional by the same slicing proof.

As a mathematical check of the random-label model, let N=abc and Z0 be the number of zero triangle sums. The first seven factorial moments are exactly those of Bin(N,1/q):

    E (Z0)_j=(N)_j q^-j, j<=7.

At eight the first discrepancy is

    E (Z0)_8=(N)_8 q^-8
      +8! C(a,2) C(b,2) C(c,2)(q^-7-q^-8).

This is a correlation count, not a search method. The statement is for independent field edge labels; actual primes and tournaments require additional joint-distribution constraints.

## 3. The next dependence: no 9, 10, or 11 support

General q: in dimension 2 line-marginal-zero arrays have minimum support4 and no support5. Indeed the support is bipartite with no degree-one vertex; five edges require at most two vertices on each shore, impossible. At support6 this graph is either an even six-cycle, K_(2,3), or K_(3,2). In the last two cases three nonzero entries sum zero along a row/column, possible exactly when q>2.

For a three-dimensional dependence: if it has exactly two nonzero slices, the slices are negatives and support size is twice a feasible 2D weight. If >=3 slices, size>=12. Therefore no support9,10,11; the next attainable support12 consists of:
- a product of a two-site axis and a length-six bipartite cycle on the other two axes, or
- for q>2, a product box with sides 3,2,2.

For the exactly-three-slice case, each slice must be a 2x2 rectangle. If two rectangles coincide then the third support must coincide to avoid any singleton cell; three nonzero coefficients add to zero, giving the 3x2x2 box. Otherwise each pair intersection has size at most two. Write z for number of cells common to all three, p for cells in exactly two. Since singleton cells impossible, 3z+2p=12 and sum of three pair intersection sizes equals 3z+p<=6. Thus z=0 and each pair intersection has size2. Two distinct 2x2 rectangles meet in two sites exactly when one coordinate pair is the same and the other overlaps in one element. Their symmetric-difference rectangle forces a common pair on one axis and three paired choices on the other, making the six-cycle product. The box contains an eight-site circuit, so is not a minimal dependent set; the six-cycle product is a circuit (its support kernel is one-dimensional). Thus the number of genuine twelve-site circuits is

    Σ over choice of two-site axis i  6 C(n_i,2) C(n_j,3) C(n_k,3).

This counts 54 on the 3x3x3 board (27 octahedra). There are no new minimal circuits of size 9..11: if any proper dependency existed on such a support, its full support would be one of the impossible weights.

## 4. Binary higher-dimensional extension

For binary tensors the same induction gives a gap from minimum2^d to second possible weight 3*2^(d-1), for d>=2. More precisely equality at that second weight must be a product of a six-cycle on two axes and two choices on every remaining axis. With two nonzero slices, apply induction on d-1; with three, they are three min-weight boxes and their XOR is zero. Two boxes then intersect in exactly half their cells, hence their coordinate pairs differ only on one axis, where they form overlapping two-element choices. This produces precisely the six-cycle on that axis and the slice axis. If some axes are too small to realize a six-cycle, the second weight may not occur. This is a support statement on all dependencies, not an assertion about minimum decoding cost for any actual system.

## 5. Exact 27-cell replay

Over F2 the 3x3x3 dependency space has dimension 8, NOT 27 independent choices. Enumerate its 256 arrays by the eight basis cubes. Full support histogram:
    0:1, 8:27, 12:54, 14:108, 16:54, 18:12.
This includes every dependency, not only circuits.

```js
let n=3,masks=[];
for(let i=0;i<n-1;i++)for(let j=0;j<n-1;j++)for(let k=0;k<n-1;k++){
 let m=0;for(let a of [i,n-1])for(let b of [j,n-1])for(let c of [k,n-1])m^=1<<(a*n*n+b*n+c);masks.push(m)
}
function pop(x){let k=0;while(x){x&=x-1;k++}return k}
let h={};
for(let z=0;z<1<<masks.length;z++){
 let w=0;for(let i=0;i<masks.length;i++)if(z>>i&1)w^=masks[i];
 h[pop(w)]=(h[pop(w)]||0)+1
}
console.log(h)
```

## 6. Archive joins and scope
- [Radix-four six-edge gluing](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/radix4_six_edge_gluing_20261209/README.md) retains four marked axes rather than a scalar sum; the octahedron here is an actual minimal support relation whose two-index marginals all vanish.
- [Prime cycle surfaces: ghost sphere](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/prime_cycle_surfaces_20261207/GHOST-SPHERE.md) considers a real matrix kernel retaining both rows, columns and diagonal sums before adding spherical quadratic directions. Our third-index kernel is a separate exact finite carrier, not a smooth-sphere result.
- [October difference diagonals and golden phase trees](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/difference_diagonals_golden_phase_recursion_20261004.md) emphasizes the endpoint information lost by scalar summing. The present tensor keeps pair labels, and pins the exact first disappearance threshold even under all seven-way marginals.
- Peer Riemann's fixed matching arc-freezing result from source207 exploited genuinely separate physical variables. Here an independent field-label model has exact seven-wise independence and first dependence at a named octahedron, suggesting why pairwise or fixed low-order independence by itself does not settle actual prime signs in Gilbreath.

No new worst-to-average reduction or cryptographic conclusion. Next: understand which named octahedral configurations survive when triangle labels are induced by actual tournaments rather than independent arbitrary field weights.
