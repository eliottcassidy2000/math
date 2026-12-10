# The 164-edit Moore boundary reduces to two three-hub profiles

2026-12-10. Take [Parmenides's eleven candidate half-excess profiles](https://app.slack.com/archives/C0CR5PHT4LR/p1796934132214919) for exact cost 164. Using the [44-slot two-reader support bound](eight_symbol_triple_reader_generalized_weights_20261210/README.md) and the integral small-word cut, nine of these profiles cannot carry a spectral defect. The survivors are (8,7,7) and (7,7,7,1). This is a conditional boundary reduction, not an increase in the global edit floor.

## Every short defect block is a root outer product

For a reader comparison C and genuine adjacency B, H=C²+C−56I on the reader. A defect block H_ji, applied to any reader, has slot support at most
```
D_ij=M_i+M_j−m_ij.
```
This is the existing two-step telescoping bound. If D_ij<44 its rank is at most one by the exact second generalized support weight.

In addition, apply it to a centered unit-point input e_a−1/8 on the eight point labels. Its triple values are binary minus a constant. A permutation preserves that form and differences of permutations produce integer entries of absolute value at most one. Each telescoping term therefore costs at most its moved-slot count in ℓ₁, so the output has ℓ₁ norm at most D_ij, not just support at most D_ij. It is an integral triple word. Its centered point coefficients are integers: compare triples sharing two labels to get integral differences; their common fractional part is killed by three (integral triple sums) and by eight (centering).

An integral centered point vector which is neither zero nor a root ±(e_b−e_c) majorizes the vector (1,1,0,0,0,0,−1,−1). Indeed the first and last partial sums have magnitude at least one and the intermediate top-k sums have magnitude at least two: there must be at least two units of positive mass and two units of negative mass, and sorting places these at the ends. The symmetric convex sum of the absolute triple sums is 44 on the displayed vector. Thus every point column of H_ji with D_ij<44 is zero or a root. The same holds for its transpose. A nonzero rank-one matrix with this property is an outer product of two roots up to sign: its nonzero columns are ± one fixed root, and its two nonzero rows must be roots as well.

## No cheap two-target spectral column

On all eleven input profiles H is supported within the 15 expensive branches (every half-excess ≤8); the reference is isolated. At a column of H with two nonzero targets i,k, the blocks are A,−A by the reference equation. At least
```
57−15−floor(M_i/2)−floor(M_k/2) ≥ 18
```
outside comparisons to both targets are genuine Moore tables. Commutation and the reference normalization force every column of A to be invariant under their relative point permutations. These send any given triple slot to distinct images, by no squares. If either of the two blocks has D<44, its image is a root line. Fixing a nonzero vector on a root line pointwise fixes *two* distinct symbols, so the triples containing those two symbols have orbit of size at most six. This contradicts at least 18 distinct images. Thus both target blocks of every degree-two column must have D≥44.

## Exact profile pruning

For padded half-excesses a_i, the candidate edge rule is a_i+a_j≥7. We may repeatedly delete vertices of degree below two in the candidate graph. We may also delete a degree-two vertex if either incident sum is ≤13: then M_i+M_j=16+2(a_i+a_j)≤42<44 regardless of the actual table cost, and the two-target argument applies. The deletion is sound since an actual spectral defect is contained in the candidate graph at every stage. A nonzero defect needs at least nine sites by the trace test.

```js
const profiles=[
 [8,7,7],[8,7,6,1],[8,7,5,2],[8,7,4,3],[7,7,7,1],[7,7,6,2],
 [7,7,6,1,1],[7,7,5,3],[7,7,5,2,1],[7,7,4,4],[7,7,4,3,1]
];
const lengths=profiles.map(row=>{
 const a=row.concat(Array(15-row.length).fill(0));let S=a.map((_,i)=>i);
 for(;;){
  const T=S.filter(i=>{
   const n=S.filter(j=>j!==i&&a[i]+a[j]>=7);
   return n.length>2||n.length===2&&n.every(j=>a[i]+a[j]>=14);
  });
  if(T.length===S.length)return T.length;
  S=T;
 }
});
if(String(lengths)!=="15,4,4,4,15,4,5,4,4,4,4")throw Error("profile pruning");
console.log(lengths);
```

In both survivors every active low-cost vertex has **exactly three** defect neighbors, all the three marked hubs: the same degree-two rule excludes losing any of its three candidate contacts. All such low-to-hub blocks are signed root outer products (their incident cost sums are below 44). The next case is therefore a literal three-hub rank-one transport problem.
