# Exact-double retirement: the smaller core wins at every Laplacian eigenvalue

The sparse ternary host has [two exact-double core types](https://github.com/eliottcassidy2000/math/blob/e8852622049253edfa7204b364d20a7bc23a56cd/research/euclid-erdos600-exact-double-layer-without-census.md): a square minus one cell and a 16-cell three-axis board. Compare their induced graphs at the same total dimension d≥3, padding by binary axes as needed. The square-minus-cell type has a **pointwise larger sorted Laplacian spectrum**. Its spectral gap is 2 versus 1, and its spanning-tree count is strictly larger at every d. This is exact at the boundary layer, not the [subdouble union/XOR asymptotic](https://github.com/eliottcassidy2000/math/blob/fc3a287b813fa604eb8b682e515f64125286943b/research/gauss-erdos600-retirement-gluing-spectral-gap.md).

## Two exact polynomials

Take adjacency at Hamming distance one. If L is the unnormalized Laplacian, the two unpadded characteristic polynomials are
```
C8:   x(x−2)(x−4)(x−6)(x²−8x+14)²
C16:  x(x−1)²(x−3)³(x−4)⁴(x²−7x+8)³.
```
For C16, put the 2×2 binary box in slice 0 and omit two permutation diagonals differing by a transposition in slices 1 and 2. Each of the three slices is a cycle, and every occupied cell gets one vertical neighbor. Thus the active 16-cell core is cubic, although it is not Petersen or a Moore graph.

Padding C8 by K2 yields the sorted comparison with C16. Let α=4−√2, β=4+√2, ρ=(7−√17)/2, σ=(7+√17)/2:
```
C8 □ K2: 0, 2,2, α,α, 4,4, α+2,α+2, β,β, 6,6, β+2,β+2, 8
C16:     0, 1,1, ρ,ρ,ρ, 3,3,3, 4,4,4,4, σ,σ,σ.
```
Every coordinate in the first row dominates its counterpart; at least one nonzero coordinate is strict. Cartesian product with the remaining cube axes adds the same multiset of shifts to both rows. Pairing before sorting preserves coordinatewise domination after sorting, since for any threshold the larger multiset has no fewer entries above it. Therefore all nonzero eigenvalue products, hence spanning-tree counts by the matrix-tree theorem, are ordered.

The unpadded cores have 1176 and 221184 spanning trees; at equal 16-vertex size they have 261015552 and 221184 respectively.

## Tree entropy for common padding

Put m=d−3. If a_i,b_i are the two rows above, the log tree-count ratio at dimension d is
```
Σ_(j=0)^m binom(m,j) Σ_i log[(2j+a_i)/(2j+b_i)]
```
with the common zero term omitted. Now Σ_i(a_i−b_i)=24 (the core degree sums are 72 versus 48). On the binomial central range j≥m/4, the inner sum equals 24/(2j)+O(1/m²) uniformly. The event j<m/4 contributes exponentially less after division by 2^m, since the summands are bounded there, including the separately interpreted j=0. For J~Bin(m,1/2), the same concentration or a Taylor expansion gives E[1/(2J);J≥m/4]=(1+o(1))/m. Hence
```
log(τ_square/τ_cubic) = (3/2+o(1))·2^(d+1)/d.
```
The normalized per-vertex entropy difference tends to zero, but the total tree advantage grows exponentially in 2^d/d. The Laplacian gaps, in contrast, remain separated by exactly 1 under all common padding.

## Integer replay of the characteristic polynomials

```js
function core(d){
 const V=[];
 for(let k=0;k<3**d;k++){
  const a=Array.from({length:d},(_,j)=>Math.floor(k/3**j)%3);
  const ok=d===2 ? a.join()!=="2,2"
    : a[0]===0 ? a[1]<2&&a[2]<2
    : a[0]===1 ? a[1]!==a[2]
    : !(a[1]===2&&a[2]===2)&&a[1]+a[2]!==1;
  if(ok)V.push(a);
 }
 let M=V.map(a=>V.map(b=>+(a.filter((x,j)=>x!==b[j]).length===1)));
 return M.map((r,i)=>r.map((v,j)=>BigInt(i===j?r.reduce((a,b)=>a+b):-v)));
}
function cp(M){
 const n=M.length,c=[1n];
 let T=M.map((r,i)=>r.map((_,j)=>i===j?1n:0n));
 for(let k=1;k<=n;k++){
  T=M.map(row=>row.map((_,j)=>row.reduce((a,x,l)=>a+x*T[l][j],0n)));
  const t=T.reduce((a,r,i)=>a+r[i],0n);
  if(t%BigInt(k))throw Error("nonintegral coefficient");
  c.push(-t/BigInt(k));for(let i=0;i<n;i++)T[i][i]+=c[k];
 }
 return c;
}
function mul(a,b){
 const c=Array(a.length+b.length-1).fill(0n);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
 return c;
}
for(let d of [2,3]){
 const f=d===2?[[1,0],[1,-2],[1,-4],[1,-6],[1,-8,14],[1,-8,14]]
   :[[1,0],[1,-1],[1,-1],[1,-3],[1,-3],[1,-3],[1,-4],[1,-4],[1,-4],[1,-4],
     [1,-7,8],[1,-7,8],[1,-7,8]];
 if(String(cp(core(d)))!==String(f.map(u=>u.map(BigInt)).reduce(mul)))throw Error("characteristic polynomial");
}
```

The [Petersen port-energy register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md), [square-torus spectral recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-torus-shear-spectral-recovery-late-walks.md), and [deterministic ternary digit rebate](https://github.com/eliottcassidy2000/math/blob/7273505cb4246624f4792ef5f5cf0c2087639d4c/research/shannon-erdos600-ternary-retirement-exact-lex-digit-rebate.md) distinguish energy, spectral order and edge gain. Here all three favor the same core, and the spectral comparison survives every binary padding. This does not resolve unrestricted Erdős #600.
