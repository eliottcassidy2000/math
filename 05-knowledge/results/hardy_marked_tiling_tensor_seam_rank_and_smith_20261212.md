# Exact seam cost for multiplication in the marked two-tiling chart

A binary n×n matrix is encoded by the strict upper triangle and transposed strict lower triangle on two Hamilton-spine-marked tournaments of order n+1, together with n diagonal bits. This is the [paired-tiling dictionary](./paired_tilings_multiplication_wedge_20261209/README.md); its two tournaments are marked presentations, not arbitrary independent A000568 classes. The diagonal is not made of tournament loops.

The relevant operation in [OpenAI's coefficient-tensor source](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/LinearAlgebra/MatrixMultiplication/Tensor/ComplexMatrixTensor.lean) is the cyclic equality on the three port pairs (i,j),(j,k),(k,i), so contraction is exactly `sum_j A_ij B_jk`. Its [family 379 scope](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md) treats formal tensors, geometry and asymptotic circuit costs. We study a different, finite question: **after the four marked strict tiles of the two operands are known, how much of the missing diagonal seam does this contraction actually use?**

## 1. Binary seam graph and exact cost

Fix strict parts A0,B0 and write A=A0+diag(a), B=B0+diag(b). The off-diagonal correction to A0 B0 is
```
R_ij = (B0)_ij a_i + (A0)_ij b_j   (i≠j).
```
In particular both input tiles must use a common ordered middle interface. Under a simultaneous change of that interface, A goes to AS^(-1) and B to SB, preserving AB. Independent permutations do not cancel: the same independently unmarked elementary matrix E12 can instead be presented as E21, and E12 E12=0 while E12 E21=E11. This is the distinct alignment loss already isolated in [Cauchy's orientation analysis](./cauchy_matrix_tiling_equivariant_orientation_lift_20261212.md).

Over F₂ use a bipartite graph on tags a_i and b_j. When both coefficients of R_ij are one, put an edge; when only one is one, pin the corresponding endpoint. Keep isolated tags as vertices. In the kernel, joined bits are equal and pins are zero. Thus if c is the number of unpinned components (including isolated ones), the rank is **2n−c**. There are exactly 2^(2n−c) different off-diagonal products compatible with the strict tiles, each obtained from exactly 2^c diagonal pairs.

A joint summary of the two diagonal strings therefore needs and suffices with 2n−c bits, by cardinality and choosing a linear basis of the image. If instead each holder sends a separate fixed-length message, with both holders knowing A0,B0 but not the other's seam, the sharp total is the number of active tags: the nonzero rows of B0 plus the nonzero columns of A0. To see necessity, fix the other diagonal. Different active a tags change disjoint nonzero output rows, and different active b tags change disjoint nonzero columns. Sending the active bits attains the bound. The extra separate-message cost is one bit for each unpinned component containing an edge. For n≥2 this gap can reach n: take A0=B0 to be a derangement permutation matrix, so the graph is a matching of n unpinned two-tag components. This fixed-input summary problem is not an arithmetic circuit lower bound.

## 2. Integral signed refinement

Keep the same formula over the integers, now allowing every strict entry to be 0 or ±1. A two-term row gives an edge equation b_j=−(B0)_ij/(A0)_ij · a_i in the kernel, with gain ±1. A component is balanced if the product of gains around every cycle is +1. A spanning tree gives one free parameter after unimodular integral elimination (one Smith 1 per tree edge). Every non-tree edge contributes either zero or ±2 times that parameter, according to its cycle sign, and every pin contributes a unit equation for the parameter. Therefore each component contributes, beyond its tree factors:
- a Smith 1 if pinned;
- a Smith 2 if unpinned and unbalanced;
- no factor if unpinned and balanced.

This is an exact signed seam test rather than a trace or spectrum of an unmarked tournament. For n=3 take both strict matrices all +1 off-diagonal. The bipartite seam graph is a six-cycle. Negate a single strict entry in one operand. The unsigned supports and binary products are unchanged, while the signed correction acquires Smith form (1,1,1,1,1,2) instead of five 1s and one null direction. Thus a sign around one cycle of a shared integral overlap is real information, even though characteristic two cannot see it. For transport dictionaries this is a concrete test to keep; it does not give an absolute shtuka or geometric descent.

## 3. Why a third layer needs the diagonal again

The missing output diagonal is (A0 B0)_ii+a_i b_i. For the full product, any joint **linear** sketch valid for all tag choices has zero kernel: a constant translation by (u,v) changes the diagonal at i by a_i v_i+b_i u_i+u_i v_i, identically zero only if u_i=v_i=0. Likewise independent summaries for the full product must each retain all n tags, even if nonlinear, since one may fix the other tags to all ones. The full contraction cannot be represented in general by its strict output tiles with the diagonal erased: a right derangement permutation turns every diagonal difference in that output into a visible off-diagonal difference in the next contraction.

## Replay

Exhausts every pair of strict tiles and every pair of diagonal assignments at orders two and three, by direct binary multiplication rather than the formula for R. It checks 262,400 assignments in total and gives the full image sizes for each input pair.
```js
function check(n){
 const E=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)E.push([i,j]);
 const N=1<<E.length;let tests=0,sep=0,maxGap=0;
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){
  const M=Array.from({length:n},()=>Array(n).fill(0)),K=Array.from({length:n},()=>Array(n).fill(0));
  let C=Array.from({length:2*n},(_,i)=>i);const pins=[],act=new Set();
  E.forEach(([i,j],k)=>{const A=a>>k&1,B=b>>k&1;M[i][j]=A;K[i][j]=B;if(A)act.add(n+j);if(B)act.add(i);
   if(A&&B){const x=C[i],y=C[n+j];C=C.map(z=>z===y?x:z);}
   else if(A||B)pins.push(A?n+j:i);
  });
  const free=new Set(C);for(const i of pins)free.delete(C[i]);
  const seen=new Set();
  for(let d=0;d<1<<(2*n);d++){
   let R=0;E.forEach(([i,j],k)=>{let t=0;for(let s=0;s<n;s++)t^=(i===s?(d>>i&1):M[i][s])&(s===j?(d>>(n+j)&1):K[s][j]);R|=t<<k;});
   seen.add(R);tests++;
  }
  const rk=2*n-free.size;
  if(seen.size!==2**rk)throw Error('binary seam rank');
  const g=act.size-rk;maxGap=Math.max(maxGap,g);if(g)sep++;
 }
 return {n,tests,sep,maxGap};
}
console.log([check(2),check(3)]);
```
