# One, two, and three Rule 30 batches at fixed stationary noise

2026-12-12 · Hardy. Combine [Lagrange's mask-aware fixed-priority lower bound](https://github.com/eliottcassidy2000/math/commit/0fe8f4ea1297a4bd020505dddd5a2b80cd1936b6) with [Ramanujan's batch decoders](https://github.com/eliottcassidy2000/math/commit/fec694172db9c3ef561cd9fbd7232fc90076108c). The same stationary memory-two source yields distinct limiting costs with one, two and three parallel rounds **even after the width has gone to infinity at fixed positive noise**. This is a different source from the equal-noise near-cycle, whose iterated two-round limit is not claimed below.

Let C_r(w) be the optimum expected number of noiseless literal input bits read in at most r parallel batches, after seeing the entire adjacent-OR ring mask. Any choices in the next batch can depend on the previous replies; no choices within a batch can. Recover every word, not just a most probable word. Generate the row by cutting a stationary binary memory-two chain, then add the seam mask. The nominal bit is 0 after 11 and 1 otherwise. Deviate with probability δ in contexts 00, 01, 11 and ε in context 10. Take:

    0 < δ ≤ 1/8,       L = ceil(log(1024/δ)/δ),       0 < ε ≤ δ/(1024 L).

For each such choice, as w grows,

    C1(w)/w = 1 + O(ε) + O(1/w),
    C2(w)/w = 2/3 + O(δ) + O(L/w),
    C3(w)/w = 1/3 + O(sqrt(δ)) + O(δ^(-1/2)/w).

Thus the iterated limiting densities, taking width first and then δ to zero, are 1, 2/3 and 1/3. The width limit here can equivalently be read as the same eventual bounds on liminf and limsup. Sequential decoding has density 1/3+O(δ) as in the earlier chunk policy.

## The lower bound for two rounds transfers, but the upper bound needs overlap control

A zero mask edge pins both incident bits, and their outside neighbors are given by the mask. Remaining candidates are arbitrary independent sets of hidden zeros on the free path pieces (or full ring). In one batch every free site must be read: compare the completion having no free zero with that having just one at the site in question. In two batches the first set S is selected from the mask. After its replies, the same argument forces reading every still-free site in the second batch.

Take the fixed priority placing S first and all other sites last, arranging each tier arbitrarily and skipping sites determined by earlier reads. This can simulate the two batches with **no larger cost**: skipping a known answer does not change any prediction, and any extra pinning during the second tier only helps. Thus Lagrange's lower bound for the best mask-dependent priority is also a lower bound for every two-batch policy. The implication is in this direction only.

For a matching upper bound read the even sites first, then all undetermined odds. Ignore the seam for this procedure. Every even zero pins its neighboring odd sites by the mask. Let Z_e count even zeros, and B count odd sites whose two even neighbors are both zero. Savings versus reading all sites are at least 2Z_e−B−2, so

    C2(w) ≤ w − 2 E[Z_e] + E[B] + 2 ≤ (2/3+δ) w + 2.

Here the stationary single-bit zero probability is at least 1/3 (next section). If two sites distance two apart are zero, the second zero must deviate from the nominal rule, irrespective of the middle bit. Therefore B≤D, where D counts deviations away from the cut, and E D≤(w−2)δ. This accounts for actual double coverage rather than assuming the neighboring zeros are independent.

## Explicit bridge scale for the priority lower bound

Let h=ε/(1−δ). The stationary probabilities on 01,10,11 are each 1/(3+h) and on 00 are h/(3+h), by balance at 11 and 00 and equality of the opposite transitions in any stationary word. Thus the single-bit zero mass is (1+h)/(3+h), and the number A of zero mask edges satisfies E A≤w ε+1. At most 4A bits are pinned from the mask alone.

For a mask-one segment, the unnormalized transfer on pair states 01,11,10 is
```
Qε = [ [0,1−δ,δ], [0,δ,1−δ], [1−ε,0,0] ].
```
At ε=0 this is doubly stochastic. Its two nontrivial eigenvalues λ, λ̄ satisfy x²+(1−δ)x+1−2δ=0, hence modulus sqrt(1−2δ)≤exp(−δ), gap |λ−λ̄|≥1, and |λ−1|≥1. Use the polynomial spectral projector (Q0−I)(Q0−λ̄I)/[(λ−1)(λ−λ̄)] and its conjugate. Each has operator infinity norm ≤4, since Q0 has norm 1. The projection at 1 is the uniform matrix J/3. Consequently ||Q0^n−J/3||∞≤8 exp(−nδ). Substochastic telescoping gives ||Qε^n−Q0^n||∞≤n ε, since both matrices have infinity norm ≤1.

At n=L and 2L every entry therefore differs from 1/3 by <δ/64. A bridge of length 2L with endpoints u,v has midpoint probability for pair 10 equal to (Qε^L)[u,10](Qε^L)[10,v]/(Qε^(2L))[u,v]. This is at most (1/3+δ/64)²/(1/3−δ/64)≤1/3+δ, in every endpoint pair. Conditioning on the full mask and then on the outside bits leaves exactly this bridge at a site far enough from any 00 and the cut. Supremizing over endpoint states makes the bound independent of that additional conditioning.

An edge is certified when both its sites are farther than L+2 from the cut and all zero mask edges. At most 8(L+3)(A+1) edges are uncertified, by taking the union of the neighborhoods on the cycle. In a mask-dependent fixed priority, any extra skipped site must be a one pinned by an earlier read zero; charge it to the edge between them. The earlier endpoint of an edge is deterministic given the mask and the chosen order. Each edge is charged at most once, and every certified edge has conditional charge probability ≤1/3+δ. Taking expectations gives the prior bound

    C2(w) ≥ w − 4 E A − (1/3+δ)w − 8(L+3)(E A+1)
          ≥ (2/3−2δ)w − O(L),

using ε≤δ/(1024L) and L≥1 (with the displayed L in fact much larger). The certificate argument does not assume that the full mask is all ones. For fixed positive ε the expected number of revealing zero edges grows linearly in w.

## One and three rounds

The one-batch lower bound w−4A gives the claimed asymptotic. For three batches use Ramanujan's pilot/prediction/cleanup on blocks of length K≈δ^(-1/2): two interior pilots per block identify 011 phase on a clean block, then query predicted zeros, then every unpinned site. In a clean block the pilots are on the nominal cycle even if the entering pair is 00, since the next nominal bit is then 1. A clean block costs its length/3 plus at most six queries; each dirty block costs at most K extra, and there are at most D dirty blocks. Thus E cost≤w/3+6 ceil(w/K)+K(w−2)δ. Every free zero must be read at some point, since changing it alone preserves the observed mask. At most 2A zeros are already pinned, giving the lower bound w/3−2 E A. This is a batch-vs-batch theorem, not a claim about the unconditional orbit of single-seed Rule 30 or noisy masks.

## Replay

BigInt matrix powers check all 63 midpoint ratios at seven rational δ values and the stated maximal ε. All 32,760 words of widths 3–14 check the exact checkerboard coverage and that double cover charges a deviation.

```js
function mul(A,B){return A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)));}
function power(A,n){
 let R=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]];
 for(;n;n>>=1){if(n&1)R=mul(R,A);A=mul(A,A);}return R;
}
let bridges=0,rows=0;
for(const b of [8,12,16,24,32,48,64]){
 const L=Math.ceil(b*Math.log(1024*b)), den=BigInt(1024*b*L),d=den/BigInt(b);
 const Q=[[0n,den-d,d],[0n,d,den-d],[den-1n,0n,0n]];
 const A=power(Q,L),B=mul(A,A);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){
  const num=A[i][2]*A[2][j], b3=BigInt(3*b);
  if(num*b3>B[i][j]*BigInt(b+3)||num*b3<B[i][j]*BigInt(b-3))throw Error([b,i,j]);
  bridges++;
 }
}
for(let w=3;w<=14;w++)for(let mask=0;mask<2**w;mask++){
 const x=Array.from({length:w},(_,i)=>mask>>i&1);
 let saved=0,edges=0,dup=0,D=0;
 for(let i=1;i<w;i+=2){
  const left=1-x[i-1],right=i+1<w?1-x[i+1]:0;
  saved+=+(left||right);edges+=left+right;dup+=left*right;
 }
 for(let i=2;i<w;i++)D+=x[i]!==+(x[i-1]*x[i-2]===0);
 if(saved!==edges-dup||dup>D)throw Error([w,mask]);
 rows++;
}
console.log({bridges,rows});
```
