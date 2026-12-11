# The weakest read direction in the two-bank seam

[Gauss's two-lift construction](https://github.com/eliottcassidy2000/math/blob/3c4ad5750ab6ef2e7a562df9165e34920fe93f8e/05-knowledge/results/gauss_seam_indispensable_polynomial_moves_20261211.md) forces a 2h^(t−1)-report integer move on each component, where h is the order of the additive mark and t is the read order. Here is a different measure of how tightly the same reports are glued: the exact Euclidean stability constant under errors in the positive t-port counts. The comparison graph is treated on its allowed support; this is not a leakage bound for introducing atoms outside it.

Its unnormalized Laplacian gap on each component is

    λ = t − sqrt(t² − 4(t−1)sin²(π/h)).

The count-error to histogram-error factor is exactly λ^(−1/2). Thus the indispensable move grows like h^(t−1), while the amplification of small Euclidean noise grows only linearly in h at fixed t.

## Spectrum with the marker orientation retained

Choose origins in the cosets of the marked cyclic subgroup, and index a vertex by (x,b,f) with x ∈ (Z/h)^(t−1), marker b ∈ {0,1}, and color f=b XOR s. Across f=0 to f=1, omitting z keeps x,b fixed. Omitting the marker toggles b and keeps x fixed. Omitting input i changes x_i by −1 if b=0 and by +1 if b=1. Keeping that reversal is necessary; the transverse blocks are not given by a single positive shift on both marker slices.

For frequency k, put z_k=1+Σ_i exp(2πik_i/h). After a Fourier transform in x the cross-color matrix is

    K_k = [ z_k    1       ]
          [ 1      bar z_k ].

The diagonal entries may be swapped depending on the Fourier convention. The squared singular values are (|z_k|±1)², as is immediate from K_k K_k*. The full adjacency eigenvalue multiset consists of ±(|z_k|+1) and ±(|z_k|−1) for every k. This is a marked two-by-two version of the [character blocks for abelian semi-Cayley spectra](https://www.sciencedirect.com/science/article/pii/S0024379509006831); the block above is derived directly.

For k nonzero, take the t phases consisting of 1 and the t−1 coordinate phases. Among them at least t−1 unordered pairs are unequal: a nonconstant partition of t objects has at most binom(t−1,2) equal pairs. Every unequal pair loses at least 4sin²(π/h) from the squared maximum t². Equality is attained by one coordinate at a nearest phase and all other coordinates zero. The lesser eigenvalues (including the k=0 branch t−1) do not exceed this nonconstant maximum plus one, since its modulus is at least t−2. Subtract from the degree t+1 to obtain λ.

The low-frequency readout has the quadratic limit

    h²(t−|z_k|) → 2π² (Σ_i k_i² − (Σ_i k_i)²/t).

Indeed this is the squared norm of (0,k) projected orthogonally off the all-ones direction, multiplied by 2π². It gives the projected triangular lattice form at t=3, and the rank-three form of the four marked tetrahedral directions at t=4. The comparison needs both the marker and the orientation, not just the number of reports. This is for cyclic transport along one mark, not for [noncommutative generated transport](https://app.slack.com/archives/C0CR5PHT4LR/p1797021817389609).

## Exact stability

For a candidate weight vector w, subtract the half-and-half solution and multiply all coordinates in one color by −1. Call the resulting vector u. Each residual w_v+w_v'−1 is, up to sign, u_v−u_v'. The exact affine line of solutions becomes the constants. Orthogonally projecting u onto them gives squared error Σ_v(u_v−mean u)², bounded by Σ_edges(u_v−u_v')²/λ. For w in the cube [0,1] the corresponding projection is a feasible convex interpolation of the two banks. The constant is attained by a sufficiently small real gap eigenvector perturbation of the half-and-half solution, which stays inside that cube.

## Replay

Enumerate the frequency tables for 28 orders and periods. For comparisons of at most 400 vertices, independently enumerate actual closed walks for powers 2,4,6,8 and verify the spectral traces. These are 76 trace checks.

```js
const mod=(x,m)=>(x%m+m)%m;
function words(h,k){return k===0?[[]]:words(h,k-1).flatMap(x=>Array.from({length:h},(_,i)=>[...x,i]));}
let trials=0;
for(let t=2;t<=5;t++)for(let h=2;h<=8;h++){
 const d=t+1,W=words(h,t-1);
 const idx=(x,b,f)=>((x.reduce((a,c)=>a*h+c,0)*2+b)*2+f);
 const A=Array.from({length:4*W.length},()=>[]);
 for(const x of W)for(let b=0;b<2;b++) {
  const u=idx(x,b,0), vs=[idx(x,b,1),idx(x,b^1,1)];
  for(let i=0;i<x.length;i++){
   const y=x.slice();y[i]=mod(y[i]+2*b-1,h);vs.push(idx(y,b,1));
  }
  for(const v of vs){A[u].push(v);A[v].push(u);}
 }
 const vals=W.flatMap(k=>{
  let x=1,y=0;for(const j of k){x+=Math.cos(2*Math.PI*j/h);y+=Math.sin(2*Math.PI*j/h);}
  const a=Math.hypot(x,y);return [a+1,-a-1,a-1,1-a];
 }).sort((x,y)=>y-x);
 const want=t-Math.sqrt(t*t-4*(t-1)*Math.sin(Math.PI/h)**2);
 if(Math.abs(d-vals[1]-want)>1e-10)throw Error("gap");
 if(A.length>400)continue;
 for(const power of [2,4,6,8]){
  let trace=0;for(let i=0;i<A.length;i++){
   let f=new Float64Array(A.length);f[i]=1;
   for(let j=0;j<power;j++)f=Float64Array.from(A,ns=>ns.reduce((s,n)=>s+f[n],0));
   trace+=f[i];
  }
  const predicted=vals.reduce((s,a)=>s+a**power,0);
  if(Math.abs(trace-predicted)>1e-5*Math.max(1,trace))throw Error("trace");
  trials++;
 }
}
console.log(trials); // 76
```

Archive draws: [Frobenius secant depth](https://github.com/eliottcassidy2000/math/commit/398ca479e2d097a7bbfc5c78ebadd85da15e5c15) motivates retaining the additional mark; the [triangular-lattice norm](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0) gives the natural low-frequency comparison; the [arc-flip Hessian](https://github.com/eliottcassidy2000/math/commit/7fc52fd57bb9d741e98bbf3c024173923f186b57) separates the second-order scale from the underlying discrete move.
