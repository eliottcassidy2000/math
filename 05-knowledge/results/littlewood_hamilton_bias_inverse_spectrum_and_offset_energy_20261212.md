# What an imbalanced Hamilton bias curve actually identifies

For the [fixed-type tournament blow-up with square-root occupation offsets](https://github.com/eliottcassidy2000/math/commit/08df56e660bec14cbdba23df0ab2193fe580458b), write K for the skew-adjoint type operator on centered L²(π), Q=−K², and x for the standardized offset. Let F_x(s) be the limiting normalized Hamilton expectation with s=t². The [Gaussian occupation formula](https://github.com/eliottcassidy2000/math/commit/80e0bffb79cc396833d674e991fa8874d0fb4558) gives
```
log F_x(s) = Σ_(ρ>0) [m_ρ atanh(ρs) − e_ρ ρs/(1−ρs)],
  m_ρ = multiplicity of the eigenvalue ρ of Q,
  e_ρ = ||projection of x to that eigenspace||².
```
The nullspace is invisible. No monotonicity of the bias curve is needed.

**One offset curve determines the complete positive spectrum with multiplicity, and the imbalance energy in each positive eigenspace.** If there are at most d distinct positive eigenvalues, the first 4d nonconstant Taylor coefficients in s suffice, even when some e_ρ vanish. This is an inverse statement for the limiting curve, not finite-board reconstruction or a stability guarantee.

## Two finite moment inverses

Write c_j=[s^j] log F_x(s), obtainable from the curve coefficients since F_x(0)=1. Its even coefficients are
```
−c_(2j+2) = Σ_(ρ>0) (e_ρ ρ²) (ρ²)^j,   j≥0.
```
The first 2d such coefficients determine the finite positive measure with atoms ρ² and masses e_ρρ². In particular modes with e_ρ=0 are simply absent at this stage. Subtract the now-known offset contributions from the odd coefficients:
```
(2j+1)(c_(2j+1)+Σ_(ρ>0)e_ρ ρ^(2j+1))
       = Σ_(ρ>0) (m_ρ ρ)(ρ²)^j,            j≥0.
```
The next moment inversion determines *all* the modes, even the silent ones, and dividing the recovered masses by ρ gives integer multiplicities. If two measures supported on at most d atoms share their first 2d moments, their difference has at most 2d distinct atoms and its weights solve a square Vandermonde system with zero right side. For a constructive procedure, take the Hankel rank, find the monic annihilating polynomial by its Hankel recurrence, then solve for the weights; this is [Prony inversion](https://www-user.tu-chemnitz.de/~potts/paper/nprony.pdf#page=5).

Equivalently the logarithmic derivative has rational poles. At s=−1/ρ its simple residue is +m_ρ/2 and cannot be canceled by offset terms. At s=+1/ρ its double-pole coefficient is −e_ρ/ρ. Thus different directions cannot disguise a different positive spectrum even when the first derivative nearly cancels or when the curve has several turning points. If the number of types is known, the multiplicities also determine the null dimension. The offset's projection into that nullspace is not recoverable.

## Several offsets at one bias recover the square but never the skew root

At one fixed s>0, compare a reference read at zero offset with reads at x. Then
```
log F_0(s) − log F_x(s) = <x,Bx>,   B=sQ(I−sQ)⁻¹.
```
For a chosen orthonormal basis of the centered space, read every basis vector and every pairwise sum. Polarization recovers B and hence Q=s⁻¹ B(I+B)⁻¹. If the centered dimension is h, this takes 1+h(h+1)/2 exact limit values including the baseline.

Even **all** offset reads at **all** biases cannot distinguish skew roots of the same Q. On a positive ρ eigenspace the possible roots are √ρ times orthogonal complex structures, restricted by the original type-edge bounds. At multiplicity two the phase is an independent sign; at larger even multiplicity there can be a continuum. This is not just a global converse ambiguity. For instance choose five distinct positive proportions (1,2,3,4,5)/15, choose orthogonal two-planes in the centered four-dimensional space, and rotate them with rates 1/100 and 2/100. Flipping just one plane's sign changes K but leaves Q unchanged. Both yield feasible skew fields: in the weighted coordinate basis |A_ij|≤||K||/sqrt(π_i π_j)≤0.30. The distinct proportions exclude any nontrivial type permutation preserving the reference profile, and flipping only one plane is not global converse.

## Exact finite check

For a rational candidate grid with up to two modes, the replay compares all 681 profiles via exact scaled integer Taylor coefficients, including profiles with silent modes. It also gives the initial coefficients for the two-scale turning-point example with ρ=16/75 and 1/75. The finite grid test is illustrative; the Vandermonde proof does not assume rational or separated eigenvalues.

```js
const rs=[1,2,3,4,5], modes=[];
for(const a of rs)for(const m of [2,4])for(const e of [0,1,2,3])modes.push([a,m,e]);
const profiles=[[],...modes.map(v=>[v])];
for(const u of modes)for(const v of modes)if(u[0]<v[0])profiles.push([u,v]);
function signature(profile,L){
 // c_j multiplied by 2*j*16^j, so every entry is integral.
 return Array.from({length:L},(_,i)=>{
  const j=i+1;
  return profile.reduce((v,[a,m,e])=>v+(BigInt(j&1?2*m-j*e:-j*e)*BigInt(a)**BigInt(j)),0n);
 }).join(",");
}
const collisions=Array.from({length:8},(_,i)=>profiles.length-new Set(profiles.map(p=>signature(p,i+1))).size);
if(collisions[7])throw Error("inverse");
console.log({profiles:profiles.length,collisions});
const rho=[16/75,1/75], mult=[2,2], energy=[0,1699/50];
console.log(Array.from({length:8},(_,i)=>{
 const j=i+1;return rho.reduce((v,r,k)=>v+r**j*((j&1?mult[k]/j:0)-energy[k]),0);
}));
```
