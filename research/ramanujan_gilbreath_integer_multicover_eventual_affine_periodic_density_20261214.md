# Bounded optimal periods and eventual affine periodicity for motif multicovers

**Proved.** Take any fixed finite family of translation motifs; normalize each minimum to zero. Let h be the smallest motif size and let B_j be the ordinary zero-one motif polynomials. Suppose the size-h polynomials have **no common unit-circle zero**. Then the optimal raw integer m-fold cover density is eventually
```
θ(m) = m/h + γ_(m mod h).
```
The γ's are rational and computable in one finite state space independent of m. More strongly, for every m there is an optimal periodic cover whose entries, after subtracting floor(m/h), lie in a single effective bounded integer interval. In particular an optimal period is bounded independently of m. This applies to a single ordinary motif with no unit-circle zero, and also to several motifs whose individual neutral modes have no common frequency. It does not require the surcharge to vanish. No claim is made when the smallest motifs have a common circle mode, or about prime-gap sparsity.

This strengthens [the Laurent gap and fixed-period observations](https://github.com/eliottcassidy2000/math/blob/a54750b3463dc5cfd3f0fdef915edd6d65ecd79c/research/hardy_gilbreath_multicover_uniform_gap_laurent_inverse_20261214.md), and complements [the cyclotomic exact-saturation criterion](https://github.com/eliottcassidy2000/math/blob/d617b48baa993f8b45193dbe522bb772754d4013/research/gauss_cyclotomic_exact_multicover_modulus_20261214.md) and [the shared-motif modulus](https://github.com/eliottcassidy2000/math/commit/990212d46027b51ce30cef87ffe11b1b543702). An exact period bound for a nonzero surcharge was missing from those results.

## A left inverse for the smallest motifs

Let J be the indices with motif size h and set
```
F_j(z)=B_j(z^(−1)) / Σ_(i in J) B_i(z)B_i(z^(−1)).
```
The denominator is strictly positive on the circle. It has no zeros on some surrounding annulus, so each F_j has an absolutely summable Laurent expansion, and Σ F_j B_j=1. Let K≥1 be any computable rational upper bound for Σ||F_j||₁. Such a bound can be obtained by rigorous annulus estimates, or a finite rational approximate left inverse with ℓ¹ residual <1 followed by the geometric series. This is the polynomial-annulus case of the reciprocal principle behind [Wiener's theorem](https://doi.org/10.2307/1968102). For a single motif it is just the ordinary Laurent inverse.

Write m=qh+t with 0≤t<h, and subtract q from each mark to get an integer word y. Then y≥−q, and the residual constraints are B_j*y≥t−q(h_j−h), where h_j is the motif size. All right sides are ≤t. For the smallest motifs their convolutions on any legal word are nonnegative. For each fixed m some optimum is periodic: cap original nonnegative picks at m (this preserves coverage), and optimize a minimum-mean cycle in the finite width-memory graph. A closed excursion may be replaced by any equal-length legal path between its endpoint memory states; if it lowered total cost, the mean on the resulting periodic word would improve. Replacing a path above the cap is still allowed, since it could then be clipped in the original mark variables.

## Bound every near-optimal excursion between small memory states

Let d be the maximum motif width and H_max the largest motif size. The trivial residual cover y≡1 is feasible, so on an optimal cycle mean y≤1. For j∈J the mean of |B_j*y| equals h mean y. Applying the left inverse to the periodic word gives mean |y|≤Kh. Mark a state `good` if its last d coordinates all have absolute value at most M, where M is an integer greater than 2dKh+1. There must be a good state on the cycle: otherwise summing the absolute values over all d-windows gives mean |y|>M/d. The case d=0 is the constant motif and is immediate.

Take a segment of N steps between successive good states on the periodically lifted word. Preserve its preceding d coordinates and its last d coordinates. Their absolute values are ≤M. For N≥3d, a comparison bridge uses the constant H=H_max M+h on the first d positions and on the d positions immediately before the fixed end state, and uses 1 in the remaining middle. Each comparison constraint meeting a negative endpoint either meets an H, or is wholly unchanged: the new leading boundary value is within the first buffer, and for trailing endpoint constraints the maximal lag of the given motif reaches either the buffer or a wholly unchanged row. More directly, any row containing a changed position and a negative fixed coordinate is within d of that boundary; its changed coordinates there have been set to H. Every other new row has all entries at least 1. For N<3d, set every unfixed position to H; unchanged rows were already legal. This bridge has cost at most N+C with C=3d(H+M+1), and never violates the lower bound −q. By optimality the segment of the original word also has Σy≤N+C.

Extend the N entries in the segment by zero. For j∈J, the convolution on the segment differed from the original nonnegative convolution only at its first d positions, by total absolute error at most hdM. The new tail after the segment also costs at most hdM, since the final memory state is bounded. The original convolution sum there is at most hΣy+2hdM, by counting which indices enter or leave the finite window. If N<d all segment entries were already bounded. Otherwise the left inverse applied to the zero extension yields
```
Σ_segment |y| ≤ Kh(N+C+4dM).
```
Every intermediate state was bad. Sum its last d absolute values and count each coordinate at most d times, with at most d²M from the preceding state. This gives
```
M(N−1) ≤ d Kh(N+C+4dM) + d² M.
```
As M>dKh, all successive-good-state distances are bounded by an explicit N₀ depending on the motifs alone: for example use the ceiling of [M+dKh(C+4dM)+d²M]/(M−dKh), plus d. Every coordinate is then bounded by U=ceil(Kh(N₀+C+4dM))+M. This also covers a cycle that wraps back to its only good state: fixing both boundary states keeps the cyclic splice legal.

## Effective eventual law

Use memory d with letters y∈[−U,U]∩Z, enforcing y≥−q and all residual motif constraints. An optimal periodic word in that graph exists for every q by the excursion bound. Once q≥U, its lower bound on y is inactive. Each larger motif constraint also becomes inactive once q(h_j−h)≥t+h_j U. So the same finite graph for each fixed residue t applies forever after an explicit threshold. If its minimum cycle mean is η_t then θ(qh+t)=q+η_t, giving γ_t=η_t−t/h. A simple optimal cycle has length at most (2U+1)^d. When t≠0, the surcharge is strictly positive: equality would make every smallest-motif slack zero, so the left inverse gives y≡t/h, not an integer. The theorem identifies finite computability, not the numerical values of γ for general motifs.

The [Collatz tube archive](https://github.com/eliottcassidy2000/math/blob/ae6fa31a2539ef937ff636ad9cc5f5697f90ae7b/01-canon/theorems/THM-4563-tube-theorem-odd-critical-points-of-real-collatz-extensions-shadow-integer-orbits.md) likewise controls an interval by its endpoint data, but its nonlinear real map and shadowing hypotheses do not give these cover bounds. The present interval control comes from bounded Laurent inversion plus a replaceable constant bridge.

## Small exact controls

The replay produces 36 integer potentials certifying minimum cycle means on signed boxes of radius ≤12, with 1,114,490 checked edges. It recovers signed-box minimum densities 2/5 and 3/4 for motif {0,1,3} at residuals 1 and 2, and the known 2/3 at residual 1 for the shared motifs {0,1} and {0,2}. These checks do not exhaust the much larger theoretical box for {0,1,3}; no exact global nonzero surcharge is inferred from them.

```js
function verify(family,h,t,N,D,R){
 const w=2*R+1, d=Math.max(...family.flat()), V=w**d;
 const F=new Int32Array(V),inQ=new Uint8Array(V),len=new Int32Array(V);
 const Q=Array.from({length:V},(_,i)=>i);inQ.fill(1);
 function edges(i,f){
  const a=Array.from({length:d},(_,s)=>Math.floor(i/w**s)%w-R);
  const tmin=Math.max(-R,...family.map(S=>t-S.reduce((x,j)=>j?x+a[j-1]:x,0)));
  for(let z=tmin;z<=R;z++)f((i%(w**(d-1)))*w+z+R,D*z-N);
 }
 for(let q=0;q<Q.length;q++){
  const i=Q[q];inQ[i]=0;
  edges(i,(j,v)=>{
   if(F[j]>F[i]+v){F[j]=F[i]+v;len[j]=len[i]+1;
    if(len[j]>=V)throw Error('negative');
    if(!inQ[j]){inQ[j]=1;Q.push(j);}
   }
  });
 }
 let checked=0;
 for(let i=0;i<V;i++)edges(i,(j,v)=>{if(F[j]>F[i]+v)throw Error('potential');checked++;});
 return checked;
}
function witness(family,t,N,D){
 let w=Array(D).fill(0);
 function go(i,s){if(i===D)return s===N&&family.every(S=>w.every((v,j)=>S.reduce((z,k)=>z+w[(j-(k%D)+D)%D],0)>=t))?w.slice():null;
  for(let z=0;z<=t;z++){w[i]=z;const r=go(i+1,s+z);if(r)return r;}return null;
 }return go(0,0);
}
let boxes=0,edges=0,examples=[];
for(const [G,h,t,N,D] of [[[[0,1,3]],3,1,2,5],[[[0,1,3]],3,2,3,4],[[[0,1],[0,2]],2,1,2,3]]){
 const x=witness(G,t,N,D);if(!x)throw Error('witness');examples.push(x);
 for(let R=1;R<=12;R++){if(Math.max(...x)>R)continue;edges+=verify(G,h,t,N,D,R);boxes++;}
}
console.log({boxes,edges,examples});
```
