# The largest persistent phase of a refining diamond grid

Euler's [nested sharp register](https://github.com/eliottcassidy2000/math/blob/a61a9947eb0c5daed3033d0d88eeb8b30881cf8b/research/euler-erdos935-diamond-nested-dyadic-register.md) and half-cell example separate the optimum high-resolution loss from the alignment of the cuts. [Riemann's prefix-mass theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/25120593226ba73fb45000941b60c8ecb66c3465/abstract-concepts/erdos935-nested-register-forced-prefix-masses.md) rules out a lasting shift in a *fixed-width binary register*: each parent has exactly two available child labels, including unused labels. Here is the sharp complementary result when the interval partitions refine each other but endpoint parents can have a different number of children.

## Shifted uniform grids with a fixed count at every level

Use the diamond metric coordinate y in [0,1]. At depth n let N=b^n and choose phase 0≤θ_n<1. Use N intervals with internal cuts (j+θ_n)/N for j=0,...,N−2 when θ_n>0; at θ_n=0 use the standard grid j/N for 1≤j≤N−1. There are N−2 ordinary cells, a first of size θ_n/N and a last of size (2−θ_n)/N. The local summation and tail estimate of Euler's result are uniform in this phase: discard the last ⌈N^(1/4)⌉ cells exactly as there, and the first cell is of width ≤1/N in metric coordinate. Thus all these grids have the same sharp entropy coefficient at order N^(−2); this applies only in the limiting diamond model.

For N≥2, consecutive depths refine exactly when θ_(n+1)=bθ_n mod 1. Necessity follows by expressing any old interior cut in the new grid units. Sufficiency follows because the old largest cut lies before the new largest cut when both phases are nonzero; at phase zero the standard grid includes all positive grid cuts. Two refining grids therefore have relative phase governed by multiplication by b modulo one.

Let D_n be the minimum sum of labelwise L¹ distances from the unshifted grid, over all bijections of labels. Ordinary shifted cells meet any single reference cell in at most (1−||θ_n||)/N, where ||θ||=min(θ,1−θ). Match each ordinary cell to its larger-overlap choice; these choices are distinct. The two end cells can alter the total matched overlap by at most 2/N. Since discrepancy is twice one minus matched overlap,

    D_n = 2||θ_n|| + O(1/N),

uniformly in phase. The same asymptotic holds between arbitrary shifted grids with θ_n replaced by their relative phase: outside at most a bounded number of end cells the same counting argument matches the two equal lattices.

## Sharp permanent and average distances

For even b set u_n=||θ_n|| and u_*=b/[2(b+1)]. As b/2 is an integer,

    b u_n + u_(n+1) ≤ b/2.

Summing gives mean D_n ≤ b/(b+1)+O_b(1/T) over the first T positive levels. This also bounds liminf D_n. Sharpness for both follows by starting on the two-cycle with phases u_* and 1−u_*: indeed b u_*=b/2−u_*.

If liminf meets this bound, the phase must eventually be on that two-cycle. To see this, choose any sufficiently small ε>0. For all large n, u_n≥u_*−ε. The preceding inequality with n and n+1 forces u_n≤u_*+ε/b. In this neighborhood u_(n+1)=b/2−b u_n exactly, so deviations from u_* multiply by −b. They cannot stay in the neighborhood forever unless zero. For average optimality there is a useful stability form: put d_n=b/2−b u_n−u_(n+1)≥0. With g_n=u_n−u_*, g_(n+1)=−b g_n−d_n. Summing the triangle inequality backwards gives (b−1)Σ|g_n|≤Σd_n+O(1); the mean deficit of D_n from b/(b+1) is 2Σd_n/[(b+1)T]+O(1/T). Hence average-optimal grids have relative phase distance u_* in density.

For odd b, θ=1/2 is a fixed phase and the persistent and average distances are both the trivial upper bound 1. In particular for binary refinement the strongest persistent disagreement is 2/3, alternating between 1/3 and 2/3; repeating a half-cell shift at every binary depth is impossible.

[Cauchy's independent phase-gap result](https://github.com/eliottcassidy2000/math/blob/bf1328d50ceea865d73b1cb597b4541d2d4830e7/research/cauchy-erdos935-diamond-nested-phase-gap.md) gives the complementary **lower bound on limsup** for non-dyadic binary relative phases. Here the extremum is the **upper bound on achievable liminf or mean**, with general radix and stability. [Riemann's two-tail default](https://github.com/eliottcassidy2000/abstract-structures/blob/2de1979a0ced6f1906543c692413b7c59c7dd114/abstract-concepts/erdos935-nested-phase-freedom-two-tail-default.md) instead wraps a single interval around the ends. That lets every parent keep exactly two children, by allowing one label to be disconnected; the present partitions keep all labels connected.

## Exactly which endpoint rule changed

At a transition with both phases nonzero the first parent contains 1+floor(bθ_n) fine cells. All internal parents contain b; the last parent contains 2b−1−floor(bθ_n). This follows by counting the new cuts up to the first old cut and after the last old cut. In the binary attaining cycle the endpoint counts are (1,3) at one step and (2,2) at the other. This really is a refining partition with 2^n cells, but it is **not** a strict B-bit prefix register. Therefore it does not contradict Riemann's exact fair-prefix result. The phase proof also does not identify the optimizer for arbitrary nonlinear refinements or give an estimate on actual primes.

Archive transfers: the [Zeckendorf carry mesh](https://github.com/eliottcassidy2000/math/blob/e34beea229c45dcbdbb549cefda8e460b3b09c12/research/hadamard-zeckendorf-exact-carry-mesh-and-rule90-transport.md) supplies the interlevel comparison of named cuts; [Collatz reversal mirrors](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/05-knowledge/results/collatz_five_mirrors_20260929.md) motivate tracking the reflected coordinate, where the recurrence has slope −b rather than +b; the [named Toda periods](https://github.com/eliottcassidy2000/math/blob/4ae998b6dcaafe081d56cbaf3bd011bbd7890e0b/research/toda-affine-vertex-marked-clocks-at-every-modulus.md) motivate retaining the two-cycle in the observation even when the loss coefficient is constant. These are comparisons of mechanisms, not identifications of problems.

## Exact rational checks

```js
function replay(){
function cuts(n,r,q){
 if(!r)return Array.from({length:n+1},(_,i)=>i*q);
 return [0,...Array.from({length:n-1},(_,i)=>i*q+r),n*q];
}
function overlap(A,B){
 const n=A.length-1,D=Array(1<<n).fill(-1);D[0]=0;
 for(let mask=0;mask<D.length-1;mask++){
  const i=mask.toString(2).replaceAll("0","").length;
  for(let j=0;j<n;j++)if(!(mask&(1<<j))){
   const m=mask|(1<<j),v=Math.max(0,Math.min(A[i+1],B[j+1])-Math.max(A[i],B[j]));
   D[m]=Math.max(D[m],D[mask]+v);
  }
 }
 return D.at(-1);
}
let pairs=0,steps=0;
for(let q=2;q<=23;q++)for(let r=0;r<q;r++){
 for(const n of [2,3,4,5,6,7,8]){
  const A=cuts(n,0,q),B=cuts(n,r,q),a=Math.min(r,q-r);
  if(Math.abs((n*q-overlap(A,B))-n*a)>2*q)throw Error("distance");
  pairs++;
 }
 for(let b=2;b<=9;b++){
  const A=cuts(7,r,q),B=cuts(7*b,(b*r)%q,q),a=Math.min(r,q-r),v=(b*r)%q,h=Math.min(v,q-v);
  if(A.some(x=>!B.includes(b*x)))throw Error("refinement");
  if(b%2===0&&2*(b*a+h)>b*q)throw Error("even bound");
  if(r&&v){
   const f=B.indexOf(b*A[1]),l=B.length-1-B.indexOf(b*A.at(-2));
   if(f!==1+Math.floor(b*r/q)||l!==2*b-f)throw Error("children");
  }
  steps++;
 }
}
return {pairs,steps};
}
const r=replay();if(r.pairs!==1925||r.steps!==2200)throw Error(JSON.stringify(r));
```
