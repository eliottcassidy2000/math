# Higher signed-window rungs clip each other when their index grows

**PROVED.** This extends the [fixed rational rung](lagrange_signed_window_rational_rung_inner_seam_20261211.md) to indices j which can grow without bound. The new variable is the distance to the *next* rung in the natural clock. When that distance is bounded, the upper-site weight is a clipped exponential mass rather than one. This includes an upper branch with vanishing conditional probability.

Let a binary cumulative board have pinned 1 at 0, pinned 0 at F, and independent Bernoulli(p) interior bits. Write E_k for legality of the shift N=F−k, with 1≤k<F. Assume p→0, j≥2 is an integer (possibly varying), and

    ell = F/[j(j+1)] → ∞,             a = p ell.

Start at m=ceil(F−F/j)−B for a fixed integer B≥0. Put h_j=F−F/j, r=p(1−p), W_e=∑_(i=0)^(e+1) p^i(1−p)^(e+1−i), and let

    A = r^(j−1) W_(j−1)^(F/j−1) / W_(j−2),
    g = 1−exp(−a).

Then the probability of a miss at or beyond m is asymptotic to **A(B+g)**. Given a miss there is just one with probability tending to one. Every one of the B sites just below the rung has mass asymptotic to A; the entire upper branch has mass asymptotic to Ag, even if g→0. Given an upper hit, its position is asymptotically that of a rate-one exponential clipped to (0,a), in the following sense:

- If a→a₀ in (0,∞), p(k−h_j) converges to Exp(1) conditioned to be less than a₀.
- If a→∞ it converges to Exp(1).
- If a→0, (k−h_j)/ell converges to Uniform(0,1).

Thus the fixed-rung weight 1/(B+1) is recovered only when the next rung is many clock units away. No bound on p²F is used.

## Exact interpolation and uniform drop

Write F=bN+s with 0≤s<N. If s=0 the two pins are on the same chain, so E_k is impossible. Otherwise the two pinned chains each have b edges and the exact probability is

    r^b W_b^(s−1) W_(b−1)^(N−s−1).

Indeed all other residue chains are free; b-edge chains number s−1 and shorter ones N−s−1. Interpolate this expression in real k inside each band. Increasing k by one multiplies it by R_b=W_b^b/W_(b−1)^(b+1). At the boundary F−F/b the upper limit divided by the lower limit is rW_(b−2)/W_b. In the notation t=p/(1−p), W_e=(1−p)^(e+1)(1−t^(e+2))/(1−t). Uniformly for b≥2 the drop is p(1+O(p)), and 1−R_b=p(1+O(p)). For the latter, log-concavity of W_e makes R_b decreasing from R₁=1−r to 1−t, so r≤1−R_b≤t. Also all drops are ≤t.

At h_j the lower limit is A, so the B lower sites each have probability A(1+O_B(p)). Above the first boundary, summing the geometric interpolation over the width ell gives mass asymptotic to Ag, since start mass is pA(1+O(p)), with at most one missing divisibility site of size O(pA). This error is o(Ag): g/p tends to infinity whenever ell does. The second drop costs another O(p), and geometric domination bounds all later bands by O(pA), also o(Ag). The same geometric sum over a restricted subinterval proves the three candidate position laws for the intensity measure.

## Why intensity is probability

Retain at most H=min(ceil(ell)+2,ceil(p^(−3/2))) upper sites. If this cuts off part of the first upper band, its discarded mass is o(Ag) by geometric decay. For two nearby shifts N₁>N₂ with d=N₁−N₂, inspect just the two forced 1s at N₂ and 2N₂ when the later reflected site is upper. Whenever E_(F−N₂) is possible, both are interior. In the earlier board their residues are −d and −2d modulo N₁. They are distinct and nonzero since 2d<N₁ throughout the retained region: the full upper band has width ell=(F/j)/(j+1) and B is fixed. If either residue hits the pinned-zero chain, the later event is impossible. Otherwise the two live in independent free chains after conditioning on the earlier event. In a free monotone chain the number of trailing 1s has truncated geometric weights proportional to t^i, so occupation of any interior bit has probability at most t. We need only two live chains, not one per pin, even when j is large.

Thus upper/upper overlap has probability at most Ht² times its first moment, and lower/upper overlap at most O_B(A Ht²)=o(Ag). Here Ht²/g→0 whether p ell stays small, tends to a positive constant, or diverges. Lower/lower overlap has O_B(pA) cost by the analogous one-pin test, which is negligible if B>0 (and absent if B=0). These bounds convert the intensity frequencies into event and position probabilities, with the relative error on the upper branch retained.

**Dictionary.** The residue-chain operation preserves endpoint forcing and local shift weights but erases the eventual spatial cutoff if only a band ratio is kept. Add the distance to the next rung as the sidecar. This is a literal finite-board dynamical readout; a matching limit on a tournament edit graph alone would not implement these pin constraints.

## Replay (Node.js)

```js
let checked=0;
for (let F=2;F<=12;F++)for(const db of [3,5]){
 const Z=BigInt(db), P=1n, Q=Z-P;
 const W=e=>Array.from({length:e+2},(_,i)=>P**BigInt(i)*Q**BigInt(e+1-i)).reduce((a,b)=>a+b);
 for(let N=1;N<F;N++){
  let yes=0n;
  for(let mask=0;mask<2**(F-1);mask++){
   const bit=x=>x===0?1:x===F?0:(mask>>(x-1))&1;
   if(!Array.from({length:F-N+1},(_,x)=>x).every(x=>bit(x)<=bit(x+N)))continue;
   let s=0;for(let x=1;x<F;x++)s+=bit(x); yes+=P**BigInt(s)*Q**BigInt(F-1-s);
  }
  const j=Math.floor(F/N), s=F%N;
  const pred=s===0?0n:(P*Q)**BigInt(j)*W(j)**BigInt(s-1)*W(j-1)**BigInt(N-s-1);
  if(yes!==pred)throw Error([F,N,db,yes,pred]);checked++;
 }
}
for (const lambda of [0.01,1,8]) {
 const p=0.0001,q=1-p,j=1000,t=p/q,r=p*q,L=Math.round(lambda/p),F=L*j*(j+1);
 const ell=e=>Math.log1p(-(t**(e+2)));
 const logDrop=Math.log(t)+ell(j-2)-ell(j);
 const logR=Math.log1p(-t)+j*ell(j)-(j+1)*ell(j-1);
 // Both endpoints divide F here, so start one site to the right.
 const firstMoment=Math.exp(logDrop+logR)*(-Math.expm1((L-1)*logR))/(-Math.expm1(logR));
 const expected=-Math.expm1(-p*L);
 if(Math.abs(firstMoment/expected-1)>0.011)throw Error([lambda,firstMoment,expected]);
 console.log({lambda,F,firstMoment,expected});
}
console.log({checked});
```

132 exact chain-weight comparisons against full enumeration, followed by three growing-rung first-moment checks at j=1000. The isolation estimates are proved above, not inferred from those checks.
