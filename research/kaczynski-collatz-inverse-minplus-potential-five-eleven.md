# Bounded-memory potential improves the all-order common Collatz inverse cost

[Euler's shortest shared inverse table](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713) gives 37/16 times the number of odd inverse letters plus 25/8 steps by concatenating length-16 optimal blocks. The fixed endpoint and freely chosen join-ray questions differ, as [Euler's ray refinement](https://github.com/eliottcassidy2000/math/commit/4ea6c3646d065277f28a52aaa2a80c5353b269c1) emphasizes. Here is an **all-depth finite-memory rule** for the fixed endpoint case, with smaller asymptotic coefficient.

## Theorem

For any positive integer y coprime to 3, any h>=0, one can take h odd inverse letters, keeping every intermediate state immediately after an odd inverse coprime to 3, in at most floor((11h+44)/5) total shortcut inverse steps. The strategy needs only y modulo 3^11 at each step. If several endpoints are congruent modulo 3^h and coprime to 3, apply the same steps to all; all inverse steps exist, and all remain units until the final odd inverse. If congruent modulo 3^(h+1), all final states remain units as well.

In particular, coupling this with Euler's bound gives min( floor((37h+50)/16), floor((11h+44)/5) ); the latter improves the leading coefficient to 11/5. (The first expression uses the earlier 25/8 additive constant.)

## Finite potential certificate and proof

Use an odd inverse preceeded by k-1 even inverse steps, namely y -> (2^k y-1)/3. This is legal when 2^k y=1 mod 3, and preserves the unit condition exactly when 2^k y≠1 mod 9. Set m=3^10. For each unit residue a mod m, construct a nonnegative integer potential P(a) satisfying the following simultaneous inequalities: for each of its three lifts x mod 3m there is a k in 1..10 with a valid unit inverse z=(2^k x-1)/3 mod m such that

    5k-11 + P(z) <= P(a).

This is a stronger finite game than the fixed 3-adic problem: the unused next ternary digit may be chosen anew by an adversary after every step, whereas actual integers carry a coherent digit history. A valid potential for this stronger game suffices. Start P=0 and iterate the max-over-lifts, min-over-actions Bellman update, also taking max with zero. At iteration 174 the vector is a fixed point, with 39366 unit entries, range 0..44, and exactly one unit entry at 44. The following replay generates it and checks all 118098 lift inequalities directly. The shortest eligible action counts for k=1,...,10 are (32102,32102,19681,19681,7227,7227,37,37,2,2).

```js
let r=10,num=11,den=5,m=3**r,M=3*m,K=10,T=new Int32Array(M*K);T.fill(-1);
for(let x=1;x<M;x++)if(x%3){let u=x;for(let i=0;i<K;i++){
 u=(u*2)%M;if(u%3===1&&((u-1)/3)%3)T[K*x+i]=(u-1)/3
}}
let P=new Int32Array(m),done=false,it=0;
for(;it<500;it++){
 let N=new Int32Array(m),change=false;
 for(let y=1;y<m;y++)if(y%3){let z=0;
  for(let x=y;x<M;x+=m){let best=Infinity;
   for(let i=0;i<K;i++){let t=T[K*x+i];if(t>=0)best=Math.min(best,den*(i+1)-num+P[t])}
   z=Math.max(z,best)
  }
  N[y]=z;if(z!==P[y])change=true
 }
 P=N;if(!change){done=true;break}
}
if(!done||it!==174||Math.max(...P)!==44)throw Error("potential");
let counts=Array(11).fill(0);
for(let y=1;y<m;y++)if(y%3)for(let x=y;x<M;x+=m){
 let i=0;for(;i<K;i++){let t=T[K*x+i];if(t>=0&&den*(i+1)-num+P[t]<=P[y])break}
 if(i===K)throw Error("uncovered lift");
 counts[i+1]++
}
if(counts.slice(1).join()!=="32102,32102,19681,19681,7227,7227,37,37,2,2")throw Error("count");
```

For actual y, compute x=y mod 3m and choose the least allowed k satisfying the inequality. The next residue is exactly z because reducing the numerator modulo 3m commutes with division by 3 once divisibility is established. At each step charge 5k-11; the potential decreases by at least that charge. Sum over h steps: 5Σk−11h<=P(initial)-P(final)<=44. If a pair starts with difference divisible by 3^h, even inverses multiply the difference by 2, odd inverses divide it by 3 and multiply it by 2. Therefore agreement modulo 3 persists until the last odd inverse, preserving the legality for the second endpoint. The unit condition for that endpoint likewise holds until the last, unless the extra initial ternary digit guarantees it there too.

There is no runtime dependence on h for the policy table. Its arbitrary-depth assertion follows by telescoping a *single* finite potential rather than estimating finite-depth cost and extrapolating. A shorter physical predecessor need not be lower than its original forward seed; the separate height fence remains essential.

## Archive cross-transfers

* [Cauchy's raw seam Perron constant](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/cauchy-erdos-dyadic-raw-gap-exact-perron-constant.md) certifies an all-length bound using a finite invariant region, not extrapolated eigenvalue fits. Here the min-plus potential replaces the invariant linear read.
* [Neményi's prime-power pentagon deadline](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/nemenyi-mac-lane-prime-power-pentagon-dirichlet-deadline.md) distinguishes actual adjacent-state closure from a coarse branch-only closure. Here the extra lifted ternary digit is similarly required for a valid unit inverse; quantifying over all three lifts makes the coarse policy safe.
* [Littlewood's finite MRB mode obstruction](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/littlewood-mrb-contour-finite-mode-versus-infinite-rigidity.md) distinguishes finite readings from an infinite conclusion. In this model the strong Markov inequality, not simply the finite readings, supplies the missing all-order implication.
