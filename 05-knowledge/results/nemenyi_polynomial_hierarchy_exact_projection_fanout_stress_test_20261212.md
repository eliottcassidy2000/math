# A projection must budget completion, target retention, and competitor simplicity separately

2026-12-12. This is a scoped, exact model of one move in the [random-projection proof of Rossman–Servedio–Tan](https://arxiv.org/abs/1504.03398). It is not an unrelativized polynomial-hierarchy separation. The independent bits may be the six free chords of the [marked order-five tournament staircase](https://github.com/eliottcassidy2000/math/blob/18101f9e351c88b828b623bbb306a58b006bf8cc/05-knowledge/results/fermat_64_seam_tilings_27_frobenius_catalan_20261212.md); they do not remain independent after forgetting the mark.

Let a random projection on m fair bits use constants 0 and 1 and copies of a single common bit Y. Draw Y independently with probability θ of one, 0<θ<1. Require that the completed vector is exactly uniform. At most k coordinates in a live projection may copy Y, with 1≤k≤m. Call an OR block live when its projected function is exactly Y. Set M=Σ_(j=1)^k binom(m,j). The exact largest live probability is
```
min { 2^(-m)/(1−θ),  M·2^(-m)/θ }.
```

At Y=0 every live projection completes to zero. At Y=1 it completes to one of the M nonempty masks of weight at most k. Exact uniform completion caps the total available mass in these two pools separately. Conversely assign the proposed total live mass uniformly to the M masks. This spends no more than the prescribed mass at zero or at any eligible nonzero mask. Supply the remaining target masses with constant projections. The same formula tensorizes on independent OR blocks with separate completion bits and no cross-copy, even if the projections are correlated: condition on each bit pattern of the independent completion bits and compare the total live mass with the corresponding product pool. Minimize over such patterns, then attain by independent sharp projections.

Two useful negative controls:
- An unbiased wire retains a fair OR block with probability only 2^(1−m), no matter how many coordinates may be copied. Tuning θ to 1−2^(−m) removes that completion obstruction, but with k copies retains only M/(2^m−1).
- With this tuned θ and unlimited copies, live probability one forces the copied set to be uniform over nonempty subsets. Any fixed coordinate, and any nonempty parity on coordinates, remain nonconstant with probability 2^(m−1)/(2^m−1). Exact completion plus perfect target retention does not in itself imply competitor simplification. RST achieves a separate projection-switching estimate for its restricted circuit family.

The marked staircase gives a small independent counterexample to forgetting labels: the orientation masks {15} and {13,14,15} are isomorphic after forgetting the spine, while the read-once formula (x15 AND (x14 OR x24)) OR (x13 AND x25 AND x35) is false on the former and true on the latter. Thus even the combinatorial experiment has a mathematically relevant mark.

Exact replay (3630 settings, 1216644 completion cells):
```js
let cases=0,cells=0;
for(let m=1;m<=10;m++)for(let k=1;k<=m;k++){
 const N=2**m, wt=Array.from({length:N},(_,a)=>a.toString(2).replaceAll("0","").length);
 const M=wt.filter(j=>j>=1&&j<=k).length;
 for(let v=2;v<=12;v++)for(let u=1;u<v;u++){
  const D=N*M*u*(v-u), w=Math.min(v*u,v*M*(v-u));
  const den=v*D, goal=den/N;let residual=0,saturated=false;
  for(let z=0;z<N;z++){
   const used=z===0?M*w*(v-u):wt[z]<=k?w*u:0;
   if(used>goal)throw Error("negative");
   residual+=goal-used;saturated ||= used===goal;cells++;
  }
  if(residual+v*M*w!==den||!saturated)throw Error("mass");
  cases++;
 }
}
console.log({cases,cells});
```
