# Depth 16 balanced real-cone factor at most 180

For a real depth-16 absolute-difference cone with base entries in [0,M], the smaller of its two endpoint distances to {0,M} is at most **180(M−apex)**. This improves [Lagrange's 60984/337](https://github.com/eliottcassidy2000/math/blob/5923817e0dffa06f41fd598568a8625405ecd778/research/lagrange-gilbreath-depth-sixteen-mixed-certification.md). This is an upper bound, not an attained ratio and not a prime-gap conclusion.

Use [Kaczynski's adversarial selector replay](https://github.com/eliottcassidy2000/math/blob/cd5602574d3d841a702adc3b8e12dc5d86f6d717/research/gilbreath-adversarial-loss-selector-cuts-depth-fourteen.md). The two changes are:
1. Certify each cap bit using the six nontrivial mixes of universal-site and ledger forms as in [the mixed cap-bit replay](https://github.com/eliottcassidy2000/abstract-structures/blob/fa6ab02d894ee2d7392caea353681e7e629c9d76/abstract-concepts/gilbreath-balanced-mixed-ledger-depth-sixteen.md). For each whole form chosen at each of three named sites, add corresponding coefficients on the common simplex; take the maximum only after adding.
2. Start the exceptional-path bank with the seven original selectors plus one selector maximizing each individually named coordinate. The result of each selector is still an entire valid vector. Use the guiding mixture cuts only if the initial bank does not certify the target.

Reproducible overlay: in that pinned replay, add the function below.
```js
function mixSame(A,C,T) {
 for(let m=1;m<7;m++) {
  let z=-Infinity;
  for(let j=0;j<A[0].length;j++) {
   let a=0;
   for(let k=0;k<3;k++) a+=(m>>k&1)?C[k]:A[k][j];
   z=Math.max(z,a);
  }
  if(z<=T)return true;
 }
 return false;
}
```
Add the following as another sufficient alternative inside the `bit[h]===0 && bita[j]>=0` test, alongside the two existing alternatives:
```js
mixSame([up[i],up[j],U[h]],[K(k+1,i),K(k+1,j),K(k,h)],T)
```
Replace the selector declaration in verify with:
```js
const modes=[3,1,11,8,5,9,10,...Array.from({length:n+1},(_,i)=>a=>a[i])];
```
Replace the driver with `console.log(verify(16,310,18000))`. The output is `[16,2,173.113128]`: only two turn words need the enlarged bank, and both pass strictly. The basic certificate still covers the other paths only at the target of 180, so the displayed 173.113128 is **not** a claimed global bound. For deficits ≥M/310 the trivial bound is 155δ. The optimizer selects weights, and the weighted coefficient inequalities are checked over integers, not by tolerance.

The same replay tested depth 17 at target 246 and returned 247.8 on its two bottleneck paths; it does not beat [the shared-half-bit depth-17 bound](https://github.com/eliottcassidy2000/math/blob/3df479d5950bec48ecfeb0d4c31e617f7d6af220/research/erdos-gilbreath-shore-aware-balanced-loss-depth-seventeen.md).

Three transfers: [rooted observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) favor the coordinate selectors; the [K4 historical receipt](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md) prevents feeding uncertified bits into later folds; [finite witness banks](https://github.com/eliottcassidy2000/math/commit/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) motivate using expensive weighted certificates only after the cheap test fails.

## Depth 18 continuation

The same scanner at `verify(18,660,43000)` returns `[18,0,0]`: all 131,072 reflected turn words already pass the basic mixed cap-bit ledger, so no adversarial selector is needed to certify **430**. The large-deficit fallback is 330. The zeros count extra certificates, not endpoint deviations. This is an upper bound for arbitrary real deficits.
