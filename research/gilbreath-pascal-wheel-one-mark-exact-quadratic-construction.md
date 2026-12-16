# Exact quadratic widths for two letters on a one-mark Pascal wheel

The [general p²/2 cap](https://github.com/eliottcassidy2000/math/blob/4709bf885a6d5593d046ec35a16bb7057213b681/research/gilbreath-pascal-submask-two-block-quadratic-prime-wheel-cap.md) has the correct order. At every prime p≥11 a single translated Pascal-submask can support two distinct letters for width b≥p²/9. Each letter may use its own starting residue; both avoid zero. This strengthens the [earlier quadratic-scale construction](https://github.com/eliottcassidy2000/math/blob/c1eeab0d3b62083aa897064d7272dc29f5db0f2a/research/ramanujan-gilbreath-two-amplitude-wheel-sharp-quadratic-scale.md). It is only a single-prime wheel, not a construction of consecutive prime gaps.

Normalize the filler to 1. Put b=Rk with R and k powers of two, R≥4 and k≥2. The submask f=b−R has exactly one mark per period R, at offset j after translation. **Some translation supports two distinct letters iff max(R,R+k−2)≤p−1.**

For necessity k−1 complete filler runs between marks each visit R consecutive addresses, so R≤p−1. At least one letter has nonzero return Δ, since the return is R plus the perturbation at the mark. Its complete runs start at successive translations by Δ, and the interval sumset bound gives at least min(p,R+k−2) visited residues. The bound is Cauchy–Davenport (or simply that adjoining a nontrivial cyclic translate to a proper nonempty subset of a prime cycle adds at least one point).

For sufficiency choose j=1, with perturbations −R and 1−R. The returns are 0 and 1. The former visits [2−R,1] in every period. The latter visits [3−R,1] in the first period and translates that interval by one each turn, giving length R+k−2 overall. Hence both miss a residue independently. For R=2 the exact condition is instead k+1≤p−1: the nonzero return already gives k+1 period-boundary addresses, and choosing offset zero and returns 0,1 attains that bound.

Let L be the largest power of two at most p/2. For p<3L use R=k=L, giving b=L²>p²/9. For p>3L use R=L, k=2L, giving b=2L²>p²/8 since p<4L. Both satisfy the exact condition. The formula attains the previously tabulated unrestricted dyadic widths at every p from 5 through 29, though it does not claim these are the only optimal masks.

Compare the [78-wheel transfer](https://github.com/eliottcassidy2000/math/blob/c2452c7b944da67722c0980b9509b77243a2e8ee/research/gilbreath-wheel78-two-port-transfer-no-multiturn-discount.md) and the [256 safe-swap wheel](https://github.com/eliottcassidy2000/math/blob/fd20b95d179ddf3b7ede4ad2807b65bde327bc41/research/gilbreath-wheel-256-safe-swap-family-and-hidden-seams.md): the point is to specify the return and the visited addresses, not just the masked gaps. The [square seams in the signed Collatz tables](https://github.com/eliottcassidy2000/math/blob/7e6856823d2ac7039daddb153c04d73ede8a04f8/research/aliquot-mersenne-receipts-and-collatz-square-seams.md) motivate checking compatibility of both marked returns, rather than only one at a time.

```js
for(let p=3;p<=59;p+=2){
 if(Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))continue;
 for(let R=2;R<=2*p;R*=2)for(let k=2;k<=2*p;k*=2){
  let any=false;
  for(let j=0;j<R;j++){
   let legal=0;
   for(let d=0;d<p;d++){
    let x=0;const seen=new Set([x]);
    for(let i=0;i<R*k&&seen.size<p;i++){
     x=(x+1+(i%R===j?d:0))%p;seen.add(x);
    }
    if(seen.size<p)legal++;
   }
   any||=legal>=2;
  }
  if(any!==(R===2?k+1<=p-1:Math.max(R,R+k-2)<=p-1))throw Error([p,R,k].join());
 }
}
```
