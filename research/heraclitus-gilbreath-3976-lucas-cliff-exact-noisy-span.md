# The 3,976→3,977 Lucas cliff with bounded-span noisy reads

[Littlewood's two-seed replay](https://github.com/eliottcassidy2000/math/commit/3e495bb6131d3659732ead8a0e26d8d379ef5b18) shows that on the later actual prime ancestry the normalized binary apex switches from the XOR of all D=3976 appended gaps to only the last gap at width D+1. Both have the same known additive constant one. Its separate prime-2 leading-one wall does not require appended parity reads. The result below is conditional on the stated finite replay only for that instance; the path theorem is independent.

## Exact interval-span price

Given D free binary gaps, allow one query for each distinct nonempty interval of length at most s, with no extra gap or lookahead. For e adversarial incorrect bits and r known erasures let q=2e+r+1. Set s=min(s,D), ℓ=ceil(D/s), c=ℓs−D+1. The exact fixed query budget for the XOR of all D bits is
```
ℓq + max(0,q−c)   if q ≤ s,
impossible (even adaptive) otherwise.
```
Thus the same two-terminal compression covers every noise level and every span, unlike the multi-terminal 4011 phase.

Proof: switch to prefix bits x_0=0,x_i, so every query reads x_i XOR x_j on a span edge. The target is x_D. The minimum Hamming distance between answers for opposite target values equals the minimum 0–D cut in the chosen graph. For a fixed query graph it must be ≥q, so the edge version of Menger's theorem supplies q edge-disjoint 0–D paths. Each needs ≥ℓ steps. Each ℓ-step path has first jump ≥D−(ℓ−1)s, so at most c such paths can have distinct first edges. For the matching construction, take the s paths whose first positive position is j∈{1,…,s}, advance by s while below D and then terminate at D. Different j have disjoint internal residue classes. Exactly c of them have length ℓ and the rest have length ℓ+1, so take the q shortest. Each path votes on the target, with at most e wrong votes and r spoiled votes. If q>s, an adaptive adversary uses the two inputs differing only in x_D: at each of their at most s differing queries, a common transcript can hide up to r of the differences with erasures and split the rest into at most e lies for each input.

At width 3977, the target is instead x_D XOR x_(D+1), in the same prefix coordinates with one more bit. With s capped at D+1, its exact fixed cost is 2q−1 if q≤s (one direct edge, s−1 available earlier common neighbors); otherwise impossible. Again at most one path can be direct and the final endpoint degree is s.

| Span | 3976 clean | 3976 one erasure | 3976 one lie | 3977 one lie |
|---:|---:|---:|---:|---:|
|2|1988|3977|impossible|impossible|
|3|1326|2652|3978|5|
|8|497|995|1493|5|
|64|63|126|189|5|
|1988|2|5|8|5|
|3976|1|3|5|5|

This quantifies what the coarse raw data can certify on either side of the carry. It does not turn the synthetic appended half-gaps into actual consecutive primes.

## Exact finite check of the path constructor

```js
let checked=0;
for(let D=1;D<=64;D++)for(let s=1;s<=D;s++){
 const l=Math.ceil(D/s), r=D-(l-1)*s, seen=new Set();
 for(let j=1;j<=s;j++){
  const p=[0]; for(let x=j;x<D;x+=s)p.push(x); p.push(D);
  if(p.length-1!==l+(j<r?1:0))throw Error("bad length");
  for(let i=1;i<p.length;i++){
   const k=p[i-1]+","+p[i];
   if(seen.has(k)||p[i]-p[i-1]>s)throw Error("bad edge");
   seen.add(k);
  }
  checked++;
 }
}
if(checked!==45760)throw Error(checked);
```
