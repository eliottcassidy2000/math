# Exact high-area acceptance can stop before the final mismatch without tail inflation

The [early-prefix upper envelope](https://github.com/eliottcassidy2000/each-problem/commit/9060389cbeaf92213d8fb1b182b1b08f75035c8e) gives a tradeoff between earlier ordinary depth and a larger high-area reference event. We can also stop on an exact positive or negative certificate, with **no inflation of the full-area tail**.

After k fair mismatch signs let r=|S_k|, b=A_k and h=m−k. The largest completion area is U=b+hr+h(h+1)/2, obtained by stepping away from zero. The smallest is
 D=b+jr−j(j+1)/2+ceil((h−j)/2), j=min(r,h),
obtained by stepping toward zero until reaching it, then oscillating. These are attainable since signs are freely chosen, and bound every path by the one-step radius limit and nonnegativity. Stop at the first k such that U<a (reject) or D≥a (accept). Otherwise both a low and a high completion exist, so no deterministic observer reading signs in order can decide the threshold before this stopping rule. The decision is exact for every sign word, including the equality case.

## Literal positive integer capacity

For a fixed gap, run that observer on actual mismatch signs, stopping also at the first correction threshold or finite ordinary cap. A bank whose observed area is ≥a must have encountered acceptance by its actual final observed sign, since then b≥a and D≥b. It cannot have encountered rejection beforehand. Stop reading ordinary bits at the first accept/reject/physical cap. Each accepting leaf is a genuine prefix-free dyadic cylinder at its own ordinary depth L. Under Haar, reference acceptance implies A_m≥a after fair padding; hence its probability is at most the original high-area tail, not the larger U-prefix tail at a fixed k. Interval capacity then gives exactly
 Σ_accepting leaves w_C / [2^L ceil((X−Δ)/2^L)] ≤ Pr_Haar(A_m≥a).
Sum over gaps with their own denominators or use an upper bound on the actual accepting leaf capacities to extract a concrete pair. This is stronger than forcing all high-area pairs to read m mismatches, but a smaller ordinary depth is not inferred from the number of saved mismatch signs (the waits may be long). It also does not choose the permanent bank.

## Exact sign-read example
At m=64, a=1300, there are 105251991346252 accepting full sign words out of 2^64. The optimal sequential rule first accepts at k=37 and first rejects at k=14. Accepted paths need a mean 56.282042 mismatch signs instead of 64, rejected paths 18.218040, overall 18.218257. This is an exact fixed-horizon fair-sign computation, not a probability estimate for ordinary positive Collatz starts.

```js
let m=64,a=1300,D=new Map([["0,0",1n]]),accept=0n,reject=0n,E=0n,Lhist=[];
function lower(r,h){let x=Math.min(r,h);return x*r-x*(x+1)/2+Math.ceil((h-x)/2)}
for(let k=0;k<=m;k++){
 let N=new Map(),A=0n,R=0n;
 for(const [key,c] of D){
  let [r,b]=key.split(",").map(Number),v=Math.abs(r),h=m-k;
  let U=b+h*v+h*(h+1)/2,L=b+lower(v,h);
  if(U<a||L>=a){let z=c<<BigInt(h);if(U<a){reject+=z;R+=z}else{accept+=z;A+=z}E+=z*BigInt(k);continue}
  for(let d of [-1,1]){let y=r+d,key2=y+","+(b+Math.abs(y));N.set(key2,(N.get(key2)||0n)+c)}
 }
 Lhist.push([k,A,R]);D=N
}
if(accept!==105251991346252n||accept+reject!==2n**64n)throw Error("census");
console.log(Number(E)/2**m,Number(Lhist.reduce((u,[k,A])=>u+BigInt(k)*A,0n))/Number(accept));
```

Archive links: [selected area quantile](https://github.com/eliottcassidy2000/math/blob/a3b889ad242578e51870dc6ba757477d54ee5ce6/research/ramanujan-collatz-exact-selected-area-quantile-capacity.md) gives the whole-bank mass condition; [source-preserving ternary refinement](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/collatz_wavelet_energy_20261013d.md) keeps the literal carrier; [observer-specific obstruction](https://github.com/eliottcassidy2000/math/commit/e0e62c04fff61b63a03eb71a954ffcdd6a670c6e) separates faithful data from efficient selection. The next target is controlling the ordinary wait to these accepting leaves or showing their actual integer capacities are too small.
