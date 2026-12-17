# The 24-piece diagram has a sharp area perturbation threshold of 3,465

Take the [published 24-piece labeled contact diagram](https://github.com/eliottcassidy2000/abstract-structures/blob/53d0383b7f57aa1821f61af196c9949e9852c7c6/research/mondrian-24-two-axis-parity-sieve-and-sharp-reads.md) with its fixed outside rectangle, full widths and heights, and original areas A=8,870,400. Allow any positive integer side lengths on the same contact diagram. We ask for a distinct realization with the smallest possible maximum error |w'_i h'_i−A|. The exact answer is **3,465**. There is a distinct actual rectangular tiling at that threshold. This strengthens the [positive uniqueness for zero area error](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md); it does not vary the diagram.

Let Δw=w'−w and Δh=h'−h. Width differences add to cuts on the vertical contact graph with zero boundary potentials; height differences obey flow conservation on that graph. Hence Δw·Δh=0. For integer lengths, if Δw_i and Δh_i have the same nonzero sign then the absolute area error at that tile is at least w_i+h_i−1, by comparing with decrementing or incrementing both sides by one. For the fixture the least w_i+h_i−1 is 5,987, at tile 19. Therefore when the maximum error is below 5,987, every summand Δw_i Δh_i is nonpositive, so every summand is zero.

Consequently an error cap E<5,987 has reduced the problem to two single-axis weighted cuts. Width changes may occur only on edges whose original height is at most E: on a changing edge the other side is unchanged, and the area changes by at least its original height. The same condition swaps axes for height changes. In each axis graph merge the two boundary vertices, or simply mark both as already reached. Process edges in descending opposite-side length. Every vertex connected to a marked boundary by edges of weight >E has fixed coordinate under an E-capped change. A free component first appears at E=3,960 for the width graph and E=3,465 for the height graph. Thus E<3,465 fixes every coordinate.

At E=3,465 the horizontal coordinate 7,890 can move by one unit; its incident tiles are 10,12,18 with widths 1,540, 1,925, and 3,465. All other coordinates are unchanged. The move is an increasing piecewise-linear reparameterization of that axis, so it preserves the actual rectangular tiling and contact diagram. Exactly those three areas change, and their maximum change is 3,465.

## Contact-graph replay

Use the full coordinate arrays H,V (not half-heights) from the [second-bit replay](https://github.com/eliottcassidy2000/abstract-structures/blob/c9cc16e6807864163a82c0e2e62f1dbca4569de6/research/mondrian-24-second-bit-lifts-and-exact-clean-banks.md):
```js
const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
function firstFree(G,weights){
 const vs=[...new Set(G.flat())].sort((a,b)=>a-b);
 for(const t of [...new Set(weights)].sort((a,b)=>a-b)){
  const fixed=new Set([vs[0],vs.at(-1)]);
  for(let j=0;j<vs.length;j++)
   G.forEach(([a,b],i)=>{if(weights[i]>t&&(fixed.has(a)||fixed.has(b))){fixed.add(a);fixed.add(b);}});
  const free=vs.filter(v=>!fixed.has(v));
  if(free.length)return [t,free];
 }
}
const signedCuts=G=>[...new Set(G.flat())].sort((a,b)=>a-b).slice(1,-1)
 .map(v=>G.map(([a,b])=>+(b===v)-+(a===v)));
for(const a of signedCuts(V))for(const b of signedCuts(H))
 if(a.reduce((s,x,i)=>s+x*b[i],0)!==0)throw Error("cuts not orthogonal");
if(Math.min(...w.map((v,i)=>v+h[i]-1))!==5987||
 JSON.stringify(firstFree(V,h))!=="[3960,[5376,7168]]"||
 JSON.stringify(firstFree(H,w))!=="[3465,[7890]]")throw Error("threshold");
```

Structural crosswalk: the [two-axis parity sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/53d0383b7f57aa1821f61af196c9949e9852c7c6/research/mondrian-24-two-axis-parity-sieve-and-sharp-reads.md) supplies the contact duality; the [shared-tile CRT phase calculation](https://github.com/eliottcassidy2000/math/blob/bba8894e2a383989d72be138ef6875f130e1a200/research/mondrian-two-prime-rounding-superadditive-merged-gaps.md) is a contrast, since here the signed area inequality rules out positive cross-terms; [joint-read fault budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/13a13cf7530bb171e61fe7de2fb6e2dbab0b98af/research/mondrian-24-joint-two-bit-certification-exact-fault-banks.md) price discrete observations rather than perturbations to the geometric object.

## Congruence-preserving perturbations
If every side length is fixed modulo q, a nonzero same-direction change on both sides causes error at least q(w+h−q)≥q(5988−q). For q≤2523 and error strictly below 3465q, this again forces disjoint change supports. The graph thresholds therefore scale by q. For 1≤q≤959 the bound is sharp: move the horizontal line at 7890 down by q without crossing the previous line at 6930. In particular fixing parity doubles the sharp threshold to 6930. This is in contrast with the [mod-4 observation budget](https://github.com/eliottcassidy2000/math/blob/5837cbd70ecf281e27a4910784762c5f8ca8f616/research/mondrian-24-joint-two-bit-tile-fault-budgets.md), which is unchanged by supplying the entire published parity placement.
