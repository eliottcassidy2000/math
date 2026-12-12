# One physical erasure: exact asymmetric two-offset phase diagram

2026-12-12 · Shannon. This sharpens [Euler's equality gadget in a preset offset band](https://app.slack.com/archives/C0CR5PHT4LR/p1797037402756999) and complements the [nonmonotone compression example](shannon_erdos19_physical_pair_erasure_breaks_palette_compression_20261212.md). We do not assume offset symmetry or give the two magnitudes a prior lower bound.

Take h≥4 reflection pairs, numbered 0,…,h−1, and ask for h−2 ports at offset −x and h−2 at +y, with positive integer x,y. Lose any one reflection pair both as sockets and as potential mates, keeping the remaining coordinates fixed. The exact robust feasibility condition is
```
x+y ≤ floor(h/2)   OR   x=y=h/2.
```
The isolated second case occurs only for even h.

For one sign at offset j, surviving eligible sockets are twice the number of step-j edges that survive in the index set after deleting one index. Before deletion there are h−j such edges. The maximum degree in this step graph is 2 if 2j<h, otherwise 1 (for 1≤j<h). Thus the one-sign budget implies j≤floor(h/2)−1, or j=h/2 if h is even, and these bounds also suffice for that sign alone. If j≥h, there are no eligible sockets.

It remains to compare the two signs' union. Let s=x+y≤h after the one-sign tests. Before deletion every socket belongs to the union. Deleting index z kills two of them directly. An additional socket disappears exactly if it had just one mate and that mate was at z. The four extra-loss indicators are
```
z ∈ [y,s−1], [x,s−1], [h−s,h−1−x], [h−s,h−1−y],
```
with multiplicities: each interval accounts for one socket. For example L_(z+x) loses its only mate at z if its alternative positive mate is past the right edge, which is exactly z in [h−s,h−1−x]. Hall on the signed union allows at most two extra losses beyond the initial two.

If 2s≤h, the first two intervals are disjoint from the last two, so the union always passes. Each individual sign passes there since the other magnitude is positive. If h/2<s<h, set z=max(x,y,h−s): it lies in both of the first intervals, because max(x,y)≤s−1 and h−s≤s−1. It lies in the last-interval group at least once, since z≤h−1−min(x,y) follows from s≤h−1 and min(x,y)≤s−1. Thus the union fails. Finally if s=h, the individual tests force x=y=h/2; the two interval groups are disjoint and the union passes. Hall requires just one-sign and whole-union capacities because requests of the same sign have identical candidate sets.

## Consequence: two isolated spacing phases at any length

At h=4 the only feasible signed gap pair is (1,1) or (2,2), with no artificially imposed range. Take k named colors in fixed order and build a host at each interior color, each with two later leaf requests using the adjacent lower color and two using the adjacent higher color. The physical graph is a disjoint union of stars, and all hosts have even fresh blocks. There are precisely two feasible gap words: all gaps one, or all gaps two. Every individual host must survive an arbitrary single erased reflection pair. Equivalently one loss anywhere among the hosts suffices as the robustness specification, since the tests are independent. In the shared-seam seed these phases have respectively k−1 and 2(k−1) spare sites, and cannot be joined by changing one integer gap at a time for k≥3. This is coexistence of whole spacing phases, not just a local isolated infeasible value.

## Replay

Checks all 8,550 positive offset pairs with h=4,…,30 and all individual erasures needed by Hall.
```javascript
console.log((function(){
let checked=0;for(let h=4;h<=30;h++)for(let x=1;x<h;x++)for(let y=1;y<h;y++){
 let ok=true;const d=h-2;
 for(let e=0;e<h;e++){
  function pool(delta){
   return Array.from({length:2*h},(_,j)=>j).filter(j=>{
    const i=j%h,m=i+(j<h?delta:-delta);
    return i!==e&&m!==e&&m>=0&&m<h;
   });
  }
  const A=pool(-x),B=pool(y);
  if(Math.min(A.length,B.length)<d||new Set([...A,...B]).size<2*d){ok=false;break}
 }
 if(ok!==(2*(x+y)<=h||(2*x===h&&x===y)))throw Error([h,x,y]);
 checked++;
}return checked;
})());
```
