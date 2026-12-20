# Sharp full-distance seam observer from parity and simultaneous cancellation

Work inside the [5,000-gap row-174 window](https://github.com/eliottcassidy2000/math/blob/02a8ccc21a3a2666207ff2d3ad39caad9a1b5713/research/gilbreath-row174-single-bit-seam-full-fault-bank-classification.md), with baseline wheel and critical cut B=5417988. The legal target class is exactly the value at B (displacement 0 for a good row, −1 for a bad row). Write D=2t+e+1 for t wrong replies and e erasures.

| Acceptance target | Fixed exact-sum optimum |
|---|---:|
| Actual tape versus all bad rows | max(D,2D−4752) |
| Every good row versus every bad row | max(D,2D−4436) |

Both formulas hold for 1≤D≤5000 among distinct physical intervals of this window. **A single tailored bit per interval suffices for the upper bounds.** D>5000 is impossible even with full sums: the two pure tapes differ only at B, with only 5000 possible incident intervals.

**Simultaneous lower bound.** The pure pair forces at least D intervals touching B. For the actual-only target, enumerate possible local paths between adjacent singleton layers. An anchor can cancel its B-interval on a bad tape exactly when its displacement can equal −1. There are 248 such anchors; in every singleton block all its canceling anchors can attain −1 on one and the same local path. Combine the blocks to obtain one bad tape canceling all 248.

For the all-good target, the same replay on pairs of local paths shows that all 564 individually unsafe anchors can cancel simultaneously on one good/bad pair. Here canceling means that the anchor's good displacement equals the bad displacement plus 1. Local choices on the two tapes may differ, but both are legal, and the critical block offers exactly the two independent B states while its neighboring cuts are fixed. Thus no more than M=4752 or 4436 incident intervals can detect the corresponding saturated pair. If the bank has size K and at least D incident intervals, the separation is at most M+K−D. This proves both lower bounds.

**Matching upper bounds.** Select D incident intervals, exhausting the M safe partners first. For each additional partner u, also query the distinct interval from u to the neutral starting cut a=5415500. Actual-only: use exact-reference equality bits. If the B check cancels, the u-to-a check detects displacement −1. Universal: use parity bits of the normalized displacement difference. A subtotal difference from reference is always even in half-gap units, so ask whether the subtotal equals its reference **modulo 4**. The resulting yes/no bit compares endpoint displacements modulo 2. Every exact-safe partner has only even displacement options ({0} or {0,±2}), so the safe B intervals alone distinguish all good/bad pairs. For every other partner, either the B check or the neutral check differs across a good/bad pair because the B displacement differs by 1. Thus distance is at least D.

**Reproduce the saturation audit.** Build the baseline forward/backward linked layers A as in the prior note, with candidate displacements in units of four prime positions; build the corresponding two band choices at each gap. Split into blocks at singleton layers. For each block enumerate all local paths and retain their sorted sequence of successive cut displacements. For each predicate below, take the union of all detected offsets and the maximum number detected by any one admitted ordered pair of paths. Exclude B itself everywhere. The union size equals the maximum in every block for the two exact predicates; the modular actual predicate also saturates. The all-good modular predicate fails saturation in three explicit local blocks, so the exact proof does not automatically give a modular all-good optimum.

```js
// P: arrays of successive layer displacements for local paths.
// start: the block's absolute starting cut. Exclude B.
const tests=[(x,y)=>x===-1,(x,y)=>(x+1)%3===0,
             (x,y)=>x+1===y,(x,y)=>(x+1-y)%3===0];
const result=tests.map((test,m)=>{
 let union=new Set(),best=0;
 for(let x of P)for(let y of (m<2?[x]:P)){
  let n=0;
  for(let k=0;k<x.length;k++)if(start+k+1!==5417988&&test(x[k],y[k])){
   union.add(k);n++;
  }
  best=Math.max(best,n);
 }
 return [union.size,best];
});
```
Sum of union sizes: (248,249,564,568). For the fourth predicate, the only (start,end,union,maximum) failures are (5416253,5416260,6,4), (5416446,5416450,3,2), (5418703,5418707,3,2). The 410 nonsingleton blocks have at most twelve paths each. The mod-3 actual-only formula, obtained by the same one-partner compensation with mod-3 match bits, is max(D,2D−4751). All claims are finite and local to the specified window.
