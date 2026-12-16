# The exact nonic onset has at least 129 marked placements with large fibres

At the [exact first width 2²²](https://github.com/eliottcassidy2000/math/blob/be348a57eb43b5e26ac2bfecd2080726837b4f72/research/gilbreath-four-hole-nonic-exact-onset-4194304.md), fix the four-hole shape (1,16384). Reserving degree-five neutral end guards before Hadamard's fractional refit gives one verified core with **4096 intact pair slots at each end**. It supplies **129 first-hole positions**, from **378880 through 395264 in steps of 128**. At each position at least **2^128 different frozen flip subsets** satisfy the exact same nonic equations. This is not a prime realization or a numerical claim about the next degree.

## Guarded refit and exact checks

Take the exact onset replay at the pinned revision above, with its original argument list and sign convention. In `close`, immediately after the declarations of `reserved, init, gadget, O, extra`, insert:

```js
for(let j=0;j<b;j++) if(j<4096 || j>=b-4096){
  reserved.add(j);
  if(pop(j%64)%2) init.add(j);
}
```

Keep the repair loop's exclusion of all reserved slots. The initial guard flip sites are automatically subtracted in the fractional refit and remain untouched by subsequent switches. Replace the final assertions by the following (and keep the original independent Taylor check inside `close`):

```js
const v=close(193536,0,0,1,16384,32n,[18,17,17,15,16],0);
if(v?.flips!==196607||v.repairs!==8582||v.reserved!==41942||
   String(v.selectedFix)!=="6,1,5,1,7,1"||
   v.pre.join()!=="0,-282,-64069700,-8541108260606,-914990523921673607,-82905896324997291490691")
 throw Error("guarded replay");
console.log(v);
```

These final assertions and the original direct nonic test were executed. I also independently ran the unmodified onset witness successfully. For the lower-bound replay at the earlier pinned [exclusion](https://github.com/eliottcassidy2000/math/blob/f8f6c0eb9c41ee7df2bddd36e7e152e6e8b4146c/research/littlewood-gilbreath-four-hole-nonic-exclusion-through-2097152.md), `scan` stores the coefficient array itself as the fifth tuple element. If running that exact revision, replace `v.res.map(BigInt)` with `v.map(BigInt)` in `cert` to match it. With that representation fix I reproduced the reported 2²⁰ and 2²¹ lattice counts, including the survivor sequence 253952,151310,14501,13831,8473,0 on the last nonnegative shape. No mathematical condition changes.

## Why this gives families rather than samples

The signed orientation polynomial of a 64-pair guard is, up to sign and translation, ∏_(j=0…5)(1−Y^(2^j)). This has six zeros at Y=1. Under Y=X^8 it still has six zeros there; the fixed pair factor has order four, so its independent addition or removal preserves all source Taylor coefficients through degree nine. Complementing a guard simply negates its polynomial and is equally neutral. Each 64-pair guard uses 32 flipped pairs under either orientation.

Cut off both end pads; the remaining core, with its four holes, still satisfies the required equations. Translate it by any multiple of 64 in the range [−4096,4096] pair slots. All coefficients simply acquire the same shift factor (in X the exponent shift is eight times the pair offset). Refill the new end pads with whole neutral guards. Their combined length is always 8192 pair slots, giving 128 independent guard signs. A shift of 64 pair slots moves the first hole by 128 in the original block indexing. This proves the stated 129 placements and fibre sizes even at the endpoints, where all the guards lie at one end.

This is the six-moment counterpart to the [earlier five-moment octic guard families](https://github.com/eliottcassidy2000/math/blob/22491a9d92ecd160506bac496642d3d061603873/research/gilbreath-octic-onset-neutral-guards-876-exact-translates.md). The width still matters; the construction is not a sequence of prime gaps and never independently chooses their physical comparison signs.
