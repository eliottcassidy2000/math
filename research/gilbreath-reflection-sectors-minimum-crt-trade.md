# Odd and even hidden CRT trades have different minimum sizes

Continue the [minimum blind trade](https://github.com/eliottcassidy2000/math/blob/064a10a16ab93dc436ad0684223d0eb992a82505/research/gilbreath-wheel-blind-trade-minimum-support.md) and the [even-sector cut witness](https://github.com/eliottcassidy2000/math/blob/c6f561c337bef16c409fcb696f9d7f40f8275c48/research/gilbreath-255255-even-full-conductor-cut-obstruction.md). On a product of k finite sets, each with a fixed-point-free involution, let J be simultaneous reflection. A blind trade has zero line-sums. For a nonzero trade with Jf=εf, ε=±1, the sharp support and positive integer mass are

| Sector | Minimum support | Minimum positive integer mass |
|---|---:|---:|
| ε=(−1)^k | 2^k | 2^(k−1) |
| ε=−(−1)^k | 2^(k+1) | 2^k |

The second sector only exists if some factor has at least four points. Indeed every coordinate support is reflection-invariant and has even cardinality. If all are of size two, each pair is antipodal and the zero line conditions force one checkerboard, of sign (−1)^k under J. Otherwise some coordinate has at least four populated slices, each with at least 2^(k−1) nonzero entries from the zero-line lemma. For sharpness in the second case, use the difference between the indicators of two distinct antipodal pairs on the four-point axis (an even zero-sum vector), and a difference on one antipodal pair on each other axis. Integer mass follows from zero total and unit magnitudes. This is a support statement, not a claim about the dimension or norm of the sector.

## Exactly one count at the required cutoff, even with the entire odd spectrum fixed

For the six-prime wheel W=255255, the 64-cell antipodal checkerboard with local residues {1,−1} crosses the given mark by −1: respectively 16 positive and 17 negative entries lie in the marked set. It is even, so changing one unit of its amplitude changes no odd character and no proper CRT margin. Moreover the disjoint bank of all 1,440 antipodal checkerboards has sum of absolute mark values 1321. Start with the symmetric baseline of the even-sector note, of mark count 172838627541. Give each checkerboard amplitude 25334 with the favorable sign, then add amplitude 1308 to the negative of the {1,−1} checkerboard. The mark count is exactly 172872095063; reducing the extra amplitude by one yields the adjacent witness. Nonnegativity holds because all baseline entries exceed 3.75 million (maximum correction 26642). Thus the full even-conductor obstruction crosses the exact stated cutoff with just 32 occurrences moved between the two witness histograms. Both still fail the [proper mod-15 route test](https://github.com/eliottcassidy2000/each-problem/blob/60635dc1cc0d83d373f6138214d41e949bec7d5a/gilbreath/three-loss-proper-wheel-route-cuts-and-full-conductor-blindness.md), since neither proper margin changed. This compares two count arrays, not two prime blocks.

```js
const W=255255, p=[3,5,7,11,13,17], d=Array(1440).fill(0);
let base=[0,0];
for(let u=1;u<W;u++){
  let j=0,s=1;
  for(const q of p){
    const r=u%q;if(!r){s=0;break;}
    const z=Math.min(r,q-r);
    j=j*((q-1)/2)+z-1;
    if(r!==z)s=-s;
  }
  if(!s||(u-5141+W)%W<127627)continue;
  d[j]+=s;
  if(j===0)base[+(s<0)]++;
}
if(base.join()!=="16,17"||d.reduce((n,x)=>n+Math.abs(x),0)!==1321||
   172838627541+25334*1321+1308!==172872095063)throw Error("fixture");
```

## Sharp amplitude for the disjoint local-antipodal bank

The preceding witness can keep every local-antipodal coefficient at or below **25335**. Start all coefficients at favorable amplitude 25335. The gain overshoots the target by exactly 13; decrease the amplitude by 13 in the gain-one cube. Decreasing it there by 14 yields the adjacent witness. This bound is optimal **within this fixed disjoint bank**, since each amplitude bound M permits total gain at most 1321M and 1321×25334 is too small. In comparison the [concurrent opposite-cube construction](https://github.com/eliottcassidy2000/math/blob/da48207a054bc9ea9148b85c75d5f1fd932d7166/research/ramanujan_gilbreath_full_wheel_antipodal_parity_blindness.md) calculates absolute gain 849 for its even bank and also gives an explicit minimal odd-sector unit witness. The two banks differ: here every local cube is itself reflection-invariant. No claim of a globally optimal amplitude, beyond this bank, is made.
