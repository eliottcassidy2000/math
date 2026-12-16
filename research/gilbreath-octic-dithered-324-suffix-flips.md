# Dither sensitivity: 324 suffix flips at the same frozen octic onset

Keep the (16,320) holes, the slab fitting, the physical prefix length 126976 and half-address 46872 of [the in-place repair construction](https://github.com/eliottcassidy2000/math/blob/4ad29175a0c0a7520ad5f9c0d8060ee94733d4a3/research/gilbreath-octic-1048576-dithered-in-place-repair.md). Change only its deterministic dither seed from 37035 to 37045. The exact frozen probe again vanishes through degree eight, but the number of suffix flips drops from 486 to **324**. The repaired support stops at pair slot 128288 (exclusive), leaving 2784 pair slots unused at width 2^20. The dither itself is not a probability model.

Replay by replacing the final entry point in the linked JavaScript with:
```js
const out=witness(0,32n,126976,46872,null,true,37045);
if(out.rep!==324||out.at!=="128288"||out.width!=="2^20"||
 out.initial.join()!=="0,18315,850405262,19599840680356,298943582411707730")
 throw Error("certificate mismatch");
console.log(out);
```
The unchanged witness function checks the exact original Taylor coefficients, legal orientations, and distinctness of the realized subset. Note the initial residuals here are larger at every nonzero grade than in the 486-flip witness: it is the supply of orientation-compatible in-place switches, not the size of the initial error alone, that controls the suffix burden. This is a frozen construction only.
