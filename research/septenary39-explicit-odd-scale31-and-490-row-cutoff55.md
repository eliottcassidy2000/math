# Explicit odd scales on the 490-row Fano pool: 31 works, and every scale from 55 on

The [490-row minimum-support theorem](https://github.com/eliottcassidy2000/math/blob/2ff422cb0821c785f43674a54d5d931ec54de27b/research/septenary39-minimum-eight-lift-pool-odd-scale-490.md) gives cofiniteness on four pools without a numerical cutoff. On its pool 80, the seven exact coefficient lists below give **nonnegative** Singer-invariant lifts at scales **8, 12, 31, 35, 41, 45, and 50**. One pool suffices for all seven. In particular scale 31 has 1,209 rows counted with multiplicity, on at most 490 named permutations.

This uses the order-seven Singer cycle, not its order-21 normalizer. The [normalizer minimum on this pool](https://github.com/eliottcassidy2000/abstract-structures/blob/f84455cfe846c8c7b3449195e7f559400812b179/abstract-concepts/septenary39-normalizer-positive-minimum-on-490-row-pools.md) is 55 for odd scale. The verified 31 witness shows a strict difference when the extra symmetry is dropped. Neither comparison asserts that 31 is minimal under sevenfold symmetry or without symmetry.

## Explicit cutoff and small signed certificate

The displayed lifts give scales in residues 0 through 7 mod 8 at

    0, 41, 50, 35, 12, 45, 31+31, 31.

Adding copies of the scale-eight bank stays in the same pool. For each residue the greatest integer below its displayed starting point in its own class is eight less than that point. The maximum of those last unfilled positions is 54, so every scale at least **55** works on this pool. This is a constructive upper bound on the conductor, not a proof of failure at 54.

The same coefficients immediately give a tangible signed unit lift: subtract four copies of the scale-eight bank and one copy of the scale-twelve bank from the scale-45 bank. The result is D and uses 290 negative rows counted with multiplicity. This is an explicit signed witness, not a minimum-negative-mass theorem and not a width-39 solution.

## Exact integer verification

Use the setting and Singer orbit setup of the [490-row support replay](https://github.com/eliottcassidy2000/math/blob/2ff422cb0821c785f43674a54d5d931ec54de27b/research/septenary39-minimum-eight-lift-pool-odd-scale-490.md) through its sorted array `L`, before `tested`. In each string a base-36 digit is a nonnegative multiplicity for the corresponding ascending Singer orbit ID of pool 80. For verification each string is expanded on **all 1,225 cells**, not only representative cells. Floating-point integer optimization was used to search for lists, not as a proof of the displayed identities or of infeasibility.

```js
const pool80=L.find(x=>x.mask===80);
const W=[[8,"1010111111010102101010101110010000112101010100220121200011001001001111112121"],[12,"3000212111101104011101303001111100234111111011111111111100110110111111021212"],[31,"505251215100255e00223113560200212306a5021646015532d1331212013510402322131995"],[35,"912233512132451g03610032810100054337c660443134351270112403350600233313209e37"],[41,"534352653501113a603153e3306046121045e222037132753534733400340024404344233032"],[45,"406263564622224a124051a2465417302157e304132501993555904043105015045456203195"],[50,"0670505c04050661702470m005542a006050h042222702cc0606c00033003027028886710101"]];
const got=new Map;
for(const [t,s] of W){
 const a=[...s].map(x=>parseInt(x,36)), C=new Int32Array(1225);
 if(pool80.n!==490||a.length!==pool80.U.length)throw Error("pool");
 const count=new Map(pool80.U.map((g,j)=>[g,a[j]]));
 let mass=0;
 for(let j=0;j<perms.length;j++){
  const z=count.get(orbit7[j])??0;
  if(z){mass+=z;for(const k of cells(perms[j]))C[k]+=z;}
 }
 if(mass!==39*t||C.some((z,i)=>z!==t*desired[i]))throw Error("certificate "+t);
 got.set(t,a);
}
const signed=got.get(45).map((v,j)=>v-4*got.get(8)[j]-got.get(12)[j]);
const neg=signed.reduce((n,x,j)=>n+Math.max(0,-x)*X7[pool80.U[j]][0],0);
if(neg!==290)throw Error("signed cost");
```
