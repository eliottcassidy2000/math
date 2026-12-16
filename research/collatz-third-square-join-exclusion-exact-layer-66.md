# Fixed Collatz pair: third fresh raw-square join excluded through 66 steps

Extend the [65-step exclusion](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-third-square-join-exclusion-65-marked-prefix.md). For the two specified length-32 fresh square joins on the original common seed, no smaller positive source can supply a third fresh raw-square join at a later landing of the initial repeated 110 ascent, through reverse length **66**, uniformly over k≥7. This is a fixed-pair statement, not an exclusion at 32 for other tape pairs or a proof of Collatz.

Check only exact depth 66, since smaller depths are already excluded. Retain the whole prefix traversal and exact integer landing/height bounds from the earlier proof. The marked ternary and height tests leave **7,973,334** tapes at that depth. **403,795** pass the dyadic test, and only **28** need full linked exponent phases after the local factor, small-prime, and shallow ternary tests. All 28 are eliminated. The largest prime used by the full phase test was **4,801**.

## Replay

Use the two blocks and the underlying 61-step functions from the linked 65-step note. In the first block change the terminal-record condition from
```js
if(a<D || a*B0+b<(B0-5n)*D){
```
to
```js
if(l===L && (a<D || a*B0+b<(B0-5n)*D)){
```
Leave the continuation pruning unchanged. The earlier continuation envelope is valid for every descendant up to the cap, so replacing the terminal test cannot remove a legitimate depth-66 tape. It is optional to omit storing tape strings; all tests use the affine parameters.

Replace the final driver by:
```js
const result=enumerate(66);
assert(result.counts.join()==="7973334,403795");
let full=0,high=0;
for(const t of result.surv){
 let z=check(t);
 if(z==="open")z=test3(t,3000)||"open";
 if(z==="open"){
   z=exactVeto(t,10002);full++;
   assert(z!=="open");
   if(z!=="phase")high=Math.max(high,Number(z));
 }
}
assert(full===28&&high===4801);
```
The use of a shared Pell exponent, not three independently selected local square roots, is unchanged. This is an exclusion for these marked landings and this seed family only.
