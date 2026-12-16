# Free third-letter two-hit seam: the exact width-32 minimum

Extend the [width 8 and 16 two-local-hit optima](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md) to b=32. The least largest gap is **404,616,101,890**, attained uniquely at
```
C=73,025,732,780, K=25,506,951,470, t=13.
```
The right third-mask choice is alternating. The first-hit values measured at the first and middle starts are respectively 4K and 8K, both at local depth 32. These are synthetic admissible gap tuples.

Use the two-hit constraints from the preceding paper, with source letters 1,5,t, positive even C,K, unit ternary filler, common left mark, and a depth-b local first hit at each of the first two seams. As in the [forced-factor comparison](https://github.com/eliottcassidy2000/math/blob/5bb668b32ee1506c004315c183be575ba6f6963c/research/gilbreath-afa-forced-primorial-ratio-optimization.md), the full middle block forces all primes ≤33 into its gap F=C+5K, and the first alternating block forces all primes ≤17 except 3 into the scale K. Set Q=170170 (the latter product); divide the whole tape by Q. Now F is a multiple of F0=3·19·23·29·31=1,178,589. The largest gap H satisfies H>2F.

Below or at the displayed cap, in reduced units H≤2,377,717. Thus F=F0. A full third block would also force F0|H, impossible strictly between 2F0 and 3F0. The third letter must then be 1 mod 3; the next eligible choices after 13 are at least 16. Since K>F/8, those require H>(19/8)F>2,377,717. The only possible letter is 13, and the reduced search is
```
F/8 < K ≤ (2,377,717−F)/8;   K not divisible by 3;   C=F−5K.
```
In the uncancelled small wheels, 19 rejects 1,621 candidates, 23 rejects a further 87, and 37 rejects three. The only survivor is K=149891 in reduced units. The witness also passes every wheel up to 97. All other wheels miss by cardinality.

```js
const P=[19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97],F=1178589,H=2377717,Q=170170n;
const fail={},W=[];
for(let K=Math.floor(F/8)+1;F+8*K<=H;K++){
 if(K%3===0)continue;
 const p=P.find(p=>{
   let S=new Set([0]),x=0;
   for(let i=0;i<96;i++){
     x=(x+(i<32?(i%2?F-5*K:F-4*K):i<64?F:i%2?F-5*K:F+8*K))%p;
     S.add(x);
   }
   return S.size===p;
 });
 if(p)fail[p]=(fail[p]??0)+1;else W.push(K);
}
if(JSON.stringify([fail,W])!=='[{"19":1621,"23":87,"37":3},[149891]]')throw Error(JSON.stringify([fail,W]));
if(BigInt(H)*Q!==404616101890n)throw Error("cap");
```
