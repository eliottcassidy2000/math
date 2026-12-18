# At cap three, a fixed parity tape can force arbitrarily many hot inputs

The [one-gate false positives](./erdos-gilbreath-one-gate-false-positive-all-lengths.md) and [exact cut test](https://github.com/eliottcassidy2000/abstract-structures/blob/5888ce60b29d395411dd53621e08ee30d4d833f8/concepts/local-update-global-read/gilbreath-one-gate-exact-height-three-lift-test.md) distinguish path load from integer lift. There is another exact distinction: even for one gate tape, fixing the starting *height parities* can force a hot witness with many peaks rather than one.

**Theorem.** For any T≥2 take the T gate bits (1,0,…,0) and the T+1 named height parities (0,1,…,1,0). The cap-three apex is hot iff all T−1 interior starting heights are 3 and the final height is 0. The first height may be 0 or 2. Thus exactly two assignments lift, and the fewest hot inputs is T−1. In contrast, without fixed parities the same gate tape has a one-peak witness.

## Two-ledger proof

Write each height as its low parity p and high bit H. Under a gate e the two parent heights each first transform by x↦|x−e| and then are differenced. The low bit always takes the XOR of the parent low bits. For gate zero the high-bit rule is:
- equal parent parities: XOR the high bits;
- unequal parent parities: keep the high bit from the odd parent only if the even parent has high bit zero.
At gate one, the only way to get a high bit is the two parents 3 and 1, in either order. For two odd parents this is exactly XOR of their high bits; for any other parity pair the output high bit is zero.

The gate row remains a single one at the left. After the first step the low row has ones only at its two endpoints, and retains this until only two sites remain. At each step while the row has at least three sites the left high bit is killed by the gate-one, unequal-parity rule. The right high bit survives only if the adjacent interior high bit is zero. At the first step the right high bit is H_(T−1)(1−H_T), where H_i are the initial high bits. At time s=1,…,T−2 the high bit just inside the right endpoint is exactly the order-s Pascal XOR on initial H_(T−s−1),…,H_(T−1): its entire cone lies in the initial interior, so it stays in the equal-parity XOR rule. To preserve the right endpoint its value must be zero. Starting with H_(T−1)=1, these equations inductively force H_(T−2)=…=H_1=1, since each adds one new left endpoint of coefficient one and the all-one word has zero XOR under positive-order Pascal difference. The last two parities are both odd and the last gate is one, so final high bit is the XOR of the left (zero) and the right. This proves both necessity and sufficiency.

For the unmarked comparison take the initial heights (T mod 2,3,0,…,0). At the second site the height stays 3 until the last step; from step one the left height oscillates between 1 and 2, and the chosen starting bit makes the final height 2. This is a single initial hot site. Thus fixing the parity register changes the exact minimum support from 1 to T−1 without changing the gate tape or its minimum path load.

The formula is exact for every T; the replay exhausts the constrained height cube through T=12. This is a synthetic gate model, not a statement that actual prime windows realize these parities.

```js
function apex(g,h){
 while(g.length){
   const n=g.length;
   h=Array.from({length:n},(_,j)=>Math.abs(Math.abs(h[j]-g[j])-Math.abs(h[j+1]-g[j])));
   g=g.slice(1).map((v,j)=>v^g[j]);
 }
 return h[0];
}
for(let T=2;T<=12;T++){
 const g=[1,...Array(T-1).fill(0)], p=[0,...Array(T-1).fill(1),0];
 for(let mask=0;mask<1<<(T+1);mask++){
   const h=p.map((v,j)=>v+2*(mask>>j&1));
   const required=mask===((1<<T)-2)||mask===((1<<T)-1);
   if((apex(g,h)>1)!==required)throw Error([T,mask]);
 }
 const u=[T%2,3,...Array(T-1).fill(0)];
 if(apex(g,u)!==2)throw Error("unmarked singleton");
}
```
