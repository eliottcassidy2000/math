# Literal Newton units in grades five, six, and seven

There are distinct-site signed switches paying exactly **+1** at grades 5, 6 and 7 with **32, 64 and 128 flips**, respectively. These flip counts are globally optimal by the [evaluation-at-minus-one bound](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md). That bound was known to be tight for an odd payment, not necessarily a literal unit. A separate pair of quartic units on the published frozen **(16,320)** board gives a grade-five change of **−4459** with 32 new, legal, unreserved flips. That board move is not a unit or a nonic witness.

## Two reflected quartic units suffice

Write A and B for the reflected Laurent polynomials built by adding the plus radii and removing the minus radii, using both ± copies:

| Mask | Add radii | Remove radii |
|---|---|---|
| A | 36,60,90,120 | 43,67,77,123 |
| B | 56,84,132,138 | 47,101,115,145 |

Each is one of the [published quartic units](https://github.com/eliottcassidy2000/math/blob/8113d18485a2f736d054bda0207ca34dc6ec96c5/research/gilbreath-octic-odd-unit-on-unreserved-boards.md). Both have zero lower moments and coefficient +1 at grade four. Since their centered fifth power sums vanish, each has coefficient −2 in grade five. The first switch is (z−1)A. The next two polynomials are
```
           P = (z−1)(zB−A),       Q = (z−1)(zA−B).
```
Both pay +1 at grade six. For P, the four masks by center and sign are +A at 0, −A and −B at 1, +B at 2. The radii are named: all 64 positions are distinct even though two masks share a center. Swapping A and B gives Q and preserves distinctness. The spanning diameters for the fifth and sixth units are 247 and 291, not asserted to be minimum.

The grade-seven coefficients of P and Q are 280694614 and −280694618. Their difference is 561389232; for example it follows from the centered sixth-power difference of B minus A divided by 720 and doubled. Thus z^561389233 Q−P pays exactly +1 at grade seven. Its two 64-slot pieces are disjoint by their spacing and the total diameter is 561389523. Translate each Laurent switch far enough if integer addresses must be nonnegative. Translation does not change the paid grade when all lower grades vanish.

The overlap test is indispensable. Applying a second formal (z−1) to the *same* quartic unit would put two copies at a center and need multiplicities, not a physical distinct-site subset. The two different masks make the first two neighboring translations work, while the difference in their higher jets sets the long grade-seven lag.

## A legal shorter quintic step on the frozen board

Reconstruct the [unreserved 390-toggle octic board](https://github.com/eliottcassidy2000/math/blob/7db9c01da6db30121893a46fdbfb32e67e86e1b7/research/gilbreath-octic-1048576-no-reserve-coprime-lag-repair.md) at width 1048576 and first hole 96768. Beyond the initial five templates, two new reflected units make the following pair legal:

| Center in pair slots | Orientation | Add radii in the positive template | Remove radii in the positive template |
|---:|:---:|---|---|
| 118473 | + | 36,132,176,198 | 91,125,137,215 |
| 122932 | − | 72,104,120,162 | 35,125,137,145 |

The 32 addresses are distinct, disjoint from all four touched-hole pair slots and all 390 prior repair slots, and actually have the incoming occupancy required by the signs. The paired grade-four change is zero. The individual grade-five coefficients are ±(center−2), so the resulting fifth change is −4459, compared with the earlier −86639 and −88988 legal examples. Append these toggles to the published first script before its Newton-jet check: the target jet and the independent original probe quotient through degree six are still identical. Testing the five earlier masks plus three fresh reflected templates gave twelve disjoint opposite-unit pairs on this board, of which this is the smallest absolute fifth change found. It was not a search over all templates. The other fresh template tested was add 48,162,176,216 and remove 55,155,179,217.

## Small replay

```js
const A=[[36,60,90,120],[43,67,77,123]], B=[[56,84,132,138],[47,101,115,145]];
const C=[[36,132,176,198],[91,125,137,215]], D=[[72,104,120,162],[35,125,137,145]];
const row=(T,c,s)=>T.flatMap((a,j)=>a.flatMap(x=>[[c-x,s*(1-2*j)],[c+x,s*(1-2*j)]]));
const six=(A,B)=>[...row(A,0,1),...row(A,1,-1),...row(B,1,-1),...row(B,2,1)];
const P=six(A,B), Q=six(B,A), L=561389233;
const p5=[...row(A,1,1),...row(A,0,-1)];
const p7=[...P.map(([x,s])=>[x,-s]),...Q.map(([x,s])=>[x+L,s])];
const boardMove=[...row(C,118473,1),...row(D,122932,-1)];
const bin=(x,j)=>{x=BigInt(x);let b=1n;for(let a=1n;a<=BigInt(j);a++)b=b*(x-a+1n)/a;return b;};
const jet=(T,r)=>Array.from({length:r+1},(_,j)=>T.reduce((s,[x,v])=>s+BigInt(v)*bin(x,j),0n));
for (const [r,T,u] of [[5,p5,1n],[6,P,1n],[7,p7,1n],[5,boardMove,-4459n]]) {
 const j=jet(T,r); if(new Set(T.map(([x])=>x)).size!==1<<r||j[r]!==u||j.slice(0,r).some(Boolean))throw Error("jet");
}
// To verify availability and preserve both original checks, insert this after
// the original replay's touched.size check:
for (const [p,s] of boardMove) {
 if (off.has(p)||touched.has(p)||S[p]!==Number(s<0))throw Error("unavailable switch");
 S[p]^=1; touched.add(p);
}
```

Three distinct mechanisms separate here: the [minus-one parity evaluation](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md) proves size rather than placement; the [periodic unit packing](https://github.com/eliottcassidy2000/math/blob/4f87bd9b3054065a2a1fa027850cbfcc0356a91e/research/gilbreath-quartic-unit-periodic-packing-and-legal-centers.md) proves disjointness but does not select a higher integer moment; the [affine midpoint lock](https://github.com/eliottcassidy2000/math/blob/82bf17b37bb11df9a19a52f2e44afd0688195c39/research/gilbreath-five-slab-quintic-six-slot-optimal-width.md) asks for fixed-width separation and lower per-slab quotas not present here. The integer-board replay is still a frozen probe, not an estimate for actual prime gaps.
