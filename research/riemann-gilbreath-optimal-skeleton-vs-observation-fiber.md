# An optimum skeleton need not saturate its observation fiber

In the [fixed 1155-wheel frame](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md), primitive packing counts paths forced through a chosen chain of marked seams. For an independent check, compile the word of an attaining skeleton, keep its initial and terminal full states, but remove all internal seam restrictions. This counts *all* paths with that observation.

| Packing cutoff | Skeleton | Full fiber of its selected word |
|---|---:|---:|
| 18 | 84934656 | 113246208 |
| 21 | 150994944 | 150994944 |
| 28 | 226492416 | 226492416 |
| 30 | 226492416 | 226492416 |

This does not maximize the full fiber over all words. The same start and terminal states apply to all four rows: [557,5,2,1,1] and [622,4,1,1,1], at physical offsets 15 and 625. Since the wheel position tracks twice the sum of gaps, and each word has fewer than 200 steps of size at most five, the modular endpoint permits no other physical span.

## The escaping quarter

At cutoff 18 every full-fiber path still passes the chosen seams at offsets 340 and 361. At the two chosen interior seams, offsets 355 and 357, exactly 84,934,656 paths remain, i.e. 3/4 of the full fiber. No other selected seam loses a path. The local segment has the four alternatives 335424, 353424, 515424, 533424; the third replaces the ternary prefix by 515. After four gaps, 5154 has span 15 as do the other three, but its marked state differs. After five gaps the same distinction survives; the last 4 heals it. The aggregate label and the total span never changed. A common position is not a common state, and a selected seam is not necessarily a dominator of the full transfer.

## Exact replay

Use the `autom` function in [Euler's replay](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md). The following applies the sum-product labeled transfer to each recorded word; the packing calculation instead maximizes a product.

```js
const {S,T}=autom(1155,4);
const start=S.findIndex(x=>x.join()==="557,5,2,1,1");
const end=S.findIndex(x=>x.join()==="622,4,1,1,1");
const words=[
 [18,"0000011110113021001111111111001100012100030302000111111110011000011011011011111100111100000011110110110111100000011111111001101130300000311111110011000000012111011110000",113246208n],
 [21,"0000011110113021001111111111001100012100030302000111111110000001111011011011111100111100000011110110110111100000011111111001101130300000311111110011000000012111011110000",150994944n],
 [28,"0000011110113021001111111111001100012100030302000111111110000001111011011011111100111100000011110110110111100000011111111001101101101100201100110011000000012111011110000",226492416n],
 [30,"0000011110113021000000000011001100012100030302000111111110000001111011011011111100111100000011110110110111100000011111111001101101101100201100110011000000012111011110000",226492416n],
];
for(const [k,w,n] of words){
 let F=new Map([[start,1n]]);
 for(const e of w){
  const N=new Map;
  for(const [i,c] of F)for(const j of T[i][+e])N.set(j,(N.get(j)||0n)+c);
  F=N;
 }
 if(F.get(end)!==n)throw Error("fiber "+k);
}
```

A full-state seam at time t and state j is universal exactly when its forward count times its backward count is the total. Applying this test gives the offset-355/357 discrepancy above. The distinction parallels the archive's first-hit versus later-meeting distinction in Collatz and the fixed-span versus full-exit distinction in Gilbreath: returning to the same register after a block does not mean the intermediate marked cuts were shared. This finite wheel count supplies no prime-adjacency claim.
