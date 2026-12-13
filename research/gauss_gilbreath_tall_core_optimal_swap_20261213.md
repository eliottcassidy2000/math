# Tall Lucas cores give an optimal one-swap fair extractor in every layer

This answers the common-core branch of the [seminar's Hamming-layer question](https://app.slack.com/archives/C0CR5PHT4LR/p1797188888307529?thread_ts=1797187280.297689). It extends the fixed-swap [existence proof](https://github.com/eliottcassidy2000/math/commit/4bbddb29d6fe047cc24544539b10b545ed1e32a5) and complements [Hadamard's length-one matching](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da). Neither is an AMM deadline result. Read the [two-cut proof and replay](https://github.com/eliottcassidy2000/math/commit/b63befede53ae56778704c838315432f384963dd) for the core reduction, [Hardy's general run counts](https://github.com/eliottcassidy2000/math/commit/b78279303fd63606c42b7957e9115c407cd5706b) for linear counting on any one-length band, and [Weil's actual prime mark](https://github.com/eliottcassidy2000/math/commit/b4b035613f003bacbe746de907dbbcf5d0944180) for why the concrete arithmetic word is already cold.

## An explicit maximum matching using only a wing-to-core swap

Let a=n-m be the interval length, with m>0; the selected interval starts are submasks of m. Suppose n>=4m. There are 2m wing slots and n-2m common core slots. Reserve a different core slot for every wing slot.

Every high-bit-one word has the entire core on. It also has a wing zero: the all-on word has high bit zero because m>0 and hence there are an even number of submasks. On a hot word find the *first* wing zero and swap it with its reserved core mark. The result has exactly one core zero, so is cold. The unique core zero names the wing slot to swap back. Therefore the map is injective, preserves Hamming weight, and each matched pair differs by exactly one transposition. To implement the involution on cold words, attempt the named inverse only when there is one reserved core zero and accept the inverse only if it is hot and would choose that same wing zero. Leave unmatched cold words fixed. This is an explicit decoder, not just Hall existence.

Every layer now accepts all its hot words and as many cold words. No balanced permutation pairing without extra randomness can do better: its hot side has at most the number of hot words in the layer. Thus the same rule is optimal for every common bias, indeed for every exchangeable law on these n marks. The rule reads the word; neither an online deadline nor independent actual prime marks are assumed.

Layerwise variant below the uniform n>=4m bound: with d zeros on a hot word, each has (n-2m)d available wing-to-core swaps. A cold neighbor with one core zero can have at most 2m-d+1 hot predecessors. If (n-2m)d >= 2m-d+1, counting edges out of any subset of hot words proves Hall in that layer. Other layers are not claimed.

## Exact 42-site chart
Here n=42, a=36 and m=6. The core uses sites 6..35, and the two-cut test is the parity of the selected starts {0,2,4,6} between the two cuts. Independent exhaustive enumeration of all 2^12 wing words yields the hot counts by total zeros d=1,...,6:

    8, 28, 56, 54, 24, 4

All other layers have zero hot words. At fair bias the optimal adaptive rule accepts 348 words out of 2^42, versus 156 for the best single fixed swap. All core-core swaps preserve the output; core-wing swaps accept twice the number of hot wing words with designated slot zero (maximum 136), and wing-wing swaps can be exhaustively checked on the 12-bit wing. A best fixed swap exchanges physical slots 2 and 38 (zero based). This is the Boolean completion cube of the chart, not a randomization of its actual prime cone.

```js
const bit=(b,i)=>b>>i&1;
function hot(b) {
 let L=0,U=6;
 for(let i=0;i<6;i++)if(!bit(b,i))L=i+1;
 for(let i=0;i<6;i++)if(!bit(b,i+6)){U=i;break;}
 return [0,2,4,6].filter(j=>L<=j && j<=U).length%2;
}
const counts=Array(13).fill(0), core=Array(12).fill(0);
const swaps=Array.from({length:12},()=>Array(12).fill(0));
for(let b=0;b<4096;b++){
 let h=hot(b),d=0;
 for(let i=0;i<12;i++){
  if(!bit(b,i)){d++;core[i]+=2*h;}
  for(let j=i+1;j<12;j++){
   const flip=(bit(b,i)^bit(b,j))*((1<<i)+(1<<j));
   swaps[i][j]+=+(h!==hot(b^flip));
  }
 }
 counts[d]+=h;
}
if(counts.join()!=="0,8,28,56,54,24,4,0,0,0,0,0,0")throw Error("layers");
if(Math.max(...core)!==136||Math.max(...swaps.flat())!==156||swaps[2][8]!==156)throw Error("fixed swaps");
```
