# Rule 30 paired selectors through 256: repeated fixed cleanup continues

Immediate continuation of [the depth-192 necklace-seeded guarded-packed verifier](https://github.com/eliottcassidy2000/math/blob/c4d8f289708b5db8ef1e09c524c60a372b890556/research/erdos-rule30-necklace-packed-tail-selectors-depth192.md). At K=256 the SAME 800-bit Y followed by five copies of the SAME 56-bit C fully selectively resets ordinary recurrent states and preserves the reject mark at every individual step. No new pulse search.

- recurrent states 25,394 (maximum period 48); safe prefix L=31,236.
- after Y, C, C, C, C, C, ordinary support sizes 64,30,11,6,2,1 and nonzero tail widths 104,70,48,25,13,0.
- W=4,140, paired physical width 35,377. The marked state never meets the ordinary support (guard test per named trajectory and step). 33,328,788 literal trajectory/step checks for the productive prefix; three further redundant C pulses also leave the certified result intact.
- The final ordinary support is {0}; the mark returns to itself at every pulse. Downward inheritance certifies every depth through 256 using [the paired prefix/downward compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/3cba56e30d0e2f5ee70b25190958c4024d27080a/abstract-concepts/rule30-tail-embedding-depth127-repeated-cleanup-certificate.md). Each physical selector at 256 accepts 4^256−3 guesses.

## Exact replay

Use the verbatim Y,C, bank(), raw(), and packedTrial() definitions in the linked depth-192 source. Then:

```js
const z=packedTrial(bank(256),[Y,C,C,C,C,C]);
if(z.n!==25394||z.P!==48||z.L!==31236||z.W!==4140||z.width!==35377||z.checks!==33328788||JSON.stringify(z.stages)!==JSON.stringify([{count:64,tail:104},{count:30,tail:70},{count:11,tail:48},{count:6,tail:25},{count:2,tail:13},{count:1,tail:0}]))throw Error("depth256");
console.log(z)
```

A single guard-arithmetic packed simulation was used at 256; the independently matching scalar/packed checks at 192 establish fidelity of the implementations on that earlier rung. No uniform tail-shrinking theorem is claimed: e.g. this new tail first shrinks 104 to 70, not by a universal factor 1/2. The observed repeated cleanup remains a finite certificate only, and the forward impulse-center prizes remain open.
