# Five deep positions are sharp when the error is in a raw gap parity

The [million-append certificate's five endpoints](https://github.com/eliottcassidy2000/math/blob/a4fe1f847597ee32450d55fe76691340209e3170/research/gilbreath-million-append-fault-bank-and-shared-raw-reads.md) need 1,1,1,2,2 deep ones. Four deep positions suffice if one *deep report* is wrong. When the wrong bit is instead **one original half-gap parity** used to compute the deep reports, the exact minimum is **five distinct depths**. The same fault can change several deep reports together, and all five endpoints share the physical history. The shallow data and the five required charges are trusted. This is an application of the atlas [whole noisy report fiber principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/noisy-report-fiber-and-later-gateway-outages.md), not another prime cutoff.

**Witness.** In this order use depths (262,258,278,334,291). In the five rows the true depth masks, low bit first, have integer encodings (28,25,3,3,3). A single erroneous raw parity at relative address s toggles exactly the coordinates whose depths contain s as a bitwise submask. The nonzero toggle masks for one row are (4,8,13,16,31). This follows directly from the binary expansions: depth 258 is the common core; 262 adds bit 4, which is shared with 278 and 334; their remaining generators are separate; depth 291 adds a disjoint set of bits. Checking the zero toggle, the five single toggles, and their pairwise XORs leaves minimum weights (1,1,2,2,2) respectively. Hence every true row has raw Hamming distance at least 3 to the set of below-target cases. In fact all five distances are exactly 3. This certifies detection against all one-error alternatives and accepts every one-error corruption of the genuine physical history.

A raw address is shared across endpoints, but it cannot defeat the proof: for a false history to invalidate the conjunction it must lower at least one row, and that row needs at least three changed raw coordinates. No assumption of independent errors across rows is made. Evaluating all five depths at all five endpoints in this witness reuses **138 distinct original gap parities**; this is a cost of the witness, not a lower bound on physical reads.

**Lower bound.** Submask 0 belongs to every depth mask, so its flip complements every measured bit at that endpoint. At either endpoint requiring two ones, any robust bank must have at least two ones and two zeros. A four-depth bank would therefore have two of each. Pick a depth maximal under bitwise containment. Its own raw address flips that depth and no other among the distinct bank depths. If its bit is 1, the singleton flip reduces the count to one. If it is 0, the full complement followed by that singleton flip reduces the count to one. Either gives raw distance at most 2 to a below-target case. Thus four cannot correct one raw error in this model, regardless of how far down the edge it reads. In particular an all-ones bank, so useful for direct-report faults, is defeated by just one raw bit in the current model.

## Replay

Generate the local parity columns as in the [previous audit](https://github.com/eliottcassidy2000/math/blob/a4fe1f847597ee32450d55fe76691340209e3170/research/gilbreath-million-append-fault-bank-and-shared-raw-reads.md#replay), exposing its functions subsets and col, and array M. Append this check:

```js
const D=[262,258,278,334,291];
const raw=[...new Set(D.flatMap(subsets))];
const T=[...new Set(raw.map(s=>D.reduce((v,d,i)=>v|(((s&d)===s?1:0)<<i),0)))].sort((a,b)=>a-b);
const V=M.map((_,r)=>D.reduce((v,d,i)=>v|(((col(d)>>r)&1)<<i),0));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
if(T.join()!=="4,8,13,16,31"||V.join()!=="28,25,3,3,3")throw Error("shape");
let H=new Set([0]),mins=[];
for(let e=0;e<=3;e++){
 mins.push(V.map(v=>Math.min(...[...H].map(h=>pc(v^h)))));
 H=new Set([...H,...[...H].flatMap(h=>T.map(t=>h^t))]);
}
if(mins[2].join()!=="1,1,2,2,2"||mins[3].join()!=="0,0,1,1,1"||
   new Set(raw.flatMap(s=>M.map(t=>s+t))).size!==138)throw Error("cost");
```
