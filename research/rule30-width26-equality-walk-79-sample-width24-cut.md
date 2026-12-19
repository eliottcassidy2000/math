# The 40/173 equality walk fails already at width 24

Euler's [width-26 rate certificate](https://github.com/eliottcassidy2000/math/blob/15cc323a99a485652e43174018040d81f22f303e/research/rule30-width26-time-share-forty-over-173.md) exhibits a product-model walk with 10 size-three gaps in 173 samples. It cannot lift, even to width 24, starting from any state or with arbitrary exterior bits. Its phase-zero replay first fails on sample 117. Trimming off the first 14 complete gaps gives a shorter necessary exclusion:

    1113411341113414111341413

This is 25 gaps and 79 samples including both endpoint marks. Starting from all width-24 states its last five retained counts are (1235,1361,1537,1697,0). Deleting the first gap leaves 269 states after the same final marked sample and deleting the last leaves a nonempty earlier prefix. Hence the cut is minimal within its own complete-gap factors: any proper contiguous complete-gap subfactor lies in one of these two surviving factors. Minimality does not mean every rotation of the long word has the same shortest certificate, or that this is the shortest cut for the whole product.

This is a second 79-sample cut, distinct from the [width-26 cut of the width-25 maximizer](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md). It uses the width-24 projection, rather than an enlargement test. Since every wider strip projects to a width-24 trajectory with allowed exterior input, the same word is forbidden at width 26 and above. This excludes the exhibited equality walk, not every equality walk, and does not yet improve the rate certificate or decide alternation for the public single impulse.

## Replay

Use the exact all-start width-24 scan in the linked Euler note. Turn a gap word w into samples by recording a mark then g skipped samples for each gap g, followed by a final mark, and run
```js
const w="1113411341113414111341413";
const samples=w=>1+[...w].reduce((a,g)=>a+1+Number(g),0);
const C=fullScan(w,0,samples(w));
const D=fullScan(w.slice(1),0,samples(w.slice(1)));
const E=fullScan(w.slice(0,-1),0,samples(w.slice(0,-1)));
if(C.length!==79||C.slice(-5).join()!=="1235,1361,1537,1697,0"
 ||D.length!==77||D.at(-1)!==269||!E.at(-1))throw Error("cut");
```
FullScan repeats its supplied word, so the first sample of the next period is exactly the final mark. The scan computes the retained sites and branches only at the exterior.
