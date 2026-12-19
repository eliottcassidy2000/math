# The width-29 strip shortens the same Rule 30 cut to 73 samples

For the alternating-center strip, a single extra spatial bit shortens [the preceding cut](https://github.com/eliottcassidy2000/math/blob/8eaa22cbc3710871aef1203e4982a13b90db3111/research/hadamard-rule30-width28-134-sample-equality-cut.md) to the complete factor `41134111341411134113411` (23 gaps, 73 samples including the final mark). Use the same projected prefix with all 32 lifts per retained width-24 state. The last seven width-29 bank sizes are 6316, 7215, 8219, 9551, 2442, 2759, 0.

For comparison, the same sound upper-bank test at widths 26, 27, 28, 29 first goes empty at samples 189, 134, 134, 73 respectively for the infinite cyclic candidate. These are exclusion times of the hybrid certificate, not assertions of actual realizability immediately before them.

```js
const w="411341113414111341134113424414134111342441413";
for(const [width,end,bank] of [[26,189,9880],[27,134,19760],[28,134,39520],[29,73,79040]]){
 const r=hybrid(width,w,0,32,end);
 if(r.n!==end||r.C[0]!==bank)throw Error("projection");
 if(width===29&&r.C.slice(-7).join()!=="6316,7215,8219,9551,2442,2759,0")throw Error("width-29 receipt");
}
```

This excludes a larger cylinder of sample words; it does not settle width-29 optimal density, singleton balance, or aperiodicity.


## Shift the starting mark before widening

Within the same word, skipping 15 gaps drops the width-27 certificate from 134 to 88 samples, giving the shorter forbidden factor `3411341134244141341113424` (24 gaps and 90 samples including both marks). This is a fresh unrestricted start at the new phase, not an inference from a failure on a longer cone. Skipping 4, 8, 12, 13, 14, 15 gaps gave failures at 121, 110, 94, 92, 90, 88 respectively. Skipping 16 instead gave failure at 139, so the extra shortening is not monotone. These cuts overlap but should be tested independently in the gap graph.

```js
const w="411341113414111341134113424414134111342441413";
const u=w.slice(15)+w.slice(0,15);
const r=hybrid(27,u,0,32,88);
if(r.n!==88||r.C[0]!==7088||r.C.slice(-4).join()!=="2911,3426,4026,0")throw Error("shifted cut");
```
