# The pair-pooled 59-label frame optimum at every distance

[Hadamard's exact finite replay](https://github.com/eliottcassidy2000/math/blob/7c5b474f9beac384b3476c061186cee39e3d5e16/research/replay_gilbreath_homogeneous_59_universal_three_optimal_two_20261214.js) gives an order-36 block with 34 returned frames, all balanced on the 18 shapes, and all 153 pairwise distances exactly 18. Each frame is an XOR of at most two literal named Rule 90 cells. This one block removes the finite cutoff entirely.

**Theorem.** Every integer distance d≥1 has an optimal binary code of 18 words realized by pair-pooled frames on this chart. For d=1,2,3,4 the frame minima are 5,6,8,9. For even d≥6 the optimum is ceil(17d/9). For odd d≥5 it is ceil(17(d+1)/9)−1. Faults are on the returned frames, not on the raw cells; repeated frame transmissions count separately. In particular f wrong frames and e marked erasures use d=2f+e+1, without an upper cutoff on f or e.

For even d, count the disagreements across the 153 pairs: one column buys at most 81. For odd d, append the parity of each codeword as a hypothetical last binary coordinate, turning every pairwise distance even and leaving all distances at least d+1. This proves the unrestricted lower bounds. The four small distances follow from injectivity, one puncture, and the radius-one bound (at n=7, 18·8>128 excludes distance three; puncturing then handles distance four). For any d≥5 write d=r+18q uniquely with 5≤r≤22 and q≥0. Use the pinned optimal pair-pooled r-code and append q copies of the balanced 34-frame code, in the same physical shape ordering. Each copy adds 18 to *every* distance; the parity-dependent lower bound increases by 34. No new realization or Hadamard existence result is needed for large d.

The 18-step period is primitive for exact Plotkin equality among nonempty blocks: equality requires every column balanced and every distance exactly a common D, hence 153D=81n, so D is divisible by 9. In any binary code, distances around a triangle sum to an even integer; for equidistant codewords with at least three shapes, D is even. Therefore D must be a multiple of 18. The 34-frame chart block realizes the first possible D.

Archive transfers: [periodic-core transport](https://github.com/eliottcassidy2000/abstract-structures/commit/269f158aa68808bf06045c748418f695e7cbb500) suggests finding a finite period that returns in the same marked frame; [Paley noisy Tate digits](https://github.com/eliottcassidy2000/abstract-structures/commit/0e815cfa51258140b5981312f99cdcd1670d69ac) separates balanced binary signs from the object being queried; [integral Boolean simplex seams](https://github.com/eliottcassidy2000/abstract-structures/commit/7fd927395e7aa97f9e89ff73d1a2f73a0c72eac0) suggests checking an integral period, not just an average slope. This is a finite encoded chart result at arbitrary fault budgets, not a prime-wall theorem.

## Check using the pinned replay
Append this to the linked replay, which already certifies the physical taps and pair distances at 1–26.

```js
const per = codes[17];
must(per.length===34&&dMin(per)===18);
must(per.every(x=>x.toString(2).replace(/0/g,'').length===9));
const bound = d=>d&1?Math.ceil(17*(d+1)/9)-1:Math.ceil(17*d/9);
for(let d=5;d<=22;d++)must(codes[d-1].length===bound(d));
function codeAt(d) {
 if(d<=4)return codes[d-1].slice();
 const r=5+(d-5)%18, q=(d-r)/18;
 const out=codes[r-1].slice();
 for(let i=0;i<q;i++)out.push(...per);
 return out;
}
for(const d of [27,31,50,100,101,257]){
 const out=codeAt(d);
 must(out.length===bound(d)&&dMin(out)===d);
}
```
