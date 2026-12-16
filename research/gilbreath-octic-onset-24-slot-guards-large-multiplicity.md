# Twenty-four-slot wrap guards give much larger exact octic fibers

Reuse the two exact bases of the [16-slot cyclic-guard construction](https://github.com/eliottcassidy2000/math/blob/3e9a757f836441108c66f513256f48f7f2dfbe6b/research/gilbreath-octic-onset-translation-families-neutral-guards.md) at width 2^20. The new 24-slot guards certify **853** placements for (16,320) and **681** for (32,192), in actual hole-start steps of 48 about 96,768. At every such placement they certify respectively **at least 2^3389 and 2^2701** distinct frozen subsets. No slab-quota condition is asserted after rotation, and this is not a prime-gap construction.

## Exact 24-slot alphabet

For each subset S⊆{0,…,23}, impose Σ_(j∈S) binom(j,k) = binom(24,k+1)/2 for k=0,…,3. An exhaustive split into two 12-bit halves gives these sixteen masks (low half first):
    
    2bc:3d4 1ea:578 35a:5ac a3a:5c5 566:66a da9:670 f19:6a4 d0e:70b
    2f1:8f4 0e6:95b 256:98f a99:995 5c5:a3a ca5:a53 e15:a87 d43:c2b

Their centered grade-four offsets are −498,−342,−258,−198,−132,−42,42,78,−78,−42,42,132,198,258,342,498. Translation leaves this centered coefficient unchanged since all lower centered moments vanish. If m words are chosen on each end, there are 16^m tuples per end, distributed among at most 996m+1 possible grade-four totals. Pair any two words-of-words with the same total, complementing the second tuple. By Cauchy–Schwarz the number of net-zero choices is ≥16^(2m)/(996m+1). Every choice gives a distinct subset.

## Replace only the ends of existing bases

For the first shape, each original guard has length 10,240. Replace the outermost 10,224 slots on each end by m=426 of the new blocks. The two retained 16-slot pieces have opposite Thue–Morse orientations, since their absolute start addresses are 16 and 0 modulo 32. Their grade-four contributions cancel. For the second shape replace the outermost 8,160 slots of each length-8,192 guard by m=340 blocks; the retained 32-slot pieces are individually neutral. Thus the original centered total through grade four stays zero with the same core and repairs, without even refitting the seed. The denominators in the bound above are 424,297 and 338,641.

Rotate by any multiple of 24 pair slots within the replaced lengths. Hole locations do not wrap. Every wrapped block has four zeros at W=1, while the cyclic discrepancy adds the fifth using W^b−1 (or W^(−b)−1), exactly as in the earlier bridge. Hence the hole-start intervals are [76,320,117,216] and [80,448,113,088]. The replacement trades fewer steps than the 16-slot lattice for a much larger choice at each step. Exponential counts concern frozen witnesses only.

```js
const scan=(n,r)=>{const C=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;}; const J=n/2, V=Array.from({length:n},(_,j)=>Array.from({length:r+1},(_,k)=>C(j,k))); const goal=Array.from({length:r+1},(_,k)=>C(n,k+1)/2);const L=new Map(),hit=[];for(let h=0;h<2**J;h++){let a=Array(r+1).fill(0);for(let j=0;j<J;j++)if(h>>j&1)for(let k=0;k<a.length;k++)a[k]+=V[j][k];let key=a.join(",");if(!L.has(key))L.set(key,[]);L.get(key).push(h);}for(let h=0;h<2**J;h++){let a=Array(r+1).fill(0);for(let j=0;j<J;j++)if(h>>j&1)for(let k=0;k<a.length;k++)a[k]+=V[j+J][k];for(let j of L.get(goal.map((g,k)=>g-a[k]).join(","))??[])hit.push(j.toString(16)+":"+h.toString(16));}return hit;};
for(const n of [8,16,24,32]) console.log(n,scan(n,3).length,scan(n,4).length);
```
