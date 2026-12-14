# An eight-row block reduces the spike shadow exponent to 3/8

Extend the [two-row spike estimate](https://github.com/eliottcassidy2000/math/blob/c00a18218de906f5bfcda0e176b87c9786f52303/research/gilbreath_single_spike_two_step_pascal_shadow_20261214.md), using the [atlas's Lucas-address Pascal cone](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md). On a finite nonnegative tape with one spike U and all other values at most M, the cells >U/2 follow the exact Pascal parity cone through depth d if

    U > 64 M · 8^floor(d/8).

In particular the sufficient contrast grows as O(2^(3d/8) M), base about 1.297 per row, rather than sqrt(2) per row. At aligned depth 8k, all low heights are at most B=8^k M and high losses from U are at most (8/7)(8^k−1)M. Neither optimal growth nor prime realization is asserted.

## Block rule

Call a block of R updates aligned when R is a power of two dividing the starting row number. By Lucas, all high inputs on that row have the same column modulo R. Each R+1 site window therefore has no high inputs, a single high input, or two highs at its endpoints. Suppose the low input heights are ≤B and high losses are ≤L. Use sufficiently separated bands through the block. If an isolated spike within such a window gives a low output ≤b_R B whenever its marked position is interior, then the new loss and low bounds can be taken as

    L' = L + R B,
    B' = max(B, b_R B, L + (R−2) B).

With no high input, the absolute difference never increases the cap B. With just an endpoint high input, it stays high and pays at most R sibling values formed solely from the low inputs. With just an interior high input use the isolated-spike low bound. With both endpoints high, each of the last two parents has followed a large endpoint up its own boundary. The two charge totals are the two edge sums of the same middle word of length R−1. The final term of those sums is shared; the other R−2 row-wise differences have magnitude ≤B. Their endpoint losses differ by at most L. This proves the block rule. In particular L rather than twice L suffices because both losses are nonnegative.

## Bootstrap and separate the bands

Hadamard's two-row estimate from (0,B) gives b_4≤2. For an isolated spike through eight rows, use the block rule twice with R=4: after four rows L≤4B and the low cap ≤2B; after eight rows the low cap is at most max(2B,4B,4B+2·2B)=8B. Thus b_8≤8. A spike contrast U>32B suffices for this local b_8 argument by the existing two-row estimate; alternatively applying the two-row update four times from (0,B) keeps all losses ≤16B and lows ≤8B.

Now run the R=8 rule globally with (L,B) initially (0,M) and thereafter L≤8B/7. The hypotheses give B'≤8B and L'≤ L+8B, preserving L'≤8 B'/7 when the new chosen envelope is B'=8B. Explicit iteration gives the aligned estimates in the statement. For intermediate rows, conservatively start from L≤2B and use the two-row update (L,B)→(L+2B,max(L,B)) four times. It keeps all intermediate losses ≤32B and lows ≤16B, so U>64B makes every mixed comparison subtract the low side from the high, and preserves strict separation by U/2. This also justifies each local single-spike R=8 application (its actual spike is at least U−2B>32B). A last incomplete block only needs the intermediate estimate. At every step the high indicators are exactly their XOR update. All claims concern windows with actual parents, so finite truncation is harmless.

## Replay

```js
function test(a,U,M,d){
 let L=0,B=M;
 const seed=a.indexOf(U);
 for(let t=0;t<=d;t++){
  for(let j=0;j<a.length;j++){
   const z=seed-j,high=z>=0&&(z&t)===z;
   if(high!==(a[j]>U/2))throw Error(["indicator",t,j]);
   if(t%8===0&&(high? U-a[j]>L : a[j]>B))throw Error(["band",t,j]);
  }
  a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));
  if(t%8===7){L+=8*B;B*=8;}
 }
}
let s=7;function rand(n){s=(Math.imul(s,1664525)+1013904223)>>>0;return (s>>>8)%n;}
for(let z=0;z<1000;z++){
 const n=17+rand(79),d=7+rand(n-7),M=1+rand(20),U=64*8**Math.floor(d/8)*M+1;
 const a=Array.from({length:n},()=>rand(M+1));a[rand(n)]=U;
 test(a,U,M,d);
}
```
