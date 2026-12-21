# The first optional prime has an exact dyadic visibility delay

Fix a prefix of a>=1 points, then a consecutive block of t>=2 optional points, then one fixed terminal point. Compare parity bottoms at that terminal point across deletion patterns **retaining the same number r** of optional points. No prefix bits need to be known. Bits throughout are normalized point parities, as in the [transposed Pascal deletion formula](https://github.com/eliottcassidy2000/math/blob/477f258eafd85c4ea0170b9d96a792a446da41e2/research/cauchy-gilbreath-omission-parity-transposed-pascal-theorem.md).

The sharp first retained counts at which an adjacent optional-bit XOR can be recovered from these equal-count contrasts, allowing all widths up to the indicated count, are:
* If a is even, **one** for every adjacent pair.
* If a is odd, **two** for every adjacent pair except the first.
* For that first pair the exact threshold is **2^v₂(a+1)**. If the threshold is at least t, there is no such equal-count contrast: r=t offers only one tape. The same convention applies to the other pairs.

In particular, for an odd prefix with 2^v₂(a+1)>=t, all contrasts can recover relative parities of the remaining t−1 optional points but are completely insensitive to the first optional bit. The delay can be arbitrarily large as a grows, independently of the values of the points. This is a statement about equal-count parity contrasts, not an integer failure or a claim that absolute parity with calibrated prefix is blind.

## Proof

With r retained optional points there are a+r+1 retained points in all. The weight of retained optional rank j, indexed from zero, is binom(a+r,a+j) mod 2. The contribution of the fixed prefix and terminal point cancels between any two tapes of equal cardinality. Swap adjacent optional positions k,k+1, keeping exactly one of them. Its retained rank can be j iff j<=k<=t-r+j-1. The contrast gives exactly the named adjacent XOR if that slot has weight one, i.e. if (a+j) AND (r-j) = 0.

For even a, r=1 and j=0 see every pair. For odd a, the r=1 weight vanishes; r=2 and j=1 have weight one and see every pair except the first (provided r<t). The first optional point, whenever retained, is always rank zero; its weight is one iff a AND r=0. The least positive such r is the lowest zero bit of a, namely 2^v₂(a+1). Until then *every* contrast is independent of the first optional bit, so combining them cannot beat the bound. At that threshold and r<t, swap the first two optional points with the same r−1 later ones to attain it.

This gives a simple way to design which prime-adjacency comparisons survive the binary shadow before pursuing the much harder question about integer overflow and a uniformly renewing prime anchor.

## Finite check of the rank-selector formula

```js
let Q=0;
function test(a,t){
 const first=Array(Math.max(0,t-1)).fill(null);
 for(let r=1;r<t;r++)for(let j=0;j<r;j++){
  if(((a+j)&(r-j))!==0)continue;
  for(let k=j;k<t-r+j;k++)first[k]??=r;
 }
 let d=1;while(a&d)d*=2;
 const want=first.map((_,i)=>{let r=!(a&1)?1:i===0?d:2;return r<t?r:null});
 if(first.join()!==want.join())throw Error(JSON.stringify({a,t,first,want}));
}
for(let a=1;a<=2048;a++)for(let t=1;t<=32;t++){test(a,t);Q++;}

if(Q!==65536)throw Error("coverage");
console.log(Q);
```
