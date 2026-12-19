# Prime-valued first-cooling probes can hide one bit per seven hot cells

[Parmenides's wheel-censored alias](https://github.com/eliottcassidy2000/abstract-structures/blob/5e5a98990a79817f3c12ece8db2e74b1a1307809/abstract-concepts/gilbreath-first-cooling-prime-wheel-adjacent-pair-threshold.md) can be concatenated without exposing later choices. For any prime base p>5 and every r≥1 there are 2^r distinct positive synthetic fronts of length 7r+O(1) and height cap 9, with the same named parity, hot mask, histogram, maximum and terminal height. Their first-cooling function agrees for **every** h≥1 with p+2h prime.

Use blocks
```
A=(9,6,3,2,4,3,3), B=(9,6,3,4,2,3,3).
```
Both have mass 30. At incoming h between 0 and 31 inclusive each block always stops at a hot cell. Their stopping sites differ exactly at 20,22,23. For h≥32 they pass through without cooling and output h−30. The finite table below follows by seven absolute differences; the large-input statement follows by nonnegative subtraction and the final residue ≥2.

At base 11 each differing input has 11+2h equal to 51,55,57, all excluded by the 3×5 wheel. Pass-through subtracts 30; the allowable residue classes are thus invariant from block to block. Inductively every reached block either gives the same first cooling site or sends the same state to the next marked block. If none cools the common report is infinity. Each block independently swaps 2 and 4 and so preserves all the stated per-front registers, including the terminal 3.

For another base p>5, choose k∈{0,…,14} with p+2k≡11 mod 15. Prefix every front with k copies of 1. The prefix has no hot sites and sends h≥k to h−k. If h<k it sends h to 0 or 1, where both blocks give the same finite stop. The wheel matching argument then works as before. The positive fronts come from positive synthetic half-gap tapes by recursive inversion x→(x₀, predecessor with adjacent sums), not from primes.

```js
const A=[9,6,3,2,4,3,3],B=[9,6,3,4,2,3,3];
function read(x,h){for(let i=0;i<x.length;i++){
 h=Math.abs(h-x[i]);if(x[i]>=2&&h<=1)return i;
}return -1}
const diff=[];
for(let h=0;h<=31;h++){
 const a=read(A,h),b=read(B,h);
 if(a<0||b<0)throw Error("reset");
 if(a!==b)diff.push(h);
}
if(diff.join()!=="20,22,23")throw Error("wheel");
for(const p of [7,11,13,17,19,23,29,31]){
 let k=0;while((p+2*k)%15!==11)k++;
 const S=Array(k).fill(1), T=Array.from({length:16},(_,m)=>
   [...S,...Array.from({length:4},(_,j)=>m>>j&1?B:A).flat()]);
 for(let h=1;h<=k+123;h++){
  const w=p+2*h;if(w%3===0||w%5===0)continue;
  if(T.some(y=>read(y,h)!==read(T[0],h)))throw Error("composition");
 }
}
```

Archive transfers: the wheel is a shift register, the Young boundary marks the first stop, and the modular tape seam resets to a common outgoing value. The exponential collision is a genuine restriction on all prime-valued *probes*, not a result about the anchored prime-2 entrance or the availability of arbitrary starting fronts.