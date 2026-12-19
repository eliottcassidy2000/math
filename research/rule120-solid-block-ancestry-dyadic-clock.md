# Rule 120: exact solid-block ancestry and the unique recurrent nonsingleton orbit

This is a nonlinear control for the [eight quiescent left-permutive rules](https://github.com/eliottcassidy2000/abstract-structures/blob/dc81462a2bc4dd56b0f1fef6c51d1290c1291fa8/abstract-concepts/wolfram-quiescent-left-permutive-run-minimum-classification.md) and the [fixed-seed additive solid-block criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/1f29a1753d924373c9a974949bf2d5c722bde2c1/abstract-concepts/additive-wolfram-solid-interval-fixed-seed-criterion.md). It concerns public, finite Rule 120 orbits, not stationary-center parity in Rule 30.

Let the inverse depth be the number of backwards steps before the finite inverse first fails. For a solid block of m ones this is:

| m | Maximum finite inverse depth |
|---|---:|
| 1 | unbounded |
| m = 2 mod 3 | 0 |
| m = 3k, k ≥ 1 | 2·4^v − 1 |
| m = 3k+1, k ≥ 1 | 4·4^v − 1 |

Here **v is the valuation ν₂(k)**. In particular the orbit beginning with two adjacent ones hits solid blocks of lengths **2, 3, 4, 6, 7, 12, 13, 24, 25, …** at times **0, 1, 3, 7, 15, 31, 63, 127, 255, …**. Up to translation, that orbit is the only one with repeated nonsingleton solid-block hits: every other finite seed has at most one. A singleton remains a singleton, and is outside the nonsingleton statement.

## 1. Triangular inverse and the failure test

Use the frame of the rightmost 1, indexing from right to left. Rule 120 is `l XOR (c AND r)`, so its normalized forward step at index j is `z[j] XOR (z[j−1] AND z[j−2])`, with negative indices zero. Thus one backward step is triangular: compute new bits from right to left, using the two *new* bits already read.

The first m inverse bits of a solid m-block coincide with those of an auxiliary row initially all ones on nonnegative indices. As long as the last two new bits in its first m columns are not both one, the zero tail inverts to a zero tail. If both are one, the zero tail inverts to an infinite string of ones; no finite predecessor exists. Hence the first positive backwards time when both boundary bits are one is the failing step.

## 2. Clock doubling in space and quadrupling in time

Set L=3·2^v and H=2·4^v. The first L columns of the all-ones auxiliary row are periodic in backward time with period H, return to all ones at time H, and the last column is one exactly at multiples of H. The base L=3 is the alternation of `111` and `110` in the right-to-left frame.

For the induction, the first two bits A,B of the *next* L-block change only at a pulse of the last bit of the first block. The pulse is accompanied by a one in the penultimate column, since the entire first block is then all ones. A toggles at each pulse. B toggles when a pulse coincides with the newly computed A=1. Therefore AB takes values **11, 01, 10, 00** in four successive H-time bands.

In the first band the second block copies the first, with the same 11 boundary and same initial word. At its last tick the first block must be `110…0`: one forward step from the upcoming all-ones state gives exactly that word. At the first reset the new pair is 01, so triangular inversion of the zero remainder leaves it zero. It remains zero in the next two bands because neither boundary pair is 11. When the pair recurs to 11 at time 4H, inversion of the zero remainder generates all ones. This proves the pulse statement for spatial width 2L and time period 4H.

For any m strictly between L and 2L, the failing time for m=L+1 is 2H, and for m=L+2 it is one. For L+3≤m<2L the test within the first band is identical to the smaller width m−L. Its first failing time is strictly below H by induction. At m=2L the first failure instead occurs at 4H, the new pulse. These reductions give exactly the valuation formula above: adding L to a smaller multiple or successor of a multiple of three does not change the relevant valuation unless it crosses the pulse width case.

## 3. Terminal ancestors separate the fixed orbits

For any backwards time n with 0≤n<H, the auxiliary row is spatially periodic with block length L. Indeed the updates at the starts of its repeated blocks have no incoming carry: the new last bit of the preceding block is zero at all positive n<H. The same applies at width 2L up to time 4H.

Let k=2^v K with K odd. At the **last successful** inverse step for length 3k, the root consists of K copies of an adjacent pair, separated by L−2 zeros. At that step for length 3k+1, the root consists of (K+1)/2 adjacent pairs, separated in the repeated 2L block pattern by (K−1)/2 interleaved singletons. Its first pair occupies indices 0 and 1; its first singleton, if present, is at index L+1. These descriptions follow from the block at times H−1 and 2H−1 respectively; exterior zeros are not counted.

If K>1, the two root types are distinguishable (one has no singleton, the other does) and each determines L and K from its run positions. A block m=2 mod 3 is already a terminal root, and if m>2 it has no collision with these roots. Only the adjacent pair root is shared, exactly by the two lengths L and L+1 at each scale and by length 2 itself. Unique backwards reconstruction up to translation now proves the fixed-orbit classification.

## Replay

Checks every width through 257, including the terminal word, and every forward time through 2047 of the adjacent-pair seed.

```js
console.log((()=>{

const bit2=k=>{let v=0;while(k%2===0){k/=2;v++;}return v;};
function predict(m){
 if(m===1)return {D:Infinity,root:[1]};
 if(m%3===2)return {D:0,root:Array(m).fill(1)};
 const k=Math.floor(m/3),v=bit2(k),L=3*2**v,H=2*4**v;
 const D=(m%3===0?H:2*H)-1;
 const root=Array.from({length:m},(_,j)=> j%L<2 && (m%3===0||((j/L)|0)%2===0||j%L===1)?1:0);
 // odd blocks in the second family carry a singleton at offset 1
 while(!root.at(-1))root.pop();
 return {D,root};
}
function calc(m){
 if(m===1)return {D:Infinity,root:[1]};
 let w=Array(m).fill(1);
 for(let t=1;t<=200000;t++){
  const z=[];for(let j=0;j<m;j++)z.push(w[j]^(j>=2?z[j-1]&z[j-2]:0));
  if(z[m-1]&&z[m-2]){while(!w.at(-1))w.pop();return {D:t-1,root:w};}w=z;
 }throw Error("bound");
}
for(let m=1;m<=257;m++){
 const p=predict(m),q=calc(m);
 if(p.D!==q.D||p.root.join()!==q.root.join())throw Error("m="+m);
}
let w=[1,1],hits=[];
for(let t=0;t<=2047;t++){
 if(w.every(Boolean))hits.push([t,w.length]);
 const z=Array.from({length:w.length+2},(_,j)=>(w[j]??0)^((w[j-1]??0)&(w[j-2]??0)));
 while(!z.at(-1))z.pop();w=z;
}
const want=[[0,2],...Array.from({length:11},(_,i)=>{const r=i+1;return [2**r-1,3*2**Math.floor((r-1)/2)+Number(r%2===0)];})];
if(JSON.stringify(hits)!==JSON.stringify(want))throw Error("solid hits");
return hits;
})());
```
